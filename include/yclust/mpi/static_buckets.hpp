#pragma once
#ifdef YCLUST_HAS_MPI

#include "yclust/engine/bucket_slices.hpp"
#include "yclust/mpi/bucket_sync.hpp"
#include "yclust/mpi/mpi_grid.hpp"

#include <array>
#include <cstring>
#include <queue>

namespace yclust::mpi {

// A lane contains the same local rank on up to four neighbouring shared
// memory groups. The membership never depends on local input or SHM space.
class StaticBuckets {
    static constexpr unsigned group = 4, max_waves = 4, candidates = 128;
    static constexpr size_t byte_limit = 1u << 20;
    const MpiGrid& grid_;
    MPI_Comm lane_ = MPI_COMM_NULL;
    int rank_ = 0, size_ = 0;
    std::array<StaticBucketStats, max_waves> stats_{};

    // Tie break by input position, not the thread which did the scan.
    using Candidate = std::pair<uint64_t, size_t>;
    using Heap = std::priority_queue<Candidate, std::vector<Candidate>, std::greater<Candidate>>;
    struct Load {
        uint64_t work = 0;
        Heap top;
        void offer(Candidate c) {
            if (top.size() == candidates) {
                if (c <= top.top()) return;
                top.pop();
            }
            top.push(c);
        }
    };
    using Loads = std::array<Load, max_waves>;
    struct Header { uint64_t ordinal, rows, work; };

    // Estimate work without pulling sequences. Entry.key already contains
    // the root at partition time. Later waves still resolve fresh roots.
    // A fixed band is common to all buckets. The hot-bucket validator caps
    // probes per row, so do not extrapolate quadratic work to large runs.
    using Members = std::vector<std::pair<uint64_t, uint32_t>>;
    template<class Entry>
    static uint64_t estimate(const std::vector<Entry>& entries, const RangeSpan& s, Members& tmp) {
        const size_t n = s.length + size_t(s.head_count);
        if (n > yclust::detail::max_unsplit_bucket) return n;  // no distinct pivots
        if (n == 2) {
            const auto& a = entries[s.offset];
            const auto& b = entries[s.offset+1];
            return a.key == b.key ? n : n + std::min({a.length, b.length, 65536u});
        }
        // Match the two longest representatives per root. Do not mutate the
        // input, which is also used to construct future wave snapshots.
        tmp.clear();
        const auto add = [&](size_t first, uint32_t count) {
            for (size_t j = first; j < first + count; ++j)
                tmp.emplace_back(entries[j].key, entries[j].length);
        };
        add(s.head_offset, s.head_count);
        add(s.offset, s.length);
        std::sort(tmp.begin(), tmp.end(), std::greater<>{});
        if (tmp.front().first == tmp.back().first) return n;
        uint64_t residues = 0, reps = 0;
        for (size_t i = 0; i < n; ++i) {
            if (i >= 2 && tmp[i].first == tmp[i-2].first) continue;
            residues += std::min(tmp[i].second, 65536u);
            ++reps;
        }
        return n + residues * std::min<uint64_t>(40, reps - 1) / 2;
    }

    static void append(std::vector<char>& buf, const void* src, size_t n) {
        const auto offset = buf.size();
        buf.resize(offset + n);
        std::memcpy(buf.data() + offset, src, n);
    }

public:
    static constexpr size_t spare_bytes = max_waves * byte_limit;
    static constexpr size_t spare_spans = max_waves * candidates;
    static bool eligible(float similarity) noexcept { return similarity < 0.62f; }

    explicit StaticBuckets(const MpiGrid& grid) : grid_(grid) {
        MPI_Comm neighbours;
        MPI_Comm_split(grid.comm(), grid.shm_node_id() / group, grid.rank(), &neighbours);
        MPI_Comm_split(neighbours, grid.shm_rank(), grid.shm_node_id(), &lane_);
        MPI_Comm_free(&neighbours);
        MPI_Comm_rank(lane_, &rank_);
        MPI_Comm_size(lane_, &size_);
    }
    StaticBuckets(const StaticBuckets&) = delete;
    StaticBuckets& operator=(const StaticBuckets&) = delete;
    ~StaticBuckets() {
        int done = 0;
        MPI_Finalized(&done);
        if (!done) MPI_Comm_free(&lane_);
    }

    StaticBucketStats stats(unsigned wave) const noexcept {
        return wave < max_waves ? stats_[wave] : StaticBucketStats{};
    }

    // Called once before the first collect. Entries on distinct owners
    // represent disjoint inputs. The original ordinal fixes the wave and
    // the negative-cache order independently of which rank owns the run.
    template<class Entry>
    void rebalance(std::vector<Entry>& entries, std::vector<RangeSpan>& spans,
                   std::vector<uint64_t>& ordinals, unsigned waves, int threads) {
        static_assert(std::is_trivially_copyable_v<Entry>);
        stats_ = {};
        if (size_ < 2 || !waves || waves > max_waves) return;
        const size_t count = spans.size();
        const int team = count < 8192 ? 1 : threads;
        std::vector<Loads> partial(team);
        std::vector<Members> scratch(team);
        for (auto& v : scratch) v.reserve(yclust::detail::max_unsplit_bucket);
        #pragma omp parallel for schedule(static) num_threads(team) if(team > 1)
        for (size_t i = 0; i < count; ++i) {
            const auto& s = spans[i];
            const int t = omp_get_thread_num();
            auto& l = partial[t][ordinals[i] % waves];
            const auto work = estimate(entries, s, scratch[t]);
            l.work += work;
            // Never separate shared pivots from any of their slices.
            if (!s.head_count && work > s.length)
                l.offer({work, i});
        }
        std::array<uint64_t, max_waves> local{};
        for (unsigned w = 0; w < waves; ++w) {
            auto& l = partial[0][w];
            for (int t = 1; t < team; ++t) {
                auto& other = partial[t][w];
                l.work += other.work;
                while (!other.top.empty()) {
                    l.offer(other.top.top());
                    other.top.pop();
                }
            }
            stats_[w].before = stats_[w].after = local[w] = l.work;
        }
        uint64_t loads[group][max_waves]{};
        {
            auto call = grid_.metrics().mpi();
            MPI_Allgather(local.data(), max_waves, MPI_UINT64_T, loads, max_waves, MPI_UINT64_T, lane_);
        }
        std::vector<char> send, recv;
        bool exported = false;
        for (unsigned w = 0; w < waves; ++w) {
            int ranks[group] = {0, 1, 2, 3};
            // Stable insertion on at most four ranks. Equal weights keep lane order.
            for (int j = 1; j < size_; ++j)
                for (int i = j; i && loads[ranks[i]][w] < loads[ranks[i-1]][w]; --i)
                    std::swap(ranks[i], ranks[i-1]);
            const auto pos = std::find(ranks, ranks + size_, rank_) - ranks;
            const int peer = ranks[size_ - 1 - pos];
            const auto mine = local[w], other = loads[peer][w];
            const auto high = std::max(mine, other), low = std::min(mine, other);
            // Skip gaps below 2%. Move at most 10% of the donor estimate.
            if (high == low || high - low < high / 50) continue;
            auto& stat = stats_[w];
            if (mine > other) {
                uint64_t budget = std::min((high - low) / 2, high / 10);
                auto& top = partial[0][w].top;
                std::vector<Candidate> choices(top.size());
                for (auto it = choices.rbegin(); it != choices.rend(); ++it) {
                    *it = top.top();
                    top.pop();
                }
                send.clear();
                for (const auto& [work, i] : choices) {
                    auto& s = spans[i];
                    const size_t bytes = s.length * sizeof(Entry);
                    if (work > budget || send.size() + sizeof(Header) + bytes > byte_limit) continue;
                    const Header h{ordinals[i], s.length, work};
                    append(send, &h, sizeof(h));
                    append(send, entries.data() + s.offset, bytes);
                    s.length = 0;
                    exported = true;
                    budget -= work;
                    stat.after -= work;
                    ++stat.sent;
                }
                stat.bytes = send.size();
                auto call = grid_.metrics().mpi();
                MPI_Send(send.data(), static_cast<int>(send.size()), MPI_BYTE, peer, w, lane_);
            } else {
                recv.resize(byte_limit);
                MPI_Status status;
                int n = 0;
                {
                    auto call = grid_.metrics().mpi();
                    MPI_Recv(recv.data(), byte_limit, MPI_BYTE, peer, w, lane_, &status);
                    MPI_Get_count(&status, MPI_BYTE, &n);
                }
                if (!n) continue;
                // Bound vector growth even when the base partition is very large.
                const size_t room = (waves - w) * candidates;
                if (spans.capacity() - spans.size() < candidates) spans.reserve(spans.size() + room);
                if (ordinals.capacity() - ordinals.size() < candidates) ordinals.reserve(ordinals.size() + room);
                const char* p = recv.data();
                while (p < recv.data() + n) {
                    Header h{};
                    std::memcpy(&h, p, sizeof(h));
                    p += sizeof(h);
                    const size_t base = entries.size();
                    if (base + h.rows > entries.capacity())
                        entries.reserve(base + (waves - w) * byte_limit / sizeof(Entry));
                    entries.resize(base + h.rows);
                    std::memcpy(entries.data() + base, p, h.rows * sizeof(Entry));
                    p += h.rows * sizeof(Entry);
                    spans.push_back({base, static_cast<uint32_t>(h.rows)});
                    ordinals.push_back(h.ordinal);
                    stat.after += h.work;
                    ++stat.received;
                }
            }
        }
        // Do not renumber or disturb the storage referenced by pivot slices.
        if (exported) {
            size_t dst = 0;
            for (size_t i = 0; i < spans.size(); ++i) {
                if (!spans[i].length) continue;
                spans[dst] = spans[i];
                ordinals[dst++] = ordinals[i];
            }
            spans.resize(dst);
            ordinals.resize(dst);
        }
    }
};

} // namespace yclust::mpi
#endif
