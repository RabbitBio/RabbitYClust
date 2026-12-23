#pragma once

#ifdef YCLUST_HAS_MPI

#include "yclust/engine/basin_executor.hpp"
#include "yclust/mpi/bucket_sync.hpp"
#include "yclust/mpi/checked_io.hpp"
#include "yclust/mpi/dist_store.hpp"
#include "yclust/mpi/parent_shards.hpp"
#include "yclust/mpi/root_delta.hpp"
#include "yclust/mpi/shared_root_cc.hpp"
#include <memory>

#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <limits>
#include <numeric>
#include <vector>

namespace yclust::mpi {

// Incremental connected components over bounded windows of accepted edges.
// Vertices stay on their pass-local owners. Edge workers need neither the
// full parent table nor the active-to-input map. Only roots have priorities.
template<class IdT>
class ComponentShards {
    using Edge = OrderedEdge<IdT>;
    struct Hook {
        IdT child, target;
        uint32_t length;
    };
    const MpiGrid& grid_;
    ParentShards<IdT>& parents_;
    std::vector<uint32_t> priority_;
    bool ready_ = false;
    bool preserve_lengths_ = false;
    RootDelta<IdT> delta_;
    std::unique_ptr<SharedRootCC<IdT>> local_cc_;
    uint64_t lost_in_pass_ = 0, last_changed_ = 0;
    uint64_t incremental_rounds_ = 0, fallback_rounds_ = 0;
    bool last_incremental_ = false;

    static bool better(IdT a, uint32_t la, IdT b, uint32_t lb) noexcept {
        return la > lb || (la == lb && a < b);
    }

    // Full pass: both ownership layouts are contiguous in input order.
    // Fill their intersection locally and exchange only the mismatches.
    // Receive directly into the destination shard, with bounded sender scratch.
    void initialize_input(const DistSeqStore& input) {
        constexpr uint64_t block = 1u << 20;
        constexpr int tag = 3620;
        const auto& offsets = input.shard_offsets();
        const int me = grid_.rank();
        const uint64_t first = parents_.first_, end = parents_.begin(me + 1);
        std::vector<MPI_Request> recv;
        std::vector<uint32_t> scratch;
        checked_io(grid_.comm(), [&] {
            if (input.global_num_sequences() != parents_.total_)
                throw std::logic_error("CC input and pass sizes differ");
            priority_.resize(end - first);
            recv.reserve(grid_.size() + (end - first) / block);
            scratch.resize(std::min(block, input.local_num_sequences()));
        });
        for (int r = 0; r < grid_.size(); ++r) {
            if (r == me) continue;
            const auto stop = std::min(end, offsets[r+1]);
            for (auto i = std::max(first, offsets[r]); i < stop; i += block) {
                recv.emplace_back();
                auto call = grid_.metrics().mpi();
                MPI_Irecv(priority_.data() + (i - first), static_cast<int>(std::min(block, stop - i)),
                          MPI_UINT32_T, r, tag, grid_.comm(), &recv.back());
            }
        }
        for (int r = 0; r < grid_.size(); ++r) {
            const auto stop = std::min(offsets[me+1], parents_.begin(r+1));
            for (auto i = std::max(offsets[me], parents_.begin(r)); i < stop; i += block) {
                const auto n = std::min(block, stop - i);
                auto* dst = r == me ? priority_.data() + (i - first) : scratch.data();
                for (uint64_t j = 0; j < n; ++j)
                    dst[j] = input.length(i + j - offsets[me]);
                if (r != me) {
                    auto call = grid_.metrics().mpi();
                    MPI_Send(dst, static_cast<int>(n), MPI_UINT32_T, r, tag, grid_.comm());
                }
            }
        }
        auto call = grid_.metrics().mpi();
        MPI_Waitall(static_cast<int>(recv.size()), recv.data(), MPI_STATUSES_IGNORE);
    }

    // Coordinator-driven cascade passes use the root's active-to-input map.
    // Scatter exact lengths once per pass without a second global array.
    template<class Length>
    void initialize(Length length) {
        constexpr uint64_t block = 1u << 22;
        const uint64_t total = parents_.total_;
        std::vector<uint32_t> scratch;
        const int ranks = grid_.size();
        std::vector<int> counts(ranks), offsets(ranks);
        checked_io(grid_.comm(), [&] {
            priority_.resize(parents_.local_size());
            if (!grid_.rank()) scratch.resize(std::min(total, block));
        });
        for (uint64_t start = 0; start < total; start += block) {
            const auto end = std::min(total, start + block);
            for (int r = 0; r < ranks; ++r) {
                const auto lo = std::clamp(parents_.begin(r), start, end);
                const auto hi = std::clamp(parents_.begin(r + 1), start, end);
                counts[r] = static_cast<int>(hi - lo);
                offsets[r] = static_cast<int>(lo - start);
            }
            checked_io(grid_.comm(), [&] {
                if (!grid_.rank())
                    for (uint64_t i = start; i < end; ++i)
                        scratch[i - start] = length(static_cast<IdT>(i));
            });
            const int count = counts[grid_.rank()];
            const uint64_t local = std::max(start, parents_.first_) - parents_.first_;
            auto call = grid_.metrics().mpi();
            MPI_Scatterv(scratch.data(), counts.data(), offsets.data(), MPI_UINT32_T,
                         count ? priority_.data() + local : nullptr, count, MPI_UINT32_T,
                         0, grid_.comm());
        }
    }

    // Return (direct parent, root length) for each key in original order.
    // There are at most 2W edge endpoints and W newly hooked roots in the
    // entire communicator. Even a single hot owner fits in MPI int counts.
    void lookup(const std::vector<IdT>& keys, std::vector<IdT>& values) const {
        static_assert(6 * BasinExecutor::window <= std::numeric_limits<int>::max());
        const int ranks = grid_.size();
        const auto* local = parents_.local_data();
        const auto first = parents_.first_;
        const auto type = parents_.datatype();
        std::vector<int> sends(ranks), starts(ranks), receives(ranks), offsets(ranks);
        for (const auto id : keys) ++sends[parents_.owner(id)];
        std::exclusive_scan(sends.begin(), sends.end(), starts.begin(), 0);
        {
            auto call = grid_.metrics().mpi(grid_.size());
            MPI_Alltoall(sends.data(), 1, MPI_INT, receives.data(), 1, MPI_INT, grid_.comm());
        }
        std::exclusive_scan(receives.begin(), receives.end(), offsets.begin(), 0);
        std::vector<IdT> packed(keys.size()), requests(offsets.back() + receives.back());
        auto cursor = starts;
        for (const auto id : keys) packed[cursor[parents_.owner(id)]++] = id;
        {
            auto call = grid_.metrics().mpi();
            MPI_Alltoallv(packed.data(), sends.data(), starts.data(), type,
                          requests.data(), receives.data(), offsets.data(), type, grid_.comm());
        }
        std::vector<IdT> reply(2 * requests.size());
        for (size_t i = 0; i < requests.size(); ++i) {
            const size_t k = requests[i] - first;
            reply[2*i] = local[k];
            reply[2*i+1] = priority_[k];
        }
        cursor = starts;
        for (int r = 0; r < ranks; ++r) {
            sends[r] *= 2; starts[r] *= 2;
            receives[r] *= 2; offsets[r] *= 2;
        }
        packed.resize(2 * keys.size());
        {
            auto call = grid_.metrics().mpi();
            MPI_Alltoallv(reply.data(), receives.data(), offsets.data(), type,
                          packed.data(), sends.data(), starts.data(), type, grid_.comm());
        }
        values.resize(packed.size());
        for (size_t i = 0; i < keys.size(); ++i) {
            const size_t j = cursor[parents_.owner(keys[i])]++;
            values[2*i] = packed[2*j];
            values[2*i+1] = packed[2*j+1];
        }
    }

public:
    ComponentShards(const MpiGrid& grid, ParentShards<IdT>& parents)
        : grid_(grid), parents_(parents) {}

    // Set before the first pass. With no edges the full pass can finish
    // without initializing any priorities and has no basins to schedule.
    void preserve_lengths(bool enabled) noexcept { preserve_lengths_ = enabled; }
    const std::vector<uint32_t>& lengths() const noexcept { return priority_; }

    // Replicated rounds know the full active order on every rank. Read
    // priority lengths directly on the owner of each parent shard.
    template<class Length>
    void initialize_replica(Length length, int threads) {
        if (ready_) return;
        priority_.resize(parents_.local_size());
        #pragma omp parallel for schedule(static) num_threads(threads) if(priority_.size() >= 16384)
        for (size_t i = 0; i < priority_.size(); ++i)
            priority_[i] = length(static_cast<IdT>(parents_.first_ + i));
        ready_ = true;
    }

    void enable_local(int threads, bool verbose) {
        local_cc_ = std::make_unique<SharedRootCC<IdT>>(grid_, parents_, threads, verbose);
    }
    bool local_enabled() const noexcept { return bool(local_cc_); }
    bool local_verbose() const noexcept { return local_cc_ && local_cc_->verbose(); }
    void finish_wave(std::vector<BucketItemT<IdT>>* items, const SeqProvider* resident,
                     CcTiming* timing = nullptr) {
        // All processes must use the same priority lookup protocol.
        const double enter = timing ? MPI_Wtime() : 0;
        if (grid_.allreduce_max_u64(!resident)) resident = nullptr;
        if (timing) timing->enter_s += MPI_Wtime() - enter;
        local_cc_->finish(parents_.parents_, priority_, items, resident, true, timing);
    }

    void enable_incremental(uint64_t bytes, int threads = 1) noexcept { delta_.enable(bytes, threads); }
    bool incremental_enabled() const noexcept { return delta_.enabled(); }
    bool last_incremental() const noexcept { return last_incremental_; }
    uint64_t last_changed() const noexcept { return last_changed_; }
    uint64_t last_delta_bytes() const noexcept {
        return last_incremental_ ? last_changed_ * 2 * sizeof(IdT) : 0;
    }
    uint64_t incremental_rounds() const noexcept { return incremental_rounds_; }
    uint64_t fallback_rounds() const noexcept { return fallback_rounds_; }

    // Only the round boundary consumes the journal. Mid-window shortcuts
    // still call ParentShards directly and keep the same round open.
    uint64_t flatten_and_count() {
        if (local_cc_) return parents_.total_ - local_cc_->lost();
        if (!delta_.enabled() || parents_.shared()) return parents_.flatten_and_count();
        last_incremental_ = delta_.try_apply(grid_, parents_.first_, parents_.parents_, last_changed_);
        delta_.clear();
        if (last_changed_ > parents_.total_ - lost_in_pass_)
            throw CollectiveValidationError("CC lost more roots than available");
        lost_in_pass_ += last_changed_;
        const uint64_t roots = parents_.total_ - lost_in_pass_;
        if (last_incremental_) {
            ++incremental_rounds_;
        } else {
            ++fallback_rounds_;
            if (parents_.flatten_and_count() != roots)
                throw CollectiveValidationError("CC hook count disagrees with full flatten");
        }
        return roots;
    }

    void reset() {
        ready_ = false;
        delta_.release();
        if (local_cc_) local_cc_->reset();
        lost_in_pass_ = last_changed_ = 0;
        last_incremental_ = false;
        std::vector<uint32_t>().swap(priority_);
    }

    // Input owners hold contiguous, potentially uneven ranges of sub-IDs.
    // Redistribute their original ordinals and exact lengths directly into
    // the two arrays on the balanced parent owners. This is done once, before
    // any edge (including a DP-only edge) can initialize the CC priorities.
    void initialize_active(const std::vector<uint64_t>& offsets, const std::vector<IdT>& active,
                           const std::vector<uint32_t>& lengths, std::vector<IdT>& parent_active) {
        constexpr uint64_t block = 1u << 20;
        constexpr int id_tag = 3621, length_tag = 3622;
        const int me = grid_.rank();
        const uint64_t first = parents_.first_, end = parents_.begin(me + 1);
        std::vector<MPI_Request> recv;
        checked_io(grid_.comm(), [&] {
            if (offsets.size() != size_t(grid_.size()) + 1 || offsets.back() != parents_.total_ ||
                offsets[me+1] - offsets[me] != active.size() || lengths.size() != active.size())
                throw std::logic_error("CC and active shard sizes differ");
            priority_.resize(end - first);
            parent_active.resize(end - first);
            // At most one partial block per source and two columns per block.
            const uint64_t requests = 2 * (grid_.size() + (end-first) / block);
            if (requests > std::numeric_limits<int>::max())
                throw std::length_error("Too many active shard transfers");
            recv.reserve(requests);
        });
        for (int r = 0; r < grid_.size(); ++r) {
            if (r == me) continue;
            const auto stop = std::min(end, offsets[r+1]);
            for (auto i = std::max(first, offsets[r]); i < stop; i += block) {
                const int n = static_cast<int>(std::min(block, stop-i));
                recv.emplace_back();
                MPI_Irecv(parent_active.data() + (i-first), n, parents_.datatype(), r, id_tag,
                          grid_.comm(), &recv.back());
                recv.emplace_back();
                MPI_Irecv(priority_.data() + (i-first), n, MPI_UINT32_T, r, length_tag,
                          grid_.comm(), &recv.back());
            }
        }
        for (int r = 0; r < grid_.size(); ++r) {
            const auto stop = std::min(offsets[me+1], parents_.begin(r+1));
            for (auto i = std::max(offsets[me], parents_.begin(r)); i < stop; i += block) {
                const int n = static_cast<int>(std::min(block, stop-i));
                const auto k = i - offsets[me];
                if (r == me) {
                    std::copy_n(active.data()+k, n, parent_active.data() + (i-first));
                    std::copy_n(lengths.data()+k, n, priority_.data() + (i-first));
                } else {
                    MPI_Send(active.data()+k, n, parents_.datatype(), r, id_tag, grid_.comm());
                    MPI_Send(lengths.data()+k, n, MPI_UINT32_T, r, length_tag, grid_.comm());
                }
            }
        }
        MPI_Waitall(static_cast<int>(recv.size()), recv.data(), MPI_STATUSES_IGNORE);
        ready_ = true;
    }

    template<class Length>
    uint64_t connect(const Edge* input, size_t n, Length length,
                     const DistSeqStore* full_input = nullptr) {
        if (!n) return 0;
        if (n > BasinExecutor::window)
            throw CollectiveValidationError("CC window exceeds the edge budget");
        const int ranks = grid_.size();
        const int rank = grid_.rank();
        std::vector<int> counts, starts;
        std::vector<Edge> edges;
        checked_io(grid_.comm(), [&] {
            if (!rank && !input) throw std::logic_error("Missing CC window");
            counts.resize(ranks);
            starts.resize(ranks);
            edges.resize(n / ranks + (size_t(rank) < n % ranks));
        });
        for (int r = 0; r < ranks; ++r) {
            // Give a single-edge tail to the coordinator.
            counts[r] = static_cast<int>(2 * (n / ranks + (size_t(r) < n % ranks)));
            starts[r] = r ? starts[r-1] + counts[r-1] : 0;
        }
        static_assert(sizeof(Edge) == 2 * sizeof(IdT));
        MPI_Scatterv(input, counts.data(), starts.data(), parents_.datatype(),
                     edges.data(), counts[rank], parents_.datatype(), 0, grid_.comm());
        const auto result = connect_local(edges, length, full_input);
        // The CPU replay path can read roots immediately after a window
        // (negative-cache keys), so expose this commit before returning.
        if (local_cc_) local_cc_->finish(parents_.parents_, priority_, nullptr, nullptr, false);
        return result;
    }

    // Consume one window already split across edge workers. Even a worker
    // without local edges participates in lookups and reductions.
    template<class Length>
    uint64_t connect_local(std::vector<Edge>& edges, Length length,
                           const DistSeqStore* full_input = nullptr) try {
        const uint64_t mine = edges.size();
        const bool invalid = std::any_of(edges.begin(), edges.end(), [&](const auto& e) {
            return e.u >= parents_.total_ || e.v >= parents_.total_;
        });
        const uint64_t local_stats[] = {mine, invalid};
        uint64_t total[2];
        grid_.allreduce_sum_u64_array(local_stats, total, 2);
        if (total[1])
            throw CollectiveValidationError("Invalid CC endpoint");
        if (!local_cc_ && total[0] > BasinExecutor::window)
            throw CollectiveValidationError("Distributed CC window exceeds the edge budget");
        if (!total[0]) return 0;
        if (!ready_) {
            if (full_input) initialize_input(*full_input);
            else initialize(length);
            ready_ = true;
        }

        if (local_cc_) {
            local_cc_->append(edges);
            return mine;
        }
        auto* local = parents_.shared_ ? parents_.shared_ + parents_.first_ : parents_.parents_.data();
        std::vector<IdT> keys, values, hooked;
        std::vector<Hook> proposals, incoming;
        std::vector<uint32_t> original_lengths;
        unsigned idle = 0;
        for (;;) {
            keys.clear();
            for (const auto& e : edges) {
                keys.push_back(e.u);
                keys.push_back(e.v);
            }
            // Also shortcut the new forest, including on ranks which have
            // exhausted their edges. All reads refer to one immutable epoch.
            for (const auto k : hooked) keys.push_back(local[k]);
            lookup(keys, values);
            const size_t tail = 4 * edges.size();
            for (size_t i = 0; i < hooked.size(); ++i) local[hooked[i]] = values[tail + 2*i];

            size_t keep = 0;
            proposals.clear();
            for (size_t i = 0; i < edges.size(); ++i) {
                const auto e = edges[i];
                const IdT u = values[4*i], v = values[4*i+2];
                if (u == v) continue;
                // A competing proposal can win. Retry this edge until its
                // endpoints meet, even if this worker submitted a hook.
                edges[keep++] = {u, v};
                if (e.u != u || e.v != v) continue;
                const uint32_t lu = values[4*i+1], lv = values[4*i+3];
                proposals.push_back(better(u, lu, v, lv) ? Hook{v, u, lu} : Hook{u, v, lv});
            }
            edges.resize(keep);
            // Distinguish convergence from a walk through older windows.
            // Long chains built across many windows would otherwise cost
            // one network round per ancestor. Fall back to distributed
            // pointer jumping, which may swap out the local parent buffer.
            const auto state = grid_.allreduce_max_u64(!proposals.empty() ? 2 : keep ? 1 : 0);
            if (!state) break;
            if (state == 1) {
                if (++idle == 16) {
                    parents_.flatten_and_count();
                    local = parents_.shared_ ? parents_.shared_ + parents_.first_ : parents_.parents_.data();
                    hooked.clear();
                    idle = 0;
                }
                continue;
            }
            idle = 0;
            grid_.route_2d_pods(proposals.data(), proposals.size(),
                                [&](const Hook& h) { return parents_.owner(h.child); }, incoming);
            // Each owner reduces conflicts by the same strict total order.
            // Use newly hooked priority slots to compare competing targets.
            // Residue scheduling restores their original lengths after the
            // epoch, saving at most one entry per child in this CC window.
            const auto first_hook = hooked.size();
            original_lengths.clear();
            for (const auto& h : incoming) {
                const IdT k = static_cast<IdT>(h.child - parents_.first_);
                if (local[k] == h.child) {
                    hooked.push_back(k);
                    if (delta_.enabled() && !parents_.shared()) delta_.record(k);
                    if (preserve_lengths_) original_lengths.push_back(priority_[k]);
                }
                if (better(h.target, h.length, local[k], priority_[k])) {
                    local[k] = h.target;
                    priority_[k] = h.length;
                }
            }
            for (size_t j = 0; j < original_lengths.size(); ++j)
                priority_[hooked[first_hook + j]] = original_lengths[j];
        }
        if (parents_.shared()) parents_.publish();
        return mine;
    } catch (const std::bad_alloc&) {
        // After entering an exchange a single rank cannot unwind to the
        // command loop while peers are blocked in another collective.
        std::fprintf(stderr, "[MPI] rank %d cannot allocate CC window scratch\n", grid_.rank());
        MPI_Abort(grid_.comm(), 1);
        throw;
    }
};

}  // namespace yclust::mpi

#endif  // YCLUST_HAS_MPI
