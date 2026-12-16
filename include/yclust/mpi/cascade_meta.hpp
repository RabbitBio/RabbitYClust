#pragma once

#ifdef YCLUST_HAS_MPI

#include "yclust/cluster/greedy_clusterer.hpp"
#include "yclust/mpi/checked_io.hpp"
#include "yclust/mpi/dist_store.hpp"

#include <algorithm>
#include <cstdint>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <type_traits>
#include <vector>

namespace yclust::mpi {

// Subtree weights live on original input owners across cascade passes.
// All IDs here are global input ordinals, never packed GIDs or pass indices.
template<class IdT>
class CascadeMeta {
    static_assert(std::is_same_v<IdT, uint32_t> || std::is_same_v<IdT, uint64_t>);
    using Meta = CentroidSubtreeMeta;
    struct Update { IdT target; Meta subtree; };

    const MpiGrid& grid_;
    const DistSeqStore& input_;
    const int threads_;
    std::vector<Meta> local_;
    static constexpr size_t batch = 1u << 19;

    int owner(IdT id) const noexcept {
        const auto& cuts = input_.shard_offsets();
        return static_cast<int>(std::upper_bound(cuts.begin(), cuts.end(), id) - cuts.begin() - 1);
    }

    struct Layout {
        std::vector<int> counts, offsets, bytes, displs;

        void resize(int ranks) {
            counts.resize(ranks);
            offsets.resize(ranks);
            bytes.resize(ranks);
            displs.resize(ranks);
        }
        void scale(int width) {
            for (size_t r = 0; r < counts.size(); ++r) {
                bytes[r] = counts[r] * width;
                displs[r] = offsets[r] * width;
            }
        }
    };

    // Limit both ends of an exchange. One very popular representative may
    // receive a whole batch from every sender. Its owner grants receive
    // space in rounds, and empty ranks keep serving requests and replies.
    struct Exchange {
        MPI_Comm comm;
        Layout send, recv;
        std::vector<int> pending;

        explicit Exchange(const MpiGrid& grid) : comm(grid.comm()) {
            checked_io(comm, [&] {
                send.resize(grid.size());
                recv.resize(grid.size());
                pending.resize(grid.size());
            });
        }

        template<class T>
        void transfer(const T* src, Layout& from, T* dst, Layout& to) {
            static_assert(std::is_trivially_copyable_v<T>);
            static_assert(batch * sizeof(T) <= std::numeric_limits<int>::max());
            from.scale(sizeof(T));
            to.scale(sizeof(T));
            MPI_Alltoallv(src, from.bytes.data(), from.displs.data(), MPI_BYTE,
                          dst, to.bytes.data(), to.displs.data(), MPI_BYTE, comm);
        }

        template<class Work>
        void run(const MpiGrid& grid, Work work) {
            MPI_Alltoall(send.counts.data(), 1, MPI_INT, pending.data(), 1, MPI_INT, comm);
            const auto peak = grid.allreduce_max_u64(
                std::accumulate(pending.begin(), pending.end(), uint64_t{0}));
            for (uint64_t start = 0; start < peak; start += batch) {
                int count = 0;
                for (int r = 0; r < grid.size(); ++r) {
                    recv.offsets[r] = count;
                    recv.counts[r] = std::min(pending[r], static_cast<int>(batch) - count);
                    pending[r] -= recv.counts[r];
                    count += recv.counts[r];
                }
                if (peak > batch)
                    MPI_Alltoall(recv.counts.data(), 1, MPI_INT, send.counts.data(), 1, MPI_INT, comm);
                work(count);
                for (int r = 0; r < grid.size(); ++r) send.offsets[r] += send.counts[r];
            }
        }
    };

    static void combine(Meta& dst, const Meta& src) noexcept {
        // Match the CPU's unsigned addition, including wrap to zero. A zero
        // weight can still carry nonempty length bounds into the next pass.
        __atomic_fetch_add(&dst.weight, src.weight, __ATOMIC_RELAXED);
        auto lo = __atomic_load_n(&dst.min_len, __ATOMIC_RELAXED);
        while (src.min_len < lo && !__atomic_compare_exchange_n(
                   &dst.min_len, &lo, src.min_len, true, __ATOMIC_RELAXED, __ATOMIC_RELAXED)) {}
        auto hi = __atomic_load_n(&dst.max_len, __ATOMIC_RELAXED);
        while (src.max_len > hi && !__atomic_compare_exchange_n(
                   &dst.max_len, &hi, src.max_len, true, __ATOMIC_RELAXED, __ATOMIC_RELAXED)) {}
    }

public:
    CascadeMeta(const MpiGrid& grid, const DistSeqStore& input, int threads)
        : grid_(grid), input_(input), threads_(std::max(1, threads)) {}

    // Every pass produces one-hop assignments for its active representatives.
    // Only absorbed representatives send their old aggregates. No destination
    // can also be a source, so the table can be updated in place across batches.
    void advance(const std::vector<IdT>* active, const std::vector<IdT>& direct) {
        const auto first = input_.global_id_offset();
        const auto total = input_.global_num_sequences();
        const auto n = active ? active->size() : direct.size();
        const auto peak = grid_.allreduce_max_u64(n);
        const auto limit = std::min<uint64_t>(peak, batch);
        Exchange ex(grid_);
        std::vector<int> ranks, cursor;
        std::vector<Update> outgoing, incoming;
        checked_io(grid_.comm(), [&] {
            if (direct.size() != input_.local_num_sequences() ||
                (active && local_.size() != direct.size()))
                throw std::logic_error("Mismatched cascade metadata shard");
            if (!active) {
                local_.resize(direct.size());
                #pragma omp parallel for schedule(static) num_threads(threads_) if(n >= 16384)
                for (size_t i = 0; i < n; ++i) {
                    const auto len = input_.compact_length(i);
                    local_[i] = {1u, len, len};
                }
            }
            ranks.resize(std::min<size_t>(n, batch));
            cursor.resize(grid_.size());
            outgoing.resize(ranks.size());
            incoming.resize(std::min<uint64_t>(batch, limit * grid_.size()));
        });

        int invalid = 0;
        for (uint64_t start = 0; start < peak; start += batch) {
            const size_t count = start < n ? std::min<size_t>(batch, n - start) : 0;
            #pragma omp parallel for schedule(static) num_threads(threads_) if(count >= 16384) reduction(|:invalid)
            for (size_t k = 0; k < count; ++k) {
                const auto pos = start + k;
                const uint64_t id = active ? (*active)[pos] : first + pos;
                ranks[k] = -1;
                if (id < first || id - first >= direct.size() ||
                    (active && pos && (*active)[pos-1] >= id)) {
                    invalid = 1;
                    continue;
                }
                const auto target = direct[id-first];
                if (target >= total) invalid = 1;
                else if (target != id) ranks[k] = owner(target);
            }
            auto& send = ex.send;
            std::fill(send.counts.begin(), send.counts.end(), 0);
            for (size_t k = 0; k < count; ++k)
                if (ranks[k] >= 0) ++send.counts[ranks[k]];
            std::exclusive_scan(send.counts.begin(), send.counts.end(), send.offsets.begin(), 0);
            cursor = send.offsets;
            for (size_t k = 0; k < count; ++k) {
                if (ranks[k] < 0) continue;
                const auto i = active ? (*active)[start+k] - first : start+k;
                outgoing[cursor[ranks[k]]++] = {direct[i], local_[i]};
                local_[i] = {0u, UINT16_MAX, 0u};
            }
            ex.run(grid_, [&](int received) {
                ex.transfer(outgoing.data(), ex.send, incoming.data(), ex.recv);
                #pragma omp parallel for schedule(static) num_threads(threads_) if(received >= 16384) reduction(|:invalid)
                for (int k = 0; k < received; ++k) {
                    const auto& msg = incoming[k];
                    const uint64_t i = msg.target - first;
                    if (i >= direct.size() || direct[i] != msg.target) invalid = 1;
                    else combine(local_[i], msg.subtree);
                }
            });
        }
        if (grid_.allreduce_max_u64(invalid))
            throw CollectiveValidationError("Invalid active ordinal or non-root cascade destination");
    }

    // Sorted global IDs are already grouped by input owner. Returning through
    // the inverse exchange writes directly to the caller's original positions.
    std::vector<Meta> fetch(const std::vector<IdT>& sorted) const {
        const auto first = input_.global_id_offset();
        const auto largest = grid_.allreduce_max_u64(sorted.size());
        if (!largest) return {};
        Exchange ex(grid_);
        std::vector<Meta> result, replies;
        std::vector<IdT> incoming;
        checked_io(grid_.comm(), [&] {
            if (local_.size() != input_.local_num_sequences() ||
                (!sorted.empty() && sorted.back() >= input_.global_num_sequences()) ||
                !std::is_sorted(sorted.begin(), sorted.end()))
                throw std::logic_error("Invalid cascade metadata request");
            result.resize(sorted.size());
            const size_t capacity = std::min<uint64_t>(batch, std::min<uint64_t>(batch, largest) * grid_.size());
            incoming.resize(capacity);
            replies.resize(capacity);
        });
        const auto& cuts = input_.shard_offsets();
        for (uint64_t start = 0; start < largest; start += batch) {
            const size_t n = start < sorted.size() ? std::min<size_t>(batch, sorted.size()-start) : 0;
            const auto* ids = n ? sorted.data()+start : nullptr;
            auto* out = n ? result.data()+start : nullptr;
            size_t pos = 0;
            for (int r = 0; r < grid_.size(); ++r) {
                const size_t begin = pos;
                if (pos < n && ids[pos] < cuts[r+1])
                    pos = std::lower_bound(ids+pos, ids+n, cuts[r+1]) - ids;
                ex.send.offsets[r] = static_cast<int>(begin);
                ex.send.counts[r] = static_cast<int>(pos-begin);
                if (r != grid_.rank()) continue;
                ex.send.counts[r] = 0;
                #pragma omp parallel for schedule(static) num_threads(threads_) if(pos-begin >= 16384)
                for (size_t i = begin; i < pos; ++i) out[i] = local_[ids[i]-first];
            }
            ex.run(grid_, [&](int received) {
                ex.transfer(ids, ex.send, incoming.data(), ex.recv);
                #pragma omp parallel for schedule(static) num_threads(threads_) if(received >= 16384)
                for (int k = 0; k < received; ++k) replies[k] = local_[incoming[k]-first];
                ex.transfer(replies.data(), ex.recv, out, ex.send);
            });
        }
        return result;
    }
};

}  // namespace yclust::mpi

#endif  // YCLUST_HAS_MPI
