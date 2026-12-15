#pragma once

#ifdef YCLUST_HAS_MPI

#include "yclust/cluster/greedy_clusterer.hpp"
#include "yclust/mpi/mpi_grid.hpp"
#include "yclust/store/seq_provider.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <stdexcept>
#include <type_traits>
#include <vector>

namespace yclust::mpi {

// All ranks participate. Only the coordinator can follow the previous
// cascade's parent chains and read lengths outside its current set of basins.
// Each original ordinal contributes once, including a root to its own tree.
template<class IdT>
std::vector<CentroidSubtreeMeta> build_subtree_shards(
    const MpiGrid& grid, const SeqProvider& provider,
    const std::vector<IdT>* direct_parent, const std::vector<IdT>& sorted, int threads) {
    static_assert(std::is_same_v<IdT, uint32_t> || std::is_same_v<IdT, uint64_t>);
    constexpr size_t batch = 1u << 20;
    const size_t ranks = static_cast<size_t>(grid.size());
    const size_t rank = static_cast<size_t>(grid.rank());
    const bool coordinator = rank == 0;
    const int nt = std::max(1, threads);
    uint64_t total = coordinator ? provider.num_sequences() : 0;
    MPI_Bcast(&total, 1, MPI_UINT64_T, 0, grid.comm());
    const bool invalid = (coordinator && (!direct_parent || direct_parent->size() != total)) ||
                         (!sorted.empty() && sorted.back() >= total);
    const uint64_t largest = grid.allreduce_max_u64(invalid ? UINT64_MAX : sorted.size());
    if (largest == UINT64_MAX) throw CollectiveValidationError("Invalid cascade subtree input");
    if (!largest) return {};

    // Root r lives in slot r/P on rank r%P, including when N < P.
    const size_t local_n = total / ranks + (rank < total % ranks);
    std::vector<CentroidSubtreeMeta> shard(local_n, {0u, UINT16_MAX, 0u});
    {
        const MPI_Datatype id_type = sizeof(IdT) == 4 ? MPI_UINT32_T : MPI_UINT64_T;
        const size_t capacity = std::min<uint64_t>(batch, total);
        std::vector<IdT> roots(coordinator ? capacity : 0);
        std::vector<IdT> slots(roots.size());
        std::vector<uint16_t> lengths(roots.size());
        std::vector<int> counts(coordinator ? ranks : 0), offsets(counts.size());
        // Keep hot counters on separate cache lines even with only two ranks.
        const size_t stride = ranks + 64 / sizeof(int);
        std::vector<int> cursors(coordinator ? stride * nt : 0);

        for (uint64_t base = 0; base < total; base += batch) {
            const size_t n = std::min<uint64_t>(batch, total - base);
            if (coordinator) {
                const auto& parent = *direct_parent;
                std::fill(cursors.begin(), cursors.end(), 0);
                // Use logical slices so the second loop can use a different
                // OpenMP team without sharing write cursors between threads.
                #pragma omp parallel for schedule(static) num_threads(nt) if(n >= 65536)
                for (int t = 0; t < nt; ++t) {
                    int* row = cursors.data() + t * stride;
                    for (size_t i = n * t / nt; i < n * (t + 1) / nt; ++i) {
                        IdT r = parent[base + i];
                        while (parent[r] != r) r = parent[r];
                        roots[i] = r;
                        ++row[r % ranks];
                    }
                }
                int pos = 0;
                for (size_t r = 0; r < ranks; ++r) {
                    offsets[r] = pos;
                    for (int t = 0; t < nt; ++t) {
                        auto& entry = cursors[t * stride + r];
                        const int count = entry;
                        entry = pos;
                        pos += count;
                    }
                    counts[r] = pos - offsets[r];
                }
                #pragma omp parallel for schedule(static) num_threads(nt) if(n >= 65536)
                for (int t = 0; t < nt; ++t) {
                    int* row = cursors.data() + t * stride;
                    for (size_t i = n * t / nt; i < n * (t + 1) / nt; ++i) {
                        const IdT r = roots[i];
                        const int dst = row[r % ranks]++;
                        slots[dst] = static_cast<IdT>(r / ranks);
                        // compact_length is exactly min(length, 65535).
                        lengths[dst] = provider.compact_length(base + i);
                    }
                }
            }

            // Counts and displacements are in elements and never exceed
            // batch. Send the columns separately to avoid padding 64-bit IDs.
            int count = 0;
            MPI_Scatter(counts.data(), 1, MPI_INT, &count, 1, MPI_INT, 0, grid.comm());
            if (!coordinator) {
                slots.resize(count);
                lengths.resize(count);
            }
            MPI_Scatterv(coordinator ? slots.data() : nullptr, counts.data(), offsets.data(), id_type,
                         coordinator ? MPI_IN_PLACE : slots.data(), count, id_type, 0, grid.comm());
            MPI_Scatterv(coordinator ? lengths.data() : nullptr, counts.data(), offsets.data(), MPI_UINT16_T,
                         coordinator ? MPI_IN_PLACE : lengths.data(), count, MPI_UINT16_T, 0, grid.comm());
            #pragma omp parallel for schedule(static) num_threads(nt) if(count >= 65536)
            for (int i = 0; i < count; ++i) {
                auto& m = shard[slots[i]];
                const uint16_t len = lengths[i];
                // Match the CPU's unsigned 32-bit addition, including wrap.
                __atomic_fetch_add(&m.weight, 1u, __ATOMIC_RELAXED);
                uint16_t lo = __atomic_load_n(&m.min_len, __ATOMIC_RELAXED);
                while (len < lo && !__atomic_compare_exchange_n(
                           &m.min_len, &lo, len, true, __ATOMIC_RELAXED, __ATOMIC_RELAXED)) {}
                uint16_t hi = __atomic_load_n(&m.max_len, __ATOMIC_RELAXED);
                while (len > hi && !__atomic_compare_exchange_n(
                           &m.max_len, &hi, len, true, __ATOMIC_RELAXED, __ATOMIC_RELAXED)) {}
            }
        }
    }

    // Disjoint basins give each ordinal at most one requester. Bounding a
    // window by *global* ordinals therefore bounds relay and owner buffers
    // too, even when one rank has been assigned a very large basin.
    struct Request { uint32_t offset, position; int requester; };
    struct Reply { CentroidSubtreeMeta meta; uint32_t position; int requester; };
    std::vector<CentroidSubtreeMeta> result(sorted.size());
    std::vector<Request> requests, incoming;
    std::vector<Reply> replies, received;
    size_t first = 0;
    for (uint64_t base = 0; base < total; base += batch) {
        const auto end = std::lower_bound(sorted.begin() + first, sorted.end(), base + batch);
        const size_t last = static_cast<size_t>(end - sorted.begin());
        requests.clear();
        for (size_t i = first; i < last; ++i) {
            const IdT id = sorted[i];
            if (id % ranks == rank) result[i] = shard[id / ranks];
            else requests.push_back({static_cast<uint32_t>(id - base),
                                     static_cast<uint32_t>(i - first), grid.rank()});
        }
        if (ranks > 1) {
            grid.route_2d_pods(requests.data(), requests.size(),
                [&](const Request& q) { return (base + q.offset) % ranks; }, incoming, nt);
            replies.resize(incoming.size());
            #pragma omp parallel for schedule(static) num_threads(nt) if(incoming.size() >= 65536)
            for (size_t i = 0; i < incoming.size(); ++i) {
                const auto& q = incoming[i];
                replies[i] = {shard[(base + q.offset) / ranks], q.position, q.requester};
            }
            grid.route_2d_pods(replies.data(), replies.size(),
                [](const Reply& reply) { return reply.requester; }, received, nt);
            for (const auto& reply : received) result[first + reply.position] = reply.meta;
        }
        first = last;
    }
    return result;
}

}  // namespace yclust::mpi

#endif  // YCLUST_HAS_MPI
