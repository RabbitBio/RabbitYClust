#pragma once

#ifdef YCLUST_HAS_MPI

#include "yclust/mpi/component_shards.hpp"
#include "yclust/mpi/basin_shards.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace yclust::mpi {

// Called collectively after reset or flatten. The caller has allocated one
// pass-sized snapshot per rank. Only the owners change parents at commit.
template<class IdT>
void round_labels(const MpiGrid& grid, const ParentShards<IdT>& parents,
                  std::vector<IdT>& frozen, int threads) {
    const uint64_t total = frozen.size();
    if (!total) return;
    const auto first = parents.begin_id(grid.rank());
    if (parents.shared()) {
        // ParentShards only publishes contiguous mappings in world rank order.
        const auto* base = parents.local_data() - first;
        #pragma omp parallel for schedule(static) num_threads(threads) if(total >= 65536)
        for (uint64_t i = 0; i < total; ++i) frozen[i] = base[i];
        grid.barrier();
        return;
    }

    // Displacements are relative to each block even for 64-bit global IDs.
    constexpr uint64_t block = 1u << 24;
    const auto type = sizeof(IdT) == 4 ? MPI_UINT32_T : MPI_UINT64_T;
    std::vector<int> counts(grid.size()), offsets(grid.size());
    for (uint64_t start = 0; start < total; start += block) {
        const auto end = std::min(start + block, total);
        for (int r = 0; r < grid.size(); ++r) {
            const auto lo = std::clamp(parents.begin_id(r), start, end);
            const auto hi = std::clamp(parents.begin_id(r + 1), start, end);
            counts[r] = static_cast<int>(hi - lo);
            offsets[r] = static_cast<int>(lo - start);
        }
        const int n = counts[grid.rank()];
        const auto* src = n ? parents.local_data() + (std::max(first, start) - first) : nullptr;
        MPI_Allgatherv(src, n, type, frozen.data() + start, counts.data(), offsets.data(), type, grid.comm());
    }
}

// Consume pass-local endpoints. Every rank joins each CC window, even if
// that rank had no active round or its round produced no accepted edges.
template<class IdT>
uint64_t round_connect(const MpiGrid& grid, ComponentShards<IdT>& components,
                       const SeqProvider& provider, const std::vector<IdT>* active,
                       std::vector<OrderedEdge<IdT>>& edges, int threads) {
    const auto length = [&](IdT id) { return provider.length(active ? (*active)[id] : id); };
    const uint64_t total = grid.allreduce_sum_u64(edges.size());
    if (!total) return 0;
    components.initialize_replica(length, threads);
    if (total <= BasinExecutor::window) return components.connect_local(edges, length);

    // As in bucket commits, distribute remainder slots cyclically across
    // ranks. Each window contains at most ceil(total/windows) edges globally.
    const uint64_t windows = 1 + (total - 1) / BasinExecutor::window;
    const uint64_t start = grid.exscan_sum_u64(edges.size()) % windows;
    std::vector<OrderedEdge<IdT>> slice;
    slice.reserve(edges.size() / windows + (edges.size() % windows != 0));
    uint64_t processed = 0;
    auto next = edges.begin();
    for (uint64_t w = 0; w < windows; ++w) {
        const auto n = edges.size() / windows + ((w + windows - start) % windows < edges.size() % windows);
        slice.assign(next, next + n);
        next += n;
        processed += components.connect_local(slice, length);
    }
    edges.clear();
    return processed;
}

// Inheritance uses input ordinals. Apply the coordinator's budget to the
// concatenation of rank-local lists, keeping the order within each round.
template<class IdT>
size_t round_retain(const MpiGrid& grid, BasinShards<IdT>& basins,
                    const std::vector<VerifiedEdgeT<IdT>>& edges, size_t budget, int threads) {
    const uint64_t local[] = {edges.size(), budget};
    std::vector<uint64_t> counts(2 * size_t(grid.size()));
    MPI_Allgather(local, 2, MPI_UINT64_T, counts.data(), 2, MPI_UINT64_T, grid.comm());
    budget = counts[1];
    size_t total = 0, first = 0, keep = 0;
    for (int r = 0; r < grid.size(); ++r) {
        const size_t n = std::min<uint64_t>(counts[2 * r], budget - total);
        if (r == grid.rank()) {
            first = total;
            keep = n;
        }
        total += n;
    }
    for (size_t start = 0; start < total;) {
        const size_t end = start + std::min(BasinExecutor::window, total - start);
        const size_t lo = std::max(first, start), hi = std::min(first + keep, end);
        const size_t n = hi > lo ? hi - lo : 0;
        basins.retain_local(n ? edges.data() + (lo - first) : nullptr, n, threads);
        start = end;
    }
    return total;
}

}  // namespace yclust::mpi

#endif  // YCLUST_HAS_MPI
