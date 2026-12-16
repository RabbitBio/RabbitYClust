#pragma once

#ifdef YCLUST_HAS_MPI

#include "yclust/mpi/basin_shards.hpp"
#include "yclust/mpi/component_shards.hpp"
#include "ips2ra.hpp"

#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <new>
#include <utility>
#include <vector>

namespace yclust::mpi {

struct BucketEdgeCommit {
    uint64_t local_count = 0, retained = 0;
    bool fallback = false;
};

// A complete collision bucket belongs to one worker, including the shared
// pivots of its slices. No other worker can produce this pair in this wave.
template<class IdT>
void dedup_bucket_edges(std::vector<VerifiedEdgeT<IdT>>& edges, int threads) {
    using Edge = VerifiedEdgeT<IdT>;
    for (auto& e : edges)
        if (e.v < e.u) std::swap(e.u, e.v);
    if (threads > 1 && edges.size() >= 16384) {
        if constexpr (sizeof(IdT) == 4) {
            ips2ra::parallel::sort(edges.begin(), edges.end(), [](const Edge& e) {
                return (uint64_t(e.u) << 32) | e.v;
            }, threads);
        } else {
            // Preserve all bits of both ordinals, even above 4B sequences.
            ips2ra::parallel::sort(edges.begin(), edges.end(),
                                   [](const Edge& e) { return e.u; }, threads);
            for (size_t i = 0, j; i < edges.size(); i = j) {
                j = i + 1;
                while (j < edges.size() && edges[j].u == edges[i].u) ++j;
                if (j > i + 1)
                    std::sort(edges.begin()+i, edges.begin()+j,
                              [](const Edge& a, const Edge& b) { return a.v < b.v; });
            }
        }
    } else {
        std::sort(edges.begin(), edges.end(), [](const Edge& a, const Edge& b) {
            return a.u != b.u ? a.u < b.u : a.v < b.v;
        });
    }
    size_t count = 0;
    for (const auto& e : edges) {
        if (e.u == e.v) continue;
        if (count && edges[count-1].u == e.u && edges[count-1].v == e.v)
            edges[count-1].id_q15 = std::max(edges[count-1].id_q15, e.id_q15);
        else
            edges[count++] = e;
    }
    edges.resize(count);
}

// All ranks enter, including those with no accepted edges. Only rank zero
// supplies the pass map and inheritance budget. CC consumes pass-local IDs,
// while inherited edges keep their original sequence IDs and best scores.
template<class IdT, class Lookup>
BucketEdgeCommit commit_bucket_edges(const MpiGrid& grid, ComponentShards<IdT>& cc,
                                     BasinShards<IdT>& basins, const SeqProvider& provider,
                                     const DistSeqStore& input, const std::vector<IdT>* active,
                                     std::vector<VerifiedEdgeT<IdT>>& edges, uint64_t remaining,
                                     int threads, Lookup&& index) try {
    const uint64_t local[] = {edges.size(), !grid.rank() && active, grid.rank() ? 0 : remaining};
    uint64_t global[3];
    grid.allreduce_sum_u64_array(local, global, 3);
    if (!global[0]) return {};
    const bool subset = global[1] != 0;
    remaining = global[2];

    // If the cap cuts through this wave, the CPU's exact global sort order
    // determines its prefix. Leave the original inputs and both stores intact
    // for the caller to replay. Only allocate a copy when the cap may bind.
    const bool possible_cut = remaining && global[0] > remaining;
    std::vector<VerifiedEdgeT<IdT>> scratch;
    if (possible_cut) scratch = edges;
    auto& normalized = possible_cut ? scratch : edges;
    dedup_bucket_edges(normalized, threads);
    const uint64_t total = grid.allreduce_sum_u64(normalized.size());
    if (remaining && total > remaining) return {0, 0, true};
    if (possible_cut) edges = std::move(scratch);
    if (!total) return {};

    // Stripe the conceptual concatenation by window number. A worker sends
    // floor(local/windows) per window, plus one for its consecutive remainder
    // slots. The sum in any window is at most ceil(total/windows), even when
    // all edges originated on one worker. Consume local items contiguously.
    const uint64_t windows = 1 + (total - 1) / BasinExecutor::window;
    const uint64_t start = windows > 1 ? grid.exscan_sum_u64(edges.size()) % windows : 0;
    const auto length = [&](IdT id) {
        return provider.length(active ? active->at(id) : id);
    };
    std::vector<OrderedEdge<IdT>> pairs;
    BucketEdgeCommit result;
    size_t first = 0;
    for (uint64_t w = 0; w < windows; ++w) {
        const size_t n = edges.size() / windows + ((w + windows - start) % windows < edges.size() % windows);
        const auto* slice = n ? edges.data() + first : nullptr;
        pairs.resize(n);
        int failed = 0;
        #pragma omp parallel for schedule(static) num_threads(threads) if(n >= 16384) reduction(|:failed)
        for (size_t i = 0; i < n; ++i) {
            const auto& e = slice[i];
            try {
                pairs[i] = subset ? OrderedEdge<IdT>{index(e.u), index(e.v)}
                                  : OrderedEdge<IdT>{e.u, e.v};
            } catch (...) {
                failed = 1;
            }
        }
        if (subset && grid.allreduce_max_u64(failed))
            throw CollectiveValidationError("Missing active ID for a verified bucket edge");
        result.local_count += cc.connect_local(pairs, length, subset ? nullptr : &input);
        if (remaining) basins.retain_local(slice, n, threads);
        first += n;
    }
    result.retained = remaining ? total : 0;
    return result;
} catch (const std::bad_alloc&) {
    std::fprintf(stderr, "[MPI] rank %d cannot allocate bucket edge scratch\n", grid.rank());
    MPI_Abort(grid.comm(), 1);
    throw;
}

}  // namespace yclust::mpi

#endif  // YCLUST_HAS_MPI
