#pragma once

#ifdef YCLUST_HAS_MPI

#include "yclust/engine/pipeline.hpp"
#include "yclust/mpi/dist_store.hpp"
#include "yclust/mpi/mpi_grid.hpp"
#include "ips2ra.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <limits>
#include <new>
#include <numeric>
#include <vector>

namespace yclust::mpi {

namespace cascade_stats_detail {

// The global distribution fits in O(sqrt(N)) words. Count small sizes
// directly and exchange only the lengths above the cutoff: there cannot be
// more than N / (cutoff + 1) such basins, including ties.
inline void basin_sizes(const MpiGrid& grid, const std::vector<uint64_t>& counts,
                        PipelineStats& stats) {
    const uint64_t cutoff = std::min<uint64_t>(stats.basin_max,
        1 + static_cast<uint64_t>(std::sqrt(static_cast<double>(stats.sequences_in_basins))));
    if (cutoff >= static_cast<uint64_t>(std::numeric_limits<int>::max()))
        throw CollectiveValidationError("Basin histogram exceeds MPI count range");
    std::vector<uint64_t> local(cutoff + 1), cumulative(cutoff + 1);
    std::vector<uint32_t> tail;
    for (const auto n : counts) {
        if (n < 2) continue;
        if (n <= cutoff) ++local[n];
        else tail.push_back(static_cast<uint32_t>(n));
    }
    grid.allreduce_sum_u64_array(local.data(), cumulative.data(), local.size());
    std::partial_sum(cumulative.begin(), cumulative.end(), cumulative.begin());
    const uint64_t nb = stats.non_singleton_basins;
    const uint64_t large = nb - cumulative.back();
    std::vector<uint32_t> largest(large);
    if (large) {
        const int count = static_cast<int>(tail.size());
        std::vector<int> lengths(grid.size()), offsets(grid.size());
        MPI_Allgather(&count, 1, MPI_INT, lengths.data(), 1, MPI_INT, grid.comm());
        std::exclusive_scan(lengths.begin(), lengths.end(), offsets.begin(), 0);
        MPI_Allgatherv(tail.data(), count, MPI_UINT32_T, largest.data(), lengths.data(),
                       offsets.data(), MPI_UINT32_T, grid.comm());
        std::sort(largest.begin(), largest.end());
    }
    const auto at = [&](uint64_t k) -> uint32_t {
        if (k >= cumulative.back()) return largest[k - cumulative.back()];
        return static_cast<uint32_t>(
            std::upper_bound(cumulative.begin(), cumulative.end(), k) - cumulative.begin());
    };
    // CPU sorts descending and indexes (nb-1) - floor(q * (nb-1)).
    const auto quantile = [&](double q) {
        return at(static_cast<uint64_t>(q * static_cast<double>(nb - 1)));
    };
    stats.basin_p50 = quantile(0.50);
    stats.basin_p90 = quantile(0.90);
    stats.basin_p99 = quantile(0.99);
    for (size_t k = 0; k < 5; ++k) stats.basin_top5[k] = k < nb ? at(nb - 1 - k) : 0;
}

}  // namespace cascade_stats_detail

// Representatives are input ordinals for final clusters and pass-local IDs
// for flattened CC parents. In either space an ID belongs to one counter
// shard, independent of where its members or their sequences are stored.
template<class IdT>
void summarize_shards(const MpiGrid& grid, const DistSeqStore& input,
                      const IdT* local_reps, size_t local_size, PipelineStats& stats,
                      int threads, bool basins = false) try {
    const uint64_t total = grid.allreduce_sum_u64(local_size);
    if (!basins && total != input.global_num_sequences())
        throw CollectiveValidationError("Final assignments do not cover the input");
    const uint64_t width = total ? 1 + (total - 1) / grid.size() : 1;
    const uint64_t first = std::min(total, width * grid.rank());
    const uint64_t end = first + std::min(width, total - first);
    std::vector<uint64_t> counts(end - first);
    threads = std::max(1, threads);

    // Bound even an all-to-one exchange. Stream local hits directly into the
    // counters and compress repeated remote IDs before sending any messages.
    struct Partial { IdT id; uint64_t count; };
    const size_t batch = std::clamp<size_t>((1u << 24) / grid.size(), 1, 1u << 20);
    std::vector<Partial> remote, received;
    size_t i = 0;
    for (;;) {
        remote.clear();
        bool invalid = false;
        while (i < local_size && remote.size() < batch) {
            const IdT id = local_reps[i++];
            if (id >= total) { invalid = true; break; }
            if (id >= first && id < end) ++counts[id - first];
            else if (!remote.empty() && remote.back().id == id) ++remote.back().count;
            else remote.push_back({id, 1});
        }
        const auto state = grid.allreduce_max_u64(invalid ? 2 : !remote.empty());
        if (state == 2) throw CollectiveValidationError("Representative ID outside the current pass");
        if (!state) break;
        if (threads > 1 && remote.size() >= 16384)
            ips2ra::parallel::sort(remote.begin(), remote.end(),
                                   [](const Partial& x) { return x.id; }, threads);
        else
            std::sort(remote.begin(), remote.end(),
                      [](const Partial& a, const Partial& b) { return a.id < b.id; });
        size_t unique = 0;
        for (const auto& x : remote) {
            if (unique && remote[unique - 1].id == x.id) remote[unique - 1].count += x.count;
            else remote[unique++] = x;
        }
        grid.route_2d_pods(remote.data(), unique,
            [width](const Partial& x) { return static_cast<int>(x.id / width); }, received, threads);
        for (const auto& x : received) counts[x.id - first] += x.count;
    }

    uint64_t clusters = 0, singletons = 0, maximum = 0, gt1k = 0, gt10k = 0, gt100k = 0;
    #pragma omp parallel for schedule(static) num_threads(threads) if(counts.size() >= 16384) \
        reduction(+:clusters,singletons,gt1k,gt10k,gt100k) reduction(max:maximum)
    for (size_t j = 0; j < counts.size(); ++j) {
        const uint64_t n = counts[j];
        clusters += n != 0;
        singletons += n == 1;
        maximum = std::max(maximum, n);
        if (basins) {
            gt1k += n > 1024;
            gt10k += n > 10000;
            gt100k += n > 100000;
        }
    }
    const uint64_t local[] = {clusters, singletons, gt1k, gt10k, gt100k};
    uint64_t global[5];
    grid.allreduce_sum_u64_array(local, global, 5);
    maximum = grid.allreduce_max_u64(maximum);
    if (!basins) {
        stats.total_sequences = total;
        stats.total_clusters = global[0];
        stats.singleton_clusters = global[1];
        stats.largest_cluster_size = maximum;
        return;
    }

    // PipelineStats and RangeSpan encode individual basin lengths in 32 bits.
    if (maximum > std::numeric_limits<uint32_t>::max())
        throw CollectiveValidationError("Basin size exceeds the 32-bit length limit");
    stats.non_singleton_basins = global[0] - global[1];
    stats.sequences_in_basins = total - global[1];
    stats.basins_gt_1k = global[2];
    stats.basins_gt_10k = global[3];
    stats.basins_gt_100k = global[4];
    if (!stats.non_singleton_basins) {
        stats.basin_max = stats.basin_p50 = stats.basin_p90 = stats.basin_p99 = 0;
        std::fill_n(stats.basin_top5, 5, 0u);
        return;
    }
    stats.basin_max = static_cast<uint32_t>(maximum);
    cascade_stats_detail::basin_sizes(grid, counts, stats);
} catch (const std::bad_alloc&) {
    std::fprintf(stderr, "[MPI] rank %d cannot allocate cluster statistics scratch\n", grid.rank());
    MPI_Abort(grid.comm(), 1);
    throw;
}

}  // namespace yclust::mpi

#endif  // YCLUST_HAS_MPI
