#pragma once

#ifdef YCLUST_HAS_MPI

#include "yclust/mpi/cascade_shards.hpp"
#include "yclust/mpi/mega_hub_counts.hpp"
#include "yclust/mpi/ordinal_source.hpp"

#include <array>
#include <cstdio>
#include <unordered_map>

namespace yclust::mpi {

namespace mega_hub_detail {

// For small inputs, non-representatives can move unconditionally. A root
// can move only after its original members have left, with no new arrivals.
// Every destination is strictly larger than its source (at least 4x for
// multi-member roots). Therefore a destination cannot already have moved
// when processing sources by increasing size. Only the <=4096 hubs can
// have incoming edges. Resolve just those dependencies identically on all
// ranks, leaving all other winners on their input owners.
template<class IdT>
void resolve_moves(const MpiGrid& grid, const DistSeqStore& input, int threads,
                   const MegaHubQueries<IdT>& queries, std::vector<MegaHubWinner<IdT>>& winners) {
    const auto& hubs = queries.hubs;
    const size_t k = hubs.size();
    std::unordered_map<IdT, size_t> index;
    index.reserve(k);
    for (size_t i = 0; i < k; ++i) index.emplace(hubs[i].rep_id, i);

    std::vector<IdT> departing;
    for (const auto& w : winners) {
        const IdT root = queries.assignments[w.seq_id-queries.first];
        if (root != w.seq_id) departing.push_back(root);
    }
    const auto moved = count_by_owner(grid, input, departing, threads);
    // First half flags incoming moves from non-hubs. Second half encodes
    // each eligible hub's unique destination, plus one for the zero sentinel.
    std::vector<uint32_t> plans(2*k);
    size_t kept = 0;
    for (const auto w : winners) {
        const auto local = w.seq_id-queries.first;
        const auto dst = index.at(w.new_rep);
        if (queries.assignments[local] == w.seq_id && queries.sizes[local] > 1) {
            if (moved[local]+1 != queries.sizes[local]) continue;
            const auto src = index.find(w.seq_id);
            if (src != index.end()) {
                plans[k+src->second] = static_cast<uint32_t>(dst+1);
                continue;
            }
        }
        plans[dst] = 1;
        winners[kept++] = w;
    }
    winners.resize(kept);
    {
        auto call = grid.metrics().mpi();
        MPI_Allreduce(MPI_IN_PLACE, plans.data(), static_cast<int>(plans.size()),
                      MPI_UINT32_T, MPI_MAX, grid.comm());
    }
    // Hubs are ordered largest first. Equal-size roots cannot target each
    // other, so reversing the ID tie break cannot change any decision.
    for (size_t i = k; i-- > 0;) {
        if (!plans[k+i] || plans[i]) continue;
        const auto dst = plans[k+i]-1;
        plans[dst] = 1;
        const auto id = hubs[i].rep_id;
        if (id >= queries.first && id-queries.first < queries.count)
            winners.push_back({id, hubs[dst].rep_id});
    }
}

} // namespace mega_hub_detail

template<class IdT>
uint64_t rehome_mega_hub_shards(const MpiGrid& grid, const SeqProvider& provider,
                                const OrdinalSource& source, CascadeShards<IdT>& cascade,
                                const SimilarityProfile& profile, bool singletons_only,
                                uint64_t& evaluations, bool verbose) {
    auto meter = grid.metrics().scope(MetricStage::Refinement);
    const auto& input = source.input_shards();
    const auto& direct = cascade.local();
    const auto first = input.global_id_offset();
    const int threads = cascade.threads();
    const double begin = MPI_Wtime();
    auto counts = mega_hub_detail::count_by_owner(grid, input, direct, threads);
    auto hubs = mega_hub_detail::top_hubs(grid, input, direct, counts, singletons_only);
    if (hubs.empty()) return 0;

    std::vector<uint8_t> sizes;
    std::vector<uint64_t> bits;
    if (singletons_only) {
        bits.resize((direct.size()+63)/64);
        #pragma omp parallel for schedule(static) num_threads(threads) if(bits.size() >= 1024)
        for (size_t w = 0; w < bits.size(); ++w) {
            uint64_t mask = 0;
            const auto end = std::min(direct.size(), (w+1)*64);
            for (size_t i = w*64; i < end; ++i)
                if (direct[i] == first+i && counts[i] == 1) mask |= uint64_t{1} << (i & 63);
            bits[w] = mask;
        }
    } else {
        sizes = cascade.member_sizes(counts);
    }
    std::vector<uint32_t>().swap(counts);
    const double counted = MPI_Wtime();

    // Fetch just the selected hub sequences. Every query is already local.
    const auto before = source.sequence_traffic();
    if (source.needs_pull()) {
        std::vector<IdT> ids;
        ids.reserve(hubs.size());
        for (const auto& hub : hubs) ids.push_back(hub.rep_id);
        std::sort(ids.begin(), ids.end());
        source.prepare(ids.data(), ids.size());
    }
    for (auto& hub : hubs) hub.len = provider.length(hub.rep_id);
    const double ready = MPI_Wtime();
    const MegaHubQueries<IdT> queries{hubs, direct, sizes, bits, first, direct.size(), singletons_only};
    MegaHubScan<IdT> result;
    if (!direct.empty()) scan_mega_hubs<true>(provider, profile, queries, result, threads, false);
    source.prepare(nullptr, 0);
    const auto after = source.sequence_traffic();
    evaluations += result.dp;
    meter.add_work(result.dp);
    const double scanned = MPI_Wtime();

    // On large inputs the only possible source is a singleton, which can
    // never be a hub. There are no inter-query dependencies in that policy.
    auto& winners = result.winners;
    const uint64_t proposed = winners.size();
    if (!singletons_only)
        mega_hub_detail::resolve_moves(grid, input, threads, queries, winners);
    std::sort(winners.begin(), winners.end(), [](const auto& a, const auto& b) {
        return a.seq_id < b.seq_id;
    });
    std::vector<IdT> ids, reps;
    ids.reserve(winners.size());
    reps.reserve(winners.size());
    for (const auto& w : winners) {
        ids.push_back(w.seq_id);
        reps.push_back(w.new_rep);
    }
    cascade.collect(ids, reps);

    const std::array<uint64_t, 7> local{direct.size(), result.candidates, proposed, winners.size(),
        result.dp, after.records-before.records, after.miss_bytes-before.miss_bytes};
    std::array<uint64_t, 7> sums{};
    grid.allreduce_sum_u64_array(local.data(), sums.data(), local.size());
    const auto [queries_n, candidates, selected, committed, dp, records, misses] = sums;
    const double end = MPI_Wtime();
    const std::array<double, 4> times{counted-begin, ready-counted, scanned-ready, end-scanned};
    std::array<double, 4> maxima{};
    MPI_Reduce(times.data(), maxima.data(), times.size(), MPI_DOUBLE, MPI_MAX, 0, grid.comm());
    if (verbose && !grid.rank()) {
        std::cerr << "[MPI MegaHub] owners=" << grid.size() << " queries=" << queries_n
                  << " hubs=" << hubs.size() << " candidates=" << candidates << " winners=" << selected
                  << " committed=" << committed << " dp=" << dp << " remote_records=" << records
                  << " miss_bytes=" << misses << '\n';
        std::fprintf(stderr, "[MPI MegaHub timing] max_count_s=%.6f max_fetch_s=%.6f "
                     "max_index_scan_s=%.6f max_commit_s=%.6f\n",
                     maxima[0], maxima[1], maxima[2], maxima[3]);
        if (selected)
            std::fprintf(stderr, "  [MegaHubRehome] Indexed %zu mega-hubs; re-homed %llu "
                         "small-cluster homologs (banded_dp=%llu) in %.3f s\n", hubs.size(),
                         static_cast<unsigned long long>(committed),
                         static_cast<unsigned long long>(dp), end-begin);
    }
    return dp;
}

}  // namespace yclust::mpi

#endif
