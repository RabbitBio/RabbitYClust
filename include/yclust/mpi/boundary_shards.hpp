#pragma once

#ifdef YCLUST_HAS_MPI

#include "yclust/engine/boundary.hpp"
#include "yclust/mpi/boundary_rehome.hpp"

#include <array>
#include <cstdio>
#include <iostream>

namespace yclust::mpi {

// Keep the member on its input owner. Only the representative can be
// remote. A bounded batch stays resident for the length gate, diagonal,
// first alignment and retry. There are no collectives between batches.
template<class IdT>
uint64_t check_boundary_shards(const MpiGrid& grid, const SeqProvider& provider,
                               const OrdinalSource& source, CascadeShards<IdT>& cascade,
                               const SimilarityProfile& profile, uint64_t& evaluations, bool verbose) {
    const int threads = cascade.threads();
    const auto start = source.input_shards().global_id_offset();
    const auto& direct = cascade.local();
    auto members = cascade.take_boundary_members();
    const auto before = source.sequence_traffic();
    const double t0 = MPI_Wtime();
    double prepare = 0, gate = 0;
    std::vector<std::pair<IdT,IdT>> drifted;
    uint64_t rejected = 0, initial = 0, retry = 0, splices = 0;
    {
        auto meter = grid.metrics().scope(MetricStage::Refinement);
        struct Pair { IdT fr, m_id; };
        std::vector<Pair> pairs;
        std::vector<IdT> roots;
        const size_t cap = source.needs_pull()
            ? std::min(CascadeStore<IdT>::window, source.prefetch_rows())
            : CascadeStore<IdT>::window;
        for (size_t base = 0; base < members.size(); base += cap) {
            const double begin = MPI_Wtime();
            const size_t n = std::min(cap, members.size()-base);
            pairs.resize(n);
            for (size_t i = 0; i < n; ++i) {
                const IdT m = members[base+i];
                pairs[i] = {direct[m-start], m};
            }
            // Verification is pairwise. Siblings are ordered globally within
            // each failed group only after all member owners finish.
            if (n > 1)
                ips2ra::parallel::sort(pairs.begin(), pairs.end(),
                    [](const Pair& p) { return p.fr; }, threads);
            if (source.needs_pull()) {
                roots.clear();
                for (const auto& p : pairs)
                    if (roots.empty() || roots.back() != p.fr) roots.push_back(p.fr);
                source.prepare(roots.data(), roots.size());
            }
            const double ready = MPI_Wtime();
            prepare += ready - begin;
            size_t kept = 0;
            uint32_t lr = 0;
            IdT last = invalid_seq_id<IdT>();
            for (const auto p : pairs) {
                if (last != p.fr) {
                    last = p.fr;
                    lr = provider.length(p.fr);
                }
                const auto lm = provider.length(p.m_id);
                if (pass_length_gate(lm, lr, profile.coverage, profile.cov_mode)) {
                    pairs[kept++] = p;
                } else {
                    drifted.emplace_back(p.fr, p.m_id);
                }
            }
            rejected += n - kept;
            pairs.resize(kept);
            gate += MPI_Wtime() - ready;
            if (!kept) continue;
            const size_t chunks = (kept + kBoundaryChunk - 1) / kBoundaryChunk;
            const auto calls = verify_boundary_chunks<true, IdT>(
                provider, profile, threads, pairs, 0, chunks, nullptr, false, nullptr, drifted);
            initial += calls.initial;
            retry += calls.retries;
            splices += calls.splices;
        }
        evaluations += initial + retry;
        meter.add_work(initial + retry);
        source.prepare(nullptr, 0);
    }
    const double checked = MPI_Wtime();
    const uint64_t count = members.size(), failed = drifted.size();
    std::vector<IdT>().swap(members);
    // Synchronize the phase boundary once, including empty owners. No rank
    // may skip the routing collectives based on its local failure count.
    const uint64_t total_failed = grid.allreduce_sum_u64(failed);
    const double routed = MPI_Wtime();
    if (total_failed)
        rehome_boundary(grid, provider, source, cascade, profile, drifted, threads);
    const double rehome = MPI_Wtime() - routed;
    const auto after = source.sequence_traffic();
    const std::array<uint64_t, 7> local{
        count, rejected, initial, retry, splices, after.records-before.records, after.miss_bytes-before.miss_bytes};
    std::array<uint64_t, 7> sums{};
    grid.allreduce_sum_u64_array(local.data(), sums.data(), local.size());
    const auto [total, length_reject, sw, retries, fast, fetched, missed] = sums;
    const std::array<double, 4> times{prepare, gate, checked-t0-prepare-gate, rehome};
    std::array<double, 4> maxima{};
    MPI_Reduce(times.data(), maxima.data(), times.size(), MPI_DOUBLE, MPI_MAX, 0, grid.comm());
    if (verbose && !grid.rank()) {
        std::cerr << "[MPI boundary] checked=" << total << " length_reject=" << length_reject
                  << " ungapped=" << total-length_reject-sw-fast << " initial_sw=" << sw
                  << " retries=" << retries << " drifted=" << total_failed << " splices=" << fast
                  << " remote_records=" << fetched << " miss_bytes=" << missed << '\n';
        std::fprintf(stderr, "[MPI boundary timing] max_prepare_s=%.6f max_gate_s=%.6f "
                     "max_kernel_s=%.6f max_rehome_s=%.6f\n",
                     maxima[0], maxima[1], maxima[2], maxima[3]);
    }
    return total_failed;
}

}  // namespace yclust::mpi

#endif
