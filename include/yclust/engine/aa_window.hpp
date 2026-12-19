#pragma once

#include "aastore/direct_io.hpp"
#include "yclust/align/simd_banded_sw.hpp"
#include "yclust/engine/bucket_executor.hpp"
#include "yclust/store/window_source.hpp"

#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <future>
#include <memory>
#include <numeric>
#include <string>

namespace yclust::aa_window {

// Opt-in experiment for the CPU single-band uncapped raw-task path. Changing
// I/O scheduling must not change when the live component table is updated.
inline bool disk() {
    const char* mode = std::getenv("YCLUST_AA_MODE");
    return mode && std::string(mode) != "full";
}

using Clock = std::chrono::steady_clock;
inline double elapsed(Clock::time_point a, Clock::time_point b = Clock::now()) {
    return std::chrono::duration<double>(b-a).count();
}
inline int readers(int budget) { return std::min(16, std::max(1, budget / 8)); }

struct Load {
    explicit Load(const SeqProvider& src) : window(src) {}
    WindowSource window;
    Clock::time_point begin, end;
};

// Walk spans twice. Pass 1 only computes the IDs needed after length, root
// and position gates. Pass 2 reuses the original validator and cached IDs.
// Each sorted span appears exactly once, including oversized-bucket slices.
template<class IdT, class MakeBucket>
void stream(const SeqProvider& file, const SimilarityProfile& prof, size_t n,
            int threads, int layout, unsigned round, unsigned part, MakeBucket make_bucket,
            std::vector<std::vector<VerifiedEdgeT<IdT>>>& ungapped,
            std::vector<VerifiedEdgeT<IdT>>& aligned, EdgeValidationStats& stats,
            double& align_seconds) {
    using Edge = VerifiedEdgeT<IdT>;
    using Task = AlignPairTaskT<IdT>;
    using Ids = std::vector<aastore::SequenceId>;
    const bool async = std::string(std::getenv("YCLUST_AA_MODE")) == "async";
    const int io = readers(threads);
    const int team = std::max(1, threads-io);
    const size_t batches = std::min<size_t>(n, 3);
    const auto start = Clock::now();
    const auto before = aastore::direct_io::snapshot();
    std::vector<Ids> ids(batches);
    std::vector<uint8_t> eligible(n);
    AnchorEdgeValidatorT<IdT> plan(prof, file);
    #pragma omp parallel num_threads(threads)
    {
        EdgeValidatorWorkspaceT<IdT> ws;
        std::vector<BucketItemT<IdT>> items;
        std::vector<Ids> requests(batches);
        EdgeValidationStats skipped{};
        #pragma omp for schedule(dynamic, 128)
        for (size_t i = 0; i < n; ++i) {
            make_bucket(i, items);
            EdgeValidationStats one{};
            if (!plan.prepare_candidates(items.data(), items.size(), ws, one)) {
                skipped += one;
                continue;
            }
            eligible[i] = 1;
            auto& local = requests[i % batches];
            for (const auto& it : ws.dedup_items) local.push_back(it.seq_id);
        }
        #pragma omp critical(aa_ids)
        {
            stats += skipped;
            for (size_t k = 0; k < batches; ++k)
                ids[k].insert(ids[k].end(), requests[k].begin(), requests[k].end());
        }
    }
    const double plan_s = elapsed(start);
    double wait = 0, initial = 0, preparation = 0, overlap = 0, compute = 0;
    uint64_t requested = 0, unique = 0, residues = 0, dp = 0;
    auto launch = [&](size_t i) {
        return std::async(std::launch::async, [&, i] {
            auto batch = std::make_unique<Load>(file);
            batch->begin = Clock::now();
            batch->window.load(std::move(ids[i]), io);
            batch->end = Clock::now();
            return batch;
        });
    };
    std::future<std::unique_ptr<Load>> next;
    Clock::time_point last_begin{}, last_end{};
    for (size_t k = 0; k < batches; ++k) {
        const auto wait_start = Clock::now();
        if (!next.valid()) next = launch(k);
        auto batch = next.get();
        wait += elapsed(wait_start);
        if (!k) initial = wait;
        auto& cache = batch->window;
        requested += cache.requested();
        unique += cache.unique();
        residues += cache.residues();
        preparation += elapsed(batch->begin, batch->end);
        if (k) overlap += std::max(0., elapsed(std::max(batch->begin,last_begin),
                                              std::min(batch->end,last_end)));
        if (async && k + 1 < batches) next = launch(k + 1);
        const SeqProvider cached(cache, 1, true);
        AnchorEdgeValidatorT<IdT> validator(prof, cached);
        std::vector<std::vector<Task>> local(team);
        last_begin = Clock::now();
        aastore::direct_io::begin_compute();
        #pragma omp parallel num_threads(team)
        {
            const int tid = omp_get_thread_num();
            auto& tasks = local[tid];
            EdgeValidatorWorkspaceT<IdT> ws;
            std::vector<BucketItemT<IdT>> items;
            std::vector<Edge> good;
            EdgeValidationStats work{};
            #pragma omp for schedule(dynamic, 32)
            for (size_t i = k; i < n; i += batches) {
                if (!eligible[i]) continue;
                make_bucket(i, items);
                good.clear();
                work += validator.collect_gpu_tasks(items.data(), items.size(), ws, good, tasks);
                ungapped[tid].insert(ungapped[tid].end(), good.begin(), good.end());
            }
            #pragma omp critical(aa_stats)
            stats += work;
        }
        const auto dp_start = Clock::now();
        std::vector<size_t> offsets(team + 1, 0);
        for (int i = 0; i < team; ++i) offsets[i+1] = offsets[i] + local[i].size();
        const size_t count = offsets.back();
        dp += count;
        std::vector<Task> tasks(count);
        #pragma omp parallel for num_threads(team) schedule(static,1)
        for (int i = 0; i < team; ++i)
            std::copy(local[i].begin(), local[i].end(), tasks.begin()+offsets[i]);
        local.clear();
        std::vector<AlignPairResult> results(count);
        if (count) {
            align::align_banded_batch_provider_simd(cached, tasks.data(), results.data(), count,
                prof.similarity, prof.coverage, lsh_alignment_coverage(prof),
                FailSpanMode::None, team, layout);
        }
        for (size_t i = 0; i < count; ++i) {
            if (!results[i].passed) continue;
            auto u = tasks[i].query_id, v = tasks[i].target_id;
            if (u > v) std::swap(u,v);
            aligned.push_back({u, v, pack_identity_q15(results[i].identity), 0});
        }
        aastore::direct_io::end_compute();
        last_end = Clock::now();
        compute += elapsed(last_begin,last_end);
        align_seconds += elapsed(dp_start,last_end);
        std::fprintf(stderr, "[AA batch] round=%u part=%u batch=%zu ids=%llu dp=%zu load=%.6f compute=%.6f\n",
            round, part, k, (unsigned long long)cache.unique(), count,
            elapsed(batch->begin,batch->end), elapsed(last_begin,last_end));
    }
    stats.pairs_banded_accepted += aligned.size();
    stats.validated_edges += aligned.size();
    const auto end = aastore::direct_io::snapshot();
    std::fprintf(stderr, "[AA wave] round=%u part=%u batches=%zu requested=%llu unique=%llu residues=%llu dp=%llu"
        " bytes=%llu calls=%llu io=%.6f io_overlap=%.6f plan=%.6f load=%.6f load_overlap=%.6f"
        " wait=%.6f first=%.6f compute=%.6f wall=%.6f\n",
        round, part, batches, (unsigned long long)requested, (unsigned long long)unique,
        (unsigned long long)residues, (unsigned long long)dp, (unsigned long long)(end.bytes-before.bytes),
        (unsigned long long)(end.calls-before.calls), (end.active_ns-before.active_ns)*1e-9,
        (end.overlap_ns-before.overlap_ns)*1e-9, plan_s, preparation, overlap, wait, initial, compute, elapsed(start));
}

}  // namespace yclust::aa_window
