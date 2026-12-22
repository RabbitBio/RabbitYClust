#pragma once

#include "aastore/direct_io.hpp"
#include "yclust/align/simd_banded_sw.hpp"
#include "yclust/engine/aa_pair_schedule.hpp"
#include "yclust/engine/bucket_executor.hpp"
#include "yclust/store/scan_source.hpp"

#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <future>
#include <memory>
#include <numeric>
#include <string>
#include <sys/resource.h>

namespace yclust::aa_window {

using Clock = std::chrono::steady_clock;
inline double elapsed(Clock::time_point a, Clock::time_point b = Clock::now()) {
    return std::chrono::duration<double>(b-a).count();
}
inline int readers(int budget) { return std::min(16, std::max(1, budget / 8)); }

// Small active sets replay negative entries and deduplicate tasks in exact
// wave order. Only move their reads. Later waves see new parents, so keep
// all members of those spans rather than guessing their future pivots.
template<class IdT, class MakeBucket>
void gather_partition(ScanSource& source, const SeqProvider& file, const SimilarityProfile& prof,
                      size_t n, size_t waves, int threads, unsigned round, unsigned part,
                      MakeBucket make_bucket) {
    const auto start = Clock::now();
    const auto before = aastore::direct_io::snapshot();
    AnchorEdgeValidatorT<IdT> plan(prof, file);
    #pragma omp parallel num_threads(threads)
    {
        EdgeValidatorWorkspaceT<IdT> ws;
        std::vector<BucketItemT<IdT>> items;
        EdgeValidationStats ignored{};
        #pragma omp for schedule(dynamic,128)
        for (size_t i = 0; i < n; ++i) {
            make_bucket(i, items);
            if (i % waves) {
                for (const auto& item : items) source.select(item.seq_id);
            } else if (plan.prepare_representatives(items.data(), items.size(), ws, ignored)) {
                for (const auto& item : ws.dedup_items) source.select(item.seq_id);
            }
        }
    }
    source.prepare(threads, true);
    if (source.unique()) {
        // The producer may change affinity. Keep the OpenMP master untouched.
        std::async(std::launch::async, [&] {
            source.native_ready(readers(threads), [](size_t, uint64_t, uint64_t) {});
        }).get();
    }
    source.expose(source.stripes());
    const auto after = aastore::direct_io::snapshot();
    std::fprintf(stderr, "[AA gather] round=%u part=%u waves=%zu unique=%llu residues=%llu bytes=%llu load=%.6f\n",
        round, part, waves, (unsigned long long)source.unique(), (unsigned long long)source.residues(),
        (unsigned long long)(after.bytes-before.bytes), elapsed(start));
}

struct Load {
    explicit Load(const SeqProvider& src) : window(src) {}
    WindowSource window;
    Clock::time_point begin, end;
};

// The three disk schedules use exactly the same validator and SIMD kernel.
template<class IdT, class MakeBucket>
size_t validate_block(const SeqProvider& cached, const SimilarityProfile& prof,
                      int team, int layout, MakeBucket make_bucket,
                      size_t first, size_t stop, size_t step,
                      const size_t* order, const uint8_t* eligible,
                      std::vector<std::vector<VerifiedEdgeT<IdT>>>& ungapped,
                      std::vector<VerifiedEdgeT<IdT>>& aligned, EdgeValidationStats& stats,
                      double& align_seconds, Clock::time_point& last_begin, Clock::time_point& last_end,
                      PairSchedule<IdT>* pairs = nullptr) {
    using Edge = VerifiedEdgeT<IdT>;
    using Task = AlignPairTaskT<IdT>;
    AnchorEdgeValidatorT<IdT> validator(prof, cached);
    std::vector<std::vector<Task>> local(team);
    uint64_t hits = 0;
    last_begin = Clock::now();
    aastore::direct_io::begin_compute();
    #pragma omp parallel num_threads(team) reduction(+:hits)
    {
        const int tid = omp_get_thread_num();
        auto& tasks = local[tid];
        EdgeValidatorWorkspaceT<IdT> ws;
        std::vector<BucketItemT<IdT>> items;
        std::vector<Edge> good;
        std::vector<Edge> reused;
        EdgeValidationStats work{};
        #pragma omp for schedule(dynamic, 32)
        for (size_t j = first; j < stop; j += step) {
            const auto i = order ? order[j] : j;
            if (eligible && !eligible[i]) continue;
            make_bucket(i, items);
            good.clear();
            const size_t begin = tasks.size();
            work += validator.collect_gpu_tasks(items.data(), items.size(), ws, good, tasks);
            if (pairs) hits += pairs->consume(i, begin, tasks, reused);
            ungapped[tid].insert(ungapped[tid].end(), good.begin(), good.end());
        }
        #pragma omp critical(aa_stats)
        {
            stats += work;
            if (!reused.empty()) {
                pairs->passed_hits += reused.size();
                aligned.insert(aligned.end(), reused.begin(), reused.end());
            }
        }
    }
    if (pairs) pairs->reused += hits;
    const auto dp_start = Clock::now();
    std::vector<size_t> offsets(team + 1, 0);
    for (int i = 0; i < team; ++i) offsets[i+1] = offsets[i] + local[i].size();
    const size_t count = offsets.back();
    std::vector<Task> tasks(count);
    #pragma omp parallel for num_threads(team) schedule(static,1)
    for (int i = 0; i < team; ++i)
        std::copy(local[i].begin(), local[i].end(), tasks.begin()+offsets[i]);
    local.clear();
    // Retire SIMD scratch and outcome buffers in bounded pair batches even
    // when the final stripe releases tens of millions of tasks at once.
    const size_t batch = pairs ? size_t{1} << 21 : count;
    for (size_t k = 0; k < count; k += batch) {
        const size_t n = std::min(batch, count-k);
        std::vector<AlignPairResult> results(n);
        align::align_banded_batch_provider_simd(cached, tasks.data()+k, results.data(), n,
            prof.similarity, prof.coverage, lsh_alignment_coverage(prof),
            FailSpanMode::None, team, layout);
        for (size_t i = 0; i < n; ++i) {
            if (!results[i].passed) continue;
            auto u = tasks[k+i].query_id, v = tasks[k+i].target_id;
            if (u > v) std::swap(u,v);
            aligned.push_back({u, v, pack_identity_q15(results[i].identity), 0});
        }
    }
    aastore::direct_io::end_compute();
    last_end = Clock::now();
    align_seconds += elapsed(dp_start,last_end);
    return count + hits;
}

// No stale roots or partial commits: every bucket uses the same snapshot.
// A bucket is ready when the stripe containing its last selected ID is ready.
template<class IdT, class MakeBucket>
void scan_wave(const SeqProvider& file, const SimilarityProfile& prof, size_t n,
               int threads, int layout, unsigned round, unsigned part, MakeBucket make_bucket,
               std::vector<std::vector<VerifiedEdgeT<IdT>>>& ungapped,
               std::vector<VerifiedEdgeT<IdT>>& aligned, EdgeValidationStats& stats,
               double& align_seconds, bool native, bool pair_mode = false) {
    const auto start = Clock::now();
    const auto before = aastore::direct_io::snapshot();
    const int io = readers(threads), team = std::max(1, threads-io);
    if (file.raw_store().resident_bytes())
        throw std::invalid_argument("Scan needs a nonresident AAStore");
    ScanSource source(file);
    std::unique_ptr<PairSchedule<IdT>> pairs;
    if (pair_mode) {
        pairs = std::make_unique<PairSchedule<IdT>>(n);
        source.enable_retirement();
    }
    const size_t stripes = source.stripes();
    constexpr uint8_t skipped = 255;
    std::vector<uint8_t> last(n, skipped);
    std::vector<uint8_t> preview(pair_mode ? n : 0);
    uint64_t requested = 0;
    AnchorEdgeValidatorT<IdT> plan(prof, file);
    #pragma omp parallel num_threads(threads) reduction(+:requested)
    {
        EdgeValidatorWorkspaceT<IdT> ws;
        std::vector<BucketItemT<IdT>> items;
        EdgeValidationStats rejected{};
        #pragma omp for schedule(dynamic,128)
        for (size_t i = 0; i < n; ++i) {
            make_bucket(i, items);
            EdgeValidationStats one{};
            if (!plan.prepare_representatives(items.data(), items.size(), ws, one)) {
                rejected += one;
                continue;
            }
            size_t tail = 0;
            requested += ws.dedup_items.size();
            for (const auto& it : ws.dedup_items) {
                if (!pairs) source.select(it.seq_id);
                tail = std::max<size_t>(tail, it.seq_id);
            }
            last[i] = static_cast<uint8_t>(source.stripe(tail));
            if (pairs) {
                for (const auto& it : ws.dedup_items) source.select_until(it.seq_id, last[i]);
                preview[i] = ws.dedup_items.size() >= 8;
            }
        }
        #pragma omp critical(aa_stats)
        stats += rejected;
    }
    source.prepare(threads, native);
    std::vector<size_t> cuts(stripes + 1);
    for (auto s : last) if (s != skipped) ++cuts[s+1];
    std::partial_sum(cuts.begin(), cuts.end(), cuts.begin());
    auto pos = cuts;
    std::vector<size_t> order(cuts.back());
    for (size_t i = 0; i < n; ++i) {
        if (last[i] == skipped) continue;
        order[pos[last[i]]++] = i;
        if (pairs && preview[i]) pairs->schedule(i, last[i]);
    }
    if (pairs) {
        std::vector<uint8_t>().swap(preview);
        std::vector<uint8_t>().swap(last);
    }
    const auto planned = Clock::now();
    const SeqProvider cached(source, 1, true);
    struct Prefix { Clock::time_point at; uint64_t ids, bytes, ranges; };
    std::vector<std::promise<Prefix>> slots(stripes);
    std::vector<std::future<Prefix>> ready;
    for (auto& slot : slots) ready.emplace_back(slot.get_future());
    // The producer can run ahead during slow alignments. Futures publish
    // decoded data with a release/acquire edge, independently of completion
    // order of the underlying positional reads. Errors wake the consumer.
    auto reader = std::async(std::launch::async, [&] {
        size_t sent = 0;
        try {
            const auto publish = [&](size_t s, uint64_t ids, uint64_t bytes, uint64_t ranges) {
                if (s != sent || s >= stripes) throw std::logic_error("Unexpected ready prefix");
                slots[s].set_value({Clock::now(), ids, bytes, ranges});
                ++sent;
            };
            if (native) {
                source.native_ready(io, [&](size_t s, uint64_t ids, uint64_t ranges) {
                    publish(s, ids, 0, ranges);
                });
            } else {
                source.scan(io, [&](size_t s, uint64_t ids, uint64_t bytes) {
                    publish(s, ids, bytes, 0);
                });
            }
            if (sent != stripes) throw std::logic_error("Missing ready prefix");
        } catch (...) {
            for (; sent < stripes; ++sent) slots[sent].set_exception(std::current_exception());
            throw;
        }
    });
    double wait = 0, first = 0, compute = 0;
    uint64_t dp = 0;
    size_t blocks = 0;
    Prefix prefix{planned,0,0,0};
    uint64_t published_ids = 0;
    uint64_t released = 0, speculative_ns = 0;
    double early_s = 0., retire_s = 0.;
    std::vector<std::pair<Clock::time_point,Clock::time_point>> work;
    for (size_t s = 0; s < stripes;) {
        const auto t = Clock::now();
        const auto previous = prefix;
        const auto from = s;
        uint64_t ids = 0, ranges = 0;
        do {
            prefix = ready[s++].get();
            ids += prefix.ids;
            ranges += prefix.ranges;
        } while (!pairs && s < stripes && ready[s].wait_for(std::chrono::seconds(0)) == std::future_status::ready);
        const double stalled = elapsed(t);
        wait += stalled;
        if (!from) first = stalled;
        source.expose(s);
        published_ids += ids;
        Clock::time_point a{}, b{};
        const uint64_t prior_hits = pairs ? pairs->reused : 0;
        const auto count = validate_block<IdT>(cached, prof, team, layout, make_bucket,
            cuts[from], cuts[s], 1, order.data(), nullptr, ungapped, aligned, stats,
            align_seconds, a, b, pairs.get());
        work.emplace_back(a,b);
        ++blocks;
        dp += count;
        compute += elapsed(a,b);
        double preview_time = 0.;
        if (pairs) {
            const auto r = Clock::now();
            const auto freed = source.retire_before(s);
            released += freed;
            retire_s += elapsed(r);
            size_t early = 0;
            // The mandatory queue always takes priority. Never start a new
            // provisional pass when the next prefix is already available.
            if (s < stripes && pairs->pending(s) &&
                ready[s].wait_for(std::chrono::seconds(0)) != std::future_status::ready) {
                const auto snap = aastore::direct_io::snapshot();
                const auto t0 = Clock::now();
                aastore::direct_io::begin_compute();
                early = pairs->predict(s, source, cached, prof, team, layout, make_bucket);
                aastore::direct_io::end_compute();
                const auto t1 = Clock::now();
                speculative_ns += aastore::direct_io::snapshot().overlap_ns - snap.overlap_ns;
                preview_time = elapsed(t0,t1);
                work.emplace_back(t0,t1);
                compute += preview_time;
                early_s += preview_time;
            }
            std::fprintf(stderr, "[AA pair block] round=%u to=%zu predicted=%zu hits=%llu freed=%llu preview=%.6f\n",
                round, s, early, (unsigned long long)(pairs->reused-prior_hits),
                (unsigned long long)freed, preview_time);
        }
        std::fprintf(stderr, "[AA %s] round=%u from=%zu to=%zu ids=%llu dp=%zu %s=%llu"
            " buckets=%zu load=%.6f wait=%.6f compute=%.6f\n",
            pairs ? "pairs" : native ? "ready" : "scan", round, from, s, (unsigned long long)ids, count,
            native ? "ranges" : "bytes", (unsigned long long)(native ? ranges : prefix.bytes-previous.bytes),
            cuts[s]-cuts[from],
            elapsed(previous.at,prefix.at), stalled, elapsed(a,b)+preview_time);
    }
    reader.get();
    if (published_ids != source.unique())
        throw std::logic_error("Published ID count differs from request union");
    double load_overlap = 0;
    for (const auto& interval : work)
        load_overlap += std::max(0., elapsed(interval.first, std::min(interval.second,prefix.at)));
    stats.pairs_banded_accepted += aligned.size();
    stats.validated_edges += aligned.size();
    const auto end = aastore::direct_io::snapshot();
    if (pairs) {
        if (released != source.residues() || pairs->reused > pairs->predicted || pairs->reused > dp)
            throw std::logic_error("Pair window accounting mismatch");
        struct rusage usage{};
        ::getrusage(RUSAGE_SELF, &usage);
        std::fprintf(stderr, "[AA pair totals] round=%u predicted=%llu hits=%llu passed_hits=%llu"
            " actual_dp=%llu freed=%llu preview=%.6f preview_overlap=%.6f retire=%.6f hwm_kib=%ld\n",
            round, (unsigned long long)pairs->predicted, (unsigned long long)pairs->reused,
            (unsigned long long)pairs->passed_hits, (unsigned long long)(dp+pairs->predicted-pairs->reused),
            (unsigned long long)released, early_s, speculative_ns*1e-9, retire_s, usage.ru_maxrss);
    }
    if (!native && aastore::direct_io::enabled() && end.bytes-before.bytes != file.packed_bytes())
        throw std::logic_error("Expected one packed-file scan per LSH round");
    std::fprintf(stderr, "[AA wave] round=%u part=%u batches=%zu requested=%llu unique=%llu residues=%llu dp=%llu"
        " bytes=%llu calls=%llu io=%.6f io_overlap=%.6f plan=%.6f load=%.6f load_overlap=%.6f"
        " wait=%.6f first=%.6f compute=%.6f wall=%.6f stripes=%zu buckets=%zu\n",
        round, part, blocks, (unsigned long long)requested, (unsigned long long)source.unique(),
        (unsigned long long)source.residues(), (unsigned long long)dp, (unsigned long long)(end.bytes-before.bytes),
        (unsigned long long)(end.calls-before.calls), (end.active_ns-before.active_ns)*1e-9,
        (end.overlap_ns-before.overlap_ns)*1e-9, elapsed(start,planned), elapsed(planned,prefix.at),
        load_overlap, wait, first, compute, elapsed(start), stripes, order.size());
}

// Walk spans twice. Pass 1 only computes the IDs needed after length, root
// and position gates. Pass 2 reuses the original validator and cached IDs.
// Each sorted span appears exactly once, including oversized-bucket slices.
template<class IdT, class MakeBucket>
void stream(const SeqProvider& file, const SimilarityProfile& prof, size_t n,
            int threads, int layout, unsigned round, unsigned part, MakeBucket make_bucket,
            std::vector<std::vector<VerifiedEdgeT<IdT>>>& ungapped,
            std::vector<VerifiedEdgeT<IdT>>& aligned, EdgeValidationStats& stats,
            double& align_seconds) {
    using Ids = std::vector<aastore::SequenceId>;
    const bool async = file.read_schedule() == ReadSchedule::Async;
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
            if (!plan.prepare_representatives(items.data(), items.size(), ws, one)) {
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
        const auto count = validate_block<IdT>(cached, prof, team, layout, make_bucket, k, n, batches,
            nullptr, eligible.data(), ungapped, aligned, stats, align_seconds, last_begin, last_end);
        dp += count;
        compute += elapsed(last_begin,last_end);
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
