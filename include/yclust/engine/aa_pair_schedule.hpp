#pragma once

#include "yclust/align/simd_banded_sw.hpp"
#include "yclust/engine/bucket_executor.hpp"
#include "yclust/store/scan_source.hpp"

#include <atomic>
#include <memory>
#include <tuple>

namespace yclust::aa_window {

// A prefix can predict a pair's SW result but cannot decide that the complete
// bucket will ask for it. Never publish provisional edges, even if SW passed.
// Slots are private to one bucket and die with this wave and its fixed profile.
template<class IdT>
class PairSchedule {
    using Task = AlignPairTaskT<IdT>;
    using Edge = VerifiedEdgeT<IdT>;
    using Item = BucketItemT<IdT>;
    struct Memo {
        IdT query, target;
        int16_t diag;
        uint16_t band, identity;
        bool passed, used;
        auto key() const { return std::tie(query, target, diag, band); }
    };
    struct Slice { uint32_t begin = 0, size = 0; };
    // No O(m^2) expansion and no per-bucket heap allocations. Discard excess
    // predictions under pressure. Every miss goes through normal validation.
    static constexpr size_t limit = (256ull << 20) / sizeof(Memo);
    std::unique_ptr<Memo[]> pool_{new Memo[limit]};
    std::vector<Slice> slots_;
    std::atomic<size_t> claimed_{0};
    std::vector<std::vector<size_t>> plan_;
    static auto key(const Task& t) {
        return std::tie(t.query_id, t.target_id, t.diag_hint, t.band_width);
    }
public:
    uint64_t predicted = 0, reused = 0, passed_hits = 0;

    explicit PairSchedule(size_t n) : slots_(n), plan_(ScanSource::max_stripes + 1) {}

    // Stagger one partial pass per large bucket over the middle of the read.
    // The tail of the read is reserved for mandatory validation.
    void schedule(size_t i, size_t last) {
        const size_t prefix = 8 + ((i * 2654435761ull >> 16) % 10);
        if (last >= prefix) plan_[prefix].push_back(i);
    }
    bool pending(size_t s) const { return !plan_[s].empty() && claimed_.load() < limit; }

    template<class MakeBucket>
    size_t predict(size_t s, const ScanSource& source, const SeqProvider& cached,
                   const SimilarityProfile& prof, int team, int layout, MakeBucket make_bucket) {
        const auto& buckets = plan_[s];
        AnchorEdgeValidatorT<IdT> validator(prof, cached);
        std::vector<std::vector<Task>> queues(team);
        std::vector<std::vector<uint32_t>> destinations(team);
        #pragma omp parallel num_threads(team)
        {
            const int tid = omp_get_thread_num();
            auto& queue = queues[tid];
            auto& dest = destinations[tid];
            EdgeValidatorWorkspaceT<IdT> ws;
            std::vector<Item> items, subset;
            std::vector<Edge> discard;
            std::vector<Task> pending;
            #pragma omp for schedule(dynamic, 16)
            for (size_t k = 0; k < buckets.size(); ++k) {
                if (claimed_.load(std::memory_order_relaxed) >= limit) continue;
                const size_t i = buckets[k];
                make_bucket(i, items);
                EdgeValidationStats ignore{};
                if (!validator.prepare_representatives(items.data(), items.size(), ws, ignore)) continue;
                subset.clear();
                for (const auto& it : ws.dedup_items)
                    if (source.stripe(it.seq_id) < s) subset.push_back(it);
                if (subset.size() < 2) continue;
                discard.clear();
                pending.clear();
                // Use the same two-pass pruning on the available representatives.
                // Only pure, directed SW tasks go into the early queue.
                validator.collect_gpu_tasks(subset.data(), subset.size(), ws, discard, pending);
                if (pending.empty()) continue;
                const size_t base = claimed_.fetch_add(pending.size(), std::memory_order_relaxed);
                if (base >= limit) continue;
                pending.resize(std::min(pending.size(), limit - base));
                std::sort(pending.begin(), pending.end(),
                          [](const Task& a, const Task& b) { return key(a) < key(b); });
                slots_[i] = {uint32_t(base), uint32_t(pending.size())};
                for (size_t j = 0; j < pending.size(); ++j) {
                    queue.push_back(pending[j]);
                    dest.push_back(uint32_t(base+j));
                }
            }
        }
        std::vector<size_t> starts(team+1);
        for (int i = 0; i < team; ++i) starts[i+1] = starts[i] + queues[i].size();
        const size_t n = starts.back();
        if (!n) return 0;
        std::vector<Task> tasks(n);
        #pragma omp parallel for num_threads(team) schedule(static,1)
        for (int i = 0; i < team; ++i)
            std::copy(queues[i].begin(), queues[i].end(), tasks.begin()+starts[i]);
        queues.clear();
        std::vector<AlignPairResult> results(n);
        align::align_banded_batch_provider_simd(cached, tasks.data(), results.data(), n,
            prof.similarity, prof.coverage, lsh_alignment_coverage(prof), FailSpanMode::None, team, layout);
        #pragma omp parallel for num_threads(team) schedule(static,1)
        for (int i = 0; i < team; ++i) {
            for (size_t j = 0; j < destinations[i].size(); ++j) {
                const size_t k = starts[i]+j;
                const auto& t = tasks[k];
                pool_[destinations[i][j]] = {t.query_id, t.target_id, t.diag_hint, t.band_width,
                    pack_identity_q15(results[k].identity), results[k].passed, false};
            }
        }
        predicted += n;
        return n;
    }

    // Called once for this bucket, by its sole owner, after both passes of
    // the authoritative validator. Preserve multiplicity even for equal keys.
    size_t consume(size_t i, size_t first, std::vector<Task>& tasks, std::vector<Edge>& good) {
        const Slice span = slots_[i];
        if (!span.size) return 0;
        auto* begin = pool_.get() + span.begin;
        auto* end = begin + span.size;
        size_t dst = first;
        for (size_t j = first; j < tasks.size(); ++j) {
            const auto& t = tasks[j];
            auto* hit = std::lower_bound(begin, end, key(t),
                [](const Memo& a, const auto& b) { return a.key() < b; });
            while (hit != end && hit->key() == key(t) && hit->used) ++hit;
            if (hit == end || hit->key() != key(t)) {
                tasks[dst++] = t;
            } else {
                hit->used = true;
                if (hit->passed) good.push_back({std::min(hit->query, hit->target),
                    std::max(hit->query, hit->target), hit->identity, 0});
            }
        }
        const size_t hits = tasks.size() - dst;
        tasks.resize(dst);
        return hits;
    }
};

} // namespace yclust::aa_window
