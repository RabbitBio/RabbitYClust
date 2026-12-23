#pragma once
#ifdef YCLUST_HAS_MPI

#include "yclust/mpi/edge_shards.hpp"
#include "yclust/mpi/wave_cache.hpp"
#include "yclust/mpi/wave_dedup.hpp"

namespace yclust::mpi {

// Transport windows may release sequences immediately after DP. Retain only
// the original task and the observable parts of the result. No speculative
// alignment may update CC, inheritance or either cache.
template<class IdT>
class BucketWave {
    using Task = AlignPairTaskT<IdT>;
    struct Decision { uint16_t identity; bool passed, clear_reject; };
    std::vector<Task> tasks_;
    std::vector<Decision> decisions_;
    std::vector<uint8_t> keep_;
    uint64_t unique_ = 0;

public:
    size_t size() const noexcept { return tasks_.size(); }

    void capture(const std::vector<Task>& batch, const std::vector<AlignPairResult>& results,
                 const SimilarityProfile& profile, const SeqProvider& provider, bool roots, int threads) {
        const auto first = tasks_.size();
        tasks_.insert(tasks_.end(), batch.begin(), batch.end());
        decisions_.resize(tasks_.size());
        #pragma omp parallel for num_threads(threads) schedule(static) if(batch.size() >= 16384)
        for (size_t i = 0; i < batch.size(); ++i) {
            const auto& r = results[i];
            auto& d = decisions_[first + i];
            d.passed = r.passed;
            if (r.passed) d.identity = pack_identity_q15(r.identity);
            else if (roots) {
                // RootNegOnly retains failed wide retries. Check their spans
                // while the endpoint lengths are still in the local window.
                d.clear_reject = r.identity < profile.similarity - 0.22f;
                if (!d.clear_reject) {
                    const auto a = std::max(1u, provider.length(batch[i].query_id));
                    const auto b = std::max(1u, provider.length(batch[i].target_id));
                    d.clear_reject = std::min(float(r.q_aligned_span) / a, float(r.t_aligned_span) / b)
                                       < profile.coverage - 0.22f;
                }
            }
        }
    }

    size_t select(const MpiGrid& grid, int threads, std::vector<VerifiedEdgeT<IdT>>& edges) {
        unique_ = select_wave_tasks(grid, tasks_, keep_, threads);
        size_t retained = 0;
        for (size_t i = 0; i < tasks_.size(); ++i) {
            if (!keep_[i]) continue;
            ++retained;
            if (decisions_[i].passed)
                edges.push_back({tasks_[i].query_id, tasks_[i].target_id, decisions_[i].identity, 0});
        }
        return retained;
    }

    // Apply the CPU's independent, all-or-nothing limits. Diagonal rejects
    // carry old roots. DP rejects use the newly merged, pass-local roots.
    void publish(const MpiGrid& grid, WaveCache& cache, const ParentShards<IdT>& parents,
                 BucketEdgeIndex<IdT>& index, bool subset, bool flat, int threads,
                 const std::vector<EdgeValidatorWorkspaceT<IdT>>& work) {
        auto* pairs = cache.pairs();
        auto* roots = cache.roots();
        const auto limit = 2ULL << pairs->log2_slots();
        size_t deferred = 0;
        for (const auto& ws : work) deferred += ws.deferred_neg_updates.size();
        const bool diag = grid.allreduce_sum_u64(deferred) <= limit;
        const bool dp = unique_ && unique_ <= limit;
        std::vector<WaveCacheUpdate> updates;
        updates.reserve((diag ? deferred : 0) + (dp ? tasks_.size() : 0));
        if (diag) {
            for (const auto& ws : work) for (const auto& u : ws.deferred_neg_updates) {
                const auto x = u.is_root ? roots->compute_tag(u.a, u.b, u.diag)
                                         : pairs->compute_entry(u.a, u.b, u.diag);
                updates.push_back({u.order_key, x.second, uint32_t(x.first), u.is_root, 0});
            }
        }
        std::vector<size_t> requests;
        if (dp) {
            for (size_t i = 0; i < tasks_.size(); ++i) {
                if (!keep_[i] || decisions_[i].passed) continue;
                const auto& t = tasks_[i];
                const auto x = pairs->compute_entry(t.query_id, t.target_id, t.diag_hint);
                updates.push_back({wave_task_key(t), x.second, uint32_t(x.first), 0, 1});
                if (decisions_[i].clear_reject) requests.push_back(i);
            }
        }
        if (dp && roots) {
            if (subset && !requests.empty()) index.prepare(threads);
            std::vector<IdT> labels(2 * requests.size());
            int missing = 0;
            #pragma omp parallel for schedule(static) num_threads(threads) if(requests.size() >= 4096) reduction(|:missing)
            for (size_t i = 0; i < requests.size(); ++i) {
                const auto& t = tasks_[requests[i]];
                if (subset) {
                    const auto* a = index.find(t.query_id);
                    const auto* b = index.find(t.target_id);
                    if (!a || !b) { missing = 1; continue; }
                    labels[2*i] = a->sub;
                    labels[2*i+1] = b->sub;
                } else {
                    labels[2*i] = t.query_id;
                    labels[2*i+1] = t.target_id;
                }
            }
            if (subset && grid.allreduce_max_u64(missing))
                throw CollectiveValidationError("Missing active ID for root cache update");
            parents.resolve_labels(labels, flat, threads, true);
            for (size_t i = 0; i < requests.size(); ++i) {
                const auto a = labels[2*i], b = labels[2*i+1];
                if (a == b) continue;
                const auto& t = tasks_[requests[i]];
                const auto x = roots->compute_tag(a, b, t.diag_hint);
                updates.push_back({wave_task_key(t), x.second, uint32_t(x.first), 1, 1});
            }
        }
        cache.commit(grid, updates, threads);
    }
};

}  // namespace yclust::mpi
#endif
