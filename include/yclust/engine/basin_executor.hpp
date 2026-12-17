#pragma once

#include "yclust/align/dp_metrics.hpp"
#include "yclust/cluster/union_find.hpp"
#include "yclust/engine/parent_store.hpp"
#include "yclust/engine/pipeline.hpp"

#include <algorithm>
#include <stdexcept>

namespace yclust {

struct RangeSpan {
    uint64_t offset;
    uint32_t length;
    uint32_t head_count = 0;
    uint64_t head_offset = 0;

    // A wide input ordinal does not imply a wide bucket or basin count.
    // Reject an unsupported run before truncation can discard its members.
    static RangeSpan checked(uint64_t start, uint64_t count) {
        if (count > UINT32_MAX) throw std::length_error("Run exceeds RangeSpan width");
        return {start, static_cast<uint32_t>(count)};
    }
};

template <typename IdT>
struct RootMemberPairT {
    IdT root_id;
    IdT seq_id;
};

template <class IdT>
struct OrderedEdge { IdT u, v; };

struct BasinStats {
    uint64_t dp = 0;
    uint64_t fast_stars = 0;
    uint64_t inherited_edges = 0;
    double max_ms = 0;
    uint64_t giant_count = 0, giant_members = 0, giant_dp = 0;
    double giant_seconds = 0;
};

// The CPU can index its sorted spans directly. Distributed workers use
// ranks in a compressed size histogram, without gathering the spans.
struct BasinSummary {
    uint64_t count = 0, members = 0, gt1k = 0, gt10k = 0, gt100k = 0;
    uint32_t p50 = 0, p90 = 0, p99 = 0, top[5]{};

    void add(uint32_t length, uint64_t copies = 1) {
        count += copies;
        members += copies * length;
        if (length > 1024) gt1k += copies;
        if (length > 10000) gt10k += copies;
        if (length > 100000) gt100k += copies;
    }

    template<class Ascending>
    void quantiles(Ascending at) {
        if (!count) return;
        const auto q = [&](double fraction) {
            return at(static_cast<uint64_t>(fraction * static_cast<double>(count - 1)));
        };
        p50 = q(0.50);
        p90 = q(0.90);
        p99 = q(0.99);
        for (size_t k = 0; k < 5 && k < count; ++k) top[k] = at(count - 1 - k);
    }
};

struct BasinTierProfile {
    align::DpCounters kernels;
    uint64_t calls = 0;
    double seconds = 0;
};

struct BasinProfile {
    BasinTierProfile giant, medium, micro;
    // Dynamic SetCover, medium tier only. Wall times include serial
    // preparation and commit. Tail times cover parallel loops only.
    uint64_t waves = 0;
    uint64_t scan_chunks = 0, scan_members = 0, scan_assisted = 0;
    double prepare_s = 0, align_s = 0, cover_s = 0, residual_s = 0, finish_s = 0;
    double prepare_tail_s = 0, cover_tail_s = 0, finish_tail_s = 0;
    align::BatchProfile align, residual;
};

// Basin offsets index the root-sorted members. Members are pass-local
// indices, while seed edges, subtree metadata keys and assignments always
// refer to original input ordinals. The CPU and MPI tiers use the same view.
template <class IdT>
struct BasinView {
    const std::vector<RangeSpan>& spans;
    const std::vector<RootMemberPairT<IdT>>& members;
    const std::vector<IdT>* active;
    const IdT* dense_lookup;
    const CentroidSubtreeMeta* meta;
    const IdT* meta_ids;
    size_t meta_count;
    const NegativePairCache* negatives;
    std::vector<IdT>& representatives;
    bool distributed_workers = false;
    BasinProfile* profile = nullptr;
    bool scalar_first = false;
    bool parallel_scan = false;

    IdT ordinal(IdT i) const noexcept { return active ? (*active)[i] : i; }
    IdT index(IdT id) const noexcept {
        if (!active) return id;
        if (dense_lookup) return dense_lookup[id];
        return static_cast<IdT>(std::lower_bound(active->begin(), active->end(), id) - active->begin());
    }
};

template <class IdT>
BasinStats refine_basin_tiers(const SeqProvider& provider, const SimilarityProfile& prof,
                              const PipelineOptions& opts, const BasinView<IdT>& view,
                              const std::vector<VerifiedEdgeT<IdT>>& edges,
                              const std::vector<uint64_t>& edge_offsets,
                              IBatchAligner* gpu_aligner, const std::string& pass_tag,
                              uint64_t total_basin_seqs);

// Each call is made by the pipeline's main thread. Edge storage and union
// execution are separate: rejected unions may still supply an inherited edge.
struct BasinExecutor {
    static constexpr size_t window = 1u << 18;
    virtual ~BasinExecutor() = default;
    virtual void retain(const VerifiedEdge*, size_t) = 0;
    virtual void retain(const VerifiedEdge64*, size_t) = 0;
    virtual ParentStore<uint32_t>& parents(uint32_t) = 0;
    virtual ParentStore<uint64_t>& parents(uint64_t) = 0;
    // Basin owners retain their schedules across parent release. The
    // coordinator needs only these global statistics for the pass.
    virtual BasinSummary group(const std::vector<uint32_t>*) = 0;
    virtual BasinSummary group(const std::vector<uint64_t>*) = 0;
    virtual void unite(const OrderedEdge<uint32_t>*, size_t, float,
                       const std::vector<uint32_t>*) = 0;
    virtual void unite(const OrderedEdge<uint64_t>*, size_t, float,
                       const std::vector<uint64_t>*) = 0;
    virtual BasinStats refine(const SimilarityProfile&, const BasinView<uint32_t>&) = 0;
    virtual BasinStats refine(const SimilarityProfile&, const BasinView<uint64_t>&) = 0;
};

}  // namespace yclust
