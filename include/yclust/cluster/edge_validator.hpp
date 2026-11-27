#pragma once

#include "aastore/store.hpp"
#include "yclust/align/batch_aligner.hpp"
#include "yclust/core/arena.hpp"
#include "yclust/core/profile.hpp"
#include "yclust/core/types.hpp"
#include "yclust/store/seq_provider.hpp"

#include <cstddef>
#include <cstdint>
#include <utility>
#include <vector>

namespace yclust {

// Compact 12-byte collision-bucket item fed into AnchorEdgeValidator.
struct BucketItem {
    LocalSeqId seq_id = 0;
    LocalSeqId prior_root = 0;
    uint16_t compact_len = 0;
    uint16_t pos16 = 0;
};

static_assert(sizeof(BucketItem) == 12, "BucketItem must be 12 bytes");

struct EdgeValidationStats {
    uint64_t buckets_seen = 0;
    uint64_t buckets_same_root_skipped = 0;
    uint64_t buckets_meta_pruned = 0;
    uint64_t pairs_meta_rejected = 0;
    uint64_t pairs_diag_accepted = 0;
    uint64_t pairs_diag_rejected = 0;
    uint64_t pairs_banded_dp = 0;
    uint64_t pairs_banded_accepted = 0;
    uint64_t validated_edges = 0;

    EdgeValidationStats& operator+=(const EdgeValidationStats& o) noexcept {
        buckets_seen += o.buckets_seen;
        buckets_same_root_skipped += o.buckets_same_root_skipped;
        buckets_meta_pruned += o.buckets_meta_pruned;
        pairs_meta_rejected += o.pairs_meta_rejected;
        pairs_diag_accepted += o.pairs_diag_accepted;
        pairs_diag_rejected += o.pairs_diag_rejected;
        pairs_banded_dp += o.pairs_banded_dp;
        pairs_banded_accepted += o.pairs_banded_accepted;
        validated_edges += o.validated_edges;
        return *this;
    }
};

// Reusable per-thread workspace for AnchorEdgeValidator (zero heap alloc in steady state!).
struct EdgeValidatorWorkspace {
    ScratchArena arena{8ULL * 1024 * 1024};
    std::vector<BucketItem> dedup_items;
    std::vector<LocalSeqId> fetch_ids;
    std::vector<aastore::SequenceId> aastore_id_scratch;
    std::vector<LocalSeqId> local_roots;
    std::vector<uint8_t> settled;
};

// Stateless 3-stage funnel + Intra-Bucket Pivot Condensation edge validator.
// Eliminates O(|C1| * |C2|) paralog DP blowup and prevents cross-scale multi-domain bridging!
class AnchorEdgeValidator {
public:
    static constexpr size_t kMaxRepsPerPriorRoot = 2;
    static constexpr size_t kMaxPivotsPerBucket  = 64;

    AnchorEdgeValidator(const SimilarityProfile& profile, const SeqProvider& provider)
        : profile_(profile), provider_(provider) {}

    // Validate a single MinHash collision bucket `items[0..count-1]` and append surviving edges
    // `(u, v)` to `out_edges`.
    EdgeValidationStats validate_bucket(const BucketItem* items,
                                        size_t count,
                                        EdgeValidatorWorkspace& ws,
                                        std::vector<std::pair<LocalSeqId, LocalSeqId>>& out_edges) const;

    // CPU-filter + SIMD-ungapped condense a collision bucket, emitting only `NeedBandedDp` pairs
    // as compact 12-byte `AlignPairTask` requests for asynchronous Multi-GPU execution.
    EdgeValidationStats collect_gpu_tasks(const BucketItem* items,
                                          size_t count,
                                          EdgeValidatorWorkspace& ws,
                                          std::vector<std::pair<LocalSeqId, LocalSeqId>>& out_ungapped_edges,
                                          std::vector<AlignPairTask>& out_gpu_tasks) const;

private:
    SimilarityProfile profile_;
    const SeqProvider& provider_;
};

}  // namespace yclust
