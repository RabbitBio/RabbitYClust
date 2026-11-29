#pragma once

#include "aastore/store.hpp"
#include "yclust/align/batch_aligner.hpp"
#include "yclust/core/arena.hpp"
#include "yclust/core/profile.hpp"
#include "yclust/core/simd.hpp"
#include "yclust/core/types.hpp"
#include "yclust/store/seq_provider.hpp"

#include <algorithm>
#include <atomic>
#include <cstddef>
#include <cstdint>
#include <memory>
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

// Compact 12-byte verified homology edge inherited from LSH directly into FinalCluster
// so intra-basin clustering never recomputes alignments already proven in LSH, and can
// perform zero-cost Best-Identity (`id_q15`) representative re-homing!
struct VerifiedEdge {
    LocalSeqId u = 0;
    LocalSeqId v = 0;
    uint16_t id_q15 = 0;
    uint16_t pad = 0;
};

static_assert(sizeof(VerifiedEdge) == 12, "VerifiedEdge must be 12 bytes");

inline uint16_t pack_identity_q15(float id) noexcept {
    const int q = static_cast<int>(id * 32767.0f + 0.5f);
    return static_cast<uint16_t>(std::clamp(q, 1, 32767));
}

struct EdgeValidationStats {
    uint64_t buckets_seen = 0;
    uint64_t buckets_same_root_skipped = 0;
    uint64_t buckets_meta_pruned = 0;
    uint64_t pairs_meta_rejected = 0;
    uint64_t pairs_diag_accepted = 0;
    uint64_t pairs_diag_rejected = 0;
    uint64_t pairs_neg_cache_skipped = 0;
    uint64_t pairs_root_neg_skipped = 0;
    uint64_t pairs_banded_dp = 0;
    uint64_t pairs_banded_accepted = 0;
    uint64_t validated_edges = 0;
    uint64_t banded_dp_ns = 0;

    EdgeValidationStats& operator+=(const EdgeValidationStats& o) noexcept {
        buckets_seen += o.buckets_seen;
        buckets_same_root_skipped += o.buckets_same_root_skipped;
        buckets_meta_pruned += o.buckets_meta_pruned;
        pairs_meta_rejected += o.pairs_meta_rejected;
        pairs_diag_accepted += o.pairs_diag_accepted;
        pairs_diag_rejected += o.pairs_diag_rejected;
        pairs_neg_cache_skipped += o.pairs_neg_cache_skipped;
        pairs_root_neg_skipped += o.pairs_root_neg_skipped;
        pairs_banded_dp += o.pairs_banded_dp;
        pairs_banded_accepted += o.pairs_banded_accepted;
        validated_edges += o.validated_edges;
        banded_dp_ns += o.banded_dp_ns;
        return *this;
    }
};

// Lock-free direct-mapped negative alignment memoization cache across LSH rounds (32 MiB default).
// Keyed by 64-bit fingerprint of `(min(u, v), max(u, v), diag >> 3)` so paralog families sharing
// multiple conserved k-mers along the same diagonal never re-run `banded_smith_waterman` across
// rounds 1..M, while off-diagonal internal repeats still evaluate distinct diagonals cleanly!
class NegativePairCache {
public:
    explicit NegativePairCache(size_t log2_slots = 22)
        : mask_((1ULL << log2_slots) - 1ULL),
          slots_(std::make_unique<std::atomic<uint64_t>[]>(1ULL << log2_slots)) {
        const size_t cap = 1ULL << log2_slots;
        for (size_t i = 0; i < cap; ++i) {
            slots_[i].store(0ULL, std::memory_order_relaxed);
        }
    }

    bool contains(LocalSeqId u, LocalSeqId v, int32_t diag) const noexcept {
        const auto [slot, fp] = make_entry(u, v, diag);
        return slots_[slot].load(std::memory_order_relaxed) == fp;
    }

    void insert(LocalSeqId u, LocalSeqId v, int32_t diag) noexcept {
        const auto [slot, fp] = make_entry(u, v, diag);
        slots_[slot].store(fp, std::memory_order_relaxed);
    }

private:
    std::pair<size_t, uint64_t> make_entry(LocalSeqId u, LocalSeqId v, int32_t diag) const noexcept {
        const uint64_t lo = std::min(u, v);
        const uint64_t hi = std::max(u, v);
        const uint64_t pair64 = (lo << 32) | hi;
        const int32_t cdiag = (u < v) ? diag : -diag;
        const uint64_t dbin = static_cast<uint64_t>(static_cast<uint32_t>((cdiag + 4) >> 3));
        const uint64_t fp = simd::murmur3_fmix64(pair64, dbin * 0x9E3779B97F4A7C15ULL) | 1ULL;
        const size_t slot = static_cast<size_t>(simd::murmur3_fmix64(fp, 0xD6E8FEB86659FD93ULL) & mask_);
        return {slot, fp};
    }

    size_t mask_;
    std::unique_ptr<std::atomic<uint64_t>[]> slots_;
};

// Lock-free Component Root-Pair Saturation Negative Cache (`(min_root, max_root, cdiag >> 5)`):
// Upper 56 bits store the 56-bit fingerprint tag; lower 8 bits store a saturating counter [1..255]
// of distinct clearly-rejected member alignments (`identity < s - 0.08` or low aligned span)
// between two prior Union-Find components along the same 32-aa canonical diagonal band.
// Once >= `kSaturationThreshold` clear rejections accumulate, subsequent low-identity collisions
// between the same two paralogous components skip gapped DP in O(1) while preserving off-diagonal
// tandem-repeat bridges and Pass-1 exact ungapped matches!
class RootPairNegCache {
public:
    static constexpr uint8_t kDefaultThreshold = 3;

    explicit RootPairNegCache(size_t log2_slots = 22)
        : mask_((1ULL << log2_slots) - 1ULL),
          slots_(std::make_unique<std::atomic<uint64_t>[]>(1ULL << log2_slots)) {
        const size_t cap = 1ULL << log2_slots;
        for (size_t i = 0; i < cap; ++i) {
            slots_[i].store(0ULL, std::memory_order_relaxed);
        }
    }

    bool is_saturated(LocalSeqId root_a,
                      LocalSeqId root_b,
                      int32_t diag_a_to_b,
                      uint8_t threshold = kDefaultThreshold) const noexcept {
        if (root_a == root_b) return true;
        const auto [slot, tag56] = make_tag(root_a, root_b, diag_a_to_b);
        const uint64_t cur = slots_[slot].load(std::memory_order_relaxed);
        return ((cur >> 8) == tag56) && ((cur & 0xFFULL) >= threshold);
    }

    void record_clear_reject(LocalSeqId root_a, LocalSeqId root_b, int32_t diag_a_to_b) noexcept {
        if (root_a == root_b) return;
        const auto [slot, tag56] = make_tag(root_a, root_b, diag_a_to_b);
        uint64_t cur = slots_[slot].load(std::memory_order_relaxed);
        for (int tries = 0; tries < 3; ++tries) {
            uint64_t desired = 0;
            if ((cur >> 8) == tag56) {
                const uint64_t cnt = cur & 0xFFULL;
                if (cnt >= 255ULL) return;
                desired = (tag56 << 8) | (cnt + 1ULL);
            } else {
                desired = (tag56 << 8) | 1ULL;
            }
            if (slots_[slot].compare_exchange_weak(
                    cur, desired, std::memory_order_relaxed, std::memory_order_relaxed)) {
                return;
            }
        }
    }

private:
    std::pair<size_t, uint64_t> make_tag(LocalSeqId root_a, LocalSeqId root_b, int32_t diag_a_to_b) const noexcept {
        const uint64_t lo = std::min(root_a, root_b);
        const uint64_t hi = std::max(root_a, root_b);
        const uint64_t pair64 = (lo << 32) | hi;
        const int32_t cdiag = (root_a < root_b) ? diag_a_to_b : -diag_a_to_b;
        const uint64_t dbin32 = static_cast<uint64_t>(static_cast<uint32_t>((cdiag + 16) >> 5));
        const uint64_t raw = simd::murmur3_fmix64(pair64, dbin32 * 0x9E3779B97F4A7C15ULL);
        const uint64_t tag56 = (raw >> 8) | 1ULL;
        const size_t slot = static_cast<size_t>(simd::murmur3_fmix64(raw, 0xC2B2AE3D27D4EB4FULL) & mask_);
        return {slot, tag56};
    }

    size_t mask_;
    std::unique_ptr<std::atomic<uint64_t>[]> slots_;
};

// Reusable per-thread workspace for AnchorEdgeValidator (zero heap alloc in steady state!).
struct EdgeValidatorWorkspace {
    ScratchArena arena{8ULL * 1024 * 1024};
    std::vector<BucketItem> dedup_items;
    std::vector<LocalSeqId> group_orig_root;
    std::vector<LocalSeqId> fetch_ids;
    std::vector<aastore::SequenceId> aastore_id_scratch;
    std::vector<uint32_t> local_uf;
    std::vector<uint8_t> settled;
    std::vector<uint64_t> bucket_tested_root_pairs;
};

// Stateless 3-stage funnel + Two-Pass Intra-Bucket Pivot Condensation + Dual-Layer Negative Cache.
class AnchorEdgeValidator {
public:
    static constexpr size_t kMaxRepsPerPriorRoot = 2;
    static constexpr size_t kMaxPivotsPerBucket  = 64;

    AnchorEdgeValidator(const SimilarityProfile& profile,
                        const SeqProvider& provider,
                        NegativePairCache* neg_cache = nullptr,
                        RootPairNegCache* root_neg_cache = nullptr)
        : profile_(profile),
          provider_(provider),
          neg_cache_(neg_cache),
          root_neg_cache_(root_neg_cache) {}

    // Validate a single MinHash collision bucket `items[0..count-1]` and append surviving edges
    // `(u, v)` to `out_edges` (legacy/test entrypoint).
    EdgeValidationStats validate_bucket(const BucketItem* items,
                                        size_t count,
                                        EdgeValidatorWorkspace& ws,
                                        std::vector<std::pair<LocalSeqId, LocalSeqId>>& out_edges) const;

    // CPU-filter + SIMD-ungapped condense a collision bucket, emitting `VerifiedEdge` tuples (with
    // exact quantized ungapped identity `id_q15`) and compact 12-byte `AlignPairTask` requests for
    // Multi-GPU or 64-core flat pair-parallel execution!
    EdgeValidationStats collect_gpu_tasks(const BucketItem* items,
                                          size_t count,
                                          EdgeValidatorWorkspace& ws,
                                          std::vector<VerifiedEdge>& out_ungapped_edges,
                                          std::vector<AlignPairTask>& out_gpu_tasks) const;

private:
    SimilarityProfile profile_;
    const SeqProvider& provider_;
    NegativePairCache* neg_cache_ = nullptr;
    RootPairNegCache* root_neg_cache_ = nullptr;
};

}  // namespace yclust
