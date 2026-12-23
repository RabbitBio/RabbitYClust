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
#include <unordered_map>
#include <utility>
#include <vector>

namespace yclust {

// Compact collision-bucket item fed into AnchorEdgeValidator (`12B` for 32-bit IDs, `24B` for 64-bit IDs).
template <typename IdT = LocalSeqId>
struct BucketItemT {
    IdT seq_id = 0;
    IdT prior_root = 0;
    uint16_t compact_len = 0;
    uint16_t pos16 = 0;

    // A missing length and an overflow sentinel both need an exact lookup.
    // All other lengths travel with the bucket, including across MPI ranks.
    uint32_t length(const SeqProvider& provider) const noexcept {
        if (!compact_len || compact_len == kLengthOverflowSentinel) return provider.length(seq_id);
        return compact_len;
    }
};

using BucketItem = BucketItemT<LocalSeqId>;
using BucketItem64 = BucketItemT<SeqId64>;

static_assert(sizeof(BucketItem) == 12, "BucketItem must be 12 bytes");

// Compact verified homology edge inherited from LSH directly into FinalCluster
// so intra-basin clustering never recomputes alignments already proven in LSH, and can
// perform zero-cost Best-Identity (`id_q15`) representative re-homing!
template <typename IdT = LocalSeqId>
struct VerifiedEdgeT {
    IdT u = 0;
    IdT v = 0;
    uint16_t id_q15 = 0;
    uint16_t pad = 0;
};

using VerifiedEdge = VerifiedEdgeT<LocalSeqId>;
using VerifiedEdge64 = VerifiedEdgeT<SeqId64>;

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

// A filter worker defers all writes until the wave commits on the coordinator.
// A view borrows either shared slots or only the matching slots for this wave.
struct NegativeCacheSnapshot {
    using Hits = std::unordered_map<size_t, uint64_t>;
    const uint64_t* shared = nullptr;
    const Hits* hits = nullptr;

    uint64_t read(size_t slot) const noexcept {
        if (shared) return shared[slot];
        const auto it = hits->find(slot);
        return it == hits->end() ? 0 : it->second;
    }
};

// Lock-free direct-mapped negative alignment memoization cache across LSH rounds (32 MiB default).
// Full 128->64-bit collision-free pair mixer (`mix_seq_pair64`), supporting arbitrary 64-bit IDs (10B..30B+).
class NegativePairCache {
public:
    explicit NegativePairCache(size_t log2_slots = 22)
        : log2_slots_(log2_slots),
          mask_((1ULL << log2_slots) - 1ULL),
          slots_(std::make_unique<std::atomic<uint64_t>[]>(1ULL << log2_slots)) {
        const size_t cap = 1ULL << log2_slots;
        for (size_t i = 0; i < cap; ++i) {
            slots_[i].store(0ULL, std::memory_order_relaxed);
        }
    }

    NegativePairCache(size_t log2_slots, NegativeCacheSnapshot view)
        : log2_slots_(log2_slots), mask_((1ULL << log2_slots) - 1ULL), view_(view) {}

    size_t log2_slots() const noexcept { return log2_slots_; }
    bool read_only() const noexcept { return !slots_; }

    bool contains(uint64_t u, uint64_t v, int32_t diag) const noexcept {
        const auto [slot, fp] = make_entry(u, v, diag);
        return load_entry(slot) == fp;
    }

    void insert(uint64_t u, uint64_t v, int32_t diag) noexcept {
        const auto [slot, fp] = make_entry(u, v, diag);
        slots_[slot].store(fp, std::memory_order_relaxed);
    }

    std::pair<size_t, uint64_t> compute_entry(uint64_t u, uint64_t v, int32_t diag) const noexcept {
        return make_entry(u, v, diag);
    }

    uint64_t load_entry(size_t slot) const noexcept {
        return slots_ ? slots_[slot].load(std::memory_order_relaxed) : view_.read(slot);
    }

    void store_entry(size_t slot, uint64_t fp) noexcept {
        slots_[slot].store(fp, std::memory_order_relaxed);
    }

    static uint64_t query_key(uint64_t u, uint64_t v, int32_t diag) noexcept {
        const uint64_t lo = std::min(u, v);
        const uint64_t hi = std::max(u, v);
        const uint64_t pair64 = (hi <= UINT32_MAX) ? ((lo << 32) | hi) : mix_seq_pair64(lo, hi);
        const int32_t cdiag = (u < v) ? diag : -diag;
        const uint64_t dbin = static_cast<uint64_t>(static_cast<uint32_t>((cdiag + 4) >> 3));
        return simd::murmur3_fmix64(pair64, dbin * 0x9E3779B97F4A7C15ULL) | 1ULL;
    }

    std::pair<size_t, uint64_t> entry_for_key(uint64_t fp) const noexcept {
        const size_t slot = static_cast<size_t>(simd::murmur3_fmix64(fp, 0xD6E8FEB86659FD93ULL) & mask_);
        return {slot, fp};
    }

private:
    std::pair<size_t, uint64_t> make_entry(uint64_t u, uint64_t v, int32_t diag) const noexcept {
        return entry_for_key(query_key(u, v, diag));
    }

    size_t log2_slots_;
    size_t mask_;
    std::unique_ptr<std::atomic<uint64_t>[]> slots_;
    NegativeCacheSnapshot view_;
};

// Lock-free Component Root-Pair Saturation Negative Cache (`(min_root, max_root, cdiag >> 5)`), 64-bit clean.
class RootPairNegCache {
public:
    static constexpr uint8_t kDefaultThreshold = 6;

    explicit RootPairNegCache(size_t log2_slots = 22)
        : log2_slots_(log2_slots),
          mask_((1ULL << log2_slots) - 1ULL),
          slots_(std::make_unique<std::atomic<uint64_t>[]>(1ULL << log2_slots)) {
        const size_t cap = 1ULL << log2_slots;
        for (size_t i = 0; i < cap; ++i) {
            slots_[i].store(0ULL, std::memory_order_relaxed);
        }
    }

    RootPairNegCache(size_t log2_slots, NegativeCacheSnapshot view)
        : log2_slots_(log2_slots), mask_((1ULL << log2_slots) - 1ULL), view_(view) {}

    size_t log2_slots() const noexcept { return log2_slots_; }
    bool read_only() const noexcept { return !slots_; }

    uint64_t load_entry(size_t slot) const noexcept {
        return slots_ ? slots_[slot].load(std::memory_order_relaxed) : view_.read(slot);
    }

#ifdef YCLUST_HAS_MPI
    // Publish a slot already reduced by its owner, including its saturation count.
    void store_entry(size_t slot, uint64_t packed) noexcept {
        slots_[slot].store(packed, std::memory_order_relaxed);
    }
#endif

    bool is_saturated(uint64_t root_a,
                      uint64_t root_b,
                      int32_t diag_a_to_b,
                      uint8_t threshold = kDefaultThreshold) const noexcept {
        if (root_a == root_b) return true;
        const auto [slot, tag56] = make_tag(root_a, root_b, diag_a_to_b);
        const uint64_t cur = load_entry(slot);
        return ((cur >> 8) == tag56) && ((cur & 0xFFULL) >= threshold);
    }

    void record_clear_reject(uint64_t root_a, uint64_t root_b, int32_t diag_a_to_b) noexcept {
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

    std::pair<size_t, uint64_t> compute_tag(uint64_t root_a,
                                            uint64_t root_b,
                                            int32_t diag_a_to_b) const noexcept {
        return make_tag(root_a, root_b, diag_a_to_b);
    }

    // Deterministic contention-free update when called by the exclusive owner of `slot`'s L2 stripe.
    void record_tag_exclusive(size_t slot, uint64_t tag56) noexcept {
        const uint64_t cur = slots_[slot].load(std::memory_order_relaxed);
        if ((cur >> 8) == tag56) {
            const uint64_t cnt = cur & 0xFFULL;
            if (cnt < 255ULL) {
                slots_[slot].store((tag56 << 8) | (cnt + 1ULL), std::memory_order_relaxed);
            }
        } else {
            slots_[slot].store((tag56 << 8) | 1ULL, std::memory_order_relaxed);
        }
    }

    static uint64_t query_key(uint64_t root_a, uint64_t root_b, int32_t diag_a_to_b) noexcept {
        const uint64_t lo = std::min(root_a, root_b);
        const uint64_t hi = std::max(root_a, root_b);
        const uint64_t pair64 = (hi <= UINT32_MAX) ? ((lo << 32) | hi) : mix_seq_pair64(lo, hi);
        const int32_t cdiag = (root_a < root_b) ? diag_a_to_b : -diag_a_to_b;
        const uint64_t dbin32 = static_cast<uint64_t>(static_cast<uint32_t>((cdiag + 16) >> 5));
        return simd::murmur3_fmix64(pair64, dbin32 * 0x9E3779B97F4A7C15ULL);
    }

    std::pair<size_t, uint64_t> entry_for_key(uint64_t raw) const noexcept {
        const uint64_t tag56 = (raw >> 8) | 1ULL;
        const size_t slot = static_cast<size_t>(simd::murmur3_fmix64(raw, 0xC2B2AE3D27D4EB4FULL) & mask_);
        return {slot, tag56};
    }

private:
    std::pair<size_t, uint64_t> make_tag(uint64_t root_a, uint64_t root_b, int32_t diag_a_to_b) const noexcept {
        return entry_for_key(query_key(root_a, root_b, diag_a_to_b));
    }

    size_t log2_slots_;
    size_t mask_;
    std::unique_ptr<std::atomic<uint64_t>[]> slots_;
    NegativeCacheSnapshot view_;
};

template <typename IdT = LocalSeqId>
struct DeferredNegCacheUpdateT {
    uint64_t order_key = 0;  // (uint64_t(bucket_ord) << 32) | local_seq
    IdT a = 0;
    IdT b = 0;
    int32_t diag = 0;
    uint8_t is_root = 0;     // 0 = NegativePairCache, 1 = RootPairNegCache
};

// Reusable per-thread workspace for AnchorEdgeValidatorT<IdT> (zero heap alloc in steady state!).
template <typename IdT = LocalSeqId>
struct EdgeValidatorWorkspaceT {
    ScratchArena arena{8ULL * 1024 * 1024};
    std::vector<BucketItemT<IdT>> dedup_items;
    std::vector<IdT> group_orig_root;
    std::vector<IdT> fetch_ids;
    std::vector<aastore::SequenceId> aastore_id_scratch;
    std::vector<uint32_t> local_uf;
    std::vector<uint8_t> settled;
    std::vector<uint64_t> bucket_tested_root_pairs;
    bool defer_neg_cache_writes = false;
    uint32_t cur_bucket_ord = 0;
    uint32_t cur_local_neg_seq = 0;
    std::vector<DeferredNegCacheUpdateT<IdT>> deferred_neg_updates;
};

using EdgeValidatorWorkspace = EdgeValidatorWorkspaceT<LocalSeqId>;
using EdgeValidatorWorkspace64 = EdgeValidatorWorkspaceT<SeqId64>;

// Stateless 3-stage funnel + Two-Pass Intra-Bucket Pivot Condensation + Dual-Layer Negative Cache.
template <typename IdT = LocalSeqId>
class AnchorEdgeValidatorT {
public:
    static constexpr size_t kMaxRepsPerPriorRoot = 2;
    static constexpr size_t kMaxPivotsPerBucket  = 64;

    AnchorEdgeValidatorT(const SimilarityProfile& profile,
                         const SeqProvider& provider,
                         NegativePairCache* neg_cache = nullptr,
                         RootPairNegCache* root_neg_cache = nullptr)
        : profile_(profile),
          provider_(provider),
          neg_cache_(neg_cache),
          root_neg_cache_(root_neg_cache) {}

    // Map prior roots to dense bucket groups and retain the same ordered
    // representatives for local validation and distributed cache lookups.
    bool select_representatives(const BucketItemT<IdT>* items, size_t count,
                                std::vector<BucketItemT<IdT>>& dedup,
                                std::vector<IdT>& roots) const;

    EdgeValidationStats validate_bucket(const BucketItemT<IdT>* items,
                                        size_t count,
                                        EdgeValidatorWorkspaceT<IdT>& ws,
                                        std::vector<std::pair<IdT, IdT>>& out_edges) const;

    // Account for the bucket and apply the metadata gates before fetching sequences.
    // On success, dedup_items has dense prior roots indexing group_orig_root.
    bool prepare_representatives(const BucketItemT<IdT>* items,
                                 size_t count,
                                 EdgeValidatorWorkspaceT<IdT>& ws,
                                 EdgeValidationStats& st) const;

    // Requires both vectors from a successful prepare_representatives, in order.
    // Only pair and edge statistics are returned here.
    EdgeValidationStats collect_prepared_tasks(EdgeValidatorWorkspaceT<IdT>& ws,
                                               std::vector<VerifiedEdgeT<IdT>>& out_ungapped_edges,
                                               std::vector<AlignPairTaskT<IdT>>& out_gpu_tasks) const;

    EdgeValidationStats collect_gpu_tasks(const BucketItemT<IdT>* items,
                                          size_t count,
                                          EdgeValidatorWorkspaceT<IdT>& ws,
                                          std::vector<VerifiedEdgeT<IdT>>& out_ungapped_edges,
                                          std::vector<AlignPairTaskT<IdT>>& out_gpu_tasks) const;

private:
    CoverageMode basin_coverage_mode() const noexcept {
        return profile_.cluster_mode == ClusterMode::ConnectedComponent
                   ? profile_.cov_mode
                   : CoverageMode::Bidirectional;
    }

    SimilarityProfile profile_;
    const SeqProvider& provider_;
    NegativePairCache* neg_cache_ = nullptr;
    RootPairNegCache* root_neg_cache_ = nullptr;
};

using AnchorEdgeValidator = AnchorEdgeValidatorT<LocalSeqId>;
using AnchorEdgeValidator64 = AnchorEdgeValidatorT<SeqId64>;

}  // namespace yclust
