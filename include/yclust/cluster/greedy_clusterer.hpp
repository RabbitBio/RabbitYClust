#pragma once

#include "aastore/store.hpp"
#include "yclust/align/batch_aligner.hpp"
#include "yclust/cluster/edge_validator.hpp"
#include "yclust/core/arena.hpp"
#include "yclust/core/profile.hpp"
#include "yclust/core/progress.hpp"
#include "yclust/core/types.hpp"
#include "yclust/store/seq_provider.hpp"

#include <cstddef>
#include <cstdint>
#include <string_view>
#include <utility>
#include <vector>

namespace yclust {

// Reusable per-thread workspace for stateless LocalGreedyClusterer.
struct GreedyClusterWorkspace {
    ScratchArena arena{8ULL * 1024 * 1024};
    std::vector<LocalSeqId> sorted_ids;
    std::vector<std::string_view> reordered_views;
    std::vector<aastore::SequenceId> aastore_id_scratch;

    // Micro-group (<= 64) buffers
    std::vector<uint64_t> sig_lo;
    std::vector<uint64_t> sig_hi;
    std::vector<uint32_t> rep_indices;

    // Macro-group (> 64) compact open-addressed inverted index of representative k-mers
    struct Posting {
        uint32_t rep_idx;
        uint16_t pos16;
        uint16_t pad;
    };
    struct HashBucket {
        uint32_t kmer_key = UINT32_MAX;
        uint32_t mega_head = UINT32_MAX;    // Tier 2: proven mega-hubs (>= 64 members)
        uint32_t hub_head = UINT32_MAX;     // Tier 1: proven medium hubs (4..63 members)
        uint32_t recent_head = UINT32_MAX;  // Tier 0: newly created reps (1..3 members)
    };
    struct PostingNode {
        uint32_t rep_idx;
        uint16_t pos16;
        uint16_t weight;
        uint32_t next;
    };
    struct CandHit {
        uint32_t rep_idx;
        uint16_t hits;
        int16_t diag_sum_last;
    };

    std::vector<HashBucket> index_table;
    std::vector<uint32_t> dirty_slots;
    std::vector<PostingNode> posting_nodes;
    std::vector<uint32_t> rep_member_counts;
    std::vector<uint8_t> rep_tier;
    std::vector<uint32_t> centrality_freq;
    std::vector<uint64_t> basin_len_deg;
    std::vector<uint16_t> rep_hit_counts;
    std::vector<uint16_t> rep_diag_votes;
    std::vector<int32_t> rep_anchor_diag;
    std::vector<uint32_t> touched_reps;
    std::vector<CandHit> candidates;

    // Reusable per-thread scratch for collaborative giant-basin clustering (zero per-basin mmap/free!)
    struct ParallelThreadScratch {
        ScratchArena arena{1024ULL * 1024};
        std::vector<uint16_t> hit_counts;
        std::vector<uint16_t> diag_votes;
        std::vector<int32_t> anchor_diag;
        std::vector<uint32_t> touched;
        std::vector<CandHit> cands;

        void ensure_size(size_t n) {
            if (hit_counts.size() < n) {
                hit_counts.assign(n, 0);
                diag_votes.assign(n, 0);
                anchor_diag.assign(n, 0);
            }
            touched.clear();
            cands.clear();
        }
    };
    std::vector<ParallelThreadScratch> par_threads;
};

struct GreedyClusterStats {
    uint64_t groups_clustered = 0;
    uint64_t sequences_clustered = 0;
    uint64_t output_clusters = 0;
    uint64_t banded_alignments = 0;
};

// Optional per-sequence subtree metadata from earlier cascade passes (`weight >= 1` original members,
// spanning `[min_len, max_len]` aa) so Set-Cover preserves multi-member hubs without boundary splitting.
struct CentroidSubtreeMeta {
    uint32_t weight = 1;
    uint32_t min_len = 0;
    uint32_t max_len = 0;
};

// Prepared state for cross-basin GPU/CPU wave-batched Sparse Homology Graph + Dynamic Set-Cover!
struct BasinGraphPendingRef {
    uint32_t basin_wave_idx = 0;
    uint32_t u_slot = 0;
    uint32_t v_slot = 0;
};

struct BasinGraphState {
    bool resolved_fast = false;
    bool needs_residual_pass = false;
    ScratchArena arena{0};
    std::vector<LocalSeqId> ids;
    std::string_view* views = nullptr;
    std::vector<VerifiedEdge> slot_edges;  // u, v store 0-based slot indices in `ids`
    std::vector<std::pair<LocalSeqId, LocalSeqId>> fast_assignments;
    uint64_t local_dp_calls = 0;
};

struct MicroBasinPendingRef {
    uint16_t local_idx = 0;
    uint8_t i_slot = 0;
    uint8_t j_slot = 0;
};

struct MicroBasinSetCoverState {
    uint32_t ids_off = 0;
    uint16_t count = 0;
    uint16_t adj[16] = {};
    uint16_t id_mat[16][16] = {};
};

// Stateless, deterministic, zero-global-state intra-basin clusterer supporting both:
// - `--cluster-mode 2` (LongestFirst incremental greedy)
// - `--cluster-mode 0` (Sparse Homology Graph + O(|V|+|E|) Lazy-Heap Dynamic Set-Cover + Best-Identity Re-homing)
class LocalGreedyClusterer {
public:
    static constexpr size_t kMicroGroupThreshold    = 16;
    static constexpr size_t kMicroMaxResidues       = 8192;
    static constexpr size_t kParallelBasinThreshold = 16384;

    LocalGreedyClusterer(const SimilarityProfile& profile,
                         const SeqProvider& provider,
                         const CentroidSubtreeMeta* subtree_meta = nullptr,
                         bool enable_hub_tiers = true)
        : profile_(profile),
          provider_(provider),
          subtree_meta_(subtree_meta),
          enable_hub_tiers_(enable_hub_tiers) {}

    // Zero-I/O check: if `seed_edges` from LSH already contains a 1-center star covering all `count`
    // basin members safely, emit assignments immediately with 0 AAStore reads and 0 alignments!
    bool try_resolve_star_from_seed_edges(
        const LocalSeqId* member_ids,
        size_t count,
        const VerifiedEdge* seed_edges,
        size_t num_seed_edges,
        std::vector<std::pair<LocalSeqId, LocalSeqId>>& out_assignments) const;

    // Cluster `member_ids[0..count-1]` and write pairs `(member_seq_id, assigned_rep_seq_id)` into `out_assignments`.
    GreedyClusterStats cluster_group(const LocalSeqId* member_ids,
                                     size_t count,
                                     GreedyClusterWorkspace& ws,
                                     std::vector<std::pair<LocalSeqId, LocalSeqId>>& out_assignments,
                                     const VerifiedEdge* seed_edges = nullptr,
                                     size_t num_seed_edges = 0,
                                     const NegativePairCache* neg_cache = nullptr) const;

    // Cluster a pre-sorted (descending length, tie-broken by ascending SeqId), pre-decoded group.
    GreedyClusterStats cluster_predecoded(const LocalSeqId* sorted_ids,
                                          const std::string_view* views,
                                          size_t count,
                                          GreedyClusterWorkspace& ws,
                                          std::vector<std::pair<LocalSeqId, LocalSeqId>>& out_assignments,
                                          const VerifiedEdge* seed_edges = nullptr,
                                          size_t num_seed_edges = 0,
                                          const NegativePairCache* neg_cache = nullptr) const;

    // Collaborative multi-thread length-tiled greedy clustering for giant basins (`count >= 16384`).
    GreedyClusterStats cluster_group_parallel(const LocalSeqId* member_ids,
                                              size_t count,
                                              size_t threads,
                                              GreedyClusterWorkspace& ws,
                                              std::vector<std::pair<LocalSeqId, LocalSeqId>>& out_assignments,
                                              ProgressBar* progress = nullptr) const;

    // Two-stage wave-batchable Sparse Homology Graph + Dynamic Set-Cover (`--cluster-mode 0`):
    // 1. `prepare_basin_graph`: inherits `seed_edges`, builds diversity-thinned centrality hub index,
    //    accepts SIMD ungapped edges immediately, and emits `NeedBandedDp` pairs for GPU/64-core batching.
    // 2. `finalize_basin_graph_set_cover`: runs O(|V|+|E|) dynamic-decrement lazy-heap Set-Cover,
    //    consolidates residual representatives, and performs Best-Identity (`id_q15`) center re-homing!
    void prepare_basin_graph(const LocalSeqId* member_ids,
                             size_t count,
                             const VerifiedEdge* seed_edges,
                             size_t num_seed_edges,
                             uint32_t basin_wave_idx,
                             size_t threads,
                             const NegativePairCache* neg_cache,
                             GreedyClusterWorkspace& ws,
                             BasinGraphState& state,
                             std::vector<AlignPairTask>& out_tasks,
                             std::vector<BasinGraphPendingRef>& out_refs) const;

    GreedyClusterStats begin_basin_set_cover_collect_residual(
        uint32_t basin_wave_idx,
        size_t threads,
        GreedyClusterWorkspace& ws,
        BasinGraphState& state,
        std::vector<AlignPairTask>& out_extra_tasks,
        std::vector<BasinGraphPendingRef>& out_extra_refs,
        std::vector<std::pair<LocalSeqId, LocalSeqId>>& out_assignments) const;

    GreedyClusterStats complete_basin_set_cover_after_residual(
        size_t threads,
        BasinGraphState& state,
        std::vector<std::pair<LocalSeqId, LocalSeqId>>& out_assignments) const;

    GreedyClusterStats finalize_basin_graph_set_cover(
        size_t threads,
        IBatchAligner* batch_aligner,
        GreedyClusterWorkspace& ws,
        BasinGraphState& state,
        std::vector<std::pair<LocalSeqId, LocalSeqId>>& out_assignments) const;

    // Convenience end-to-end solver for a single giant Set-Cover basin (`count >= 16384`).
    GreedyClusterStats cluster_basin_graph_set_cover(
        const LocalSeqId* member_ids,
        size_t count,
        const VerifiedEdge* seed_edges,
        size_t num_seed_edges,
        size_t threads,
        IBatchAligner* batch_aligner,
        const NegativePairCache* neg_cache,
        GreedyClusterWorkspace& ws,
        std::vector<std::pair<LocalSeqId, LocalSeqId>>& out_assignments,
        ProgressBar* progress = nullptr) const;

    // Two-phase cross-basin SIMD batch helpers for Tier-3 Set-Cover micro-basins (`2 <= count <= 16`):
    void prepare_micro_set_cover(
        const LocalSeqId* sorted_ids,
        const std::string_view* views,
        size_t count,
        uint32_t ids_off,
        uint16_t local_idx,
        GreedyClusterWorkspace& ws,
        MicroBasinSetCoverState& state,
        std::vector<AlignPairTask>& out_tasks,
        std::vector<MicroBasinPendingRef>& out_refs,
        uint64_t& inline_dp_calls,
        const VerifiedEdge* seed_edges = nullptr,
        size_t num_seed_edges = 0,
        const NegativePairCache* neg_cache = nullptr) const;

    GreedyClusterStats finalize_micro_set_cover(
        const LocalSeqId* sorted_ids,
        const std::string_view* views,
        const MicroBasinSetCoverState& state,
        std::vector<std::pair<LocalSeqId, LocalSeqId>>& out_assignments) const;

private:
    void cluster_micro_group(const LocalSeqId* sorted_ids,
                             const std::string_view* views,
                             size_t count,
                             GreedyClusterWorkspace& ws,
                             GreedyClusterStats& st,
                             std::vector<std::pair<LocalSeqId, LocalSeqId>>& out_assignments) const;

    void cluster_micro_set_cover(const LocalSeqId* sorted_ids,
                                 const std::string_view* views,
                                 size_t count,
                                 GreedyClusterWorkspace& ws,
                                 GreedyClusterStats& st,
                                 std::vector<std::pair<LocalSeqId, LocalSeqId>>& out_assignments,
                                 const VerifiedEdge* seed_edges = nullptr,
                                 size_t num_seed_edges = 0,
                                 const NegativePairCache* neg_cache = nullptr) const;

    void reorder_by_centrality(LocalSeqId* ids,
                               std::string_view* views,
                               size_t count,
                               int nthreads,
                               GreedyClusterWorkspace& ws) const;

    void cluster_macro_group(const LocalSeqId* sorted_ids,
                             const std::string_view* views,
                             size_t count,
                             GreedyClusterWorkspace& ws,
                             GreedyClusterStats& st,
                             std::vector<std::pair<LocalSeqId, LocalSeqId>>& out_assignments) const;

    void cluster_macro_group_exact_simd(const LocalSeqId* sorted_ids,
                                        const std::string_view* views,
                                        size_t count,
                                        size_t threads,
                                        GreedyClusterWorkspace& ws,
                                        GreedyClusterStats& st,
                                        std::vector<std::pair<LocalSeqId, LocalSeqId>>& out_assignments) const;

    void cluster_predecoded_simd_tiled(const LocalSeqId* ordered_ids,
                                       const std::string_view* views,
                                       size_t count,
                                       size_t threads,
                                       GreedyClusterWorkspace& ws,
                                       GreedyClusterStats& st,
                                       std::vector<std::pair<LocalSeqId, LocalSeqId>>& out_assignments,
                                       ProgressBar* progress = nullptr) const;

    SimilarityProfile profile_;
    const SeqProvider& provider_;
    const CentroidSubtreeMeta* subtree_meta_ = nullptr;
    bool enable_hub_tiers_ = true;
};

}  // namespace yclust
