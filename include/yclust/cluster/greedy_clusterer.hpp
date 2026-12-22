#pragma once

#include "aastore/store.hpp"
#include "yclust/align/batch_aligner.hpp"
#include "yclust/align/dp_metrics.hpp"
#include "yclust/cluster/edge_validator.hpp"
#include "yclust/core/arena.hpp"
#include "yclust/core/profile.hpp"
#include "yclust/core/progress.hpp"
#include "yclust/core/types.hpp"
#include "yclust/store/seq_provider.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <string_view>
#include <utility>
#include <vector>

namespace yclust {

// Width-independent scratch buffers shared by 32-bit and 64-bit GreedyClusterWorkspaceT<IdT>.
struct GreedyClusterWorkspaceBase {
    ScratchArena arena{8ULL * 1024 * 1024};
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

// Reusable per-thread workspace for stateless LocalGreedyClustererT<IdT>.
template <typename IdT = LocalSeqId>
struct GreedyClusterWorkspaceT : GreedyClusterWorkspaceBase {
    std::vector<IdT> sorted_ids;
};

using GreedyClusterWorkspace = GreedyClusterWorkspaceT<LocalSeqId>;
using GreedyClusterWorkspace64 = GreedyClusterWorkspaceT<SeqId64>;

// Shared by one OpenMP team while preparing a wave of independent basins.
// A helper uses scratch separate from its own suspended basin's workspace.
struct BasinScanTeam {
    struct Worker {
        std::unique_ptr<GreedyClusterWorkspace::ParallelThreadScratch> scratch;
        uint64_t chunks = 0, members = 0, assisted = 0;
    };
    std::vector<Worker> workers;
    align::WorkerFinish* finish = nullptr;
};

struct GreedyClusterStats {
    uint64_t groups_clustered = 0;
    uint64_t sequences_clustered = 0;
    uint64_t output_clusters = 0;
    uint64_t banded_alignments = 0;
};

// Compact 8-byte per-centroid subtree metadata from earlier cascade passes (`weight >= 1` original members,
// spanning `[min_len, max_len]` aa, clamped at 65535) so Set-Cover preserves multi-member hubs cleanly.
struct CentroidSubtreeMeta {
    uint32_t weight = 1;
    uint16_t min_len = 0;
    uint16_t max_len = 0;
};

static_assert(sizeof(CentroidSubtreeMeta) == 8, "CentroidSubtreeMeta must be compact 8 bytes");

// Prepared state for cross-basin GPU/CPU wave-batched Sparse Homology Graph + Dynamic Set-Cover!
struct BasinGraphPendingRef {
    uint32_t basin_wave_idx = 0;
    uint32_t u_slot = 0;
    uint32_t v_slot = 0;
};

template <typename IdT = LocalSeqId>
struct BasinGraphStateT {
    bool resolved_fast = false;
    bool needs_residual_pass = false;
    ScratchArena arena{0};
    std::vector<IdT> ids;
    std::string_view* views = nullptr;
    std::vector<VerifiedEdge> slot_edges;  // u, v store 0-based 32-bit slot indices in `ids` (`12B`!)
    std::vector<std::pair<IdT, IdT>> fast_assignments;
    uint64_t local_dp_calls = 0;
};

using BasinGraphState = BasinGraphStateT<LocalSeqId>;
using BasinGraphState64 = BasinGraphStateT<SeqId64>;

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

// Stateless, deterministic, zero-global-state intra-basin clusterer parameterized over 32/64-bit `IdT`:
// - `--cluster-mode 2` (LongestFirst incremental greedy)
// - `--cluster-mode 0` (Sparse Homology Graph + O(|V|+|E|) Lazy-Heap Dynamic Set-Cover + Best-Identity Re-homing)
template <typename IdT = LocalSeqId>
class LocalGreedyClustererT {
public:
    static constexpr size_t kMicroGroupThreshold    = 16;
    static constexpr size_t kMicroMaxResidues       = 8192;
    static constexpr size_t kParallelBasinThreshold = 16384;

    LocalGreedyClustererT(const SimilarityProfile& profile,
                          const SeqProvider& provider,
                          const CentroidSubtreeMeta* subtree_meta = nullptr,
                          bool enable_hub_tiers = true,
                          const IdT* subtree_sorted_ids = nullptr,
                          size_t subtree_sorted_cnt = 0,
                          bool distributed_worker = false)
        : profile_(profile),
          provider_(&provider),
          subtree_meta_(subtree_meta),
          subtree_sorted_ids_(subtree_sorted_ids),
          subtree_sorted_cnt_(subtree_sorted_cnt),
          enable_hub_tiers_(enable_hub_tiers), distributed_worker_(distributed_worker) {}

    // Provider-free constructor for distributed / in-memory predecoded basin clustering!
    explicit LocalGreedyClustererT(const SimilarityProfile& profile,
                                   const CentroidSubtreeMeta* subtree_meta = nullptr,
                                   bool enable_hub_tiers = true,
                                   const IdT* subtree_sorted_ids = nullptr,
                                   size_t subtree_sorted_cnt = 0)
        : profile_(profile),
          provider_(nullptr),
          subtree_meta_(subtree_meta),
          subtree_sorted_ids_(subtree_sorted_ids),
          subtree_sorted_cnt_(subtree_sorted_cnt),
          enable_hub_tiers_(enable_hub_tiers) {}

    bool try_resolve_star_from_seed_edges(
        const IdT* member_ids,
        size_t count,
        const VerifiedEdgeT<IdT>* seed_edges,
        size_t num_seed_edges,
        std::vector<std::pair<IdT, IdT>>& out_assignments) const;

    bool try_resolve_star_from_predecoded(
        const IdT* member_ids,
        const std::string_view* views,
        size_t count,
        const VerifiedEdgeT<IdT>* seed_edges,
        size_t num_seed_edges,
        std::vector<std::pair<IdT, IdT>>& out_assignments) const;

    GreedyClusterStats cluster_group(const IdT* member_ids,
                                     size_t count,
                                     GreedyClusterWorkspaceT<IdT>& ws,
                                     std::vector<std::pair<IdT, IdT>>& out_assignments,
                                     const VerifiedEdgeT<IdT>* seed_edges = nullptr,
                                     size_t num_seed_edges = 0,
                                     const NegativePairCache* neg_cache = nullptr) const;

    GreedyClusterStats cluster_predecoded(const IdT* sorted_ids,
                                          const std::string_view* views,
                                          size_t count,
                                          GreedyClusterWorkspaceT<IdT>& ws,
                                          std::vector<std::pair<IdT, IdT>>& out_assignments,
                                          const VerifiedEdgeT<IdT>* seed_edges = nullptr,
                                          size_t num_seed_edges = 0,
                                          const NegativePairCache* neg_cache = nullptr) const;

    GreedyClusterStats cluster_group_parallel(const IdT* member_ids,
                                              size_t count,
                                              size_t threads,
                                              GreedyClusterWorkspaceT<IdT>& ws,
                                              std::vector<std::pair<IdT, IdT>>& out_assignments,
                                              ProgressBar* progress = nullptr) const;

    void prepare_basin_graph(const IdT* member_ids,
                             size_t count,
                             const VerifiedEdgeT<IdT>* seed_edges,
                             size_t num_seed_edges,
                             uint32_t basin_wave_idx,
                             size_t threads,
                             const NegativePairCache* neg_cache,
                             GreedyClusterWorkspaceT<IdT>& ws,
                             BasinGraphStateT<IdT>& state,
                             std::vector<AlignPairTaskT<IdT>>& out_tasks,
                             std::vector<BasinGraphPendingRef>& out_refs,
                             BasinScanTeam* scan_team = nullptr) const;

    void prepare_predecoded_basin_graph(const IdT* sorted_ids,
                                        const std::string_view* views,
                                        size_t count,
                                        const VerifiedEdgeT<IdT>* seed_edges,
                                        size_t num_seed_edges,
                                        uint32_t basin_wave_idx,
                                        size_t threads,
                                        const NegativePairCache* neg_cache,
                                        GreedyClusterWorkspaceT<IdT>& ws,
                                        BasinGraphStateT<IdT>& state,
                                        std::vector<AlignPairTaskT<IdT>>& out_tasks,
                                        std::vector<BasinGraphPendingRef>& out_refs) const;

    GreedyClusterStats begin_basin_set_cover_collect_residual(
        uint32_t basin_wave_idx,
        size_t threads,
        GreedyClusterWorkspaceT<IdT>& ws,
        BasinGraphStateT<IdT>& state,
        std::vector<AlignPairTaskT<IdT>>& out_extra_tasks,
        std::vector<BasinGraphPendingRef>& out_extra_refs,
        std::vector<std::pair<IdT, IdT>>& out_assignments) const;

    GreedyClusterStats complete_basin_set_cover_after_residual(
        size_t threads,
        BasinGraphStateT<IdT>& state,
        std::vector<std::pair<IdT, IdT>>& out_assignments) const;

    GreedyClusterStats finalize_basin_graph_set_cover(
        size_t threads,
        IBatchAligner* batch_aligner,
        GreedyClusterWorkspaceT<IdT>& ws,
        BasinGraphStateT<IdT>& state,
        std::vector<std::pair<IdT, IdT>>& out_assignments) const;

    GreedyClusterStats cluster_predecoded_parallel(const IdT* sorted_ids,
                                                   const std::string_view* views,
                                                   size_t count,
                                                   size_t threads,
                                                   GreedyClusterWorkspaceT<IdT>& ws,
                                                   std::vector<std::pair<IdT, IdT>>& out_assignments,
                                                   const VerifiedEdgeT<IdT>* seed_edges = nullptr,
                                                   size_t num_seed_edges = 0,
                                                   const NegativePairCache* neg_cache = nullptr) const;

    GreedyClusterStats cluster_predecoded_basin_graph_set_cover(
        const IdT* sorted_ids,
        const std::string_view* views,
        size_t count,
        const VerifiedEdgeT<IdT>* seed_edges,
        size_t num_seed_edges,
        size_t threads,
        const NegativePairCache* neg_cache,
        GreedyClusterWorkspaceT<IdT>& ws,
        std::vector<std::pair<IdT, IdT>>& out_assignments) const;

    GreedyClusterStats cluster_basin_graph_set_cover(
        const IdT* member_ids,
        size_t count,
        const VerifiedEdgeT<IdT>* seed_edges,
        size_t num_seed_edges,
        size_t threads,
        IBatchAligner* batch_aligner,
        const NegativePairCache* neg_cache,
        GreedyClusterWorkspaceT<IdT>& ws,
        std::vector<std::pair<IdT, IdT>>& out_assignments,
        ProgressBar* progress = nullptr) const;

    void prepare_micro_set_cover(
        const IdT* sorted_ids,
        const std::string_view* views,
        size_t count,
        uint32_t ids_off,
        uint16_t local_idx,
        GreedyClusterWorkspaceT<IdT>& ws,
        MicroBasinSetCoverState& state,
        std::vector<AlignPairTaskT<IdT>>& out_tasks,
        std::vector<MicroBasinPendingRef>& out_refs,
        uint64_t& inline_dp_calls,
        const VerifiedEdgeT<IdT>* seed_edges = nullptr,
        size_t num_seed_edges = 0,
        const NegativePairCache* neg_cache = nullptr) const;

    GreedyClusterStats finalize_micro_set_cover(
        const IdT* sorted_ids,
        const std::string_view* views,
        const MicroBasinSetCoverState& state,
        std::vector<std::pair<IdT, IdT>>& out_assignments) const;

private:
    inline CentroidSubtreeMeta get_subtree_meta(IdT id) const noexcept {
        if (subtree_meta_ == nullptr) return CentroidSubtreeMeta{};
        if (subtree_sorted_ids_ == nullptr) return subtree_meta_[static_cast<size_t>(id)];
        const IdT* end_ptr = subtree_sorted_ids_ + subtree_sorted_cnt_;
        const IdT* it = std::lower_bound(subtree_sorted_ids_, end_ptr, id);
        if (it != end_ptr && *it == id) {
            return subtree_meta_[static_cast<size_t>(it - subtree_sorted_ids_)];
        }
        return CentroidSubtreeMeta{};
    }

    void cluster_micro_group(const IdT* sorted_ids,
                             const std::string_view* views,
                             size_t count,
                             GreedyClusterWorkspaceT<IdT>& ws,
                             GreedyClusterStats& st,
                             std::vector<std::pair<IdT, IdT>>& out_assignments) const;

    void cluster_micro_set_cover(const IdT* sorted_ids,
                                 const std::string_view* views,
                                 size_t count,
                                 GreedyClusterWorkspaceT<IdT>& ws,
                                 GreedyClusterStats& st,
                                 std::vector<std::pair<IdT, IdT>>& out_assignments,
                                 const VerifiedEdgeT<IdT>* seed_edges = nullptr,
                                 size_t num_seed_edges = 0,
                                 const NegativePairCache* neg_cache = nullptr) const;

    void reorder_by_centrality(IdT* ids,
                               std::string_view* views,
                               size_t count,
                               int nthreads,
                               GreedyClusterWorkspaceT<IdT>& ws) const;

    void cluster_macro_group(const IdT* sorted_ids,
                             const std::string_view* views,
                             size_t count,
                             GreedyClusterWorkspaceT<IdT>& ws,
                             GreedyClusterStats& st,
                             std::vector<std::pair<IdT, IdT>>& out_assignments) const;

    void cluster_macro_group_exact_simd(const IdT* sorted_ids,
                                        const std::string_view* views,
                                        size_t count,
                                        size_t threads,
                                        GreedyClusterWorkspaceT<IdT>& ws,
                                        GreedyClusterStats& st,
                                        std::vector<std::pair<IdT, IdT>>& out_assignments) const;

    void cluster_predecoded_simd_tiled(const IdT* ordered_ids,
                                       const std::string_view* views,
                                       size_t count,
                                       size_t threads,
                                       GreedyClusterWorkspaceT<IdT>& ws,
                                       GreedyClusterStats& st,
                                       std::vector<std::pair<IdT, IdT>>& out_assignments,
                                       ProgressBar* progress = nullptr) const;

    void prepare_basin_graph_from_predecoded_state(
        size_t count,
        const VerifiedEdgeT<IdT>* seed_edges,
        size_t num_seed_edges,
        uint32_t basin_wave_idx,
        size_t threads,
        const NegativePairCache* neg_cache,
        GreedyClusterWorkspaceT<IdT>& ws,
        BasinGraphStateT<IdT>& state,
        std::vector<AlignPairTaskT<IdT>>& out_tasks,
        std::vector<BasinGraphPendingRef>& out_refs,
        BasinScanTeam* scan_team = nullptr) const;

    SimilarityProfile profile_;
    const SeqProvider* provider_ = nullptr;
    const CentroidSubtreeMeta* subtree_meta_ = nullptr;
    const IdT* subtree_sorted_ids_ = nullptr;
    size_t subtree_sorted_cnt_ = 0;
    bool enable_hub_tiers_ = true;
    bool distributed_worker_ = false;
};

using LocalGreedyClusterer = LocalGreedyClustererT<LocalSeqId>;
using LocalGreedyClusterer64 = LocalGreedyClustererT<SeqId64>;

}  // namespace yclust
