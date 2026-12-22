#pragma once

#include "yclust/align/batch_aligner.hpp"
#include "yclust/cluster/edge_validator.hpp"
#include "yclust/cluster/greedy_clusterer.hpp"
#include "yclust/core/profile.hpp"
#include "yclust/core/types.hpp"
#include "yclust/store/seq_provider.hpp"
#include "yclust/store/sketch_store.hpp"

#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <string>
#include <vector>

namespace yclust {

enum class FailSpanMode : uint8_t;

struct BasinExecutor;
struct BucketExecutor;
struct CascadeExecutor;
struct RoundExecutor;
enum class BatchStage : uint8_t { Lsh, Slide, Boundary, MegaHub, Count };

// Decisions are committed by the caller after the results have been restored
// to their original positions. The executor is only invoked on the main thread.
struct LshBatchExecutor {
    virtual ~LshBatchExecutor() = default;
    virtual void evaluate(const AlignPairTask*, AlignPairResult*, size_t,
                          float, float, CoverageMode, FailSpanMode, BatchStage = BatchStage::Lsh) = 0;
    virtual void evaluate(const AlignPairTask64*, AlignPairResult*, size_t,
                          float, float, CoverageMode, FailSpanMode, BatchStage = BatchStage::Lsh) = 0;
};

enum class OutputFormat : uint8_t {
    YClustMemberRep = 0,  // `<member_name>\t<rep_name>`
    MmseqsRepMember = 1   // `<rep_name>\t<member_name>` (drop-in compatible with MMseqs2 TSV tools)
};

// Component construction precedes the refinement selected by ClusterMode.
enum class ComponentMode : uint8_t { ConnectedComponents, OrderedUnion };

struct PipelineOptions {
    float similarity = 0.90f;
    float coverage = 0.80f;
    CoverageMode cov_mode = CoverageMode::Bidirectional;
    ClusterMode cluster_mode = ClusterMode::SetCover;

    uint32_t min_seq_len = 11;
    uint8_t kmer_weight_override = 0;   // 0 = profile auto; 5..12 overrides seed weight / k
    uint8_t alphabet_override = 0;      // 0 = profile auto; 12, 15, or 20
    uint32_t max_rounds_override = 0;   // 0 = use profile.num_hashes
    uint32_t hashes_per_band_override = 0;
    uint32_t lsh_round_batch = 1;      // 1 = original path, 0 = all rounds of this pass
    uint32_t lsh_round_workers = 1;    // Concurrent round limit per batch, 0 = auto
    uint32_t radix_bits = 0;            // 0 = auto from memory_limit_bytes; B > 0 streams 2^B MSB hash partitions
    size_t threads = 1;
    // MPI uses the OpenMP default for the deterministic partition and edge
    // schedule only. Physical shard admission is separate from these rules.
    static constexpr uint64_t default_plan_bytes = 32ULL << 30;
    uint64_t memory_limit_bytes = default_plan_bytes;
    bool resident_shards = false;

    bool enable_edge_validation = true;
    bool enable_final_clustering = true;
    bool allow_micro_core_cascade = true;
    bool enable_rep_consolidation = false;  // Opt-in exhaustive sliding-window rep pass (--consolidate-reps)
    bool fast_mode = false;                 // Opt-in O(L) zero-DP ungapped + 1-shift splice mode (--fast)
    bool use_gpu = false;
    bool verbose = true;
    bool show_progress = true;

    // Ultra-scale (10B .. 30B+) dual-width & zero-resident row-streaming sketch controls
    bool force_64bit_ids = false;           // Force 64-bit SeqId64 engine even when N < 4.29B
    bool stream_sketch_rows = false;        // Force 0 B/seq 8-lane paged radix-spill sketch (auto when 72*N > budget)
    std::string spill_dir;                  // Scratch directory for auto-unlinked spill files (empty = DB parent dir)

    ComponentMode component_mode = ComponentMode::ConnectedComponents;
    bool enable_uf_root_length_limit = false; // Only applies to OrderedUnion.

    // Core SOTA engine toggles (enabled by default; configurable for controlled ablations)
    bool enable_lsh_edge_inheritance = true;
    bool enable_dynamic_graph_set_cover = true;
    bool enable_root_neg_cache = true;
    bool enable_length_pos_keying = true;
    bool enable_hub_tier_index = true;
    bool enable_boundary_check = true;

    std::string blacklist_path;
    OutputFormat output_format = OutputFormat::YClustMemberRep;
    LshBatchExecutor* refinement_executor = nullptr;
    BasinExecutor* basin_executor = nullptr;
    BucketExecutor* bucket_executor = nullptr;
    CascadeExecutor* cascade_executor = nullptr;
    RoundExecutor* round_executor = nullptr;
    LshBatchExecutor* lsh_executor = nullptr; // borrowed for the duration of the call

    // Storage can change how sequences arrive, never which refinement passes
    // run. Use the same eligibility rule for the CLI and the shared pipeline.
    bool supports_disk_schedule() const noexcept {
        return !use_gpu && lsh_round_batch == 1 && component_mode == ComponentMode::ConnectedComponents;
    }
};

struct PipelineStats {
    uint64_t total_sequences = 0;
    uint64_t total_clusters = 0;
    uint64_t singleton_clusters = 0;
    uint64_t largest_cluster_size = 0;
    uint32_t rounds_executed = 0;
    bool early_stopped = false;
    bool used_64bit_ids = false;
    bool used_row_spill_sketch = false;

    // Coarse & fine stage timings (seconds)
    double sketch_seconds = 0.0;
    double grouping_seconds = 0.0;
    double lsh_sort_scan_seconds = 0.0;       // Radix sort + bucket discovery + Union-Find flatten
    double edge_filter_seconds = 0.0;         // Bucket dedup + metadata gates + SIMD false-edge filter
    double edge_align_seconds = 0.0;          // GPU/CPU Banded Smith-Waterman edge validation
    double intra_basin_greedy_seconds = 0.0;  // Phase 4 intra-basin greedy / graph Set-Cover clustering
    double boundary_check_seconds = 0.0;      // Multi-hop cascade boundary false-edge check & re-homing
    double final_cluster_seconds = 0.0;       // intra_basin_greedy_seconds + boundary_check_seconds
    double output_seconds = 0.0;
    double total_seconds = 0.0;

    // Alignment & false-edge rejection counters
    uint64_t lsh_buckets_evaluated = 0;
    uint64_t lsh_ungapped_accepted = 0;
    uint64_t lsh_diag_rejected = 0;
    uint64_t lsh_root_neg_skipped = 0;
    uint64_t lsh_banded_dp_calls = 0;
    uint64_t lsh_banded_dp_rejected = 0;
    uint64_t inherited_lsh_edges = 0;
    uint64_t fast_star_basins_resolved = 0;
    uint64_t greedy_banded_dp_calls = 0;
    uint64_t boundary_checked_members = 0;
    uint64_t boundary_drifted_members = 0;

    // Final-pass homology basin long-tail distribution
    uint64_t non_singleton_basins = 0;
    uint64_t sequences_in_basins = 0;
    uint32_t basin_p50 = 0;
    uint32_t basin_p90 = 0;
    uint32_t basin_p99 = 0;
    uint32_t basin_max = 0;
    uint64_t basins_gt_1k = 0;
    uint64_t basins_gt_10k = 0;
    uint64_t basins_gt_100k = 0;
    uint32_t basin_top5[5] = {0, 0, 0, 0, 0};
    double max_single_basin_seconds = 0.0;
};

class ClusteringPipeline {
public:
    // Run clustering from an existing `.aastore` DB + existing `.sketch` file on disk.
    static PipelineStats run_from_sketch_file(
        const SeqProvider& provider,
        const std::filesystem::path& sketch_path,
        const PipelineOptions& opts,
        std::vector<LocalSeqId>& out_rep_of);

    static PipelineStats run_from_sketch_file(
        const SeqProvider& provider,
        const std::filesystem::path& sketch_path,
        const PipelineOptions& opts,
        std::vector<SeqId64>& out_rep_of);

    static PipelineStats run_from_sketch_file(
        const SeqProvider& provider,
        const std::filesystem::path& sketch_path,
        const PipelineOptions& opts,
        DualWidthIdBuffer& out_rep_of);

    // Run full in-memory / elastic-memory clustering on an open SeqProvider (supports automatic
    // 32/64-bit dual-width dispatch for 10B..30B+ and 0 B/seq row-spill sketching!).
    static PipelineStats run_end_to_end(
        const SeqProvider& provider,
        const PipelineOptions& opts,
        std::vector<LocalSeqId>& out_rep_of);

    static PipelineStats run_end_to_end(
        const SeqProvider& provider,
        const PipelineOptions& opts,
        std::vector<SeqId64>& out_rep_of);

    static PipelineStats run_end_to_end(
        const SeqProvider& provider,
        const PipelineOptions& opts,
        DualWidthIdBuffer& out_rep_of);

    // Write `<member>\t<rep>` or `<rep>\t<member>` cluster assignments in parallel (wave-streamed for >50M..30B!).
    static double write_cluster_tsv(
        const SeqProvider& provider,
        const std::vector<LocalSeqId>& rep_of,
        const std::filesystem::path& output_path,
        OutputFormat fmt,
        size_t threads,
        bool show_progress = false);

    static double write_cluster_tsv(
        const SeqProvider& provider,
        const std::vector<SeqId64>& rep_of,
        const std::filesystem::path& output_path,
        OutputFormat fmt,
        size_t threads,
        bool show_progress = false);

    static double write_cluster_tsv(
        const SeqProvider& provider,
        const DualWidthIdBuffer& rep_of,
        const std::filesystem::path& output_path,
        OutputFormat fmt,
        size_t threads,
        bool show_progress = false);

    // Wave-streamed multi-threaded representative FASTA writer (`rep_of[i] == i` in exact ascending ID order;
    // bounded `< 64 MiB` peak decode buffer even on 10B..30B datasets!).
    static double write_rep_fasta(
        const SeqProvider& provider,
        const std::vector<LocalSeqId>& rep_of,
        const std::filesystem::path& fasta_output_path,
        size_t threads,
        bool show_progress = false);

    static double write_rep_fasta(
        const SeqProvider& provider,
        const std::vector<SeqId64>& rep_of,
        const std::filesystem::path& fasta_output_path,
        size_t threads,
        bool show_progress = false);

    static double write_rep_fasta(
        const SeqProvider& provider,
        const DualWidthIdBuffer& rep_of,
        const std::filesystem::path& fasta_output_path,
        size_t threads,
        bool show_progress = false);
};

}  // namespace yclust
