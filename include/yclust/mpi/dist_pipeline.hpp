#pragma once

#ifdef YCLUST_HAS_MPI

#include "yclust/engine/pipeline.hpp"
#include "yclust/mpi/dist_store.hpp"
#include "yclust/mpi/mpi_grid.hpp"

#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <string>
#include <vector>

namespace yclust::mpi {

struct DistPipelineOptions {
    PipelineOptions base;

    int mpi_group_size = 0;                 // 0 = auto sqrt(P) 2D grid
    uint32_t mega_basin_threshold = 32768;  // Switch to parallel Hub-Canopy stripping above this size
    bool round_sync_lsh = false;            // Per-round LSH sync for the sharded engine only
    bool keep_descriptions = false;
    bool sharded_output = false;            // Ordered node-local shards, independent of the routing grid
    std::string checkpoint_dir;             // Optional cascade pass checkpoint directory
    bool resume = false;                    // Resume from latest valid cascade pass in checkpoint_dir
    bool coordinator = false;               // Only LSH alignments run on workers
    bool sharded_engine = false;            // Independent distributed heuristic, not CPU-equivalent
    bool replicate_input = false;           // Share one packed input image per node
    bool sequence_rma = false;              // Expose only each input owner's packed shard
    bool sequence_packed = false;           // Use owner-packed replies for batches, keeping RMA for misses
    uint64_t sequence_cache_bytes = 4096ULL << 20;  // Remote sequence data and index, per rank
    bool prefetch_sequences = false;          // Request explicit prefetch from resident owners
    bool push_sequences = false;              // Carry remote sequences in LSH bucket messages
    bool local_cc = false;                   // Distributed local contraction and shared-root propagation
    uint64_t cc_delta_bytes = 0;              // Max replicated root-change payload per rank, 0 disables
    bool cache_profile = false;               // Per-stage sequence and communication counters
    bool basin_by_residues = false;          // Keep each basin whole, weight by amino acids
    bool basin_profile = false;              // Per-pass, per-rank DP instrumentation
    bool basin_scalar_first = false;         // Dispatch scalar DP before SIMD in medium SetCover waves
    bool basin_parallel_scan = false;        // Share immutable hub-index scans within the rank
    bool parallel_buckets = false;           // Parallel stable bucket preparation and packed responses
    bool bucket_on_demand = false;           // Fetch only surviving bucket members using known lengths
    int bucket_window_batches = 8;           // Max compute batches per on-demand window on a flat grid
    bool bucket_overlap = false;             // Prefetch the next window during verification
    bool bucket_profile = false;             // Measure on-demand transfer and compute intervals
    bool bucket_rotate = false;              // Interleave owner-packed LSH payload requests
    bool bucket_prune = false;               // Select representatives before owner requests
    bool bucket_sync_profile = false;        // Report rank-local wave and collective timings
    bool static_buckets = false;             // Plan low-similarity bucket placement before pulling sequences
    bool node_dp = false;                    // Balance LSH alignments within each shared-memory group
};

class DistClusteringPipeline {
public:
    // CPU decision order by default. The legacy sharded algorithm is an explicit opt-in.
    // Populates `out_local_rep_of[0 .. store.local_num_sequences() - 1]` with each local sequence's final
    // canonical `GlobalSeqId` representative.
    static PipelineStats run_end_to_end(const MpiGrid& grid,
                                        DistSeqStore& store,
                                        const DistPipelineOptions& opts,
                                        std::vector<GlobalSeqId>& out_local_rep_of);

    static PipelineStats run_sharded(const MpiGrid& grid,
                                     DistSeqStore& store,
                                     const DistPipelineOptions& opts,
                                     std::vector<GlobalSeqId>& out_local_rep_of);

    // POSIX wave TSV writer (single file via rank 0 or ordered node-local shards).
    static double write_cluster_tsv(const MpiGrid& grid,
                                    DistSeqStore& store,
                                    const std::vector<GlobalSeqId>& local_rep_of,
                                    const std::filesystem::path& output_path,
                                    OutputFormat fmt,
                                    size_t threads,
                                    bool sharded_output = false);

    // POSIX wave representative FASTA writer (single file or ordered node-local shards).
    static double write_rep_fasta(const MpiGrid& grid,
                                  DistSeqStore& store,
                                  const std::vector<GlobalSeqId>& local_rep_of,
                                  const std::filesystem::path& fasta_output_path,
                                  size_t threads,
                                  bool keep_descriptions = false,
                                  bool sharded_output = false);
};

}  // namespace yclust::mpi

#endif  // YCLUST_HAS_MPI
