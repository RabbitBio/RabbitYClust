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
    uint32_t mega_basin_threshold = 250000; // Switch to parallel Hub-Canopy stripping above this size
    bool round_sync_lsh = false;            // Per-round LSH sync (--mpi-round-sync) for exact single-node LSH parity
    bool keep_descriptions = false;
    bool sharded_output = false;            // Write group_XXXX/part_YYYYYY.tsv instead of single MPI-IO file
    std::string checkpoint_dir;             // Optional cascade pass checkpoint directory
    bool resume = false;                    // Resume from latest valid cascade pass in checkpoint_dir
};

class DistClusteringPipeline {
public:
    // Run full distributed multi-pass cascade + Block-Epoch LSH + Two-Regime FinalCluster + BoundaryCheck.
    // Populates `out_local_rep_of[0 .. store.local_num_sequences() - 1]` with each local sequence's final
    // canonical `GlobalSeqId` representative.
    static PipelineStats run_end_to_end(const MpiGrid& grid,
                                        DistSeqStore& store,
                                        const DistPipelineOptions& opts,
                                        std::vector<GlobalSeqId>& out_local_rep_of);

    // Collective MPI-IO single-file TSV writer (or hierarchical sharded directory when `sharded_output == true`).
    static double write_cluster_tsv(const MpiGrid& grid,
                                    DistSeqStore& store,
                                    const std::vector<GlobalSeqId>& local_rep_of,
                                    const std::filesystem::path& output_path,
                                    OutputFormat fmt,
                                    size_t threads,
                                    bool sharded_output = false);

    // Collective MPI-IO single-file representative FASTA writer (or sharded directory when `sharded_output == true`).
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
