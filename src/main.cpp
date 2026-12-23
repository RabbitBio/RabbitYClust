#include "aastore/store.hpp"
#include "aastore/direct_io.hpp"
#include "CLI11.hpp"
#include "yclust/core/profile.hpp"
#include "yclust/core/simd.hpp"
#include "yclust/core/types.hpp"
#include "yclust/engine/pipeline.hpp"
#include "yclust/sketch/khf_sketcher.hpp"
#include "yclust/sketch/kmer_blacklist.hpp"
#include "yclust/store/seq_provider.hpp"
#include "yclust/store/sketch_store.hpp"

#ifdef YCLUST_HAS_MPI
#include "yclust/mpi/dist_pipeline.hpp"
#include "yclust/mpi/dist_store.hpp"
#include "yclust/mpi/mpi_grid.hpp"
#endif

#include <algorithm>
#include <chrono>
#include <cstdlib>
#include <fstream>
#include <omp.h>
#include <filesystem>
#include <iomanip>
#include <iostream>
#include <string>
#include <string_view>
#include <thread>
#include <vector>

namespace {

// Account for the process' available memory as well as the preload limit.
// A missing host/cgroup counter leaves the explicit preload limit in force.
uint64_t available_memory() {
    uint64_t available = UINT64_MAX;
    std::ifstream info("/proc/meminfo");
    std::string key, units;
    uint64_t kib;
    while (info >> key >> kib >> units) {
        if (key == "MemAvailable:") {
            available = kib * 1024;
            break;
        }
    }
    auto restrict_to = [&](const std::string& limit_file, const std::string& usage_file) {
        uint64_t limit, used;
        if (std::ifstream(limit_file) >> limit && std::ifstream(usage_file) >> used)
            available = std::min(available, limit - std::min(limit, used));
    };
    restrict_to("/sys/fs/cgroup/memory.max", "/sys/fs/cgroup/memory.current");
    restrict_to("/sys/fs/cgroup/memory/memory.limit_in_bytes", "/sys/fs/cgroup/memory/memory.usage_in_bytes");
    return available;
}

struct StorageFlags {
    std::string policy;
    uint64_t final_mib = 0;

    void add_to(CLI::App& cmd) {
        cmd.add_option("--storage", policy,
                       "CPU AAStore storage: auto (default), full preload, or disk with batched reads")
            ->check(CLI::IsMember({"auto", "full", "disk"}));
        cmd.add_option("--final-buffer-mib", final_mib,
                       "Decoded sequence budget across both final clustering buffers in MiB (0 = automatic)")
            ->check(CLI::Range(uint64_t{0}, UINT64_MAX >> 20));
    }

    void configure(const std::filesystem::path& path, const yclust::PipelineOptions& opts,
                   yclust::SeqProviderOptions& input) const {
        using yclust::ReadSchedule;
        const char* legacy = std::getenv("YCLUST_AA_MODE");
        std::string mode = !policy.empty() ? policy : legacy ? legacy : "auto";
        const bool supported = opts.supports_disk_schedule();
        if (!supported && mode == "auto") return; // Preserve native AAStore for other backends.
        const aastore::Store metadata(path);
        const uint64_t packed = metadata.packed_bytes();
        const uint64_t available = available_memory();
        if (mode == "auto") {
            // Allow for the sketch, sort records, edges and per-thread work.
            // This is a planning estimate, not a hard bound on process RSS.
            const bool wide = opts.force_64bit_ids || metadata.size() >= yclust::kInvalidLocalId;
            const uint64_t reserve = (wide ? 256ULL : 192ULL) * metadata.size();
            const bool fits = packed <= opts.memory_limit_bytes && packed <= available &&
                              reserve <= available - packed;
            mode = fits ? "full" : "disk";
        }
        if (mode == "full") input.memory_limit_bytes = packed;
        else if (!supported)
            throw std::invalid_argument("Disk scheduling requires CPU CC with sequential LSH rounds");
        else if (mode == "disk" || mode == "pairs") input.schedule = ReadSchedule::Disk;
        else if (mode == "sync") input.schedule = ReadSchedule::Sync;
        else if (mode == "async") input.schedule = ReadSchedule::Async;
        else if (mode == "ready") input.schedule = ReadSchedule::Ready;
        else if (mode == "scan") input.schedule = ReadSchedule::Scan;
        else throw std::invalid_argument("Unknown YCLUST_AA_MODE: " + mode);
        const uint64_t planning = opts.memory_limit_bytes ? opts.memory_limit_bytes : (32ULL << 30);
        input.final_buffer_bytes = final_mib ? final_mib << 20 :
            std::clamp<uint64_t>(std::min(planning / 2, available / 4), 1ULL << 20, 16ULL << 30);
        std::cerr << "[Storage] mode=" << mode << " packed=" << packed
                  << " preload_limit=" << opts.memory_limit_bytes << " available=" << available
                  << " final_buffer=" << input.final_buffer_bytes << '\n';
    }
};

void print_basin_summary(const yclust::PipelineStats& stats) {
    std::cerr << "--- Final-Stage Basin Long-Tail ---\n"
              << "Non-Singleton Basins : " << stats.non_singleton_basins
              << " (" << stats.sequences_in_basins << " seqs)"
              << " | P50=" << stats.basin_p50
              << ", P90=" << stats.basin_p90
              << ", P99=" << stats.basin_p99
              << ", Max=" << stats.basin_max
              << " | >1k=" << stats.basins_gt_1k
              << ", >10k=" << stats.basins_gt_10k
              << ", >100k=" << stats.basins_gt_100k
              << " | Top5=[" << stats.basin_top5[0] << "," << stats.basin_top5[1] << ","
              << stats.basin_top5[2] << "," << stats.basin_top5[3] << "," << stats.basin_top5[4]
              << "] (max_basin_time=" << std::setprecision(2) << stats.max_single_basin_seconds << "s)\n";
}

struct ComponentFlags {
    bool ordered = false;
    bool disable_limit = false;

    void add_to(CLI::App& command) {
        command.add_flag("--ordered-uf", ordered,
                         "Build basins with the previous ordered Union-Find and its root length test "
                         "(default: deterministic connected components)");
        command.add_flag("--no-uf-root-length-limit", disable_limit,
                         "Skip the root length test with --ordered-uf. The default already skips it.");
    }

    void apply(yclust::PipelineOptions& opts) const {
        opts.component_mode = ordered ? yclust::ComponentMode::OrderedUnion
                                      : yclust::ComponentMode::ConnectedComponents;
        opts.enable_uf_root_length_limit = ordered && !disable_limit;
    }
};

struct LshRoundFlags {
    std::string batch = "1";
    uint32_t workers = 1;

    void add_to(CLI::App& command, bool supports_replication = false) {
        command.add_option("--lsh-round-batch", batch,
            std::string("Experimental LSH rounds per component snapshot (default 1 = original, all = full pass). "
                        "Requires CPU, default CC and edge validation. ") +
            (supports_replication ? "Use OpenMP or distribute rounds across ranks with --mpi-replicate-input."
                                  : "OpenMP only."))
            ->check(CLI::IsMember({"1", "2", "4", "8", "all"}));
        command.add_option("--lsh-round-workers", workers,
            std::string("Max concurrent rounds per process within a batch (default 1, 0 = auto). "
                        "Shares the thread budget set by -t.") +
            (supports_replication ? " MPI requires 1 round per rank." : ""))
            ->check(CLI::NonNegativeNumber);
    }

    bool apply(yclust::PipelineOptions& opts, bool multi_rank, const CLI::App& command,
               const std::string& input, bool replicate_input = false) const {
        if (replicate_input && workers != 1) {
            std::cerr << "--mpi-replicate-input requires --lsh-round-workers 1. Use -t for threads per rank.\n";
            return false;
        }
        if (batch == "1") {
            if (workers == 1) return true;
            std::cerr << "--lsh-round-workers other than 1 requires --lsh-round-batch 2, 4, 8 or all.\n";
            return false;
        }
        if (opts.use_gpu || opts.component_mode != yclust::ComponentMode::ConnectedComponents ||
            !opts.enable_edge_validation) {
            std::cerr << "Batched LSH rounds exclude --gpu, --ordered-uf and --no-edge-validate.\n";
            return false;
        }
        // Include MPI tuning flags that by themselves do not select the distributed engine.
        const auto& options = command.parse_order();
        const bool mpi_flag = std::any_of(options.begin(), options.end(), [](const CLI::Option* opt) {
            const auto name = opt->get_name();
            return name.rfind("--mpi-", 0) == 0 || name == "--force-mpi" || name == "--sharded-output" ||
                   name == "--checkpoint-dir" || name == "--resume";
        });
        namespace fs = std::filesystem;
        if (!replicate_input && (multi_rank || mpi_flag ||
            (fs::is_directory(input) && fs::exists(fs::path(input) / "manifest.txt")))) {
            std::cerr << "Batched LSH rounds require single-process OpenMP or multi-rank easy-cluster "
                         "with --mpi-replicate-input.\n";
            return false;
        }
        opts.lsh_round_batch = batch == "all" ? 0U : static_cast<uint32_t>(std::stoul(batch));
        opts.lsh_round_workers = workers;
        return true;
    }
};

}  // namespace

int main(int argc, char* argv[]) {
#ifdef YCLUST_HAS_MPI
    // Missing shards are served from their owners, including on the default
    // easy-cluster path. Their MPI windows may be accessed by OpenMP threads.
    const bool request_rma = std::any_of(argv + 1, argv + argc, [](const char* arg) {
        const std::string_view value(arg);
        const auto option = value.substr(0, value.find('='));
        return option == "easy-cluster" || option == "--mpi-sequence-rma" || option == "--mpi-sequence-packed";
    });
    yclust::mpi::MpiSession mpi_session(&argc, &argv, request_rma ? MPI_THREAD_MULTIPLE : MPI_THREAD_FUNNELED);
#endif

    CLI::App app{"RabbitYClust v2.0.0 — Ultra-scalable high-sensitivity protein clustering"};
    app.require_subcommand(1);

    const size_t default_threads = 1;

    // ---- Subcommand: makedb (RabbitAAStore 5-bit database builder) ----
    std::string makedb_in;
    std::string makedb_out;
    size_t makedb_threads = default_threads;
    bool makedb_overwrite = false;
    bool makedb_no_desc = true;
    bool makedb_keep_desc = false;
    bool makedb_sharded = false;

    auto* sub_makedb = app.add_subcommand("makedb", "Build compact 5-bit RabbitAAStore database from FASTA or FASTA.gz");
    sub_makedb->add_option("-i,--input", makedb_in, "Input FASTA or gzip-compressed FASTA.gz file")->required();
    sub_makedb->add_option("-o,--output", makedb_out, "Output .aastore or .dist_aastore directory path")->required();
    sub_makedb->add_option("-t,--threads", makedb_threads, "Number of worker threads (default 1)");
    sub_makedb->add_flag("--overwrite", makedb_overwrite, "Overwrite existing database directory");
    sub_makedb->add_flag("--no-descriptions", makedb_no_desc, "Omit FASTA header descriptions (default: true)");
    sub_makedb->add_flag("--keep-descriptions", makedb_keep_desc, "Store FASTA header descriptions for --rep-fasta");
    sub_makedb->add_flag("--sharded-db", makedb_sharded, "Build MPI-sharded .dist_aastore directory across MPI ranks");

    // ---- Subcommand: info (Inspect .aastore DB & compiled SIMD/Profile capabilities) ----
    std::string info_db;
    float info_sim = 0.90f;
    float info_cov = 0.80f;
    int info_cov_mode = 0;

    auto* sub_info = app.add_subcommand("info", "Inspect hardware SIMD capabilities, profile, and .aastore database");
    sub_info->add_option("-d,--db", info_db, "Optional .aastore database path to inspect");
    sub_info->add_option("-s,--similarity", info_sim, "Target sequence similarity in [0.40, 1.00]");
    sub_info->add_option("-c,--coverage", info_cov, "Target alignment coverage in [0.10, 1.00]");
    sub_info->add_option("--cov-mode", info_cov_mode, "Coverage mode: 0=bidirectional, 1=short, 2=rep")
        ->check(CLI::IsMember({0, 1, 2}));

    // ---- Subcommand: sketch (Columnar KHF MinHash Sketcher with Anchor Positions) ----
    std::string sketch_db;
    std::string sketch_out;
    std::string sketch_blacklist;
    float sketch_sim = 0.90f;
    float sketch_cov = 0.80f;
    int sketch_cov_mode = 0;
    uint32_t sketch_m_override = 0;
    uint32_t sketch_min_len = 11;
    double sketch_mem_gib = 32.0;
    size_t sketch_threads = default_threads;
    bool sketch_no_progress = false;

    auto* sub_sketch = app.add_subcommand("sketch", "Generate columnar KHF MinHash sketches with anchor positions");
    sub_sketch->add_option("-i,--input,-d,--db", sketch_db, "Input .aastore database directory")->required();
    sub_sketch->add_option("-o,--output", sketch_out, "Output .sketch file path")->required();
    sub_sketch->add_option("-s,--similarity", sketch_sim, "Target similarity in [0.40, 1.00] (default 0.90)");
    sub_sketch->add_option("-c,--coverage", sketch_cov, "Target coverage in [0.10, 1.00] (default 0.80)");
    sub_sketch->add_option("--cov-mode", sketch_cov_mode, "Coverage mode: 0=bidirectional, 1=short, 2=rep")
        ->check(CLI::IsMember({0, 1, 2}));
    sub_sketch->add_option("-m,--num-hashes", sketch_m_override, "Override hash count M (0 = profile auto)");
    sub_sketch->add_option("--min-len", sketch_min_len, "Minimum sequence length (default 11)");
    sub_sketch->add_option("-b,--blacklist", sketch_blacklist, "Optional high-frequency k-mer blacklist file");
    sub_sketch->add_option("--memory-limit", sketch_mem_gib, "Max sequence preload budget in GiB (default 32)");
    sub_sketch->add_option("-t,--threads", sketch_threads, "Number of worker threads (default 1)");
    sub_sketch->add_flag("--no-progress", sketch_no_progress, "Disable runtime progress bars");

    // ---- Subcommand: cluster (Stream from .aastore + .sketch on disk) ----
    std::string cl_db;
    std::string cl_sketch;
    std::string cl_out;
    std::string cl_rep_fasta;
    float cl_sim = 0.90f;
    float cl_cov = 0.80f;
    int cl_cov_mode = 0;
    int cl_cluster_mode = 0;
    uint32_t cl_m_override = 0;
    uint32_t cl_r_override = 0;
    uint32_t cl_radix_bits = 0;
    double cl_mem_gib = 32.0;
    StorageFlags cl_storage;
    size_t cl_threads = default_threads;
    bool cl_no_edge_val = false;
    ComponentFlags cl_components;
    LshRoundFlags cl_rounds;
    bool cl_no_final = false;
    bool cl_mmseqs_fmt = false;
    bool cl_fast = false;
    bool cl_use_gpu = false;
    bool cl_no_progress = false;

    auto* sub_cluster = app.add_subcommand("cluster", "Run percolation-controlled streaming LSH clustering");
    cl_storage.add_to(*sub_cluster);
    sub_cluster->add_option("-i,--input,-d,--db", cl_db, "Input .aastore database directory")->required();
    sub_cluster->add_option("-S,--sketch", cl_sketch, "Input .sketch file path")->required();
    sub_cluster->add_option("-o,--output", cl_out, "Output cluster TSV path (optional if --rep-fasta is set)");
    sub_cluster->add_option("--rep-fasta", cl_rep_fasta, "Optional output FASTA path for non-redundant representative sequences");
    sub_cluster->add_option("-s,--similarity", cl_sim, "Target similarity in [0.40, 1.00] (default 0.90)");
    sub_cluster->add_option("--cov", cl_cov, "Target alignment coverage in [0.10, 1.00] (default 0.80)");
    sub_cluster->add_option("--cov-mode", cl_cov_mode, "Coverage mode: 0=bidirectional, 1=short, 2=rep")
        ->check(CLI::IsMember({0, 1, 2}));
    sub_cluster->add_option(
        "--cluster-mode", cl_cluster_mode,
        "Clustering mode: 0=set-cover (default), 1=connected-component (fast coarse single-linkage, non-pairwise), 2=longest-first")
        ->check(CLI::IsMember({0, 1, 2}));
    sub_cluster->add_option("-m,--num-hashes", cl_m_override, "Max hash columns to stream (0 = all in sketch)");
    sub_cluster->add_option("-r,--band-size", cl_r_override, "Hashes per band R (default 1)");
    sub_cluster->add_option("--radix-bits", cl_radix_bits, "MSB radix partition bits 0..8 (0 = auto)");
    sub_cluster->add_option("--memory-limit", cl_mem_gib, "Max sequence preload budget in GiB (default 32)");
    sub_cluster->add_option("-t,--threads", cl_threads, "Number of worker threads (default 1)");
    sub_cluster->add_flag("--no-edge-validate", cl_no_edge_val, "Disable per-round bad-edge breaking");
    cl_components.add_to(*sub_cluster);
    cl_rounds.add_to(*sub_cluster);
    sub_cluster->add_flag("-f,--no-final-cluster", cl_no_final, "Disable Phase 4 intra-basin greedy refinement");
    sub_cluster->add_flag("--mmseqs-tsv", cl_mmseqs_fmt, "Output `<rep>\\t<member>` order instead of `<member>\\t<rep>`");
    sub_cluster->add_flag("--fast", cl_fast, "Fast linear O(L) ungapped + 1-shift splice mode for s >= 0.85 (skips banded SW DP)");
    sub_cluster->add_flag("--gpu", cl_use_gpu, "Use CUDA Multi-GPU batch Smith-Waterman edge validation");
    sub_cluster->add_flag("--no-progress", cl_no_progress, "Disable runtime progress bars");

    // ---- Subcommand: easy-cluster (One-shot FASTA or .aastore -> cluster TSV / rep FASTA) ----
    std::string ez_in;
    std::string ez_out;
    std::string ez_rep_fasta;
    std::string ez_tmp_dir;
    std::string ez_blacklist;
    float ez_sim = 0.90f;
    float ez_cov = 0.80f;
    int ez_cov_mode = 0;
    int ez_cluster_mode = 0;
    uint32_t ez_min_len = 11;
    uint32_t ez_kmer_weight = 0;
    uint32_t ez_alphabet_size = 0;
    uint32_t ez_m_override = 0;
    uint32_t ez_r_override = 0;
    uint32_t ez_radix_bits = 0;
    double ez_mem_gib = 32.0;
    StorageFlags ez_storage;
    size_t ez_threads = default_threads;
    bool ez_no_edge_val = false;
    ComponentFlags ez_components;
    LshRoundFlags ez_rounds;
    bool ez_no_final = false;
    bool ez_no_cascade = false;
    bool ez_consolidate_reps = false;
    bool ez_mmseqs_fmt = false;
    bool ez_keep_db = false;
    bool ez_keep_desc = false;
    bool ez_fast = false;
    bool ez_use_gpu = false;
    bool ez_no_progress = false;
    bool ez_no_edge_inherit = false;
    bool ez_no_dyn_setcover = false;
    bool ez_no_root_neg = false;
    bool ez_no_2d_key = false;
    bool ez_no_hub_tiers = false;
    bool ez_no_boundary_check = false;
    bool ez_force_64bit = false;
    bool ez_stream_sketch_rows = false;
    int ez_mpi_group_size = 0;
    int ez_mpi_shm_size = 0;
    bool ez_mpi_replicate_input = false;
    bool ez_mpi_sequence_rma = false;
    bool ez_mpi_sequence_packed = false;
    bool ez_bucket_rotate = false;
    bool ez_bucket_prune = false;
    bool ez_bucket_sync_profile = false;
    int ez_mpi_cache_mib = 4096;
    bool ez_mpi_prefetch = false;
    bool ez_mpi_push = false;
    bool ez_parallel_buckets = false;
    bool ez_bucket_on_demand = false;
    int ez_bucket_window_batches = 8;
    bool ez_bucket_overlap = false;
    bool ez_bucket_profile = false;
    bool ez_local_cc = false;
    int ez_cc_delta_mib = 0;
    bool ez_cache_profile = false;
    std::string ez_basin_weight = "members";
    bool ez_basin_profile = false;
    bool ez_basin_scalar_first = false;
    bool ez_basin_parallel_scan = false;
    uint32_t ez_mpi_mega_basin = 32768;
    bool ez_mpi_round_sync = false;
    bool ez_mpi_sharded_engine = false;
    bool ez_mpi_coordinator = false;
    bool ez_sharded_output = false;
    bool ez_force_mpi = false;
    std::string ez_checkpoint_dir;
    bool ez_resume = false;

    auto* sub_easy = app.add_subcommand("easy-cluster", "End-to-end FASTA/FASTA.gz/.aastore -> sketch -> cluster/dedup pipeline");
    ez_storage.add_to(*sub_easy);
    sub_easy->add_option("-i,--input", ez_in, "Input FASTA / FASTA.gz file OR prebuilt .aastore directory")->required();
    sub_easy->add_option("-o,--output", ez_out, "Output cluster TSV path (optional if --rep-fasta is set)");
    sub_easy->add_option("--rep-fasta", ez_rep_fasta, "Optional output FASTA path for non-redundant representative sequences");
    sub_easy->add_option("--tmp-dir", ez_tmp_dir, "Temporary directory if building .aastore from FASTA");
    sub_easy->add_option("-s,--similarity", ez_sim, "Target similarity in [0.40, 1.00] (default 0.90)");
    sub_easy->add_option("--cov", ez_cov, "Target alignment coverage in [0.10, 1.00] (default 0.80)");
    sub_easy->add_option("--cov-mode", ez_cov_mode, "Coverage mode: 0=bidirectional, 1=short, 2=rep")
        ->check(CLI::IsMember({0, 1, 2}));
    sub_easy->add_option(
        "--cluster-mode", ez_cluster_mode,
        "Clustering mode: 0=set-cover (default), 1=connected-component (fast coarse single-linkage, non-pairwise), 2=longest-first")
        ->check(CLI::IsMember({0, 1, 2}));
    sub_easy->add_option("--min-len", ez_min_len, "Minimum sequence length (default 11)");
    sub_easy->add_option("-k,--kmer-weight", ez_kmer_weight, "Override k-mer / spaced-seed weight 5..14 (0 = auto)");
    sub_easy->add_option("--alphabet-size", ez_alphabet_size, "Override alphabet classes: 12, 15, or 20 (0 = auto)");
    sub_easy->add_option("-m,--num-hashes", ez_m_override, "Override hash count M (0 = profile auto)");
    sub_easy->add_option("-r,--band-size", ez_r_override, "Hashes per band R (default 1)");
    sub_easy->add_option("--radix-bits", ez_radix_bits, "MSB radix partition bits 0..8 (0 = auto)");
    sub_easy->add_option("-b,--blacklist", ez_blacklist, "Optional high-frequency k-mer blacklist file");
    sub_easy->add_option("--memory-limit", ez_mem_gib, "OpenMP only: max sequence preload budget in GiB (default 32)");
    sub_easy->add_option("-t,--threads", ez_threads, "Number of worker threads per process (default 1)");
    sub_easy->add_flag("--no-edge-validate", ez_no_edge_val, "Disable per-round bad-edge breaking");
    ez_components.add_to(*sub_easy);
    ez_rounds.add_to(*sub_easy, true);
    sub_easy->add_flag("-f,--no-final-cluster", ez_no_final, "Disable Phase 4 intra-basin greedy refinement");
    sub_easy->add_flag("--no-cascade", ez_no_cascade, "Disable automatic micro-core cascade for s < 0.75");
    sub_easy->add_flag("--consolidate-reps", ez_consolidate_reps, "Run exhaustive sliding-window representative consolidation (for small dereplicated sparse sets)");
    sub_easy->add_flag("--mmseqs-tsv", ez_mmseqs_fmt, "Output `<rep>\\t<member>` order instead of `<member>\\t<rep>`");
    sub_easy->add_flag("--keep-db", ez_keep_db, "Keep generated .aastore directory when input is FASTA");
    sub_easy->add_flag("--keep-descriptions", ez_keep_desc, "Preserve FASTA header descriptions when writing --rep-fasta");
    sub_easy->add_flag("--fast", ez_fast, "Fast linear O(L) ungapped + 1-shift splice mode for s >= 0.85 (skips banded SW DP)");
    sub_easy->add_flag("--gpu", ez_use_gpu, "Use CUDA Multi-GPU batch Smith-Waterman edge validation");
    sub_easy->add_flag("--no-progress", ez_no_progress, "Disable runtime progress bars");
    sub_easy->add_flag("--no-edge-inherit", ez_no_edge_inherit, "Ablation: disable LSH verified-edge inheritance into FinalCluster");
    sub_easy->add_flag("--no-dynamic-setcover", ez_no_dyn_setcover, "Ablation: use static centrality First-Fit instead of sparse-graph dynamic Set-Cover");
    sub_easy->add_flag("--no-root-neg-cache", ez_no_root_neg, "Ablation: disable component root-pair negative cache");
    sub_easy->add_flag("--no-2d-keying", ez_no_2d_key, "Ablation: disable alternating half-shifted 2D length/position LSH keying");
    sub_easy->add_flag("--no-hub-tiers", ez_no_hub_tiers, "Ablation: disable 3-tier mega/hub/recent k-mer inverted index");
    sub_easy->add_flag("--no-boundary-check", ez_no_boundary_check, "Ablation: disable multi-hop cascade boundary re-homing");
    sub_easy->add_flag("--force-64bit", ez_force_64bit, "Force 64-bit SeqId64 execution engine even when sequence count < 4.29B");
    sub_easy->add_flag("--stream-sketch-rows", ez_stream_sketch_rows,
        "Stream eight sketch columns per block. MPI keeps blocks in memory. OpenMP can spill to disk.");
    sub_easy->add_option("--mpi-group-size", ez_mpi_group_size, "MPI 2D grid intra-group size hint (0 = auto)");
    sub_easy->add_option("--mpi-shm-size", ez_mpi_shm_size, "Max intra-node shared-memory group size (0 = auto hardware node)");
    sub_easy->add_flag("--mpi-replicate-input", ez_mpi_replicate_input,
        "Share one full packed sequence replica per node. Requires at least two MPI ranks, CPU, default CC "
        "and edge validation. Add --lsh-round-batch 2, 4, 8 or all to distribute rounds across ranks "
        "with one active round and -t threads per rank.");
    sub_easy->add_flag("--mpi-sequence-rma", ez_mpi_sequence_rma,
        "Keep packed input sharded and prefetch remote sequences via passive MPI RMA. "
        "Enables on-demand buckets and requires MPI_THREAD_MULTIPLE for cache misses.");
    sub_easy->add_flag("--mpi-sequence-packed", ez_mpi_sequence_packed,
        "Request batches of sequence IDs from shard owners and receive contiguous 5-bit replies. "
        "Enables on-demand buckets and requires MPI_THREAD_MULTIPLE. Excludes --mpi-sequence-rma.");
    sub_easy->add_flag("--mpi-bucket-rotate", ez_bucket_rotate,
        "Interleave LSH sequence requests across owners with a rank-dependent starting point. "
        "Requires --mpi-sequence-packed.");
    sub_easy->add_flag("--mpi-bucket-prune", ez_bucket_prune,
        "Apply bucket metadata checks and representative selection before packed sequence requests. "
        "Requires --mpi-sequence-packed.");
    sub_easy->add_flag("--mpi-bucket-sync-profile", ez_bucket_sync_profile,
        "Report per-rank LSH wave traffic and synchronization timings. Requires --mpi-bucket-profile.");
#ifdef YCLUST_HAS_MPI
    bool ez_static_buckets = false;
    sub_easy->add_flag("--mpi-static-buckets", ez_static_buckets,
        "Rebalance complete LSH buckets before sequence pulls in distributed CPU passes below 0.62.");
    bool ez_node_dp = false;
    sub_easy->add_flag("--mpi-node-dp", ez_node_dp,
        "Balance LSH alignments among MPI ranks in the same shared-memory group during distributed CPU clustering.");
#endif
    auto* cache_option = sub_easy->add_option("--mpi-cache-mib", ez_mpi_cache_mib,
        "Remote sequence cache per canonical MPI rank in MiB (default 4096, minimum 1). "
        "Remote blocks are fetched from resident sequence shards.")->check(CLI::PositiveNumber);
    sub_easy->add_flag("--mpi-prefetch", ez_mpi_prefetch,
        "Prefetch remote sequences from MPI owners (enabled by default for partitioned input).");
    sub_easy->add_flag("--mpi-push-sequences", ez_mpi_push,
        "Include remote 5-bit sequences in canonical MPI bucket transfers (extra partition memory).");
    sub_easy->add_flag("--mpi-parallel-buckets", ez_parallel_buckets,
        "Parallelize deterministic bucket preparation and packed sequence responses.");
    sub_easy->add_flag("--mpi-bucket-on-demand", ez_bucket_on_demand,
        "Fetch surviving remote bucket members using known lengths. Requires --mpi-prefetch and excludes --mpi-push-sequences.");
    auto* bucket_window_option = sub_easy->add_option("--mpi-bucket-window-batches", ez_bucket_window_batches,
        "Max compute batches per on-demand transfer window on a flat MPI grid (1 to 8, default 8).")
        ->check(CLI::Range(1, 8));
    sub_easy->add_flag("--mpi-bucket-overlap", ez_bucket_overlap,
        "Overlap remote sequence pulls with bucket verification on eligible windows. Requires --mpi-bucket-on-demand.");
    sub_easy->add_flag("--mpi-bucket-profile", ez_bucket_profile,
        "Report timing for on-demand bucket transfers and verification. Requires --mpi-bucket-on-demand.");
    sub_easy->add_flag("--mpi-local-cc", ez_local_cc,
        "Contract verified edges locally, propagate shared roots and push changed labels to subscribers.");
    sub_easy->add_option("--mpi-cc-delta-mib", ez_cc_delta_mib,
        "Maximum root-change payload replicated per rank at a CC round boundary in MiB "
        "(0 disables, index and temporary buffers extra).")->check(CLI::Range(0, 2047));
    sub_easy->add_flag("--mpi-cache-profile", ez_cache_profile,
        "Report sequence access, remote cache and communication counters by rank and stage.");
    auto* basin_option = sub_easy->add_option("--mpi-basin-weight", ez_basin_weight,
        "Whole-basin scheduling weight in distributed CC: members (default) or residues. "
        "MPI batched LSH rounds require members.")
        ->check(CLI::IsMember({"members", "residues"}));
    sub_easy->add_flag("--mpi-basin-profile", ez_basin_profile,
        "Report per-rank FinalCluster kernel work and timings for each pass of distributed CC.");
    sub_easy->add_flag("--mpi-basin-scalar-first", ez_basin_scalar_first,
        "Run long scalar alignments first within medium distributed SetCover batches.");
    sub_easy->add_flag("--mpi-basin-parallel-scan", ez_basin_parallel_scan,
        "Share read-only hub-index queries among threads in medium distributed SetCover basins.");
    sub_easy->add_option("--mpi-mega-basin", ez_mpi_mega_basin, "Hub-Canopy stripping threshold for --mpi-sharded-engine (default 32768)");
    sub_easy->add_flag("--mpi-round-sync", ez_mpi_round_sync, "Synchronize sharded LSH after each round (canonical mode already does this)");
    sub_easy->add_flag("--mpi-coordinator", ez_mpi_coordinator,
        "Reference mode: distribute LSH alignments only and run all graph work on rank 0.");
    sub_easy->add_flag("--mpi-sharded-engine", ez_mpi_sharded_engine,
        "Use the memory-distributed heuristic instead of CPU-equivalent clustering. Results may differ.");
    sub_easy->add_flag("--sharded-output", ez_sharded_output, "Write ordered shards per shared-memory domain (per rank for interleaved placement)");
    sub_easy->add_option("--checkpoint-dir", ez_checkpoint_dir, "Directory for MPI cascade pass checkpoints");
    sub_easy->add_flag("--resume", ez_resume, "Resume MPI cascade from latest completed pass in --checkpoint-dir");
    sub_easy->add_flag("--force-mpi", ez_force_mpi, "Force MPI distributed engine even when world_size == 1");

    CLI11_PARSE(app, argc, argv);

#ifdef YCLUST_HAS_MPI
    const bool multi_rank = mpi_session.world_size() > 1;
#else
    const bool multi_rank = false;
#endif

    if (*sub_makedb) {
#ifdef YCLUST_HAS_MPI
        const bool out_has_dist_ext =
            makedb_out.size() >= 13 &&
            makedb_out.compare(makedb_out.size() - 13, 13, ".dist_aastore") == 0;
        if (makedb_sharded || out_has_dist_ext || mpi_session.world_size() > 1) try {
            yclust::mpi::MpiGrid grid(MPI_COMM_WORLD);
            yclust::mpi::DistIngestOptions dopts{};
            dopts.threads = makedb_threads;
            dopts.keep_descriptions = makedb_keep_desc || !makedb_no_desc;
            dopts.load_names = true;
            const auto st = yclust::mpi::DistSeqStore::build_dist_aastore(
                grid, makedb_in, makedb_out, makedb_overwrite, dopts);
            if (grid.rank() == 0) {
                std::cerr << "[MPI makedb] Built sharded .dist_aastore (" << grid.size()
                          << " shards): " << makedb_out << "\n"
                          << "  Sequences    : " << st.global_sequences << "\n"
                          << "  Total AAs    : " << st.global_residues << "\n"
                          << "  Elapsed time : " << std::fixed << std::setprecision(3)
                          << st.ingest_seconds << " s\n";
            }
            return 0;
        } catch (const yclust::mpi::CollectiveValidationError& e) {
            if (mpi_session.world_rank() == 0) std::cerr << "[MPI makedb] " << e.what() << '\n';
            return 1;
        }
#endif
        const auto t0 = std::chrono::steady_clock::now();
        aastore::BuildOptions opts{};
        opts.threads = makedb_threads;
        opts.overwrite = makedb_overwrite;
        opts.write_names = true;
        opts.write_descriptions = makedb_keep_desc || !makedb_no_desc;

        const auto stats = yclust::build_aastore_from_fasta(makedb_in, makedb_out, opts);
        const double sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();

        std::cerr << "[makedb] Built RabbitAAStore database: " << makedb_out << "\n"
                  << "  Sequences    : " << stats.sequences << "\n"
                  << "  Total AAs    : " << stats.residues << "\n"
                  << "  Packed 5-bit : " << std::fixed << std::setprecision(2)
                  << (stats.packed_bytes / (1024.0 * 1024.0)) << " MiB\n"
                  << "  Name bytes   : " << (stats.name_bytes / (1024.0 * 1024.0)) << " MiB\n"
                  << "  Elapsed time : " << std::setprecision(3) << sec << " s\n";
        return 0;
    }

    if (*sub_info) {
        const auto mode = yclust::parse_coverage_mode(info_cov_mode);
        const auto prof = yclust::SimilarityProfile::from_similarity(info_sim, info_cov, mode);

        std::cout << "=== RabbitYClust v2.0 Runtime & Profile Diagnostics ===\n"
                  << "Compiled SIMD ISA    : " << yclust::simd::isa_name() << "\n"
                  << "Hardware BMI2 (PEXT) : " << (yclust::simd::compiled_has_bmi2() ? "Enabled" : "Fallback") << "\n"
                  << "Target Similarity    : " << prof.similarity << " (cov=" << prof.coverage
                  << ", cov_mode=" << static_cast<int>(prof.cov_mode) << ")\n"
                  << "Alphabet Size        : " << static_cast<int>(prof.alphabet_size) << " classes\n"
                  << "Seed Span / Weight   : " << static_cast<int>(prof.seed_span)
                  << " / " << static_cast<int>(prof.seed_weight) << "\n"
                  << "Streaming Hashes (M) : " << prof.num_hashes
                  << " (band R=" << prof.hashes_per_band << ")\n"
                  << "Banded Align Half-W  : " << prof.band_width << "\n"
                  << "Micro-Core Prepass   : " << (prof.enable_micro_core_prepass ? "ON (0.92)" : "OFF") << "\n";

        if (!info_db.empty()) {
            aastore::Store store(info_db);
            std::cout << "--- Database: " << info_db << " ---\n"
                      << "Sequences            : " << store.size() << "\n"
                      << "Total Residues       : " << store.total_residues() << "\n"
                      << "Packed Bytes         : " << store.packed_bytes() << "\n"
                      << "AAStore Decode Kernel: " << store.decode_kernel_name() << "\n";
        }
        return 0;
    }

    if (*sub_sketch) {
        const auto mode = yclust::parse_coverage_mode(sketch_cov_mode);
        const auto prof = yclust::SimilarityProfile::from_similarity(sketch_sim, sketch_cov, mode);

        yclust::SeqProviderOptions sp_opts{};
        sp_opts.memory_limit_bytes = static_cast<uint64_t>(std::max(0.0, sketch_mem_gib) * 1024.0 * 1024.0 * 1024.0);
        sp_opts.io_threads = sketch_threads;

        const auto t_open = std::chrono::steady_clock::now();
        yclust::SeqProvider provider(sketch_db, sp_opts);
        const double open_sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_open).count();

        yclust::KmerBlacklist blacklist;
        if (!sketch_blacklist.empty()) {
            const size_t n_bl = blacklist.load_from_file(sketch_blacklist, prof);
            std::cerr << "[sketch] Loaded " << n_bl << " blacklisted seeds from " << sketch_blacklist << "\n";
        }

        yclust::SketchBuildOptions sb_opts{};
        sb_opts.min_seq_len = sketch_min_len;
        sb_opts.num_hashes_override = sketch_m_override;
        sb_opts.threads = sketch_threads;
        sb_opts.blacklist = blacklist.empty() ? nullptr : &blacklist;
        sb_opts.show_progress = !sketch_no_progress;

        yclust::KHFSketcher sketcher(prof, sb_opts);
        yclust::SketchMatrix matrix;
        const auto stats = sketcher.build_all(provider, matrix);

        const auto t_write = std::chrono::steady_clock::now();
        yclust::SketchStoreIO::write_matrix(sketch_out, matrix);
        const double write_sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_write).count();

        const double residues_per_sec = (stats.elapsed_seconds > 0.0)
                                            ? (static_cast<double>(provider.total_residues()) / stats.elapsed_seconds)
                                            : 0.0;
        std::cerr << "[sketch] Completed columnar KHF MinHash sketching -> " << sketch_out << "\n"
                  << "  Sequences (valid/tot): " << stats.valid_sketched_sequences
                  << " / " << stats.total_sequences << " (short skipped: " << stats.skipped_short_sequences << ")\n"
                  << "  Hash columns (M)     : " << sketcher.num_hashes()
                  << " (alphabet=" << static_cast<int>(prof.alphabet_size)
                  << ", span=" << static_cast<int>(prof.seed_span)
                  << ", weight=" << static_cast<int>(prof.seed_weight) << ")\n"
                  << "  Open & Length Index  : " << std::fixed << std::setprecision(3) << open_sec << " s\n"
                  << "  SIMD Sketch Compute  : " << stats.elapsed_seconds << " s ("
                  << std::setprecision(1) << (residues_per_sec / 1e6) << " M aa/s)\n"
                  << "  Columnar Disk Write  : " << std::setprecision(3) << write_sec << " s\n";
        return 0;
    }

    if (*sub_cluster) {
        namespace fs = std::filesystem;
        if (cl_out.empty() && cl_rep_fasta.empty()) {
            std::cerr << "Error: Specify at least one of -o/--output or --rep-fasta\n";
            return 1;
        }
        const auto mode = yclust::parse_coverage_mode(cl_cov_mode);
        const auto cl_mode = yclust::parse_cluster_mode(cl_cluster_mode);
        omp_set_dynamic(0);
        cl_threads = std::clamp<size_t>(cl_threads, 1, omp_get_thread_limit());
        omp_set_num_threads(static_cast<int>(cl_threads));
        yclust::SeqProviderOptions sp_opts{};
        sp_opts.memory_limit_bytes = static_cast<uint64_t>(std::max(0.0, cl_mem_gib) * 1024.0 * 1024.0 * 1024.0);
        sp_opts.io_threads = cl_threads;
        std::error_code ec_nm;
        const uint64_t nm_bytes = fs::exists(fs::path(cl_db) / "names.bin", ec_nm)
                                      ? fs::file_size(fs::path(cl_db) / "names.bin", ec_nm)
                                      : 0ULL;
        sp_opts.preload_names = (nm_bytes > 0ULL && nm_bytes <= (1ULL << 30));

        yclust::PipelineOptions popts{};
        popts.similarity = cl_sim;
        popts.coverage = cl_cov;
        popts.cov_mode = mode;
        popts.cluster_mode = cl_mode;
        popts.max_rounds_override = cl_m_override;
        popts.hashes_per_band_override = cl_r_override;
        popts.radix_bits = cl_radix_bits;
        popts.threads = cl_threads;
        popts.memory_limit_bytes = sp_opts.memory_limit_bytes;
        popts.enable_edge_validation = !cl_no_edge_val;
        cl_components.apply(popts);
        popts.enable_final_clustering = !cl_no_final;
        popts.fast_mode = cl_fast;
        popts.use_gpu = cl_use_gpu;
        popts.show_progress = !cl_no_progress;
        popts.spill_dir = fs::path(cl_db).parent_path().string();
        popts.output_format = cl_mmseqs_fmt ? yclust::OutputFormat::MmseqsRepMember
                                            : yclust::OutputFormat::YClustMemberRep;
        if (!cl_rounds.apply(popts, multi_rank, *sub_cluster, cl_db)) return 1;

        cl_storage.configure(cl_db, popts, sp_opts);
        yclust::SeqProvider provider(cl_db, sp_opts);
        yclust::DualWidthIdBuffer rep_of;
        auto stats = yclust::ClusteringPipeline::run_from_sketch_file(provider, cl_sketch, popts, rep_of);
        stats.output_seconds = 0.0;
        if (!cl_out.empty()) {
            stats.output_seconds += yclust::ClusteringPipeline::write_cluster_tsv(
                provider, rep_of, cl_out, popts.output_format, cl_threads, popts.show_progress);
        }
        if (!cl_rep_fasta.empty()) {
            stats.output_seconds += yclust::ClusteringPipeline::write_rep_fasta(
                provider, rep_of, cl_rep_fasta, cl_threads, popts.show_progress);
        }

        std::cerr << "================ RabbitYClust v2 Summary ================\n"
                  << "Total Sequences      : " << stats.total_sequences
                  << " (" << (stats.used_64bit_ids ? "64-bit SeqId64" : "32-bit LocalSeqId")
                  << (stats.used_row_spill_sketch ? ", 0 B/seq RowSpill Sketch" : "") << ")\n"
                  << "Total Clusters       : " << stats.total_clusters << " (singletons: "
                  << stats.singleton_clusters << ", max_size: " << stats.largest_cluster_size << ")\n"
                  << "LSH Grouping Time    : " << std::fixed << std::setprecision(3) << stats.grouping_seconds
                  << " s (sort/scan: " << stats.lsh_sort_scan_seconds
                  << " s, filter: " << stats.edge_filter_seconds
                  << " s, SW align: " << stats.edge_align_seconds << " s)\n"
                  << "Final Cluster Time   : " << stats.final_cluster_seconds << " s\n"
                  << "Output Write Time    : " << stats.output_seconds << " s\n"
                  << "Basin Tail Dist      : basins=" << stats.non_singleton_basins
                  << ", P50=" << stats.basin_p50 << ", P90=" << stats.basin_p90
                  << ", P99=" << stats.basin_p99 << ", Max=" << stats.basin_max
                  << " (>1k: " << stats.basins_gt_1k << ", >10k: " << stats.basins_gt_10k
                  << ", >100k: " << stats.basins_gt_100k << ")\n"
                  << "=========================================================\n";
        return 0;
    }

    if (*sub_easy) {
        namespace fs = std::filesystem;
        if (ez_out.empty() && ez_rep_fasta.empty()) {
            std::cerr << "Error: Specify at least one of -o/--output or --rep-fasta\n";
            return 1;
        }
        const auto mode = yclust::parse_coverage_mode(ez_cov_mode);
        const auto cl_mode = yclust::parse_cluster_mode(ez_cluster_mode);

        // Keep algorithm parameters identical across CPU and MPI entry points.
        // Some work queues partition by the requested OpenMP team size.
        omp_set_dynamic(0);
        ez_threads = std::clamp<size_t>(ez_threads, 1, omp_get_thread_limit());
        omp_set_num_threads(static_cast<int>(ez_threads));
        yclust::PipelineOptions popts{};
        popts.similarity = ez_sim;
        popts.coverage = ez_cov;
        popts.cov_mode = mode;
        popts.cluster_mode = cl_mode;
        popts.min_seq_len = ez_min_len;
        popts.kmer_weight_override = static_cast<uint8_t>(ez_kmer_weight);
        popts.alphabet_override = static_cast<uint8_t>(ez_alphabet_size);
        popts.max_rounds_override = ez_m_override;
        popts.hashes_per_band_override = ez_r_override;
        popts.radix_bits = ez_radix_bits;
        popts.threads = ez_threads;
        popts.enable_edge_validation = !ez_no_edge_val;
        ez_components.apply(popts);
        popts.enable_final_clustering = !ez_no_final;
        popts.allow_micro_core_cascade = !ez_no_cascade;
        popts.enable_rep_consolidation = ez_consolidate_reps;
        popts.fast_mode = ez_fast;
        popts.use_gpu = ez_use_gpu;
        popts.show_progress = !ez_no_progress;
        popts.force_64bit_ids = ez_force_64bit;
        popts.stream_sketch_rows = ez_stream_sketch_rows;
        popts.spill_dir = ez_tmp_dir;
        popts.enable_lsh_edge_inheritance = !ez_no_edge_inherit;
        popts.enable_dynamic_graph_set_cover = !ez_no_dyn_setcover;
        popts.enable_root_neg_cache = !ez_no_root_neg;
        popts.enable_length_pos_keying = !ez_no_2d_key;
        popts.enable_hub_tier_index = !ez_no_hub_tiers;
        popts.enable_boundary_check = !ez_no_boundary_check;
        popts.blacklist_path = ez_blacklist;
        popts.output_format = ez_mmseqs_fmt ? yclust::OutputFormat::MmseqsRepMember
                                            : yclust::OutputFormat::YClustMemberRep;
        if (ez_mpi_sequence_rma && ez_mpi_sequence_packed) {
            std::cerr << "--mpi-sequence-packed excludes --mpi-sequence-rma.\n";
            return 1;
        }
        if (ez_bucket_rotate && !ez_mpi_sequence_packed) {
            std::cerr << "--mpi-bucket-rotate requires --mpi-sequence-packed.\n";
            return 1;
        }
        if (ez_bucket_prune && !ez_mpi_sequence_packed) {
            std::cerr << "--mpi-bucket-prune requires --mpi-sequence-packed.\n";
            return 1;
        }
        if (ez_bucket_sync_profile && !ez_bucket_profile) {
            std::cerr << "--mpi-bucket-sync-profile requires --mpi-bucket-profile.\n";
            return 1;
        }
        const bool sharded_sequences = ez_mpi_sequence_rma || ez_mpi_sequence_packed;
        if (sharded_sequences) {
            if (ez_mpi_replicate_input || ez_mpi_push) {
                std::cerr << (ez_mpi_sequence_packed ? "--mpi-sequence-packed" : "--mpi-sequence-rma")
                          << " excludes --mpi-replicate-input and --mpi-push-sequences.\n";
                return 1;
            }
            ez_bucket_on_demand = true;
            ez_mpi_prefetch = true;
        }
        if (ez_mpi_replicate_input) {
            if (ez_mpi_sharded_engine || ez_mpi_coordinator || ez_components.ordered || ez_no_edge_val ||
                ez_use_gpu || ez_stream_sketch_rows) {
                std::cerr << "--mpi-replicate-input excludes --mpi-sharded-engine, --mpi-coordinator, "
                             "--ordered-uf, --no-edge-validate, --gpu and --stream-sketch-rows.\n";
                return 1;
            }
            if (ez_mpi_round_sync || sub_easy->count("--mpi-mega-basin")) {
                std::cerr << "--mpi-replicate-input excludes --mpi-round-sync and --mpi-mega-basin.\n";
                return 1;
            }
            if (cache_option->count() || ez_cache_profile || ez_mpi_prefetch || ez_mpi_push ||
                ez_bucket_on_demand || bucket_window_option->count() || ez_bucket_overlap || ez_bucket_profile) {
                std::cerr << "--mpi-replicate-input excludes --mpi-cache-mib, --mpi-cache-profile, "
                             "--mpi-prefetch, --mpi-push-sequences, --mpi-bucket-on-demand "
                             "and its window, overlap and profiling options.\n";
                return 1;
            }
            if (ez_rounds.batch != "1" && (ez_parallel_buckets || sub_easy->count("--mpi-cc-delta-mib") ||
                                          ez_basin_weight == "residues")) {
                std::cerr << "MPI batched LSH rounds exclude --mpi-parallel-buckets, --mpi-cc-delta-mib "
                             "and --mpi-basin-weight residues.\n";
                return 1;
            }
        }
        if (!ez_rounds.apply(popts, multi_rank, *sub_easy, ez_in, ez_mpi_replicate_input)) return 1;
        const bool medium_options = ez_basin_scalar_first || ez_basin_parallel_scan;
        const bool basin_requested = basin_option->count() || ez_basin_profile || medium_options;
        if (medium_options && (!popts.enable_dynamic_graph_set_cover ||
            cl_mode != yclust::ClusterMode::SetCover || mode == yclust::CoverageMode::TargetShort)) {
            std::cerr << "Medium basin scheduling requires dynamic SetCover.\n";
            return 1;
        }
        const bool delta_requested = ez_cc_delta_mib > 0;
        if (ez_local_cc && (ez_mpi_sharded_engine || ez_mpi_coordinator || ez_components.ordered ||
                            ez_no_edge_val || delta_requested || ez_rounds.batch != "1" || ez_use_gpu)) {
            std::cerr << "--mpi-local-cc requires CPU distributed CC, edge validation, single-round "
                         "snapshots and no --mpi-cc-delta-mib.\n";
            return 1;
        }
        if (delta_requested && (ez_mpi_sharded_engine || ez_mpi_coordinator ||
                                ez_components.ordered || ez_no_edge_val)) {
            std::cerr << "--mpi-cc-delta-mib requires canonical distributed CC and edge validation.\n";
            return 1;
        }
        if (basin_requested && (ez_mpi_sharded_engine || ez_mpi_coordinator ||
                                ez_components.ordered || ez_no_edge_val || ez_no_final)) {
            std::cerr << "MPI basin options require canonical distributed CC, edge validation and FinalCluster.\n";
            return 1;
        }
        if (ez_mpi_push && (ez_mpi_sharded_engine || ez_mpi_coordinator || ez_components.ordered || ez_no_edge_val)) {
            std::cerr << "--mpi-push-sequences requires canonical distributed CC and edge validation.\n";
            return 1;
        }
        if (!ez_bucket_on_demand && (bucket_window_option->count() || ez_bucket_overlap || ez_bucket_profile)) {
            std::cerr << (ez_bucket_overlap ? "--mpi-bucket-overlap" :
                          ez_bucket_profile ? "--mpi-bucket-profile" : "--mpi-bucket-window-batches")
                      << " requires --mpi-bucket-on-demand.\n";
            return 1;
        }
        const bool bucket_options = ez_parallel_buckets || ez_bucket_on_demand;
        if (bucket_options && (ez_mpi_sharded_engine || ez_mpi_coordinator || ez_components.ordered || ez_no_edge_val)) {
            std::cerr << "MPI bucket options require canonical distributed CC and edge validation.\n";
            return 1;
        }
        if (ez_bucket_on_demand && (!ez_mpi_prefetch || ez_mpi_push)) {
            std::cerr << "--mpi-bucket-on-demand requires --mpi-prefetch and excludes --mpi-push-sequences.\n";
            return 1;
        }
        const bool mpi_cache_requested = cache_option->count() || ez_mpi_prefetch || ez_cache_profile || ez_mpi_push || bucket_options;
        if (mpi_cache_requested && ez_mpi_sharded_engine) {
            std::cerr << (ez_cache_profile ? "--mpi-cache-profile" :
                          ez_mpi_prefetch ? "--mpi-prefetch" : "--mpi-cache-mib")
                      << " applies only to canonical MPI clustering.\n";
            return 1;
        }
        if (ez_mpi_sharded_engine && (ez_components.ordered || ez_components.disable_limit)) {
            std::cerr << "--mpi-sharded-engine does not support --ordered-uf or --no-uf-root-length-limit.\n";
            return 1;
        }
        if (ez_mpi_coordinator && ez_mpi_sharded_engine) {
            std::cerr << "--mpi-coordinator and --mpi-sharded-engine select different algorithms.\n";
            return 1;
        }
        if ((!ez_checkpoint_dir.empty() || ez_resume) && !ez_mpi_sharded_engine) {
            std::cerr << "MPI cascade checkpoints require --mpi-sharded-engine.\n";
            return 1;
        }
#ifndef YCLUST_HAS_MPI
        if (ez_mpi_replicate_input || ez_mpi_coordinator || ez_mpi_sharded_engine || ez_force_mpi || ez_sharded_output ||
            mpi_cache_requested || basin_requested || delta_requested || ez_local_cc) {
            std::cerr << "This command requires a build with MPI enabled.\n";
            return 1;
        }
#endif
        const auto t_wall0 = std::chrono::steady_clock::now();

#ifdef YCLUST_HAS_MPI
        if (ez_mpi_replicate_input && !multi_rank) {
            std::cerr << "--mpi-replicate-input requires at least two MPI ranks.\n";
            return 1;
        }
        if (ez_local_cc && !multi_rank) {
            std::cerr << "--mpi-local-cc requires at least two MPI ranks.\n";
            return 1;
        }
        if (delta_requested && mpi_session.world_size() < 2) {
            std::cerr << "--mpi-cc-delta-mib requires at least two MPI ranks.\n";
            return 1;
        }
        if (basin_requested && mpi_session.world_size() < 2) {
            std::cerr << "MPI basin options require at least two MPI ranks.\n";
            return 1;
        }
        if (bucket_options && mpi_session.world_size() < 2) {
            std::cerr << "MPI bucket options require at least two MPI ranks.\n";
            return 1;
        }
        if ((ez_mpi_push || ez_cache_profile) && mpi_session.world_size() < 2) {
            std::cerr << (ez_mpi_push ? "--mpi-push-sequences" : "--mpi-cache-profile")
                      << " requires at least two MPI ranks.\n";
            return 1;
        }
        const bool run_mpi_easy =
            multi_rank || ez_mpi_replicate_input || ez_mpi_coordinator || ez_force_mpi || ez_sharded_output ||
            ez_mpi_sharded_engine || mpi_cache_requested ||
            (fs::is_directory(ez_in) && fs::exists(fs::path(ez_in) / "manifest.txt"));
        if (run_mpi_easy && sub_easy->count("--memory-limit")) {
            if (mpi_session.world_rank() == 0)
                std::cerr << "--memory-limit is only supported by OpenMP. Remove it for MPI. "
                             "MPI keeps sequence shards in memory.\n";
            return 1;
        }
        if (run_mpi_easy && ((!ez_storage.policy.empty() && ez_storage.policy != "auto") ||
                             sub_easy->count("--final-buffer-mib"))) {
            std::cerr << "--storage full/disk and --final-buffer-mib require the OpenMP path. "
                         "Distributed MPI uses its own sequence shards.\n";
            return 1;
        }
        if (run_mpi_easy) try {
            yclust::mpi::MpiGrid grid(MPI_COMM_WORLD, ez_mpi_group_size, ez_mpi_shm_size);
            yclust::mpi::DistIngestOptions ing_opts{};
            ing_opts.threads = ez_threads;
            ing_opts.publish_shm = !(ez_mpi_replicate_input && grid.num_nodes() > 1);
            // Defer FASTA / AAStore / DistAAStore sequence headers until output writing so LSH & FinalCluster
            // run with 0 B/seq header RAM across the cluster (streaming .gz loads headers in single pass).
            ing_opts.load_names = false;
            ing_opts.keep_descriptions = ez_keep_desc;
            ing_opts.verbose = !ez_no_progress;

            yclust::mpi::DistSeqStore store;
            const auto ing_st = store.open_or_ingest(grid, ez_in, ing_opts);
            if (grid.rank() == 0) {
                std::cerr << "[MPI easy-cluster] Ingested " << ing_st.global_sequences
                          << " sequences (" << ing_st.global_residues << " aa) across "
                          << grid.size() << " MPI ranks on " << grid.num_nodes() << " SMP node(s) ("
                          << grid.num_groups() << "x" << grid.min_lanes() << " grid) in "
                          << std::fixed << std::setprecision(3) << ing_st.ingest_seconds << " s\n"
                          << std::flush;
            }

            yclust::mpi::DistPipelineOptions dopts{};
            dopts.base = popts;
            dopts.base.verbose = (grid.rank() == 0);
            dopts.base.show_progress = popts.show_progress && grid.rank() == 0;
            dopts.sharded_engine = ez_mpi_sharded_engine;
            dopts.coordinator = ez_mpi_coordinator;
            dopts.replicate_input = ez_mpi_replicate_input;
            dopts.sequence_rma = sharded_sequences;
            dopts.sequence_packed = ez_mpi_sequence_packed;
            dopts.bucket_rotate = ez_bucket_rotate;
            dopts.bucket_prune = ez_bucket_prune;
            dopts.bucket_sync_profile = ez_bucket_sync_profile;
            dopts.node_dp = ez_node_dp;
            dopts.static_buckets = ez_static_buckets;
            dopts.sequence_cache_bytes = static_cast<uint64_t>(ez_mpi_cache_mib) << 20;
            dopts.prefetch_sequences = ez_mpi_prefetch;
            dopts.push_sequences = ez_mpi_push;
            dopts.parallel_buckets = ez_parallel_buckets;
            dopts.bucket_on_demand = ez_bucket_on_demand;
            dopts.bucket_window_batches = ez_bucket_window_batches;
            dopts.bucket_overlap = ez_bucket_overlap;
            dopts.bucket_profile = ez_bucket_profile;
            dopts.local_cc = ez_local_cc;
            dopts.cc_delta_bytes = static_cast<uint64_t>(ez_cc_delta_mib) << 20;
            dopts.cache_profile = ez_cache_profile;
            dopts.basin_by_residues = ez_basin_weight == "residues";
            dopts.basin_profile = ez_basin_profile;
            dopts.basin_scalar_first = ez_basin_scalar_first;
            dopts.basin_parallel_scan = ez_basin_parallel_scan;
            dopts.mpi_group_size = ez_mpi_group_size;
            dopts.mega_basin_threshold = ez_mpi_mega_basin;
            dopts.round_sync_lsh = ez_mpi_round_sync;
            // As with SeqProvider, preserve stored descriptions when opening an AAStore.
            dopts.keep_descriptions = ez_keep_desc ||
                (fs::is_directory(ez_in) && !fs::exists(fs::path(ez_in) / "manifest.txt"));
            dopts.sharded_output = ez_sharded_output;
            dopts.checkpoint_dir = ez_checkpoint_dir;
            dopts.resume = ez_resume;

            std::vector<yclust::GlobalSeqId> local_rep_of;
            auto stats = yclust::mpi::DistClusteringPipeline::run_end_to_end(
                grid, store, dopts, local_rep_of);
            stats.output_seconds = 0.0;
            if (!ez_out.empty()) {
                stats.output_seconds += yclust::mpi::DistClusteringPipeline::write_cluster_tsv(
                    grid, store, local_rep_of, ez_out, dopts.base.output_format,
                    ez_threads, ez_sharded_output);
            }
            if (!ez_rep_fasta.empty()) {
                stats.output_seconds += yclust::mpi::DistClusteringPipeline::write_rep_fasta(
                    grid, store, local_rep_of, ez_rep_fasta, ez_threads,
                    dopts.keep_descriptions, ez_sharded_output);
            }

            const double wall_sec =
                std::chrono::duration<double>(std::chrono::steady_clock::now() - t_wall0).count();
            if (grid.rank() == 0) {
                std::cerr << "============= RabbitYClust v2 MPI Summary (" << grid.size()
                          << " ranks x " << ez_threads << " threads) =============\n"
                          << "Total Sequences      : " << stats.total_sequences << " (64-bit GlobalSeqId)\n"
                          << "Total Clusters       : " << stats.total_clusters << " (singletons: "
                          << stats.singleton_clusters << ", max_size: " << stats.largest_cluster_size << ")\n"
                          << "SIMD Sketch Time     : " << std::fixed << std::setprecision(3) << stats.sketch_seconds << " s\n"
                          << (dopts.sharded_engine ? "LSH Superstep Time   : " : "LSH Grouping Time    : ")
                          << (dopts.sharded_engine ? stats.lsh_sort_scan_seconds + stats.edge_filter_seconds +
                              stats.edge_align_seconds + stats.grouping_seconds : stats.grouping_seconds)
                          << " s [Sort/Route=" << stats.lsh_sort_scan_seconds
                          << "s, Pull/Filter=" << stats.edge_filter_seconds
                          << "s, BandedSW=" << stats.edge_align_seconds;
                if (dopts.sharded_engine) std::cerr << "s, SV-UF=" << stats.grouping_seconds;
                std::cerr << "s]\n"
                          << "Final Cluster Time   : " << stats.final_cluster_seconds
                          << " s [BasinGreedy=" << stats.intra_basin_greedy_seconds
                          << "s, BoundaryCheck=" << stats.boundary_check_seconds << "s]\n"
                          << "POSIX Write Time     : " << stats.output_seconds << " s\n"
                          << "Total Wall Time      : " << wall_sec << " s\n"
                          << "Alignment Telemetry  : Rounds=" << stats.rounds_executed
                          << (stats.early_stopped ? " (early_stop)" : "")
                          << " | LSH_diag_ok=" << stats.lsh_ungapped_accepted
                          << ", LSH_diag_rej=" << stats.lsh_diag_rejected
                          << ", LSH_SW=" << stats.lsh_banded_dp_calls
                          << ", Greedy_SW=" << stats.greedy_banded_dp_calls << "\n";
                if (!dopts.sharded_engine) print_basin_summary(stats);
                std::cerr << "======================================================================\n";
            }
            return 0;
        } catch (const yclust::mpi::CollectiveValidationError& e) {
            if (mpi_session.world_rank() == 0) std::cerr << "[MPI easy-cluster] " << e.what() << '\n';
            return 1;
        } catch (const std::bad_alloc&) {
            std::fprintf(stderr, "[MPI easy-cluster] rank %d ran out of memory. Request more memory or nodes.\n",
                         mpi_session.world_rank());
            MPI_Abort(MPI_COMM_WORLD, 1);
            return 1;
        }
#endif
        popts.memory_limit_bytes = static_cast<uint64_t>(std::max(0.0, ez_mem_gib) * 1024.0 * 1024.0 * 1024.0);
        const bool input_is_db = fs::is_directory(ez_in);
        fs::path db_path = ez_in;
        bool created_temp_db = false;

        if (!input_is_db) {
            const fs::path ref_out = !ez_out.empty() ? fs::path(ez_out) : fs::path(ez_rep_fasta);
            const fs::path base_tmp = ez_tmp_dir.empty() ? ref_out.parent_path() : fs::path(ez_tmp_dir);
            db_path = (base_tmp.empty() ? fs::current_path() : base_tmp) /
                      (ref_out.filename().string() + ".tmp.aastore");
            aastore::BuildOptions bopts{};
            bopts.threads = ez_threads;
            bopts.overwrite = true;
            bopts.write_names = true;
            bopts.write_descriptions = ez_keep_desc;
            const auto t_db0 = std::chrono::steady_clock::now();
            const auto bstats = yclust::build_aastore_from_fasta(ez_in, db_path, bopts);
            const double db_sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_db0).count();
            std::cerr << "[easy-cluster] Built 5-bit AAStore (" << bstats.sequences << " seqs, "
                      << std::fixed << std::setprecision(1) << (bstats.packed_bytes / (1024.0 * 1024.0))
                      << " MiB) in " << std::setprecision(3) << db_sec << " s\n";
            created_temp_db = true;
        }

        yclust::SeqProviderOptions sp_opts{};
        sp_opts.memory_limit_bytes = popts.memory_limit_bytes;
        sp_opts.io_threads = ez_threads;
        ez_storage.configure(db_path, popts, sp_opts);
        std::error_code ec_nm;
        const uint64_t nm_bytes = fs::exists(db_path / "names.bin", ec_nm)
                                      ? fs::file_size(db_path / "names.bin", ec_nm)
                                      : 0ULL;
        sp_opts.preload_names = (nm_bytes > 0ULL && nm_bytes <= (1ULL << 30));

        yclust::SeqProvider provider(db_path, sp_opts);
        auto log_io = [&](const char* after) {
            if (!aastore::direct_io::enabled() && !std::getenv("YCLUST_AA_MODE")) return;
            const auto io = aastore::direct_io::snapshot();
            std::cerr << "[AA totals] after=" << after << " direct=" << aastore::direct_io::enabled()
                      << " resident=" << (provider.storage_mode() == aastore::StorageMode::FullMemory)
                      << " bytes=" << io.bytes << " calls=" << io.calls
                      << " active_ns=" << io.active_ns << " overlap_ns=" << io.overlap_ns << "\n";
        };
        log_io("open");

        if (popts.spill_dir.empty()) popts.spill_dir = db_path.parent_path().string();

        yclust::DualWidthIdBuffer rep_of;
        auto stats = yclust::ClusteringPipeline::run_end_to_end(provider, popts, rep_of);
        log_io("cluster");
        stats.output_seconds = 0.0;
        if (!ez_out.empty()) {
            stats.output_seconds += yclust::ClusteringPipeline::write_cluster_tsv(
                provider, rep_of, ez_out, popts.output_format, ez_threads, popts.show_progress);
        }
        if (!ez_rep_fasta.empty()) {
            stats.output_seconds += yclust::ClusteringPipeline::write_rep_fasta(
                provider, rep_of, ez_rep_fasta, ez_threads, popts.show_progress);
        }

        log_io("output");
        if (created_temp_db && !ez_keep_db) {
            fs::remove_all(db_path);
        }

        const double wall_sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_wall0).count();
        const double denom = std::max(1e-9, wall_sec);
        const double align_false_edge_sec =
            stats.edge_filter_seconds + stats.edge_align_seconds + stats.boundary_check_seconds;
        std::cerr << "================ RabbitYClust v2 Summary ================\n"
                  << "Total Sequences      : " << stats.total_sequences
                  << " (" << (stats.used_64bit_ids ? "64-bit SeqId64" : "32-bit LocalSeqId")
                  << (stats.used_row_spill_sketch ? ", 0 B/seq RowSpill Sketch" : "") << ")\n"
                  << "Total Clusters       : " << stats.total_clusters << " (singletons: "
                  << stats.singleton_clusters << ", max_size: " << stats.largest_cluster_size << ")\n"
                  << "SIMD Sketch Time     : " << std::fixed << std::setprecision(3) << stats.sketch_seconds
                  << " s (" << std::setprecision(1) << (100.0 * stats.sketch_seconds / denom) << "%)\n"
                  << "LSH Grouping Time    : " << std::setprecision(3) << stats.grouping_seconds
                  << " s (" << std::setprecision(1) << (100.0 * stats.grouping_seconds / denom) << "%)"
                  << " [Sort/Scan=" << std::setprecision(2) << stats.lsh_sort_scan_seconds
                  << "s, FalseEdgeFilter=" << stats.edge_filter_seconds
                  << "s, BandedSW=" << stats.edge_align_seconds << "s]\n"
                  << "Final Cluster Time   : " << std::setprecision(3) << stats.final_cluster_seconds
                  << " s (" << std::setprecision(1) << (100.0 * stats.final_cluster_seconds / denom) << "%)"
                  << " [IntraBasinGreedy=" << std::setprecision(2) << stats.intra_basin_greedy_seconds
                  << "s, BoundaryFalseEdgeCheck=" << stats.boundary_check_seconds << "s]\n"
                  << "Output Write Time    : " << std::setprecision(3) << stats.output_seconds
                  << " s (" << std::setprecision(1) << (100.0 * stats.output_seconds / denom) << "%)\n"
                  << "Total Wall Time      : " << std::setprecision(3) << wall_sec << " s\n"
                  << "--- False-Edge & Alignment Overhead ---\n"
                  << "Edge/Boundary Check  : " << std::setprecision(2) << align_false_edge_sec
                  << " s (" << std::setprecision(1) << (100.0 * align_false_edge_sec / denom) << "% of wall)"
                  << " | LSH_diag_rej=" << stats.lsh_diag_rejected
                  << ", LSH_SW=" << stats.lsh_banded_dp_calls
                  << " (rej=" << stats.lsh_banded_dp_rejected << ")"
                  << ", Greedy_SW=" << stats.greedy_banded_dp_calls
                  << ", Boundary_checked=" << stats.boundary_checked_members
                  << " (drifted=" << stats.boundary_drifted_members << ")\n";
        print_basin_summary(stats);
        std::cerr << "=========================================================\n";
        return 0;
    }

    return 0;
}
