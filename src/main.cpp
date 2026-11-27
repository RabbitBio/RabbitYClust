#include "aastore/store.hpp"
#include "CLI11.hpp"
#include "yclust/core/profile.hpp"
#include "yclust/core/simd.hpp"
#include "yclust/core/types.hpp"
#include "yclust/sketch/khf_sketcher.hpp"
#include "yclust/sketch/kmer_blacklist.hpp"
#include "yclust/store/seq_provider.hpp"
#include "yclust/store/sketch_store.hpp"

#include <chrono>
#include <filesystem>
#include <iomanip>
#include <iostream>
#include <string>
#include <thread>

int main(int argc, char* argv[]) {
    CLI::App app{"RabbitYClust v2.0.0 — Ultra-scalable high-sensitivity protein clustering"};
    app.require_subcommand(1);

    const size_t hw_threads = std::max<size_t>(1, std::thread::hardware_concurrency());

    // ---- Subcommand: makedb (RabbitAAStore 5-bit database builder) ----
    std::string makedb_in;
    std::string makedb_out;
    size_t makedb_threads = hw_threads;
    bool makedb_overwrite = false;
    bool makedb_no_desc = true;

    auto* sub_makedb = app.add_subcommand("makedb", "Build compact 5-bit RabbitAAStore database from FASTA");
    sub_makedb->add_option("-i,--input", makedb_in, "Input uncompressed FASTA file")->required();
    sub_makedb->add_option("-o,--output", makedb_out, "Output .aastore directory path")->required();
    sub_makedb->add_option("-t,--threads", makedb_threads, "Number of threads");
    sub_makedb->add_flag("--overwrite", makedb_overwrite, "Overwrite existing database directory");
    sub_makedb->add_flag("--no-descriptions", makedb_no_desc, "Omit FASTA header descriptions (default: true)");

    // ---- Subcommand: info (Inspect .aastore DB & compiled SIMD/Profile capabilities) ----
    std::string info_db;
    float info_sim = 0.90f;
    float info_cov = 0.80f;
    int info_cov_mode = 0;

    auto* sub_info = app.add_subcommand("info", "Inspect hardware SIMD capabilities, profile, and .aastore database");
    sub_info->add_option("-d,--db", info_db, "Optional .aastore database path to inspect");
    sub_info->add_option("-s,--similarity", info_sim, "Target sequence similarity in [0.50, 0.99]");
    sub_info->add_option("-c,--coverage", info_cov, "Target alignment coverage in [0.10, 1.00]");
    sub_info->add_option("--cov-mode", info_cov_mode, "Coverage mode: 0=bidirectional, 1=short, 2=rep");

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
    size_t sketch_threads = hw_threads;

    auto* sub_sketch = app.add_subcommand("sketch", "Generate columnar KHF MinHash sketches with anchor positions");
    sub_sketch->add_option("-i,--input,-d,--db", sketch_db, "Input .aastore database directory")->required();
    sub_sketch->add_option("-o,--output", sketch_out, "Output .sketch file path")->required();
    sub_sketch->add_option("-s,--similarity", sketch_sim, "Target similarity in [0.50, 0.99] (default 0.90)");
    sub_sketch->add_option("-c,--coverage", sketch_cov, "Target coverage in [0.10, 1.00] (default 0.80)");
    sub_sketch->add_option("--cov-mode", sketch_cov_mode, "Coverage mode: 0=bidirectional, 1=short, 2=rep");
    sub_sketch->add_option("-m,--num-hashes", sketch_m_override, "Override hash count M (0 = profile auto)");
    sub_sketch->add_option("--min-len", sketch_min_len, "Minimum sequence length (default 11)");
    sub_sketch->add_option("-b,--blacklist", sketch_blacklist, "Optional high-frequency k-mer blacklist file");
    sub_sketch->add_option("--memory-limit", sketch_mem_gib, "Max sequence preload budget in GiB (default 32)");
    sub_sketch->add_option("-t,--threads", sketch_threads, "Number of worker threads");

    // ---- Placeholders for Stage 2-3 subcommands ----
    auto* sub_cluster = app.add_subcommand("cluster", "Run percolation-controlled streaming LSH clustering");
    auto* sub_easy = app.add_subcommand("easy-cluster", "End-to-end FASTA -> makedb -> sketch -> cluster pipeline");

    CLI11_PARSE(app, argc, argv);

    if (*sub_makedb) {
        const auto t0 = std::chrono::steady_clock::now();
        aastore::BuildOptions opts{};
        opts.threads = makedb_threads;
        opts.overwrite = makedb_overwrite;
        opts.write_names = true;
        opts.write_descriptions = !makedb_no_desc;

        const auto stats = aastore::build_fasta(makedb_in, makedb_out, opts);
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
        const auto mode = static_cast<yclust::CoverageMode>(std::clamp(info_cov_mode, 0, 2));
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
        const auto mode = static_cast<yclust::CoverageMode>(std::clamp(sketch_cov_mode, 0, 2));
        const auto prof = yclust::SimilarityProfile::from_similarity(sketch_sim, sketch_cov, mode);

        yclust::SeqProviderOptions sp_opts{};
        sp_opts.memory_limit_bytes = static_cast<uint64_t>(std::max(0.0, sketch_mem_gib) * 1024.0 * 1024.0 * 1024.0);
        sp_opts.io_threads = sketch_threads;
        sp_opts.preload_names = false;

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

    if (*sub_cluster || *sub_easy) {
        std::cerr << "[RabbitYClust v2.0] Stage 1 sketching ready; cluster kernels land in Stages 2-3.\n";
        return 0;
    }

    return 0;
}
