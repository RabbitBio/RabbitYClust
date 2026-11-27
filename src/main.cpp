#include "aastore/store.hpp"
#include "CLI11.hpp"
#include "yclust/core/profile.hpp"
#include "yclust/core/simd.hpp"
#include "yclust/core/types.hpp"

#include <chrono>
#include <filesystem>
#include <iostream>
#include <string>
#include <thread>

int main(int argc, char* argv[]) {
    CLI::App app{"RabbitYClust v2.0.0 — Ultra-scalable high-sensitivity protein clustering"};
    app.require_subcommand(1);

    // ---- Subcommand: makedb (RabbitAAStore 5-bit database builder) ----
    std::string makedb_in;
    std::string makedb_out;
    size_t makedb_threads = std::max<size_t>(1, std::thread::hardware_concurrency());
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

    // ---- Placeholders for Stage 1-3 subcommands ----
    auto* sub_sketch = app.add_subcommand("sketch", "Generate columnar KHF MinHash sketches with anchor positions");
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
                  << "  Packed 5-bit : " << (stats.packed_bytes / (1024.0 * 1024.0)) << " MiB\n"
                  << "  Name bytes   : " << (stats.name_bytes / (1024.0 * 1024.0)) << " MiB\n"
                  << "  Elapsed time : " << sec << " s\n";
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

    if (*sub_sketch || *sub_cluster || *sub_easy) {
        std::cerr << "[RabbitYClust v2.0] Stage 0 skeleton initialized; "
                     "sketch/cluster kernels land in Stages 1-3.\n";
        return 0;
    }

    return 0;
}
