#include "aastore/store.hpp"
#include "yclust/core/arena.hpp"
#include "yclust/core/profile.hpp"
#include "yclust/sketch/khf_sketcher.hpp"
#include "yclust/sketch/kmer_blacklist.hpp"
#include "yclust/store/seq_provider.hpp"
#include "yclust/store/sketch_store.hpp"

#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

#define YCLUST_REQUIRE(cond)                                                               \
    do {                                                                                   \
        if (!(cond)) {                                                                     \
            std::cerr << "[FAIL] " << __FILE__ << ":" << __LINE__ << ": " #cond << "\n";   \
            std::abort();                                                                  \
        }                                                                                  \
    } while (0)

namespace {

void test_provider_sketcher_and_columnar_io() {
    namespace fs = std::filesystem;
    const fs::path tmp_fa = fs::temp_directory_path() / "yclust_stage1.fa";
    const fs::path tmp_db = fs::temp_directory_path() / "yclust_stage1.aastore";
    const fs::path tmp_sk = fs::temp_directory_path() / "yclust_stage1.sketch";
    const fs::path tmp_bl = fs::temp_directory_path() / "yclust_stage1.blacklist";
    fs::remove_all(tmp_db);

    const std::string base_seq =
        "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQFEVVHSLAKWKRQTLGQHDFSAGE";
    // Homolog with 2 mutations near the C-terminus (shares N-terminal & middle 9-mers at identical offsets!)
    std::string hom_seq = base_seq;
    hom_seq[hom_seq.size() - 3] = 'V';
    hom_seq[hom_seq.size() - 2] = 'L';

    {
        std::ofstream ofs(tmp_fa);
        ofs << ">seq0\n" << base_seq << "\n"
            << ">seq1\n" << hom_seq << "\n"
            << ">seq2_short\nACDEFG\n"
            << ">seq3_ambig\nXXXXXXXXXX" << base_seq.substr(10) << "\n";
    }
    {
        std::ofstream ofs(tmp_bl);
        ofs << "# blacklist test\n" << base_seq.substr(0, 8) << "\t99999\n";
    }

    aastore::BuildOptions bopts{};
    bopts.threads = 2;
    bopts.overwrite = true;
    aastore::build_fasta(tmp_fa, tmp_db, bopts);

    yclust::SeqProviderOptions sp_opts{};
    sp_opts.memory_limit_bytes = 64 * 1024 * 1024;
    sp_opts.io_threads = 2;
    yclust::SeqProvider provider(tmp_db, sp_opts);

    YCLUST_REQUIRE(provider.num_sequences() == 4);
    YCLUST_REQUIRE(provider.length(0) == base_seq.size());
    YCLUST_REQUIRE(provider.length(2) == 6);

    // Test zero-allocation arena fetch
    yclust::ScratchArena arena(65536);
    std::vector<aastore::SequenceId> id_scratch;
    const yclust::LocalSeqId req_ids[2] = {1, 0};
    std::string_view views[2];
    provider.fetch_into_arena(req_ids, 2, arena, views, id_scratch);
    YCLUST_REQUIRE(views[0] == hom_seq);
    YCLUST_REQUIRE(views[1] == base_seq);

    // Test KHFSketcher determinism (1 thread vs 4 threads) and homolog collision + pos16 accuracy!
    const auto prof90 = yclust::SimilarityProfile::from_similarity(0.90f, 0.80f);
    yclust::KmerBlacklist bl;
    YCLUST_REQUIRE(bl.load_from_file(tmp_bl.string(), prof90) == 1);

    yclust::SketchBuildOptions sb1{};
    sb1.min_seq_len = 11;
    sb1.threads = 1;
    sb1.blacklist = &bl;
    yclust::KHFSketcher sketcher1(prof90, sb1);

    yclust::SketchMatrix mat1;
    const auto st1 = sketcher1.build_all(provider, mat1);
    YCLUST_REQUIRE(st1.total_sequences == 4);
    YCLUST_REQUIRE(st1.skipped_short_sequences == 1);
    YCLUST_REQUIRE(st1.valid_sketched_sequences == 3);

    yclust::SketchBuildOptions sb4 = sb1;
    sb4.threads = 4;
    yclust::KHFSketcher sketcher4(prof90, sb4);
    yclust::SketchMatrix mat4;
    sketcher4.build_all(provider, mat4);

    int shared_cols = 0;
    for (uint32_t c = 0; c < sketcher1.num_hashes(); ++c) {
        for (size_t i = 0; i < 4; ++i) {
            YCLUST_REQUIRE(mat1.columns[c][i] == mat4.columns[c][i]);
        }
        // Short sequence #2 must be empty
        YCLUST_REQUIRE(mat1.columns[c][2].empty());
        // Blacklisted pos=0 9-mer must never be selected on seq0!
        YCLUST_REQUIRE(mat1.columns[c][0].pos16() != 0);

        if (mat1.columns[c][0].hash48() == mat1.columns[c][1].hash48()) {
            ++shared_cols;
            // Matching conserved k-mer on seq0 & seq1 is at the exact same offset -> diag = 0!
            YCLUST_REQUIRE(mat1.columns[c][0].pos16() == mat1.columns[c][1].pos16());
        }
    }
    YCLUST_REQUIRE(shared_cols >= 12);  // High-identity homologs collide on almost all 16 lanes!

    // Test columnar disk write & parallel pread round-trip
    yclust::SketchStoreIO::write_matrix(tmp_sk, mat1);
    const auto hdr = yclust::SketchStoreIO::read_header(tmp_sk);
    YCLUST_REQUIRE(hdr.num_sequences == 4);
    YCLUST_REQUIRE(hdr.num_hashes == sketcher1.num_hashes());

    std::vector<yclust::PackedSketch> col_buf(4);
    for (uint32_t c = 0; c < hdr.num_hashes; ++c) {
        yclust::SketchStoreIO::read_column(tmp_sk, c, col_buf.data(), 4, 2);
        for (size_t i = 0; i < 4; ++i) {
            YCLUST_REQUIRE(col_buf[i] == mat1.columns[c][i]);
        }
    }

    // Also test 0.50 reduced-alphabet spaced-seed sketching + Milestone-2 8-lane block-streaming parity!
    auto prof50 = yclust::SimilarityProfile::from_similarity(0.50f, 0.80f);
    prof50.configure_adaptive_schedule(32000000ULL, 3.501, true);  // 4x w=9 + 4x w=8 interleaved!
    yclust::KHFSketcher sketcher50(prof50, yclust::SketchBuildOptions{11, 0, 2, 42, nullptr});
    yclust::SketchMatrix mat50;
    sketcher50.build_all(provider, mat50);
    YCLUST_REQUIRE(mat50.header.num_hashes == 48);
    YCLUST_REQUIRE(!mat50.columns[0][0].empty());

    // Verify `sketch_sequence_block8` matches `sketch_sequence` on single-pattern 20-AA AND covers all 8 seed plans!
    yclust::PackedSketch blk8[8];
    for (uint32_t b = 0; b < sketcher1.num_hashes() / 8u; ++b) {
        YCLUST_REQUIRE(sketcher1.sketch_sequence_block8(base_seq, b, blk8));
        for (uint32_t l = 0; l < 8u; ++l) {
            YCLUST_REQUIRE(blk8[l] == mat1.columns[b * 8u + l][0]);
        }
    }
    for (uint32_t b = 0; b < sketcher50.num_hashes() / 8u; ++b) {
        YCLUST_REQUIRE(sketcher50.sketch_sequence_block8(base_seq, b, blk8));
        YCLUST_REQUIRE(sketcher50.sketch_sequence_block8(hom_seq, b, blk8));
        for (uint32_t l = 0; l < 8u; ++l) {
            YCLUST_REQUIRE(!blk8[l].empty());
        }
    }

    fs::remove(tmp_fa);
    fs::remove(tmp_bl);
    fs::remove(tmp_sk);
    fs::remove_all(tmp_db);
}

}  // namespace

int main() {
    test_provider_sketcher_and_columnar_io();
    std::cout << "[PASS] All Stage 1 SeqProvider, AVX-512+PEXT KHFSketcher, and SketchStoreIO tests passed!\n";
    return 0;
}
