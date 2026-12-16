#include "aastore/store.hpp"
#include "yclust/align/banded_align.hpp"
#include "yclust/align/cuda_aligner.hpp"
#include "yclust/align/diag_filter.hpp"
#include "yclust/align/exact_sw.hpp"
#include "yclust/align/simd_banded_sw.hpp"
#include "yclust/core/arena.hpp"
#include "yclust/core/profile.hpp"
#include "yclust/core/simd.hpp"
#include "yclust/core/types.hpp"
#include "yclust/engine/basin_executor.hpp"

#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <random>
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

void test_range_span_width() {
    const uint64_t start = uint64_t{1} << 36;
    const auto span = yclust::RangeSpan::checked(start, UINT32_MAX);
    YCLUST_REQUIRE(span.offset == start && span.length == UINT32_MAX);
    bool rejected = false;
    try {
        yclust::RangeSpan::checked(start, uint64_t{1} << 32);
    } catch (const std::length_error&) {
        rejected = true;
    }
    YCLUST_REQUIRE(rejected);
}

void test_types_and_packed_sketch() {
    using namespace yclust;
    const GlobalSeqId gid = make_global_id(42, 0x123456789ABULL);
    YCLUST_REQUIRE(shard_of(gid) == 42);
    YCLUST_REQUIRE(local_of(gid) == 0x123456789ABULL);

    // Verify ultra-scale 22-bit shard_id (> 65,535 up to 4,194,302 = kMaxGlobalShards - 1)
    // and 42-bit local_id (up to 4.40 trillion sequences per rank) never collide with kInvalidGlobalId!
    const ShardId hi_shard = kMaxGlobalShards - 1u;  // 4,194,302 (> 2.56M cores across 20k nodes!)
    const uint64_t hi_local = kGlobalLocalMask;
    const GlobalSeqId hi_gid = make_global_id(hi_shard, hi_local);
    YCLUST_REQUIRE(hi_gid != kInvalidGlobalId);
    YCLUST_REQUIRE(shard_of(hi_gid) == hi_shard);
    YCLUST_REQUIRE(local_of(hi_gid) == hi_local);

    const PackedSketch empty_sk{};
    YCLUST_REQUIRE(empty_sk.empty());

    const PackedSketch s1 = PackedSketch::pack(0x1122334455667788ULL, 128);
    const PackedSketch s2 = PackedSketch::pack(0x1122334455669999ULL, 300);
    YCLUST_REQUIRE(!s1.empty());
    YCLUST_REQUIRE(s1.hash48() == s2.hash48());
    YCLUST_REQUIRE(s1.pos16() == 128);
    YCLUST_REQUIRE(s2.pos16() == 300);
    YCLUST_REQUIRE(s1 < s2);  // Tie-broken by pos16!

    const PackedSketch long_sk = PackedSketch::pack(0xABCDEF0011223344ULL, 100000);
    YCLUST_REQUIRE(!long_sk.has_exact_pos());

    // Geometric overhang gate
    YCLUST_REQUIRE(pass_length_gate(100, 110, 0.80f, CoverageMode::Bidirectional));
    YCLUST_REQUIRE(!pass_length_gate(50, 200, 0.80f, CoverageMode::Bidirectional));
    // Anchor at N-terminus (pos=5) vs C-terminus (pos=490) on 500aa proteins cannot colinearly cover 80%!
    YCLUST_REQUIRE(!pass_geometric_overhang(500, 5, 500, 490, 0.80f, 50, CoverageMode::Bidirectional));
    // Anchor at matching positions (pos=120 vs pos=125) easily passes!
    YCLUST_REQUIRE(pass_geometric_overhang(500, 120, 500, 125, 0.80f, 50, CoverageMode::Bidirectional));
}

void test_arena() {
    yclust::ScratchArena arena(4096);
    arena.ensure_capacity(65536);
    const size_t cap_before = arena.capacity();

    double* p1 = arena.allocate<double>(128);
    YCLUST_REQUIRE(reinterpret_cast<uintptr_t>(p1) % 64 == 0);
    const size_t cp = arena.checkpoint();
    int* p2 = arena.allocate<int>(256);
    YCLUST_REQUIRE(reinterpret_cast<uintptr_t>(p2) % 64 == 0);

    arena.rewind(cp);
    YCLUST_REQUIRE(arena.used_bytes() == cp);
    arena.reset();
    YCLUST_REQUIRE(arena.used_bytes() == 0);
    YCLUST_REQUIRE(arena.capacity() == cap_before);  // Zero reallocation
}

void test_simd_seed_and_minhash() {
    using namespace yclust::simd;
    // Spaced seed 111011010111 (span=12, weight=9)
    const SeedExtractPlan plan = make_seed_extract_plan(0b111011010111u, 12);
    YCLUST_REQUIRE(plan.active_slots == 9);

    std::mt19937_64 rng(12345);
    for (int iter = 0; iter < 1000; ++iter) {
        const uint64_t win = rng() & ((1ULL << 60) - 1);
        const uint64_t code = extract_seed_code(win, plan);
        uint64_t ref = 0;
        for (uint8_t s = 0; s < plan.active_slots; ++s) {
            ref = (ref << 5) | ((win >> plan.slot_shifts[s]) & 0x1FULL);
        }
        YCLUST_REQUIRE(code == ref);
    }

    // Verify AVX-512 / Scalar update_minhash_block8 matches exact scalar reference
    alignas(64) uint64_t lanes[8];
    alignas(64) uint64_t ref_lanes[8];
    std::fill(std::begin(lanes), std::end(lanes), UINT64_MAX);
    std::fill(std::begin(ref_lanes), std::end(ref_lanes), UINT64_MAX);

    for (uint16_t pos = 0; pos < 200; ++pos) {
        const uint64_t kmer_code = rng();
        update_minhash_block8(kmer_code, pos, kDefaultLaneSeeds16, lanes);
        for (int i = 0; i < 8; ++i) {
            const uint64_t h = murmur3_fmix64(kmer_code, kDefaultLaneSeeds16[i]);
            const uint64_t packed = (h & 0xFFFFFFFFFFFF0000ULL) | static_cast<uint64_t>(pos);
            if (packed < ref_lanes[i]) ref_lanes[i] = packed;
        }
    }
    for (int i = 0; i < 8; ++i) {
        YCLUST_REQUIRE(lanes[i] == ref_lanes[i]);
    }
}

void test_profiles_and_exact_sw() {
    using namespace yclust;
    const auto p90 = SimilarityProfile::from_similarity(0.90f, 0.80f);
    YCLUST_REQUIRE(p90.alphabet_size == 20);
    YCLUST_REQUIRE(!p90.enable_micro_core_prepass);
    YCLUST_REQUIRE(p90.alphabet_lut[static_cast<unsigned char>('X')] == kInvalidResidue);

    const auto p50 = SimilarityProfile::from_similarity(0.50f, 0.80f);
    YCLUST_REQUIRE(p50.alphabet_size == 15);
    YCLUST_REQUIRE(p50.num_seed_patterns == 8);
    YCLUST_REQUIRE(p50.enable_micro_core_prepass);
    // Stereochemical equivalence checks: I == V, L == M, I != L, K == R, D == E
    YCLUST_REQUIRE(p50.alphabet_lut[static_cast<unsigned char>('I')] ==
                   p50.alphabet_lut[static_cast<unsigned char>('V')]);
    YCLUST_REQUIRE(p50.alphabet_lut[static_cast<unsigned char>('L')] ==
                   p50.alphabet_lut[static_cast<unsigned char>('M')]);
    YCLUST_REQUIRE(p50.alphabet_lut[static_cast<unsigned char>('I')] !=
                   p50.alphabet_lut[static_cast<unsigned char>('L')]);
    YCLUST_REQUIRE(p50.alphabet_lut[static_cast<unsigned char>('K')] ==
                   p50.alphabet_lut[static_cast<unsigned char>('R')]);
    YCLUST_REQUIRE(p50.alphabet_lut[static_cast<unsigned char>('D')] ==
                   p50.alphabet_lut[static_cast<unsigned char>('E')]);
    YCLUST_REQUIRE(p50.alphabet_lut[static_cast<unsigned char>('X')] == kInvalidResidue);

    ScratchArena arena(1024 * 1024);
    const std::string seq_a =
        "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQFEVVHSLAKWKRQTLGQHDFSAGE"
        "GLYTHMKALRPDEDRLSPLHSVYVDQWDWERVMGDGERQFSTLKSTVEAIWAGIKATEAAVSEEFGLAPFLPDQIHFVHSQELLSRYPDL"
        "DAKGRERAIAKDLGAVFLVGIGGKLSDGHRHDVRAPDYDDWSTPSELGHAGLNGDILVWNPVLEDAFELSSMGIRVDADTLKHQLALTGD"
        "EDRLELEWHQALLRGEMPQTIGGGIGQSRLTMLLLQLPHIGQVQAGVWPAAVRESVPSLL";
    // Mutate ~5% and introduce a 2-aa deletion -> ~94% identity
    std::string seq_b = seq_a;
    seq_b[20] = 'K';
    seq_b[55] = 'V';
    seq_b[110] = 'D';
    seq_b.erase(150, 2);

    const auto res_near = align::exact_smith_waterman(
        seq_a, seq_b, 0.90f, 0.80f, CoverageMode::Bidirectional, arena);
    YCLUST_REQUIRE(res_near.passed);
    YCLUST_REQUIRE(res_near.identity > 0.92f);

    const std::string unrelated = "GGGGGGGGPPPPPPPPCCCCCCCCWWWWWWWWHHHHHHHHNNNNNNNNQQQQQQQQ";
    const auto res_neg = align::exact_smith_waterman(
        seq_a, unrelated, 0.50f, 0.80f, CoverageMode::Bidirectional, arena);
    YCLUST_REQUIRE(!res_neg.passed);

#ifdef YCLUST_HAS_CUDA
    if (CudaBatchAligner::available_gpu_count() > 0) {
        std::vector<std::string> seqs = {seq_a, seq_b, unrelated};
        CudaBatchAligner gpu(seqs, 0.90f, 0.80f, CoverageMode::Bidirectional);
        std::vector<AlignPairTask> tasks = {
            AlignPairTask{0, 1, 0, 16},   // Banded SW positive pair (2-aa deletion)
            AlignPairTask{0, 2, 0, 16},   // Banded SW negative pair
            AlignPairTask{0, 1, 0, 0},    // Exact unbanded SW positive pair
            AlignPairTask{0, 2, 0, 0}     // Exact unbanded SW negative pair
        };
        std::vector<AlignPairResult> gres(tasks.size());
        gpu.align_batch(tasks.data(), gres.data(), tasks.size());

        const auto cpu_band_pos = align::banded_smith_waterman(
            seq_a, seq_b, 0, 16, 0.90f, 0.80f, CoverageMode::Bidirectional, arena);
        YCLUST_REQUIRE(gres[0].passed == cpu_band_pos.passed);
        YCLUST_REQUIRE(gres[0].score == cpu_band_pos.score);
        YCLUST_REQUIRE(gres[0].matches == cpu_band_pos.matches);
        YCLUST_REQUIRE(!gres[1].passed);

        YCLUST_REQUIRE(gres[2].passed == res_near.passed);
        YCLUST_REQUIRE(gres[2].score == res_near.score);
        YCLUST_REQUIRE(gres[2].matches == res_near.matches);
        YCLUST_REQUIRE(gres[2].aligned_cols == res_near.aligned_cols);
        YCLUST_REQUIRE(!gres[3].passed);

        // Verify `< 0.80` 2-Tier Adaptive Band Escalation parity (`48-aa` internal insertion > `bw=36`!):
        static constexpr const char* kAA20 = "ACDEFGHIKLMNPQRSTVWY";
        std::string base360;
        base360.reserve(360);
        uint64_t rng = 0x9E3779B97F4A7C15ULL;
        for (int i = 0; i < 360; ++i) {
            rng ^= rng << 13;
            rng ^= rng >> 7;
            rng ^= rng << 17;
            base360.push_back(kAA20[rng % 20]);
        }
        std::string ins408 = base360.substr(0, 180) +
                             "GSGSGSGSGSGSGSGSGSGSGSGSGSGSGSGSGSGSGSGSGSGSGSGS" +  // +48 aa > bw=36
                             base360.substr(180);
        std::vector<std::string> esc_seqs = {ins408, base360};
        CudaBatchAligner gpu70(esc_seqs, 0.70f, 0.80f, CoverageMode::Bidirectional);
        AlignPairTask esc_tasks[2] = {AlignPairTask{0, 1, 0, 36}, AlignPairTask{0, 1, 0, 128}};
        AlignPairResult esc_gres[2]{};
        gpu70.align_batch(esc_tasks, esc_gres, 2);
        const auto esc_cres = align::banded_smith_waterman(
            ins408, base360, 0, 36, 0.70f, 0.80f, CoverageMode::Bidirectional, arena);
        const auto dir_cres = align::banded_smith_waterman(
            ins408, base360, 0, 128, 0.70f, 0.80f, CoverageMode::Bidirectional, arena);
        YCLUST_REQUIRE(esc_cres.passed && esc_cres.escalated);
        YCLUST_REQUIRE(esc_gres[0].passed == esc_cres.passed && esc_gres[0].escalated);
        YCLUST_REQUIRE(esc_gres[0].score == esc_cres.score);
        YCLUST_REQUIRE(esc_gres[0].matches == esc_cres.matches);
        YCLUST_REQUIRE(esc_gres[1].passed == dir_cres.passed && !esc_gres[1].escalated);
        YCLUST_REQUIRE(esc_gres[1].score == dir_cres.score);
        YCLUST_REQUIRE(esc_gres[1].matches == dir_cres.matches);
        std::cout << "[Stage0-CUDA] Verified exact bit-for-bit parity (incl. <0.80 wide-band escalation) on "
                  << gpu.backend_name() << "!\n";
    }
#endif
}

void test_aastore_roundtrip() {
    namespace fs = std::filesystem;
    const fs::path tmp_fa = fs::temp_directory_path() / "yclust_stage0_test.fa";
    const fs::path tmp_db = fs::temp_directory_path() / "yclust_stage0_test.aastore";
    fs::remove_all(tmp_db);

    {
        std::ofstream ofs(tmp_fa);
        ofs << ">prot_0 desc0\nACDEFGHIKLMNPQRSTVWY\n"
            << ">prot_1 desc1\nMKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQ\n";
    }

    aastore::BuildOptions bopts{};
    bopts.threads = 1;
    bopts.overwrite = true;
    const auto stats = aastore::build_fasta(tmp_fa, tmp_db, bopts);
    YCLUST_REQUIRE(stats.sequences == 2);
    YCLUST_REQUIRE(stats.residues == 53);

    aastore::StoreOptions sopts{};
    sopts.preload_bytes = 1024 * 1024;
    aastore::Store store(tmp_db, sopts);
    YCLUST_REQUIRE(store.size() == 2);
    YCLUST_REQUIRE(store.sequence_length(0) == 20);
    YCLUST_REQUIRE(store.sequence_length(1) == 33);

    const auto batch = store.get({1, 0});
    YCLUST_REQUIRE(batch.view(0) == "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQ");
    YCLUST_REQUIRE(batch.view(1) == "ACDEFGHIKLMNPQRSTVWY");

#ifdef YCLUST_HAS_CUDA
    if (yclust::CudaBatchAligner::available_gpu_count() > 0) {
        yclust::SeqProvider prov(tmp_db, yclust::SeqProviderOptions{4 * 1024 * 1024, 1, false});
        yclust::CudaBatchAligner stream_gpu(
            prov, 0.90f, 0.80f, yclust::CoverageMode::Bidirectional, 0, /*force_streaming=*/true);
        YCLUST_REQUIRE(stream_gpu.is_streaming());
        std::vector<yclust::AlignPairTask> stasks = {
            yclust::AlignPairTask{0, 0, 0, 16},
            yclust::AlignPairTask{0, 1, 0, 16},
            yclust::AlignPairTask{1, 1, 0, 0}
        };
        std::vector<yclust::AlignPairResult> sres(stasks.size());
        stream_gpu.align_batch(stasks.data(), sres.data(), stasks.size());
        YCLUST_REQUIRE(sres[0].passed && sres[0].matches == 20);
        YCLUST_REQUIRE(!sres[1].passed);
        YCLUST_REQUIRE(sres[2].passed && sres[2].matches == 33);

        // Also verify `< 0.80` wide-band escalation in `CUDA-Streaming` mode:
        const fs::path esc_fa = fs::temp_directory_path() / "yclust_stage0_esc.fa";
        const fs::path esc_db = fs::temp_directory_path() / "yclust_stage0_esc.aastore";
        fs::remove_all(esc_db);
        static constexpr const char* kAA20 = "ACDEFGHIKLMNPQRSTVWY";
        std::string b360;
        b360.reserve(360);
        uint64_t rng = 0x9E3779B97F4A7C15ULL;
        for (int i = 0; i < 360; ++i) {
            rng ^= rng << 13;
            rng ^= rng >> 7;
            rng ^= rng << 17;
            b360.push_back(kAA20[rng % 20]);
        }
        const std::string i408 = b360.substr(0, 180) +
                                 "GSGSGSGSGSGSGSGSGSGSGSGSGSGSGSGSGSGSGSGSGSGSGSGS" +
                                 b360.substr(180);
        {
            std::ofstream ofs(esc_fa);
            ofs << ">s0\n" << i408 << "\n>s1\n" << b360 << "\n";
        }
        aastore::build_fasta(esc_fa, esc_db, bopts);
        yclust::SeqProvider eprov(esc_db, yclust::SeqProviderOptions{4 * 1024 * 1024, 1, false});
        yclust::CudaBatchAligner sgpu70(
            eprov, 0.70f, 0.80f, yclust::CoverageMode::Bidirectional, 0, /*force_streaming=*/true);
        yclust::AlignPairTask et[2] = {yclust::AlignPairTask{0, 1, 0, 36}, yclust::AlignPairTask{0, 1, 0, 128}};
        yclust::AlignPairResult er[2]{};
        sgpu70.align_batch(et, er, 2);
        yclust::ScratchArena earena(2 * 1024 * 1024);
        const auto esc_cres = yclust::align::banded_smith_waterman(
            i408, b360, 0, 36, 0.70f, 0.80f, yclust::CoverageMode::Bidirectional, earena);
        const auto dir_cres = yclust::align::banded_smith_waterman(
            i408, b360, 0, 128, 0.70f, 0.80f, yclust::CoverageMode::Bidirectional, earena);
        YCLUST_REQUIRE(esc_cres.passed && esc_cres.escalated);
        YCLUST_REQUIRE(er[0].passed == esc_cres.passed && er[0].escalated);
        YCLUST_REQUIRE(er[0].score == esc_cres.score);
        YCLUST_REQUIRE(er[0].matches == esc_cres.matches);
        YCLUST_REQUIRE(er[0].aligned_cols == esc_cres.aligned_cols);
        YCLUST_REQUIRE(er[1].passed == dir_cres.passed && !er[1].escalated);
        YCLUST_REQUIRE(er[1].score == dir_cres.score);
        YCLUST_REQUIRE(er[1].matches == dir_cres.matches);
        std::cout << "[Stage0-CUDA-Streaming] Verified exact bit-for-bit parity (matches="
                  << er[0].matches << ", score=" << er[0].score << ")!\n";
        fs::remove(esc_fa);
        fs::remove_all(esc_db);
    }
#endif

    fs::remove(tmp_fa);
    fs::remove_all(tmp_db);
}

void test_cpu_simd_banded_sw() {
    using namespace yclust;
    const auto& mat = blosum62_matrix();
    const auto& btabs = align::detail::simd_blosum_tables();
    for (int a = 0; a < 24; ++a) {
        for (int b = 0; b < 24; ++b) {
            const int u = (a < b) ? a : b;
            const int v = (a < b) ? b : a;
            const int r = (u < 12) ? u : (23 - u);
            const int c = (u < 12) ? (v + 1) : (23 - v);
            YCLUST_REQUIRE(btabs.sym384[(r << 5) | c] == mat.score[a][b]);
        }
    }

    static constexpr const char* kAlphabet = "ACDEFGHIKLMNPQRSTVWYBZXJOU*";
    std::mt19937_64 gen(20261201ULL);
    std::vector<std::string> seqs(96);
    for (size_t i = 0; i < 64; ++i) {
        const size_t len = 120 + (gen() % 320);
        seqs[i].resize(len);
        for (size_t p = 0; p < len; ++p) seqs[i][p] = kAlphabet[gen() % 26];
    }
    // Inject homologous pairs (with substitutions, small indels, and >36-aa wide indels)
    for (size_t i = 64; i < 96; ++i) {
        std::string s = seqs[i - 64];
        for (size_t p = 0; p < s.size(); p += 5) s[p] = kAlphabet[gen() % 20];
        if ((i % 4) == 0 && s.size() > 160) {
            s = s.substr(0, 80) + "GSGSGSGSGSGSGSGSGSGSGSGSGSGSGSGSGSGSGSGSGSGS" + s.substr(80);  // +44 aa
        } else if ((i % 4) == 1 && s.size() > 60) {
            s.erase(30, 5);
        }
        seqs[i] = std::move(s);
    }

    std::vector<AlignPairTask> tasks;
    std::vector<std::pair<size_t, size_t>> pairs;
    for (size_t rep = 0; rep < 6; ++rep) {
        for (size_t i = 64; i < 96; ++i) {
            tasks.push_back(AlignPairTask{0, 0, 0, 36});
            pairs.emplace_back(i, i - 64);
        }
    }
    // Also inject paralog pairs (~40%..68% identity) that trigger narrow-band escalation and fail wide-band!
    const size_t base_sz = seqs.size();
    for (size_t i = 0; i < 32; ++i) {
        std::string pseq = seqs[i];
        const size_t stride = 2 + (i % 3);  // ~50%..67% identity
        for (size_t p = 0; p < pseq.size(); p += stride) pseq[p] = kAlphabet[(p + i) % 27];
        seqs.push_back(std::move(pseq));
        for (size_t rep = 0; rep < 8; ++rep) {
            tasks.push_back(AlignPairTask{0, 0, static_cast<int16_t>((rep & 1) ? 4 : -4), 28});
            pairs.emplace_back(base_sz + i, i);
        }
    }
    for (size_t i = 0; i < 512; ++i) {
        const int16_t dh = static_cast<int16_t>(static_cast<int>(gen() % 121) - 60);
        tasks.push_back(AlignPairTask{0, 0, dh, static_cast<uint16_t>((i & 1) ? 36 : 16)});
        pairs.emplace_back(i % 64, (i * 7 + 13) % 64);
    }

    ScratchArena ref_arena(4 * 1024 * 1024);
    for (float sim : {0.90f, 0.70f, 0.50f}) {
        for (FailSpanMode fmode : {FailSpanMode::None, FailSpanMode::RootNegOnly, FailSpanMode::SlideRetry}) {
            std::vector<AlignPairResult> simd_res(tasks.size());
            align::align_banded_batch_views_simd(
                tasks.data(), simd_res.data(), tasks.size(),
                [&](size_t k) noexcept {
                    return std::pair<std::string_view, std::string_view>{
                        seqs[pairs[k].first], seqs[pairs[k].second]};
                },
                sim, 0.80f, CoverageMode::Bidirectional, fmode, 4);

            for (size_t k = 0; k < tasks.size(); ++k) {
                const auto& qv = seqs[pairs[k].first];
                const auto& tv = seqs[pairs[k].second];
                ref_arena.reset();
                const auto ref = align::banded_smith_waterman(
                    qv, tv, tasks[k].diag_hint, tasks[k].band_width,
                    sim, 0.80f, CoverageMode::Bidirectional, ref_arena,
                    /*preserve_fail_meta=*/true);
                YCLUST_REQUIRE(simd_res[k].passed == ref.passed);
                if (ref.passed) {
                    YCLUST_REQUIRE(simd_res[k].escalated == ref.escalated);
                    YCLUST_REQUIRE(simd_res[k].score == ref.score);
                    YCLUST_REQUIRE(simd_res[k].matches == ref.matches);
                    YCLUST_REQUIRE(simd_res[k].aligned_cols == ref.aligned_cols);
                    YCLUST_REQUIRE(simd_res[k].q_aligned_span == ref.q_aligned_span);
                    YCLUST_REQUIRE(simd_res[k].t_aligned_span == ref.t_aligned_span);
                } else if (fmode == FailSpanMode::SlideRetry && sim < 0.80f && tasks[k].band_width < 96) {
                    YCLUST_REQUIRE(simd_res[k].escalated == ref.escalated);
                    if (!ref.escalated) {
                        const float req_q = static_cast<float>(qv.size()) * 0.80f;
                        const bool ref_retry  = (static_cast<float>(ref.q_aligned_span) >= req_q / 3.0f) &&
                                                (ref.identity >= sim * 0.94f);
                        const bool simd_retry = (static_cast<float>(simd_res[k].q_aligned_span) >= req_q / 3.0f) &&
                                                (simd_res[k].identity >= sim * 0.94f);
                        YCLUST_REQUIRE(simd_retry == ref_retry);
                    }
                } else if (fmode == FailSpanMode::RootNegOnly) {
                    const float ql = static_cast<float>(std::max<size_t>(1, qv.size()));
                    const float tl = static_cast<float>(std::max<size_t>(1, tv.size()));
                    const float ref_mc  = std::min(ref.q_aligned_span / ql, ref.t_aligned_span / tl);
                    const float simd_mc = std::min(simd_res[k].q_aligned_span / ql, simd_res[k].t_aligned_span / tl);
                    const bool ref_rej  = (ref.identity < sim - 0.22f) || (ref_mc < 0.80f - 0.22f);
                    const bool simd_rej = (simd_res[k].identity < sim - 0.22f) || (simd_mc < 0.80f - 0.22f);
                    YCLUST_REQUIRE(simd_rej == ref_rej);
                }
            }
        }
    }
    std::cout << "[Stage0-CPU-SIMD] Verified exact 64-way epu8 + 32-way AVX-512 parity across s=0.90/0.70/0.50 & all FailSpanModes!\n";
}

void test_milestone1_continuous_schedule_and_spaced_seeds() {
    using namespace yclust;
    // 1. Verify w=10 (span=14) and w=11 (span=15) 15-AA spaced seeds have 8 distinct non-contiguous patterns
    //    and exact 4-bit rolling-window extraction parity!
    for (uint8_t w : {uint8_t{10}, uint8_t{11}, uint8_t{12}}) {
        auto prof = SimilarityProfile::from_similarity(0.70f, 0.80f);
        prof.apply_seed_override(w, 15);
        YCLUST_REQUIRE(prof.alphabet_size == 15);
        YCLUST_REQUIRE(prof.seed_weight == w);
        YCLUST_REQUIRE(prof.seed_span > w && prof.seed_span <= 16);
        YCLUST_REQUIRE(prof.num_seed_patterns == 8);
        YCLUST_REQUIRE(prof.seed_plan.bits_per_slot == 4);
        YCLUST_REQUIRE(prof.seed_plan.active_slots == w);
        for (int a = 0; a < 8; ++a) {
            YCLUST_REQUIRE(prof.block_seed_plans[a].active_slots == w);
            YCLUST_REQUIRE(prof.block_seed_plans[a].bits_per_slot == 4);
            for (int b = a + 1; b < 8; ++b) {
                YCLUST_REQUIRE(prof.block_seed_plans[a].pext_mask != prof.block_seed_plans[b].pext_mask);
            }
        }

        std::mt19937_64 rng(9900u + w);
        for (int iter = 0; iter < 500; ++iter) {
            uint64_t win = 0;
            for (uint8_t s = 0; s < prof.seed_span; ++s) {
                win = (win << 4) | (rng() % 15ULL);
            }
            for (int b = 0; b < 8; ++b) {
                const auto& pl = prof.block_seed_plans[b];
                const uint64_t code = simd::extract_seed_code(win, pl);
                uint64_t ref = 0;
                for (uint8_t s = 0; s < pl.active_slots; ++s) {
                    ref = (ref << 4) | ((win >> pl.slot_shifts[s]) & 0xFULL);
                }
                YCLUST_REQUIRE(code == ref);
            }
        }
    }

    // 2. Verify continuous adaptive schedule eliminates the 45M step cliff (e.g. 42.64M at s=0.70 selects w=9+8, NOT all w=8)
    {
        auto p_42m = SimilarityProfile::from_similarity(0.70f, 0.80f);
        p_42m.configure_adaptive_schedule(42640000ULL, 3.501, true);
        YCLUST_REQUIRE(p_42m.seed_weight >= 9);
        // Even/odd block interleaving: b=0 is w=9, b=1 is w=8!
        YCLUST_REQUIRE(p_42m.block_seed_plans[0].active_slots == 9);
        YCLUST_REQUIRE(p_42m.block_seed_plans[1].active_slots == 8);
    }

    // 3. Verify 0.75 <= s < 0.85 unlocks above k=9 at large scale (e.g. 250M..707M reaches k=10..11)
    {
        auto p_80_big = SimilarityProfile::from_similarity(0.80f, 0.80f);
        p_80_big.configure_adaptive_schedule(707000000ULL, 4.035, true);
        YCLUST_REQUIRE(p_80_big.seed_weight >= 11);
    }

    // 4. Verify smooth monotonic round scaling across 100K..10B (zero [0.5M, 2.5M] dip or <=5M step cliffs!)
    {
        const uint64_t scales[] = {
            100000ULL, 400000ULL, 1000000ULL, 3000000ULL, 6000000ULL, 12000000ULL, 50000000ULL, 10000000000ULL};
        uint32_t prev_m50 = 0;
        uint32_t prev_m90 = UINT32_MAX;
        for (uint64_t n : scales) {
            auto p50 = SimilarityProfile::from_similarity(0.50f, 0.80f);
            p50.configure_adaptive_schedule(n, 3.68, true);
            YCLUST_REQUIRE(p50.num_hashes >= prev_m50);
            prev_m50 = p50.num_hashes;

            auto p90 = SimilarityProfile::from_similarity(0.90f, 0.80f);
            p90.configure_adaptive_schedule(n, 4.05, true);
            YCLUST_REQUIRE(p90.num_hashes <= prev_m90);
            prev_m90 = p90.num_hashes;
        }
        auto p50_4m = SimilarityProfile::from_similarity(0.50f, 0.80f);
        p50_4m.configure_adaptive_schedule(4000000ULL, 3.68, true);
        YCLUST_REQUIRE(p50_4m.num_hashes > 28u && p50_4m.num_hashes < 48u);

        auto p90_4m = SimilarityProfile::from_similarity(0.90f, 0.80f);
        p90_4m.configure_adaptive_schedule(4000000ULL, 4.05, true);
        YCLUST_REQUIRE(p90_4m.num_hashes > 16u && p90_4m.num_hashes < 24u);
    }
    std::cout << "[Stage0-M1] Verified w=10/11/12 8-seed spaced templates & continuous collision-entropy schedule!\n";
}

void test_deep_twilight_s40_profile_and_ultrawide_diag_filter() {
    using namespace yclust;
    const auto p40 = SimilarityProfile::from_similarity(0.40f, 0.80f);
    YCLUST_REQUIRE(p40.alphabet_size == 12);
    YCLUST_REQUIRE(p40.band_width == 48);
    YCLUST_REQUIRE(std::abs(p40.max_indel_ratio - 0.42f) < 1e-6f);
    YCLUST_REQUIRE(p40.num_hashes == 48);
    YCLUST_REQUIRE(p40.num_seed_patterns == 8);
    YCLUST_REQUIRE(p40.enable_micro_core_prepass);
    // 12-AA biochemical equivalence checks: {I,L,V,M} unified, {S,T} unified, {N,Q} unified, X invalid
    YCLUST_REQUIRE(p40.alphabet_lut[static_cast<unsigned char>('I')] ==
                   p40.alphabet_lut[static_cast<unsigned char>('L')]);
    YCLUST_REQUIRE(p40.alphabet_lut[static_cast<unsigned char>('I')] ==
                   p40.alphabet_lut[static_cast<unsigned char>('V')]);
    YCLUST_REQUIRE(p40.alphabet_lut[static_cast<unsigned char>('I')] ==
                   p40.alphabet_lut[static_cast<unsigned char>('M')]);
    YCLUST_REQUIRE(p40.alphabet_lut[static_cast<unsigned char>('S')] ==
                   p40.alphabet_lut[static_cast<unsigned char>('T')]);
    YCLUST_REQUIRE(p40.alphabet_lut[static_cast<unsigned char>('N')] ==
                   p40.alphabet_lut[static_cast<unsigned char>('Q')]);
    YCLUST_REQUIRE(p40.alphabet_lut[static_cast<unsigned char>('X')] == kInvalidResidue);

    // Adaptive schedule at s=0.40 must keep 12-AA alphabet, unlock w=5 (5-of-7) on small sets (~4K),
    // interleave 6-of-9 + 5-of-7 on SCOP40-scale sets (~15K), and keep num_hashes a multiple of 8 (48 -> 56).
    auto p40_small = p40;
    p40_small.configure_adaptive_schedule(4000ULL, 2.96, true);
    YCLUST_REQUIRE(p40_small.alphabet_size == 12);
    YCLUST_REQUIRE(p40_small.seed_weight == 5);
    YCLUST_REQUIRE(p40_small.seed_span == 7);
    YCLUST_REQUIRE(p40_small.num_hashes == 48);

    auto p40_scop = p40;
    p40_scop.configure_adaptive_schedule(15000ULL, 2.96, true);
    YCLUST_REQUIRE(p40_scop.alphabet_size == 12);
    YCLUST_REQUIRE(p40_scop.block_seed_plans[0].active_slots == 6);
    YCLUST_REQUIRE(p40_scop.block_seed_plans[1].active_slots == 5);
    YCLUST_REQUIRE(p40_scop.num_hashes == 48);

    auto p40_10m = p40;
    p40_10m.configure_adaptive_schedule(4000000ULL, 2.96, true);
    YCLUST_REQUIRE(p40_10m.alphabet_size == 12);
    YCLUST_REQUIRE(p40_10m.num_hashes == 56);
    YCLUST_REQUIRE((p40_10m.num_hashes % 8u) == 0u);

    // Verify AVX-512 / scalar `count_equiv_matches_simd` exact parity across random mixed-case + invalid bytes
    std::mt19937_64 rng(2026040ULL);
    static constexpr const char* kTestChars = "ACDEFGHIKLMNPQRSTVWYacdefghiklmnpqrstvwyXBZJUO*-";
    for (size_t len : {size_t{1}, size_t{17}, size_t{63}, size_t{64}, size_t{191}, size_t{333}}) {
        std::string sa(len, 'A');
        std::string sb(len, 'A');
        uint32_t ref_eq = 0;
        for (size_t i = 0; i < len; ++i) {
            sa[i] = kTestChars[rng() % 48];
            sb[i] = kTestChars[rng() % 48];
            const uint8_t ca = p40.alphabet_lut[static_cast<unsigned char>(sa[i])];
            const uint8_t cb = p40.alphabet_lut[static_cast<unsigned char>(sb[i])];
            if (ca == cb && ca != kInvalidResidue) ++ref_eq;
        }
        YCLUST_REQUIRE(align::count_equiv_matches_simd(sa.data(), sb.data(), len, p40.alphabet_lut) == ref_eq);
    }

    // Verify 97-diagonal `kShiftsUltraWide[-48..+48]` 12-AA 1D chaining passes a ~43% homolog with a +42-aa
    // wide internal insertion (> 36 old band, <= 48 new band!) while rejecting unrelated random sequences!
    static constexpr const char* kAA20 = "ACDEFGHIKLMNPQRSTVWY";
    auto conservative_sub = [](char c) noexcept -> char {
        switch (c) {
            case 'I': return 'L'; case 'L': return 'V'; case 'V': return 'M'; case 'M': return 'I';
            case 'D': return 'E'; case 'E': return 'D'; case 'K': return 'R'; case 'R': return 'K';
            case 'F': return 'Y'; case 'Y': return 'F'; case 'S': return 'T'; case 'T': return 'S';
            case 'N': return 'Q'; case 'Q': return 'N';
            default:  return (c == 'A') ? 'G' : 'A';
        }
    };
    std::string anc(300, 'A');
    for (size_t i = 0; i < anc.size(); ++i) anc[i] = kAA20[rng() % 20];
    std::string hom = anc;
    for (size_t i = 0; i < hom.size(); ++i) {
        const size_t mod = i % 20;
        if (mod >= 10 && mod < 16) {
            hom[i] = conservative_sub(hom[i]);
        } else if (mod >= 16) {
            char r = kAA20[(i * 7 + 3) % 20];
            if (r == hom[i]) r = kAA20[(i * 7 + 4) % 20];
            hom[i] = r;
        }
    }
    std::string ins42(42, 'G');
    for (size_t i = 0; i < 42; ++i) ins42[i] = kAA20[(i * 5 + 1) % 20];
    const std::string hom_wide_indel = hom.substr(0, 150) + ins42 + hom.substr(150);

    ScratchArena arena(1024 * 1024);
    const auto ex_pos = align::exact_smith_waterman(
        hom_wide_indel, anc, 0.40f, 0.80f, CoverageMode::Bidirectional, arena);
    YCLUST_REQUIRE(ex_pos.passed && ex_pos.identity >= 0.40f && ex_pos.identity < 0.48f);

    const auto de_pos = align::evaluate_anchor_diagonal(hom_wide_indel, anc, 0, p40);
    YCLUST_REQUIRE(de_pos.decision == align::DiagDecision::NeedBandedDp);
    const auto bsw_pos = align::banded_smith_waterman(
        hom_wide_indel, anc, 0, p40.band_width, 0.40f, 0.80f, CoverageMode::Bidirectional, arena);
    YCLUST_REQUIRE(bsw_pos.passed);

    std::string neg_rand(300, 'A');
    for (size_t i = 0; i < neg_rand.size(); ++i) neg_rand[i] = kAA20[rng() % 20];
    const auto de_neg = align::evaluate_anchor_diagonal(neg_rand, anc, 0, p40);
    YCLUST_REQUIRE(de_neg.decision == align::DiagDecision::Reject);
    std::cout << "[Stage0-s40] Verified 12-AA profile, w=5..6 schedule, and 97-diagonal UltraWide 1D chain!\n";
}

}  // namespace

int main() {
    test_range_span_width();
    test_types_and_packed_sketch();
    test_arena();
    test_simd_seed_and_minhash();
    test_profiles_and_exact_sw();
    test_cpu_simd_banded_sw();
    test_milestone1_continuous_schedule_and_spaced_seeds();
    test_deep_twilight_s40_profile_and_ultrawide_diag_filter();
    test_aastore_roundtrip();
    std::cout << "[PASS] All Stage 0 core, SIMD (" << yclust::simd::isa_name()
              << "), RabbitAAStore, and Exact-SW tests passed!\n";
    return 0;
}
