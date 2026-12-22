#include "aastore/store.hpp"
#include "yclust/align/banded_align.hpp"
#include "yclust/align/diag_filter.hpp"
#include "yclust/align/dp_metrics.hpp"
#include "yclust/align/exact_sw.hpp"
#include "yclust/align/simd_banded_sw.hpp"
#include "yclust/cluster/edge_validator.hpp"
#include "yclust/cluster/greedy_clusterer.hpp"
#include "yclust/cluster/union_find.hpp"
#include "yclust/core/profile.hpp"
#include "yclust/engine/lsh_team.hpp"
#include "yclust/store/seq_provider.hpp"

#include <chrono>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <numeric>
#include <random>
#include <string>
#include <unordered_set>
#include <vector>

#define YCLUST_REQUIRE(cond)                                                               \
    do {                                                                                   \
        if (!(cond)) {                                                                     \
            std::cerr << "[FAIL] " << __FILE__ << ":" << __LINE__ << ": " #cond << "\n";   \
            std::abort();                                                                  \
        }                                                                                  \
    } while (0)

namespace {

std::string random_protein(size_t len, std::mt19937_64& rng) {
    constexpr const char* kAA = "ACDEFGHIKLMNPQRSTVWY";
    std::string s(len, 'A');
    for (size_t i = 0; i < len; ++i) {
        s[i] = kAA[rng() % 20];
    }
    return s;
}

std::string mutate_protein(const std::string& base, double mut_rate, int indel_len, std::mt19937_64& rng) {
    constexpr const char* kAA = "ACDEFGHIKLMNPQRSTVWY";
    std::string s = base;
    const size_t n_mut = static_cast<size_t>(static_cast<double>(s.size()) * mut_rate);
    std::vector<size_t> pos(s.size());
    std::iota(pos.begin(), pos.end(), 0);
    std::shuffle(pos.begin(), pos.end(), rng);
    for (size_t k = 0; k < n_mut && k < pos.size(); ++k) {
        const size_t p = pos[k];
        // Avoid mutating the conserved anchor motif [40..50)
        if (p >= 40 && p < 52) continue;
        char c = kAA[rng() % 20];
        if (c == s[p]) c = kAA[(rng() + 1) % 20];
        s[p] = c;
    }
    if (indel_len > 0 && s.size() > 120) {
        s.erase(100, static_cast<size_t>(indel_len));
    }
    return s;
}

void test_dp_metrics() {
    using yclust::align::DpMetrics;
    using yclust::align::detail::band_cells;
    constexpr auto mode = yclust::CoverageMode::Bidirectional;

    // Compare clipped areas with a literal matrix, including empty rows
    // and diagonals completely outside one side of the matrix.
    for (int d = -32; d <= 32; ++d) {
        for (const int w : {0, 8, 16}) {
            uint64_t cells = 0;
            for (int i = 0; i <= 23; ++i) {
                if (i) for (int j = 1; j <= 13; ++j) cells += std::abs(i - j - d) <= w;
                YCLUST_REQUIRE(band_cells(i, 13, d, w) == cells);
            }
        }
    }
    YCLUST_REQUIRE(band_cells(1000000, 1000000, 0, 65535) > UINT32_MAX);

    const std::string a(100, 'A'), w(100, 'W'), long_a(3001, 'A');
    const auto full = band_cells(100, 100, 0, 16);
    // For this gate 71 matches are required. The A/W pair cannot score
    // a match, so it retires after row 30 (only 70 remaining).
    const auto partial = band_cells(30, 100, 0, 16);
    yclust::ScratchArena arena;
    DpMetrics::start();
    YCLUST_REQUIRE(yclust::align::banded_smith_waterman(a, a, 0, 16, .9f, .8f, mode, arena).passed);
    YCLUST_REQUIRE(!yclust::align::banded_smith_waterman(a, w, 0, 16, .9f, .8f, mode, arena).passed);
    auto scalar = DpMetrics::stop();
    YCLUST_REQUIRE(scalar.scalar_pairs == 2 && scalar.estimated_cells == 2 * full);
    YCLUST_REQUIRE(scalar.scalar_cells == full + partial && scalar.simd_cells == 0);

    // The long A/W pair requires 2159 matches and retires at row 843.
    // Any speculative computation beyond that row counts only as issued work.
    const auto long_full = band_cells(3001, 3001, 0, 16);
    const auto long_partial = band_cells(843, 3001, 0, 16);
    const std::string long_w(3001, 'W');
    DpMetrics::start();
    YCLUST_REQUIRE(!yclust::align::banded_smith_waterman(
        long_a, long_w, 0, 16, .9f, .8f, mode, arena).passed);
    const auto rejected = DpMetrics::stop();
    YCLUST_REQUIRE(rejected.estimated_cells == long_full);
#if defined(__AVX2__) || defined(__AVX512F__)
    constexpr uint64_t long_packets = 1;
    YCLUST_REQUIRE(rejected.simd_cells == long_partial && !rejected.scalar_cells);
    YCLUST_REQUIRE(rejected.simd_issued >= long_partial);
#else
    constexpr uint64_t long_packets = 0;
    YCLUST_REQUIRE(rejected.scalar_cells == long_partial && !rejected.simd_cells);
#endif
    YCLUST_REQUIRE(rejected.packets == long_packets && rejected.simd_pairs == long_packets);
    YCLUST_REQUIRE(rejected.scalar_pairs == 1 - long_packets);

    // Two short lanes bypass screening. One retires early, the other runs
    // to row 100. The long and unbanded pairs run individually.
    std::vector<yclust::AlignPairTask> tasks{
        {0, 0, 0, 16}, {0, 1, 0, 16}, {2, 2, 0, 16}, {0, 0, 0, 0}, {0, 2, 0, 16}};
    const std::string_view seqs[] = {a, w, long_a};
    const auto views = [&](size_t i) {
        return std::make_pair(seqs[tasks[i].query_id], seqs[tasks[i].target_id]);
    };
    const auto run = [&](int threads) {
        std::vector<yclust::AlignPairResult> out(tasks.size());
        yclust::align::align_banded_batch_views_simd(tasks.data(), out.data(), tasks.size(),
            views, .9f, .8f, mode, yclust::FailSpanMode::None, threads);
        return out;
    };
    DpMetrics::start();
    const auto out = run(1);
    const auto mixed = DpMetrics::stop();
    YCLUST_REQUIRE(out[0].passed && !out[1].passed && out[2].passed && out[3].passed && !out[4].passed);
    constexpr uint64_t unbanded = 100 * 100;
    YCLUST_REQUIRE(mixed.estimated_cells == 2 * full + long_full + unbanded);
    YCLUST_REQUIRE(mixed.simd_cells + mixed.scalar_cells == full + partial + long_full + unbanded);
#if defined(__AVX2__) || defined(__AVX512BW__)
    constexpr uint64_t short_packets = 1;
    constexpr uint64_t short_issued = 100 * 33 * yclust::align::detail::kSimdPacketWidth;
#else
    constexpr uint64_t short_packets = 0, short_issued = 0;
#endif
    YCLUST_REQUIRE(mixed.packets == short_packets + long_packets);
    YCLUST_REQUIRE(mixed.simd_pairs == 2 * short_packets + long_packets);
    YCLUST_REQUIRE(mixed.scalar_pairs == 4 - mixed.simd_pairs);
    YCLUST_REQUIRE(mixed.simd_cells == short_packets * (full + partial) + long_packets * long_full);
    YCLUST_REQUIRE(mixed.simd_issued >= short_issued + long_packets * long_full);

    // Repeat sessions on the same workers. Prescreens and exact passes
    // each contribute one cell count per lane that enters the kernel.
    tasks.resize(256);
    for (uint32_t i = 0; i < tasks.size(); ++i) tasks[i] = {0, i % 2, 0, 16};
    const auto expected = run(4);
    for (int repeat = 0; repeat < 2; ++repeat) {
        DpMetrics::start();
        const auto measured = run(4);
        const auto counts = DpMetrics::stop();
        const auto executed = counts.simd_cells + counts.scalar_cells;
        YCLUST_REQUIRE(counts.estimated_cells == full * (counts.simd_pairs + counts.scalar_pairs));
        YCLUST_REQUIRE(executed > 0 && executed < counts.estimated_cells && counts.thread_seconds > 0);
#if defined(__AVX2__) || defined(__AVX512BW__)
        YCLUST_REQUIRE(counts.screen_pairs >= tasks.size() && counts.screen_cells > 0);
        YCLUST_REQUIRE(counts.screen_cells < executed && counts.simd_cells <= counts.simd_issued);
#endif
        for (size_t i = 0; i < tasks.size(); ++i) {
            YCLUST_REQUIRE(expected[i].passed == measured[i].passed && expected[i].score == measured[i].score);
        }
    }
    DpMetrics::start();
    const auto empty = DpMetrics::stop();
    YCLUST_REQUIRE(!empty.estimated_cells && !empty.packets && !empty.thread_seconds);
}

void test_lsh_team_size() {
    using yclust::detail::lsh_team_size;
    YCLUST_REQUIRE(lsh_team_size(1, 2000, true) == 1);
    YCLUST_REQUIRE(lsh_team_size(64, 1000000, true) == 64);
    YCLUST_REQUIRE(lsh_team_size(128, 1000000, false) == 128);
    YCLUST_REQUIRE(lsh_team_size(128, 1000000, true) == 64);
    YCLUST_REQUIRE(lsh_team_size(128, 64 * 16384 + 1, true) == 65);
    YCLUST_REQUIRE(lsh_team_size(128, 96 * 16384, true) == 96);
    YCLUST_REQUIRE(lsh_team_size(128, 128 * 16384, true) == 128);
    YCLUST_REQUIRE(lsh_team_size(128, UINT64_MAX, true) == 128);
    YCLUST_REQUIRE(!yclust::detail::spans_numa_nodes(1));
}

void require_same_alignment(const yclust::AlignPairResult& a, const yclust::AlignPairResult& b) {
    YCLUST_REQUIRE(a.passed == b.passed && a.identity == b.identity &&
                   a.score == b.score && a.matches == b.matches &&
                   a.aligned_cols == b.aligned_cols && a.escalated == b.escalated &&
                   a.q_aligned_span == b.q_aligned_span && a.t_aligned_span == b.t_aligned_span);
}

template<class IdT>
void test_scalar_first_layout() {
    using namespace yclust;
    constexpr IdT base = sizeof(IdT) == 8 ? static_cast<IdT>(1ULL << 33) : IdT{0};
    const std::string a(39, 'A'), w(39, 'W'), longer(42, 'A');
    const std::string long_a(align::detail::kSimdMaxLen + 1, 'A');
    const std::string_view seqs[] = {a, w, longer, long_a};
    enum class Batch { Simd, Individual, Mixed };
    const auto run = [&](Batch batch, size_t count, int threads, FailSpanMode mode) {
        std::vector<AlignPairTaskT<IdT>> tasks(count);
        for (size_t i = 0; i < count; ++i) {
            auto& t = tasks[i];
            t.query_id = base;
            t.target_id = base + static_cast<IdT>(i % 3);
            t.diag_hint = static_cast<int16_t>(static_cast<int>(i % 7) - 3);
            t.band_width = i % 2 ? 8 : 16;
            if (batch == Batch::Individual || (batch == Batch::Mixed && i % 17 == 16))
                t.band_width = i % 2 ? 0 : 193;  // Exact and wide-band scalar paths.
        }
        if (batch != Batch::Simd) {
            // Include a narrow band above the int16 length limit, both in
            // the middle and at the tail after the last packet.
            tasks[count / 2] = tasks.back() = {base + 3, base + 3, 0, 8};
        }
        if (batch == Batch::Mixed) tasks[1] = {base, base + 3, 0, 8};  // Coverage gate.
        const auto views = [&](size_t i) {
            return std::make_pair(seqs[tasks[i].query_id - base], seqs[tasks[i].target_id - base]);
        };
        std::vector<AlignPairResult> expected(count), actual(count);
        for (auto& r : actual) r.score = -1;  // Detect missed writes even for rejected tasks.
        constexpr auto cov = CoverageMode::Bidirectional;
        align::align_banded_batch_views_simd(tasks.data(), expected.data(), count, views,
                                            .90f, .80f, cov, mode, threads);
        align::BatchProfile profile;
        align::align_banded_batch_views_simd(tasks.data(), actual.data(), count, views,
                                            .90f, .80f, cov, mode, threads, nullptr, true, &profile);
        size_t expected_scalar = 0;
        for (const auto& task : tasks)
            expected_scalar += task.band_width == 0 || task.band_width > 192;
        if (batch != Batch::Simd && !align::detail::use_int32_sw(long_a.size(), long_a.size(), 8))
            expected_scalar += 2;
        YCLUST_REQUIRE(profile.scalar_tasks == expected_scalar);
        if (!expected_scalar) YCLUST_REQUIRE(profile.scalar_last == 0);
        YCLUST_REQUIRE(profile.parallel_batches == (threads > 1 ? 1u : 0u));
        YCLUST_REQUIRE(profile.scalar_last <= profile.parallel_batches);
        YCLUST_REQUIRE(profile.scalar_tail_s <= profile.tail_s);
        size_t passed = 0;
        for (size_t i = 0; i < count; ++i) {
            require_same_alignment(expected[i], actual[i]);
            passed += actual[i].passed;
        }
        YCLUST_REQUIRE(passed > 0 && passed < count);
        if (batch != Batch::Simd) YCLUST_REQUIRE(actual.back().passed);
    };
    run(Batch::Simd, 257, 4, FailSpanMode::None);
    run(Batch::Individual, 7, 4, FailSpanMode::None);
    run(Batch::Individual, 65, 4, FailSpanMode::None);
    run(Batch::Mixed, 7, 4, FailSpanMode::None);  // Two long pairs and no wide or unbanded tasks.
    run(Batch::Mixed, 37, 1, FailSpanMode::None);
    // The task classifier switches to parallel assembly at 4096 pairs.
    run(Batch::Mixed, 4095, 4, FailSpanMode::RootNegOnly);
    run(Batch::Mixed, 4096, 4, FailSpanMode::None);
    run(Batch::Mixed, 4101, 4, FailSpanMode::SlideRetry);
}

void test_lsh_packet_layout(const yclust::SeqProvider& provider) {
    // An incomplete last packet and a mix of passing and failing alignments.
    // The execution team changes but each result, including fail spans, must
    // still match the original four-thread layout at the same task index.
    std::vector<yclust::AlignPairTask> tasks;
    for (uint32_t i = 0; i < 3077; ++i)
        tasks.push_back({0, 1 + i % 799, static_cast<int16_t>(static_cast<int>(i % 5) - 2), 16});
    std::vector<yclust::AlignPairResult> ref(tasks.size()), small(tasks.size());
    using yclust::align::align_banded_batch_provider_simd;
    for (auto mode : {yclust::FailSpanMode::None, yclust::FailSpanMode::RootNegOnly}) {
        align_banded_batch_provider_simd(provider, tasks.data(), ref.data(), tasks.size(),
            .90f, .80f, yclust::CoverageMode::Bidirectional, mode, 4);
        align_banded_batch_provider_simd(provider, tasks.data(), small.data(), tasks.size(),
            .90f, .80f, yclust::CoverageMode::Bidirectional, mode, 2, 4);
        size_t passed = 0;
        for (size_t i = 0; i < tasks.size(); ++i) {
            passed += ref[i].passed;
            require_same_alignment(ref[i], small[i]);
        }
        YCLUST_REQUIRE(passed > 0 && passed < tasks.size());
    }
}

void test_root_negative_retry_layout() {
    // The narrow optimum spans 66 residues. A stronger off-diagonal
    // match spans only 22. Both fail, but only the latter records a
    // root negative. Test full packets, direct scalar tails and splits.
    using namespace yclust;
    const std::string q = std::string(22, 'W') + std::string(66, 'I') + std::string(22, 'A');
    std::string t(22, 'C');
    for (int i = 0; i < 22; ++i) t += "IVV";
    t += std::string(22, 'W');
    ScratchArena arena(1024 * 1024);
    const auto ref = align::banded_smith_waterman(
        q, t, 0, 36, .50f, .80f, CoverageMode::Bidirectional, arena, true);
    YCLUST_REQUIRE(!ref.passed && ref.escalated && ref.q_aligned_span == 22);
    for (size_t n : {1, 2, 3, 4, 16, 17, 32, 33, 64, 129}) {
        std::vector<AlignPairTask> tasks(n, {0, 1, 0, 36});
        std::vector<AlignPairResult> out(n);
        align::align_banded_batch_views_simd(tasks.data(), out.data(), n, [&](size_t) {
            return std::pair<std::string_view, std::string_view>{q, t};
        }, .50f, .80f, CoverageMode::Bidirectional, FailSpanMode::RootNegOnly, 2);
        for (const auto& r : out) {
            YCLUST_REQUIRE(!r.passed && r.escalated && r.score == ref.score);
            YCLUST_REQUIRE(r.identity == ref.identity && r.q_aligned_span == ref.q_aligned_span &&
                           r.t_aligned_span == ref.t_aligned_span);
        }
    }
}

void test_wait_free_union_find() {
    yclust::WaitFreeUnionFind uf(10000);
    #pragma omp parallel for schedule(dynamic, 64) num_threads(8)
    for (int i = 0; i < 9990; ++i) {
        if (i % 10 != 9) {
            uf.unite(static_cast<yclust::LocalSeqId>(i),
                     static_cast<yclust::LocalSeqId>(i + 1));
        }
    }
    uf.flatten_all(4);
    YCLUST_REQUIRE(uf.count_sets(4) == 1009);
    // Deterministic min-index root guarantee: group [0..9] MUST have root == 0!
    for (uint32_t k = 0; k < 10; ++k) {
        YCLUST_REQUIRE(uf.find(k) == 0u);
    }
}

// Stress-test the exact NR pathology where legacy libcc + EDLIB_MODE_HW hung:
// - 400 sequences of Subfamily A (~96% identical internally, 3aa indel)
// - 400 sequences of Paralog Subfamily B (~96% identical internally, ~81% identical to A -> MUST NOT MERGE at s=0.90!)
// - 10 multi-domain 1200-aa chimeras containing Subfamily A's 9-mer motif -> MUST NOT BRIDGE!
void test_paralog_bucket_and_greedy_clusterer() {
    namespace fs = std::filesystem;
    const fs::path tmp_fa = fs::temp_directory_path() / "yclust_stage2_paralog.fa";
    const fs::path tmp_db = fs::temp_directory_path() / "yclust_stage2_paralog.aastore";
    fs::remove_all(tmp_db);

    std::mt19937_64 rng(20261127);
    const std::string seed_A = random_protein(300, rng);
    std::string seed_B = mutate_protein(seed_A, 0.22, 0, rng);  // ~78-80% identical paralog
    // Force an identical conserved 9-mer motif at pos=40 so A, B, and chimeras all collide in one bucket!
    const std::string motif = seed_A.substr(40, 12);
    seed_B.replace(40, 12, motif);

    std::vector<std::string> all_seqs;
    // 0..399: Subfamily A
    all_seqs.push_back(seed_A);
    for (int i = 1; i < 400; ++i) {
        all_seqs.push_back(mutate_protein(seed_A, 0.04, (i % 5 == 0) ? 3 : 0, rng));
    }
    // 400..799: Paralog Subfamily B
    all_seqs.push_back(seed_B);
    for (int i = 1; i < 400; ++i) {
        all_seqs.push_back(mutate_protein(seed_B, 0.04, (i % 5 == 0) ? 2 : 0, rng));
    }
    // 800..809: Giant 1200-aa multi-domain chimeras embedding motif at pos=600
    for (int i = 0; i < 10; ++i) {
        std::string chimera = random_protein(1200, rng);
        chimera.replace(600, 12, motif);
        all_seqs.push_back(chimera);
    }

    {
        std::ofstream ofs(tmp_fa);
        for (size_t i = 0; i < all_seqs.size(); ++i) {
            ofs << ">s_" << i << "\n" << all_seqs[i] << "\n";
        }
    }

    aastore::BuildOptions bopts{};
    bopts.threads = 2;
    bopts.overwrite = true;
    aastore::build_fasta(tmp_fa, tmp_db, bopts);

    yclust::SeqProvider provider(tmp_db, yclust::SeqProviderOptions{64 * 1024 * 1024, 2, false});
    const auto prof90 = yclust::SimilarityProfile::from_similarity(0.90f, 0.80f);
    test_lsh_packet_layout(provider);

    // Construct the 810-item collision bucket
    std::vector<yclust::BucketItem> bucket(all_seqs.size());
    for (size_t i = 0; i < all_seqs.size(); ++i) {
        const uint16_t anchor_pos = (i < 800) ? 40 : 600;
        bucket[i] = yclust::BucketItem{
            static_cast<yclust::LocalSeqId>(i),
            static_cast<yclust::LocalSeqId>(i),  // Worst case Round 0: every sequence has distinct prior_root!
            provider.compact_length(static_cast<yclust::LocalSeqId>(i)),
            anchor_pos};
    }

    yclust::AnchorEdgeValidator validator(prof90, provider);
    yclust::EdgeValidatorWorkspace vws;
    std::vector<std::pair<yclust::LocalSeqId, yclust::LocalSeqId>> edges;

    // Preselecting before an AAStore read or an MPI fetch must preserve the
    // representative order, directed DP tasks and one set of bucket counters.
    {
        using namespace yclust;
        std::vector<VerifiedEdge> direct, prepared;
        std::vector<AlignPairTask> tasks, pending;
        const auto baseline = validator.collect_gpu_tasks(bucket.data(), bucket.size(), vws, direct, tasks);
        EdgeValidatorWorkspace staged;
        EdgeValidationStats first{};
        YCLUST_REQUIRE(validator.prepare_representatives(bucket.data(), bucket.size(), staged, first));
        const auto second = validator.collect_prepared_tasks(staged, prepared, pending);
        YCLUST_REQUIRE(first.buckets_seen == 1 && second.buckets_seen == 0);
        YCLUST_REQUIRE(baseline.pairs_banded_dp == second.pairs_banded_dp);
        YCLUST_REQUIRE(!direct.empty() && direct.size() == prepared.size());
        YCLUST_REQUIRE(!tasks.empty() && tasks.size() == pending.size());
        for (size_t i = 0; i < tasks.size(); ++i) {
            const auto& a = tasks[i];
            const auto& b = pending[i];
            YCLUST_REQUIRE(a.query_id == b.query_id && a.target_id == b.target_id &&
                           a.diag_hint == b.diag_hint && a.band_width == b.band_width);
        }
        for (size_t i = 0; i < direct.size(); ++i) {
            YCLUST_REQUIRE(direct[i].u == prepared[i].u && direct[i].v == prepared[i].v &&
                           direct[i].id_q15 == prepared[i].id_q15);
        }
        BucketItem rejected[] = {bucket.front(), bucket.back()};
        EdgeValidationStats skips{};
        YCLUST_REQUIRE(!validator.prepare_representatives(rejected, 2, staged, skips));
        rejected[1].prior_root = rejected[0].prior_root;
        YCLUST_REQUIRE(!validator.prepare_representatives(rejected, 2, staged, skips));
        YCLUST_REQUIRE(skips.buckets_seen == 2 && skips.buckets_meta_pruned == 1 &&
                       skips.buckets_same_root_skipped == 1);
    }

    const auto t0 = std::chrono::steady_clock::now();
    const auto vst = validator.validate_bucket(bucket.data(), bucket.size(), vws, edges);
    const double ms = std::chrono::duration<double, std::milli>(
        std::chrono::steady_clock::now() - t0).count();

    std::cout << "[Stage2] 810-seq paralog+chimera bucket validated in " << ms << " ms "
              << "(diag_accept=" << vst.pairs_diag_accepted
              << ", banded_dp=" << vst.pairs_banded_dp
              << ", edges=" << vst.validated_edges << ")\n";

    // Must NOT execute 400x400 = 160,000 DP alignments! Pivot condensation keeps DP calls tiny!
    YCLUST_REQUIRE(vst.pairs_banded_dp < 2500);

    yclust::WaitFreeUnionFind uf(all_seqs.size());
    for (const auto& [u, v] : edges) {
        uf.unite(u, v);
    }
    uf.flatten_all(1);

    // Verify Subfamily A [0..399] united together, Subfamily B [400..799] united together,
    // A and B NEVER merged together, and Chimeras [800..809] NEVER bridged into A or B!
    const uint32_t root_A = uf.find(0);
    const uint32_t root_B = uf.find(400);
    YCLUST_REQUIRE(root_A != root_B);
    for (uint32_t i = 0; i < 400; ++i) YCLUST_REQUIRE(uf.find(i) == root_A);
    for (uint32_t i = 400; i < 800; ++i) YCLUST_REQUIRE(uf.find(i) == root_B);
    for (uint32_t i = 800; i < 810; ++i) {
        YCLUST_REQUIRE(uf.find(i) != root_A);
        YCLUST_REQUIRE(uf.find(i) != root_B);
    }

    // Test LocalGreedyClusterer on the combined macro-group [0..799] -> must cleanly split back into 2 clusters!
    std::vector<yclust::LocalSeqId> mixed_group(800);
    std::iota(mixed_group.begin(), mixed_group.end(), 0u);
    yclust::LocalGreedyClusterer greedy(prof90, provider);
    yclust::GreedyClusterWorkspace gws;
    std::vector<std::pair<yclust::LocalSeqId, yclust::LocalSeqId>> assignments;
    const auto gst = greedy.cluster_group(mixed_group.data(), mixed_group.size(), gws, assignments);
    YCLUST_REQUIRE(gst.output_clusters == 2);
    YCLUST_REQUIRE(assignments.size() == 800);

    // Verify multi-thread collaborative giant-basin solver produces exact identical assignments!
    std::vector<std::pair<yclust::LocalSeqId, yclust::LocalSeqId>> assignments_par;
    const auto gst_par = greedy.cluster_group_parallel(
        mixed_group.data(), mixed_group.size(), 4, gws, assignments_par);
    YCLUST_REQUIRE(gst_par.output_clusters == 2);
    YCLUST_REQUIRE(assignments_par == assignments);

    // Also test micro-group path (size 20: 10 from A + 10 from B) -> must also output exact 2 clusters!
    std::vector<yclust::LocalSeqId> micro_group;
    for (uint32_t i = 0; i < 10; ++i) micro_group.push_back(i);
    for (uint32_t i = 400; i < 410; ++i) micro_group.push_back(i);
    assignments.clear();
    const auto gst_micro = greedy.cluster_group(micro_group.data(), micro_group.size(), gws, assignments);
    YCLUST_REQUIRE(gst_micro.output_clusters == 2);

    fs::remove(tmp_fa);
    fs::remove_all(tmp_db);
}

// Regression test for high-entropy `s=0.50` macro-basins where nearly every sequence becomes a
// distinct representative (>120,000 unique 7-mers vs old `count * 64 = 16,384` table size).
void test_high_entropy_macro_rehash() {
    namespace fs = std::filesystem;
    const fs::path tmp_fa = fs::temp_directory_path() / "yclust_stage2_rehash.fa";
    const fs::path tmp_db = fs::temp_directory_path() / "yclust_stage2_rehash.aastore";
    fs::remove_all(tmp_db);

    std::mt19937_64 rng(987654321ULL);
    constexpr size_t kNumDiverse = 250;
    {
        std::ofstream ofs(tmp_fa);
        for (size_t i = 0; i < kNumDiverse; ++i) {
            ofs << ">div_" << i << "\n" << random_protein(500, rng) << "\n";
        }
    }

    aastore::BuildOptions bopts{};
    bopts.threads = 2;
    bopts.overwrite = true;
    aastore::build_fasta(tmp_fa, tmp_db, bopts);

    yclust::SeqProvider provider(tmp_db, yclust::SeqProviderOptions{64 * 1024 * 1024, 2, false});
    const auto prof50 = yclust::SimilarityProfile::from_similarity(0.50f, 0.80f);
    yclust::LocalGreedyClusterer greedy50(prof50, provider);
    yclust::GreedyClusterWorkspace gws;

    std::vector<yclust::LocalSeqId> ids(kNumDiverse);
    std::iota(ids.begin(), ids.end(), 0u);
    std::vector<std::pair<yclust::LocalSeqId, yclust::LocalSeqId>> assignments;
    const auto gst = greedy50.cluster_group(ids.data(), ids.size(), gws, assignments);
    YCLUST_REQUIRE(gst.output_clusters == kNumDiverse);
    YCLUST_REQUIRE(assignments.size() == kNumDiverse);
    // Verify load-factor <= 0.50 invariant held!
    YCLUST_REQUIRE(gws.dirty_slots.size() * 2 < gws.index_table.size());

    fs::remove(tmp_fa);
    fs::remove_all(tmp_db);
}

// A wide range of lengths and repeated motifs create both admissible and
// inadmissible hits in each tier, including lists spanning several words.
template <class Id>
void test_compact_hub_lists(const yclust::SeqProvider& provider, bool tiers, float similarity,
                            yclust::CoverageMode coverage = yclust::CoverageMode::Bidirectional) {
    std::mt19937_64 rng(23069113);
    const auto base = random_protein(4300, rng);
    std::vector<std::string> rows;
    for (size_t i = 0; i < 384; ++i) {
        const size_t length = i < 3     ? 4200
                              : i < 9   ? 2073
                              : i < 18  ? 1051
                              : i < 130 ? 336
                              : i < 240 ? 256
                              : i < 320 ? 210
                                        : 145;
        auto row = mutate_protein(base.substr(0, length), 0.14, 0, rng);
        row.replace(12, 12, "VILPAACSTNQK");
        if (i % 29 == 0) row.replace(89, 12, "VILPAACSTNQK");
        if (i % 41 == 0) row[80] = 'X';
        if (i && !(i % 17) && rows.back().size() == length) row = rows.back();
        rows.push_back(std::move(row));
    }
    const auto p =
        yclust::SimilarityProfile::from_similarity(similarity, 0.80f, coverage, yclust::ClusterMode::SetCover);
    std::vector<Id> ids;
    std::vector<std::string_view> views;
    for (const auto& row : rows) {
        ids.push_back(Id((sizeof(Id) == 8 ? 1ull << 34 : 0) + views.size()));
        views.push_back(row);
    }
    using Graph = yclust::BasinGraphStateT<Id>;
    using Task = yclust::AlignPairTaskT<Id>;
    Graph graph[2];
    std::vector<Task> dp[2];
    std::vector<yclust::BasinGraphPendingRef> refs[2];
    bool compacted = false;
    // A real worker reuses the index across independent basins. Exercise
    // the reset from compact to ordinary heads as well as the first build.
    yclust::GreedyClusterWorkspaceT<Id> ws;
    for (int k : {1, 0}) {
        yclust::LocalGreedyClustererT<Id> worker(p, provider, nullptr, tiers, nullptr, 0, k != 0);
        worker.prepare_predecoded_basin_graph(ids.data(), views.data(), ids.size(), nullptr, 0, 5, 1, nullptr, ws,
                                              graph[k], dp[k], refs[k]);
        if (k)
            for (auto s : ws.dirty_slots) {
                const auto& b = ws.index_table[s];
                for (uint32_t head : {b.mega_head, b.hub_head, b.recent_head})
                    compacted |= head != UINT32_MAX && head >= (1u << 31);
            }
    }
    YCLUST_REQUIRE(compacted);
    YCLUST_REQUIRE(graph[0].ids == graph[1].ids);
    YCLUST_REQUIRE(graph[0].local_dp_calls == graph[1].local_dp_calls);
    YCLUST_REQUIRE(graph[0].slot_edges.size() == graph[1].slot_edges.size());
    for (size_t i = 0; i < graph[0].slot_edges.size(); ++i) {
        const auto& a = graph[0].slot_edges[i];
        const auto& b = graph[1].slot_edges[i];
        YCLUST_REQUIRE(a.u == b.u && a.v == b.v && a.id_q15 == b.id_q15);
    }
    YCLUST_REQUIRE(dp[0].size() == dp[1].size() && refs[0].size() == refs[1].size());
    YCLUST_REQUIRE(dp[0].size() == refs[0].size());
    for (size_t i = 0; i < dp[0].size(); ++i) {
        const auto& a = dp[0][i];
        const auto& b = dp[1][i];
        YCLUST_REQUIRE(a.query_id == b.query_id && a.target_id == b.target_id && a.diag_hint == b.diag_hint &&
                       a.band_width == b.band_width);
        YCLUST_REQUIRE(refs[0][i].u_slot == refs[1][i].u_slot && refs[0][i].v_slot == refs[1][i].v_slot);
    }
}

void test_sparse_graph_dynamic_setcover_and_root_neg_cache() {
    // 1. Verify RootPairNegCache saturation & 32-aa diagonal-bin isolation
    {
        yclust::RootPairNegCache rcache(12);
        YCLUST_REQUIRE(!rcache.is_saturated(10, 20, 0));
        for (uint8_t k = 0; k + 1 < yclust::RootPairNegCache::kDefaultThreshold; ++k) {
            if (k & 1u) {
                rcache.record_clear_reject(20, 10, -3);  // Reversed orientation, same canonical bin (`~0`)
            } else {
                rcache.record_clear_reject(10, 20, 2);
            }
            YCLUST_REQUIRE(!rcache.is_saturated(10, 20, 0));
        }
        rcache.record_clear_reject(10, 20, -5);
        YCLUST_REQUIRE(rcache.is_saturated(10, 20, 0));
        YCLUST_REQUIRE(rcache.is_saturated(20, 10, 0));
        // Off-diagonal tandem repeat at diag = -96 MUST remain unsaturated!
        YCLUST_REQUIRE(!rcache.is_saturated(10, 20, -96));
    }

    // 2. Verify Sparse-Graph Dynamic Set-Cover + Best-Identity (`id_q15`) Re-Homing + Star Fast-Path
    namespace fs = std::filesystem;
    const fs::path tmp_fa = fs::temp_directory_path() / "yclust_stage2_graph_sc.fa";
    const fs::path tmp_db = fs::temp_directory_path() / "yclust_stage2_graph_sc.aastore";
    fs::remove_all(tmp_db);

    std::mt19937_64 rng(20261130ULL);
    const std::string center_A = random_protein(320, rng);
    // `center_B` shares ~91% identity with `bridge` members, while `center_A` has ~98% identity with `bridge`!
    std::string center_B = mutate_protein(center_A, 0.08, 0, rng);

    std::vector<std::string> seqs;
    // 0: center_A (320 aa)
    seqs.push_back(center_A);
    // 1: center_B (320 aa, mutated further on C-half so A and B are ~85% identical -> distinct clusters at s=0.90!)
    for (size_t p = 160; p < 220; ++p) {
        center_B[p] = (center_A[p] == 'W') ? 'A' : 'W';
    }
    seqs.push_back(center_B);

    // 2..41: 40 pure A-members (~97% to A, ~79% to B)
    for (int i = 0; i < 40; ++i) {
        seqs.push_back(mutate_protein(center_A, 0.025, 0, rng));
    }
    // 42..81: 40 pure B-members (~97% to B, ~79% to A)
    for (int i = 0; i < 40; ++i) {
        seqs.push_back(mutate_protein(center_B, 0.025, 0, rng));
    }
    // 82: Bridge sequence (~98% to center_A on N-terminal 270 aa, ~91% to center_B? Let's make an explicit
    // 90-seq single-star test for `cluster_basin_graph_set_cover` + Best-Identity re-homing!)
    for (int i = 0; i < 10; ++i) {
        seqs.push_back(mutate_protein(center_A.substr(0, 275), 0.02, 0, rng));
    }

    {
        std::ofstream ofs(tmp_fa);
        for (size_t i = 0; i < seqs.size(); ++i) {
            ofs << ">g_" << i << "\n" << seqs[i] << "\n";
        }
    }

    aastore::BuildOptions bopts{};
    bopts.threads = 2;
    bopts.overwrite = true;
    aastore::build_fasta(tmp_fa, tmp_db, bopts);

    yclust::SeqProvider provider(tmp_db, yclust::SeqProviderOptions{32 * 1024 * 1024, 2, true});
    const auto prof90_sc = yclust::SimilarityProfile::from_similarity(
        0.90f, 0.80f, yclust::CoverageMode::Bidirectional, yclust::ClusterMode::SetCover);
    yclust::LocalGreedyClusterer greedy(prof90_sc, provider);
    yclust::GreedyClusterWorkspace gws;
    test_compact_hub_lists<yclust::LocalSeqId>(provider, true, 0.90f);
    test_compact_hub_lists<yclust::SeqId64>(provider, false, 0.90f);
    test_compact_hub_lists<yclust::LocalSeqId>(provider, true, 0.75f);
    test_compact_hub_lists<yclust::SeqId64>(provider, true, 0.90f, yclust::CoverageMode::QueryRep);

    // 2a. Verify 0-DP star fast-path on [0, 2, 3, 4, 5] using pre-verified seed edges
    {
        std::vector<yclust::LocalSeqId> star_ids = {0, 2, 3, 4, 5};
        std::vector<yclust::VerifiedEdge> seed_edges = {
            {0, 2, yclust::pack_identity_q15(0.97f), 0},
            {0, 3, yclust::pack_identity_q15(0.97f), 0},
            {0, 4, yclust::pack_identity_q15(0.97f), 0},
            {0, 5, yclust::pack_identity_q15(0.97f), 0},
        };
        std::vector<std::pair<yclust::LocalSeqId, yclust::LocalSeqId>> asgn;
        const bool ok = greedy.try_resolve_star_from_seed_edges(
            star_ids.data(), star_ids.size(), seed_edges.data(), seed_edges.size(), asgn);
        YCLUST_REQUIRE(ok);
        YCLUST_REQUIRE(asgn.size() == 5);
        for (const auto& [m, r] : asgn) YCLUST_REQUIRE(r == 0u);
    }

    // 2b. Verify `cluster_basin_graph_set_cover` cleanly separates A-cluster (51 seqs) and B-cluster (41 seqs) = 2 clusters!
    {
        std::vector<yclust::LocalSeqId> all_ids(seqs.size());
        std::iota(all_ids.begin(), all_ids.end(), 0u);
        std::vector<yclust::VerifiedEdge> partial_seeds = {
            {0, 2, yclust::pack_identity_q15(0.98f), 0},
            {1, 42, yclust::pack_identity_q15(0.98f), 0},
        };
        std::vector<std::pair<yclust::LocalSeqId, yclust::LocalSeqId>> asgn;
        const auto gst = greedy.cluster_basin_graph_set_cover(
            all_ids.data(), all_ids.size(), partial_seeds.data(), partial_seeds.size(),
            4, nullptr, nullptr, gws, asgn);
        YCLUST_REQUIRE(gst.output_clusters == 2);
        YCLUST_REQUIRE(asgn.size() == seqs.size());

        yclust::ScratchArena arena(2 * 1024 * 1024);
        for (const auto& [m, r] : asgn) {
            if (m != r) {
                const auto sw = yclust::align::exact_smith_waterman(
                    seqs[m], seqs[r], 0.90f, 0.80f, yclust::CoverageMode::Bidirectional, arena);
                YCLUST_REQUIRE(sw.passed);
            }
        }
    }

    fs::remove(tmp_fa);
    fs::remove_all(tmp_db);
}

void test_chained_multi_diag_prefilter_snr() {
    std::mt19937_64 rng(2026120199ULL);
    const auto prof50 = yclust::SimilarityProfile::from_similarity(0.50f, 0.80f);
    const auto prof70 = yclust::SimilarityProfile::from_similarity(0.70f, 0.80f);

    // 1. 200 random unrelated 350-aa pairs sharing an exact 8-mer LSH seed at pos=40 -> >=99% MUST be rejected!
    size_t false_passes = 0;
    for (int t = 0; t < 200; ++t) {
        std::string a = random_protein(350, rng);
        std::string b = random_protein(350, rng);
        b.replace(40, 8, a.substr(40, 8));
        const auto de = yclust::align::evaluate_anchor_diagonal(a, b, 0, prof50);
        if (de.decision != yclust::align::DiagDecision::Reject) ++false_passes;
    }
    std::cout << "[Stage2-DiagSNR] s=0.50 random+8mer false pass rate: " << false_passes << "/200\n";
    YCLUST_REQUIRE(false_passes <= 2);

    // 2. True s=0.50 homologs with multiple indels AND >36-aa wide internal insertion MUST pass (`NeedBandedDp`)!
    const std::string base = random_protein(350, rng);
    std::string hom_multi = mutate_protein(base, 0.44, 0, rng);  // ~56% identity
    hom_multi.erase(90, 5);
    hom_multi.insert(180, "GSGSGSG");
    hom_multi.erase(260, 4);
    const auto de_hom = yclust::align::evaluate_anchor_diagonal(hom_multi, base, 0, prof50);
    YCLUST_REQUIRE(de_hom.decision == yclust::align::DiagDecision::NeedBandedDp);

    std::string hom_wide70 = mutate_protein(base, 0.25, 0, rng);  // ~75% identity + 48-aa wide insertion
    hom_wide70.insert(170, "GSGSGSGSGSGSGSGSGSGSGSGSGSGSGSGSGSGSGSGSGSGSGSGS");
    const auto de_wide = yclust::align::evaluate_anchor_diagonal(hom_wide70, base, 0, prof70);
    YCLUST_REQUIRE(de_wide.decision == yclust::align::DiagDecision::NeedBandedDp);
}

}  // namespace

int main() {
    // Unmasked AVX2 and AVX-512 gathers also read padded query and target lanes.
    const auto& scores = yclust::align::detail::simd_blosum_tables().flat1024;
    static_assert(sizeof(scores) / sizeof(scores[0]) >= (1u << 10));
    YCLUST_REQUIRE(scores[(31u << 5) | 31u] == 0);
    test_dp_metrics();
    test_scalar_first_layout<uint32_t>();
    test_scalar_first_layout<uint64_t>();
    test_lsh_team_size();
    test_root_negative_retry_layout();
    test_wait_free_union_find();
    test_chained_multi_diag_prefilter_snr();
    test_paralog_bucket_and_greedy_clusterer();
    test_high_entropy_macro_rehash();
    test_sparse_graph_dynamic_setcover_and_root_neg_cache();
    std::cout << "[PASS] All Stage 2 WaitFreeUnionFind, AnchorEdgeValidator, and LocalGreedyClusterer tests passed!\n";
    return 0;
}
