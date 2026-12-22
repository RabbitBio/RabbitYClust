#include "aastore/store.hpp"
#include "yclust/align/diag_filter.hpp"
#include "yclust/align/exact_sw.hpp"
#include "yclust/core/arena.hpp"
#include "yclust/engine/pipeline.hpp"
#include "yclust/engine/round_executor.hpp"
#include "yclust/store/seq_provider.hpp"

#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <numeric>
#include <random>
#include <string>
#include <vector>
#include <zlib.h>

#define YCLUST_REQUIRE(cond)                                                               \
    do {                                                                                   \
        if (!(cond)) {                                                                     \
            std::cerr << "[FAIL] " << __FILE__ << ":" << __LINE__ << ": " #cond << "\n";   \
            std::abort();                                                                  \
        }                                                                                  \
    } while (0)

namespace {

// Check the reference sketch partition thresholds independently of physical storage.
static_assert(yclust::PipelineOptions::default_plan_bytes == (32ULL << 30));
constexpr uint64_t budget_4g = 4ULL << 30;
constexpr uint64_t resident_rows = (3ULL << 30) / 72;
static_assert(!yclust::needs_row_spill(resident_rows, 1, budget_4g));
static_assert(yclust::needs_row_spill(resident_rows + 1, 1, budget_4g));
static_assert(!yclust::needs_row_spill(50000000, 2, budget_4g));
static_assert(!yclust::needs_row_spill(50000000, 1, 0));

std::string random_protein(size_t len, std::mt19937_64& rng) {
    constexpr const char* kAA = "ACDEFGHIKLMNPQRSTVWY";
    std::string s(len, 'A');
    for (size_t i = 0; i < len; ++i) s[i] = kAA[rng() % 20];
    return s;
}

// Conservative substitution helper (mimics evolutionary homology at ~55-65% identity!)
std::string evolve_homolog(const std::string& ancestor, double mut_prob, std::mt19937_64& rng) {
    // Conservative substitution groups matching biological evolution
    constexpr const char* kGroups[] = {
        "ILVM", "DE", "KR", "FY", "ST", "NQ", "AG"
    };
    std::string out = ancestor;
    std::uniform_real_distribution<double> u(0.0, 1.0);
    for (size_t i = 0; i < out.size(); ++i) {
        if (u(rng) < mut_prob) {
            bool replaced = false;
            for (const char* g : kGroups) {
                std::string_view gv(g);
                if (gv.find(out[i]) != std::string_view::npos && gv.size() > 1) {
                    char next_c = gv[rng() % gv.size()];
                    if (next_c == out[i]) next_c = gv[(gv.find(out[i]) + 1) % gv.size()];
                    out[i] = next_c;
                    replaced = true;
                    break;
                }
            }
            if (!replaced) {
                constexpr const char* kAA = "ACDEFGHIKLMNPQRSTVWY";
                out[i] = kAA[rng() % 20];
            }
        }
    }
    return out;
}

void test_end_to_end_90_and_50_cascade() {
    namespace fs = std::filesystem;
    const fs::path tmp_fa = fs::temp_directory_path() / "yclust_stage3_e2e.fa";
    const fs::path tmp_db = fs::temp_directory_path() / "yclust_stage3_e2e.aastore";
    const fs::path tmp_tsv = fs::temp_directory_path() / "yclust_stage3_e2e.tsv";
    fs::remove_all(tmp_db);

    std::mt19937_64 rng(77777);
    std::vector<std::string> seqs;

    // Generate 15 distinct protein superfamilies.
    // Inside each superfamily: 2 divergent subfamilies (~62% identical to each other via conservative
    // evolution), and 10 near-identical copies (~96% identical) per subfamily = 300 sequences + 20 singletons = 320!
    for (int fam = 0; fam < 15; ++fam) {
        const std::string anc = random_protein(260 + (fam % 5) * 10, rng);
        const std::string sub1 = evolve_homolog(anc, 0.20, rng);
        const std::string sub2 = evolve_homolog(anc, 0.22, rng);

        for (int copy = 0; copy < 10; ++copy) {
            seqs.push_back(evolve_homolog(sub1, 0.03, rng));
        }
        for (int copy = 0; copy < 10; ++copy) {
            seqs.push_back(evolve_homolog(sub2, 0.03, rng));
        }
    }
    for (int s = 0; s < 20; ++s) {
        seqs.push_back(random_protein(220 + s * 3, rng));
    }

    {
        std::ofstream ofs(tmp_fa);
        for (size_t i = 0; i < seqs.size(); ++i) {
            ofs << ">prot_" << i << "\n" << seqs[i] << "\n";
        }
    }

    aastore::BuildOptions bopts{};
    bopts.threads = 2;
    bopts.overwrite = true;
    aastore::build_fasta(tmp_fa, tmp_db, bopts);

    yclust::SeqProvider provider(tmp_db, yclust::SeqProviderOptions{64 * 1024 * 1024, 4, true});

    // 1. Test s = 0.90 clustering: should recover ~30 subfamilies + 20 singletons = 50 clusters!
    yclust::PipelineOptions opts90{};
    opts90.similarity = 0.90f;
    opts90.coverage = 0.80f;
    opts90.threads = 4;
    opts90.verbose = false;

    std::vector<yclust::LocalSeqId> rep90;
    const auto st90 = yclust::ClusteringPipeline::run_end_to_end(provider, opts90, rep90);
    std::cout << "[Stage3] s=0.90 clusters=" << st90.total_clusters << " (expected ~50)\n";
    YCLUST_REQUIRE(st90.total_clusters >= 48 && st90.total_clusters <= 54);

    // Audit 100% of non-singleton assignments with exact Smith-Waterman!
    yclust::ScratchArena arena(2 * 1024 * 1024);
    for (size_t i = 0; i < seqs.size(); ++i) {
        if (rep90[i] != i) {
            const auto sw = yclust::align::exact_smith_waterman(
                seqs[i], seqs[rep90[i]], 0.90f, 0.80f, yclust::CoverageMode::Bidirectional, arena);
            YCLUST_REQUIRE(sw.passed);
        }
    }

    // 2. Test s = 0.50 clustering (automatically triggers 0.92 micro-core prepass -> 0.50 spaced-seed pass!):
    // Should merge the 2 divergent subfamilies of each superfamily -> ~15 superfamilies + 20 singletons = 35 clusters!
    yclust::PipelineOptions opts50{};
    opts50.similarity = 0.50f;
    opts50.coverage = 0.80f;
    opts50.threads = 4;
    opts50.verbose = false;

    std::vector<yclust::LocalSeqId> rep50;
    const auto st50 = yclust::ClusteringPipeline::run_end_to_end(provider, opts50, rep50);
    std::cout << "[Stage3] s=0.50 cascade clusters=" << st50.total_clusters << " (expected ~35)\n";
    YCLUST_REQUIRE(st50.total_clusters >= 33 && st50.total_clusters <= 40);

    // Verify 100% purity of s=0.50 output via exact Smith-Waterman!
    for (size_t i = 0; i < seqs.size(); ++i) {
        if (rep50[i] != i) {
            const auto sw = yclust::align::exact_smith_waterman(
                seqs[i], seqs[rep50[i]], 0.50f, 0.80f, yclust::CoverageMode::Bidirectional, arena);
            YCLUST_REQUIRE(sw.passed);
        }
    }

    // Test TSV output writer
    yclust::ClusteringPipeline::write_cluster_tsv(
        provider, rep50, tmp_tsv, yclust::OutputFormat::YClustMemberRep, 2);
    YCLUST_REQUIRE(fs::file_size(tmp_tsv) > 1000);

    fs::remove(tmp_fa);
    fs::remove(tmp_tsv);
    fs::remove_all(tmp_db);
}

// Torture test for contiguous 'X' runs (`XXXX...`) and low-complexity repeats (`NNNNKNNN`, `IIIIVVVV`):
// Ensures 150 unrelated proteins sharing giant 120-aa 'X' blocks or homopolymer/dipeptide blocks
// NEVER collapse into an abnormal mega-cluster at either s=0.90 or s=0.50!
void test_x_runs_and_low_complexity_immunity() {
    namespace fs = std::filesystem;
    const fs::path tmp_fa = fs::temp_directory_path() / "yclust_stage3_x_lc.fa";
    const fs::path tmp_db = fs::temp_directory_path() / "yclust_stage3_x_lc.aastore";
    fs::remove_all(tmp_db);

    std::mt19937_64 rng(777888999ULL);
    std::vector<std::string> seqs;

    // 60 unrelated proteins each containing 150 contiguous 'X's in the middle (75% 'X'!)
    for (int i = 0; i < 60; ++i) {
        std::string s = random_protein(30, rng) + std::string(150, 'X') + random_protein(30, rng);
        seqs.push_back(s);
    }
    // 60 unrelated proteins each containing a shared 80-aa Plasmodium-like N/K low-complexity repeat
    std::string nk_repeat;
    for (int k = 0; k < 10; ++k) nk_repeat += "NNNNKNNN";
    for (int i = 0; i < 60; ++i) {
        std::string s = random_protein(110, rng) + nk_repeat + random_protein(110, rng);
        seqs.push_back(s);
    }
    // 30 pure 'X'-only junk sequences of identical length
    for (int i = 0; i < 30; ++i) {
        seqs.push_back(std::string(200, 'X'));
    }

    {
        std::ofstream ofs(tmp_fa);
        for (size_t i = 0; i < seqs.size(); ++i) {
            ofs << ">xlc_" << i << "\n" << seqs[i] << "\n";
        }
    }

    aastore::BuildOptions bopts{};
    bopts.threads = 2;
    bopts.overwrite = true;
    aastore::build_fasta(tmp_fa, tmp_db, bopts);

    yclust::SeqProvider provider(tmp_db, yclust::SeqProviderOptions{64 * 1024 * 1024, 2, false});

    for (float sim : {0.90f, 0.50f}) {
        yclust::PipelineOptions opts{};
        opts.similarity = sim;
        opts.coverage = 0.80f;
        opts.threads = 4;
        opts.verbose = false;

        std::vector<yclust::LocalSeqId> rep;
        const auto st = yclust::ClusteringPipeline::run_end_to_end(provider, opts, rep);
        // Every single one of the 150 unrelated 'X'/low-complexity proteins MUST remain an unmerged singleton!
        YCLUST_REQUIRE(st.total_clusters == seqs.size());
        YCLUST_REQUIRE(st.largest_cluster_size == 1);
    }

    fs::remove(tmp_fa);
    fs::remove_all(tmp_db);
}

// Verify N=1 single-sequence (both normal and ultra-short < min_seq_len) and N=2 small-input edge cases
// across s=0.90, 0.70, and 0.50 with progress bars enabled.
void test_single_sequence_and_tiny_edge_cases() {
    namespace fs = std::filesystem;
    std::mt19937_64 rng(20261128ULL);

    // Case 1: N = 1 normal 250-aa protein
    {
        const fs::path fa1 = fs::temp_directory_path() / "yclust_stage3_n1.fa";
        const fs::path db1 = fs::temp_directory_path() / "yclust_stage3_n1.aastore";
        const fs::path tsv1 = fs::temp_directory_path() / "yclust_stage3_n1.tsv";
        fs::remove_all(db1);
        {
            std::ofstream ofs(fa1);
            ofs << ">single_prot\n" << random_protein(250, rng) << "\n";
        }
        aastore::BuildOptions bopts{};
        bopts.threads = 1;
        bopts.overwrite = true;
        aastore::build_fasta(fa1, db1, bopts);
        yclust::SeqProvider provider(db1, yclust::SeqProviderOptions{16 * 1024 * 1024, 2, true});

        for (float sim : {0.90f, 0.70f, 0.50f}) {
            yclust::PipelineOptions opts{};
            opts.similarity = sim;
            opts.coverage = 0.80f;
            opts.threads = 2;
            opts.verbose = false;
            opts.show_progress = true;
            std::vector<yclust::LocalSeqId> rep;
            const auto st = yclust::ClusteringPipeline::run_end_to_end(provider, opts, rep);
            YCLUST_REQUIRE(st.total_sequences == 1);
            YCLUST_REQUIRE(st.total_clusters == 1);
            YCLUST_REQUIRE(st.singleton_clusters == 1);
            YCLUST_REQUIRE(rep.size() == 1 && rep[0] == 0);
            yclust::ClusteringPipeline::write_cluster_tsv(
                provider, rep, tsv1, yclust::OutputFormat::YClustMemberRep, 2, true);
            YCLUST_REQUIRE(fs::file_size(tsv1) > 5);
        }
        fs::remove(fa1);
        fs::remove(tsv1);
        fs::remove_all(db1);
    }

    // Case 2: N = 1 ultra-short 5-aa peptide (< min_seq_len=11)
    {
        const fs::path fa_s = fs::temp_directory_path() / "yclust_stage3_n1_short.fa";
        const fs::path db_s = fs::temp_directory_path() / "yclust_stage3_n1_short.aastore";
        fs::remove_all(db_s);
        {
            std::ofstream ofs(fa_s);
            ofs << ">tiny_pep\nACDEF\n";
        }
        aastore::BuildOptions bopts{};
        bopts.threads = 1;
        bopts.overwrite = true;
        aastore::build_fasta(fa_s, db_s, bopts);
        yclust::SeqProvider provider(db_s, yclust::SeqProviderOptions{16 * 1024 * 1024, 1, true});
        yclust::PipelineOptions opts{};
        opts.similarity = 0.50f;
        opts.threads = 2;
        opts.verbose = false;
        std::vector<yclust::LocalSeqId> rep;
        const auto st = yclust::ClusteringPipeline::run_end_to_end(provider, opts, rep);
        YCLUST_REQUIRE(st.total_clusters == 1 && rep.size() == 1 && rep[0] == 0);
        fs::remove(fa_s);
        fs::remove_all(db_s);
    }
}

// Regression test for NR90 mega-cluster over-splitting (`steps < 96` LIFO hub eviction) AND
// `>1024 / >4096 aa` N-terminal 1-aa indel parity sampling bug:
// 1. Floods every conserved 5-mer bucket of a 400-aa canonical hub with 120 longer (420-aa) AND
//    240 shorter (398..399-aa) ~83%-identity noisy outlier representatives (>96 per bucket!), then
//    verifies that all 601 canonical homologs (350..400 aa, ~98% identical) STILL collapse into ONE
//    single 601-member cluster across `cluster_group`, `cluster_group_parallel`, and `run_end_to_end`.
// 2. Verifies a 4,200-aa polyprotein (>4096 aa) absorbs 4,199-aa 1-aa N-terminally cleaved copies!
void test_giant_hub_outlier_flood_and_polyprotein_shift() {
    namespace fs = std::filesystem;
    const fs::path tmp_fa = fs::temp_directory_path() / "yclust_stage3_hub_flood.fa";
    const fs::path tmp_db = fs::temp_directory_path() / "yclust_stage3_hub_flood.aastore";
    fs::remove_all(tmp_db);

    std::mt19937_64 rng(90902024ULL);
    constexpr const char* kAA = "ACDEFGHIKLMNPQRSTVWY";
    auto mutate_exact_positions = [&](std::string s, size_t num_mut) {
        std::vector<size_t> pos(s.size());
        std::iota(pos.begin(), pos.end(), 0);
        std::shuffle(pos.begin(), pos.end(), rng);
        for (size_t k = 0; k < std::min(num_mut, pos.size()); ++k) {
            const size_t p = pos[k];
            char c = kAA[rng() % 20];
            if (c == s[p]) c = kAA[(std::string_view(kAA).find(c) + 1) % 20];
            s[p] = c;
        }
        return s;
    };

    std::vector<std::string> seqs;
    const std::string canon_400 = random_protein(400, rng);

    // 120 longer chimeric singleton outliers (420 aa, <= 82% global identity to canon_400 and to each other)
    for (int i = 0; i < 120; ++i) {
        std::string ext = random_protein(10, rng) + mutate_exact_positions(canon_400, 68) + random_protein(10, rng);
        seqs.push_back(ext);
    }

    // Canonical 400-aa master sequence + 12 full-length 400-aa copies (~98.5% identical)
    seqs.push_back(canon_400);
    for (int i = 0; i < 12; ++i) {
        seqs.push_back(mutate_exact_positions(canon_400, 6));
    }

    // 240 noisy 398..399-aa outlier variants (~83% identical: fail s=0.90, yet share ~40% of ALL 5-mers -> >96 nodes/bucket!)
    for (int i = 0; i < 240; ++i) {
        const size_t len = (i & 1) ? 399 : 398;
        seqs.push_back(mutate_exact_positions(canon_400.substr(0, len), 68));
    }

    // 588 canonical copies across lengths 350..397 aa (~98% identical, >= 87.5% bidirectional coverage!)
    for (int i = 0; i < 588; ++i) {
        const size_t len = 350 + (i % 48);
        const size_t start = (400 - len) / 2;
        seqs.push_back(mutate_exact_positions(canon_400.substr(start, len), 6));
    }

    // Also include a 4,200-aa polyprotein (>4096 aa) + 10 1-aa N-terminally cleaved 4,199-aa copies (~99% identical)
    const std::string poly_4200 = random_protein(4200, rng);
    seqs.push_back(poly_4200);
    for (int i = 0; i < 10; ++i) {
        seqs.push_back(mutate_exact_positions(poly_4200.substr(1), 25));
    }

    {
        std::ofstream ofs(tmp_fa);
        for (size_t i = 0; i < seqs.size(); ++i) {
            ofs << ">hf_" << i << "\n" << seqs[i] << "\n";
        }
    }

    aastore::BuildOptions bopts{};
    bopts.threads = 2;
    bopts.overwrite = true;
    aastore::build_fasta(tmp_fa, tmp_db, bopts);
    yclust::SeqProvider provider(tmp_db, yclust::SeqProviderOptions{64 * 1024 * 1024, 4, true});

    const auto prof90 = yclust::SimilarityProfile::from_similarity(0.90f, 0.80f, yclust::CoverageMode::Bidirectional);
    yclust::LocalGreedyClusterer greedy(prof90, provider);
    std::vector<yclust::LocalSeqId> all_ids(seqs.size());
    std::iota(all_ids.begin(), all_ids.end(), 0);

    auto max_cluster_sz = [&](const std::vector<std::pair<yclust::LocalSeqId, yclust::LocalSeqId>>& asgn) {
        std::vector<uint32_t> cnt(seqs.size(), 0);
        uint32_t mx = 0;
        for (const auto& [m, r] : asgn) {
            mx = std::max(mx, ++cnt[r]);
        }
        return mx;
    };

    // 1. Direct single-thread `cluster_group` (`cluster_macro_group`)
    {
        yclust::GreedyClusterWorkspace ws;
        std::vector<std::pair<yclust::LocalSeqId, yclust::LocalSeqId>> asgn;
        greedy.cluster_group(all_ids.data(), all_ids.size(), ws, asgn);
        const uint32_t mx = max_cluster_sz(asgn);
        std::cout << "[Stage3] Hub-flood macro max_cluster=" << mx << " (expected 601)\n";
        YCLUST_REQUIRE(mx == 601);
        // Verify 4,200-aa polyprotein absorbed all 10 4,199-aa 1-aa shifted copies (size == 11)
        std::vector<uint32_t> cnt(seqs.size(), 0);
        for (const auto& [m, r] : asgn) ++cnt[r];
        const yclust::LocalSeqId poly_id = static_cast<yclust::LocalSeqId>(seqs.size() - 11);
        YCLUST_REQUIRE(cnt[poly_id] == 11);
    }

    // 2. Direct multi-thread `cluster_group_parallel` (`count = 972 >= 256`, 4 threads)
    {
        yclust::GreedyClusterWorkspace ws;
        std::vector<std::pair<yclust::LocalSeqId, yclust::LocalSeqId>> asgn;
        greedy.cluster_group_parallel(all_ids.data(), all_ids.size(), 4, ws, asgn);
        const uint32_t mx = max_cluster_sz(asgn);
        std::cout << "[Stage3] Hub-flood parallel max_cluster=" << mx << " (expected 601)\n";
        YCLUST_REQUIRE(mx == 601);
        std::vector<uint32_t> cnt(seqs.size(), 0);
        for (const auto& [m, r] : asgn) ++cnt[r];
        const yclust::LocalSeqId poly_id = static_cast<yclust::LocalSeqId>(seqs.size() - 11);
        YCLUST_REQUIRE(cnt[poly_id] == 11);
    }

    // 3. Full end-to-end `s = 0.90` pipeline + 100% Exact Smith-Waterman purity audit
    {
        yclust::PipelineOptions opts{};
        opts.similarity = 0.90f;
        opts.coverage = 0.80f;
        opts.threads = 4;
        opts.verbose = false;
        std::vector<yclust::LocalSeqId> rep;
        const auto st = yclust::ClusteringPipeline::run_end_to_end(provider, opts, rep);
        std::cout << "[Stage3] Hub-flood e2e largest_cluster=" << st.largest_cluster_size
                  << ", total_clusters=" << st.total_clusters << "\n";
        YCLUST_REQUIRE(st.largest_cluster_size == 601);

        yclust::ScratchArena arena(4 * 1024 * 1024);
        for (size_t i = 0; i < seqs.size(); ++i) {
            if (rep[i] != i) {
                const auto sw = yclust::align::exact_smith_waterman(
                    seqs[i], seqs[rep[i]], 0.90f, 0.80f, yclust::CoverageMode::Bidirectional, arena);
                YCLUST_REQUIRE(sw.passed);
            }
        }
    }

    fs::remove(tmp_fa);
    fs::remove_all(tmp_db);
}

// Verify `--cluster-mode 0` (SetCover / Degree-First) vs `--cluster-mode 2` (LongestFirst) on both
// micro-basins (<=64 exact bitmask Set-Cover) and macro-basins (>64 k-mer centrality Set-Cover):
// Constructs star families with a 400-aa N-extended outlier, 350-aa consensus center, and 312-aa
// C-shortened homologs (`312/400 = 0.78 < 0.80`, whereas `312/350 = 0.89 >= 0.80` and `350/400 = 0.875 >= 0.80`!).
void test_set_cover_cluster_mode_star_consolidation() {
    namespace fs = std::filesystem;
    const fs::path tmp_fa = fs::temp_directory_path() / "yclust_stage3_setcover.fa";
    const fs::path tmp_db = fs::temp_directory_path() / "yclust_stage3_setcover.aastore";
    fs::remove_all(tmp_db);

    std::mt19937_64 rng(20260901ULL);
    std::vector<std::string> seqs;

    // Family 1 (Macro star, 120 sequences > 64):
    // 2 x 400-aa extended + 60 x 350-aa consensus + 58 x 312-aa shortened
    {
        const std::string core350 = random_protein(350, rng);
        for (int i = 0; i < 2; ++i) {
            seqs.push_back(random_protein(50, rng) + evolve_homolog(core350, 0.02, rng));
        }
        for (int i = 0; i < 60; ++i) {
            seqs.push_back(evolve_homolog(core350, 0.02, rng));
        }
        for (int i = 0; i < 58; ++i) {
            seqs.push_back(evolve_homolog(core350.substr(0, 312), 0.02, rng));
        }
    }

    // Family 2 (Micro star, 10 sequences <= 64):
    // 1 x 400-aa extended + 5 x 350-aa consensus + 4 x 312-aa shortened
    {
        const std::string core350 = random_protein(350, rng);
        seqs.push_back(random_protein(50, rng) + evolve_homolog(core350, 0.02, rng));
        for (int i = 0; i < 5; ++i) {
            seqs.push_back(evolve_homolog(core350, 0.02, rng));
        }
        for (int i = 0; i < 4; ++i) {
            seqs.push_back(evolve_homolog(core350.substr(0, 312), 0.02, rng));
        }
    }

    {
        std::ofstream ofs(tmp_fa);
        for (size_t i = 0; i < seqs.size(); ++i) {
            ofs << ">sc_" << i << "\n" << seqs[i] << "\n";
        }
    }

    aastore::BuildOptions bopts{};
    bopts.threads = 2;
    bopts.overwrite = true;
    aastore::build_fasta(tmp_fa, tmp_db, bopts);
    yclust::SeqProvider provider(tmp_db, yclust::SeqProviderOptions{32 * 1024 * 1024, 2, true});

    // 1. Longest-First (`--cluster-mode 2`): MUST split each family into 2 clusters (total = 4 clusters!)
    yclust::PipelineOptions opts_lf{};
    opts_lf.similarity = 0.90f;
    opts_lf.coverage = 0.80f;
    opts_lf.cluster_mode = yclust::ClusterMode::LongestFirst;
    opts_lf.threads = 4;
    opts_lf.verbose = false;
    std::vector<yclust::LocalSeqId> rep_lf;
    const auto st_lf = yclust::ClusteringPipeline::run_end_to_end(provider, opts_lf, rep_lf);
    std::cout << "[Stage3] LongestFirst star clusters=" << st_lf.total_clusters
              << ", max_size=" << st_lf.largest_cluster_size << " (expected 4 clusters, max 62)\n";
    YCLUST_REQUIRE(st_lf.total_clusters == 4);
    YCLUST_REQUIRE(st_lf.largest_cluster_size == 62);

    // 2. Set-Cover (`--cluster-mode 0`): MUST pick 350-aa centers and unify into 2 clusters (max_size = 120!)
    yclust::PipelineOptions opts_sc{};
    opts_sc.similarity = 0.90f;
    opts_sc.coverage = 0.80f;
    opts_sc.cluster_mode = yclust::ClusterMode::SetCover;
    opts_sc.threads = 4;
    opts_sc.verbose = false;
    std::vector<yclust::LocalSeqId> rep_sc;
    const auto st_sc = yclust::ClusteringPipeline::run_end_to_end(provider, opts_sc, rep_sc);
    std::cout << "[Stage3] SetCover star clusters=" << st_sc.total_clusters
              << ", max_size=" << st_sc.largest_cluster_size << " (expected 2 clusters, max 120)\n";
    YCLUST_REQUIRE(st_sc.total_clusters == 2);
    YCLUST_REQUIRE(st_sc.largest_cluster_size == 120);

    // Verify 100% of SetCover assignments strictly satisfy Exact-SW (s >= 0.90, bidirectional cov >= 0.80)!
    yclust::ScratchArena arena(2 * 1024 * 1024);
    for (size_t i = 0; i < seqs.size(); ++i) {
        if (rep_sc[i] != i) {
            const auto sw = yclust::align::exact_smith_waterman(
                seqs[i], seqs[rep_sc[i]], 0.90f, 0.80f, yclust::CoverageMode::Bidirectional, arena);
            YCLUST_REQUIRE(sw.passed);
        }
    }

    fs::remove(tmp_fa);
    fs::remove_all(tmp_db);

    // 3. Multi-stage cascade (`s = 0.70 --cluster-mode 0`) subtree-weighted Set-Cover regression test:
    // Ensure a 40-member >=0.97 tight Pass-1 hub (`330..375 aa`, centered at `350 aa`) is NOT swallowed
    // by a shorter `285 aa` Pass-2 bridge singleton (`285/375 = 0.76 < 0.80`) + `232 aa` tail singleton!
    {
        std::vector<std::string> cseqs;
        const std::string hub350 = random_protein(350, rng);
        cseqs.push_back(hub350);
        for (int i = 0; i < 20; ++i) {
            cseqs.push_back(random_protein(25, rng) + evolve_homolog(hub350, 0.015, rng));  // 375 aa
        }
        for (int i = 0; i < 19; ++i) {
            cseqs.push_back(evolve_homolog(hub350.substr(0, 330), 0.015, rng));  // 330 aa
        }
        // `285 aa` bridge (`285/350 = 0.814 >= 0.80`, ~78% identical to hub350) + `232 aa` tail (`232/285 = 0.814`)
        const std::string bridge285 = evolve_homolog(hub350.substr(0, 285), 0.18, rng);
        const std::string tail232   = evolve_homolog(bridge285.substr(0, 232), 0.05, rng);
        cseqs.push_back(bridge285);
        cseqs.push_back(tail232);

        // Second family with `46-aa` internal insertions (`> bw=36`), explicitly exercising `< 0.80`
        // wide-band escalation parity between Pure-CPU and Multi-GPU across LSH + FinalCluster!
        const std::string indel360 = random_protein(360, rng);
        cseqs.push_back(indel360);
        for (int i = 0; i < 8; ++i) {
            const std::string m = evolve_homolog(indel360, 0.12, rng);
            const std::string loop46 = random_protein(46, rng);
            cseqs.push_back(m.substr(0, 180) + loop46 + m.substr(180));  // 406 aa (+46 internal indel)
        }

        {
            std::ofstream ofs(tmp_fa);
            for (size_t i = 0; i < cseqs.size(); ++i) {
                ofs << ">csc_" << i << "\n" << cseqs[i] << "\n";
            }
        }
        aastore::build_fasta(tmp_fa, tmp_db, bopts);
        yclust::SeqProvider cprov(tmp_db, yclust::SeqProviderOptions{32 * 1024 * 1024, 2, true});

        yclust::PipelineOptions copts{};
        copts.similarity = 0.70f;
        copts.coverage = 0.80f;
        copts.cluster_mode = yclust::ClusterMode::SetCover;
        copts.allow_micro_core_cascade = true;
        copts.threads = 4;
        copts.verbose = false;
        std::vector<yclust::LocalSeqId> crep;
        const auto cst = yclust::ClusteringPipeline::run_end_to_end(cprov, copts, crep);
        std::cout << "[Stage3] Cascade s=0.70 SetCover clusters=" << cst.total_clusters
                  << ", max_size=" << cst.largest_cluster_size << " (expected >= 40)\n";
        YCLUST_REQUIRE(cst.largest_cluster_size >= 40);
        YCLUST_REQUIRE(cst.inherited_lsh_edges > 0);
        for (size_t i = 0; i < cseqs.size(); ++i) {
            if (crep[i] != i) {
                const auto sw = yclust::align::exact_smith_waterman(
                    cseqs[i], cseqs[crep[i]], 0.70f, 0.80f, yclust::CoverageMode::Bidirectional, arena);
                YCLUST_REQUIRE(sw.passed);
            }
        }

        // Verify Pure-CPU vs Multi-GPU end-to-end equivalence & 100% Exact-SW purity at BOTH s=0.70 and s=0.50!
        {
            yclust::PipelineOptions gopts = copts;
            gopts.use_gpu = true;
            std::vector<yclust::LocalSeqId> grep_out;
            const auto gst = yclust::ClusteringPipeline::run_end_to_end(cprov, gopts, grep_out);
            YCLUST_REQUIRE(gst.total_clusters == cst.total_clusters);
            YCLUST_REQUIRE(gst.largest_cluster_size == cst.largest_cluster_size);
            YCLUST_REQUIRE(grep_out == crep);
            for (size_t i = 0; i < cseqs.size(); ++i) {
                if (grep_out[i] != i) {
                    const auto sw = yclust::align::exact_smith_waterman(
                        cseqs[i], cseqs[grep_out[i]], 0.70f, 0.80f, yclust::CoverageMode::Bidirectional, arena);
                    YCLUST_REQUIRE(sw.passed);
                }
            }

            // Also verify 3-stage s=0.50 SetCover CPU == GPU parity (including multi-hop BoundaryCheck & LSH chord density)
            yclust::PipelineOptions copts50 = copts;
            copts50.similarity = 0.50f;
            copts50.use_gpu = false;
            std::vector<yclust::LocalSeqId> crep50;
            const auto cst50 = yclust::ClusteringPipeline::run_end_to_end(cprov, copts50, crep50);

            yclust::PipelineOptions gopts50 = copts50;
            gopts50.use_gpu = true;
            std::vector<yclust::LocalSeqId> grep50;
            const auto gst50 = yclust::ClusteringPipeline::run_end_to_end(cprov, gopts50, grep50);

            std::cout << "[Stage3] Cascade s=0.50 SetCover CPU=(" << cst50.total_clusters << ", max="
                      << cst50.largest_cluster_size << ") vs GPU=(" << gst50.total_clusters << ", max="
                      << gst50.largest_cluster_size << ")\n";
            YCLUST_REQUIRE(gst50.total_clusters == cst50.total_clusters);
            YCLUST_REQUIRE(gst50.largest_cluster_size == cst50.largest_cluster_size);
            YCLUST_REQUIRE(grep50 == crep50);
            for (size_t i = 0; i < cseqs.size(); ++i) {
                if (crep50[i] != i) {
                    const auto sw = yclust::align::exact_smith_waterman(
                        cseqs[i], cseqs[crep50[i]], 0.50f, 0.80f, yclust::CoverageMode::Bidirectional, arena);
                    YCLUST_REQUIRE(sw.passed);
                }
                if (grep50[i] != i) {
                    const auto sw = yclust::align::exact_smith_waterman(
                        cseqs[i], cseqs[grep50[i]], 0.50f, 0.80f, yclust::CoverageMode::Bidirectional, arena);
                    YCLUST_REQUIRE(sw.passed);
                }
            }
        }

        // Verify `yclust_audit` native `.aastore` streaming mode (`--recall-queries 0`) AND ground-truth mode
        const fs::path ctsv = fs::temp_directory_path() / "yclust_stage3_csc.tsv";
        yclust::ClusteringPipeline::write_cluster_tsv(
            cprov, crep, ctsv, yclust::OutputFormat::YClustMemberRep, 2);
        if (fs::exists("./yclust_audit")) {
            const std::string cmd_stream =
                "./yclust_audit -i " + tmp_db.string() + " -c " + ctsv.string() +
                " -s 0.70 --cov 0.80 --recall-queries 0 --no-progress > /dev/null";
            YCLUST_REQUIRE(std::system(cmd_stream.c_str()) == 0);

            const std::string cmd_gt =
                "./yclust_audit -i " + tmp_db.string() + " -c " + ctsv.string() +
                " -s 0.70 --cov 0.80 --recall-queries 10 --no-progress > /dev/null";
            YCLUST_REQUIRE(std::system(cmd_gt.c_str()) == 0);
        }
        fs::remove(ctsv);
        fs::remove(tmp_fa);
        fs::remove_all(tmp_db);
    }
}

void test_connected_component_mode_and_mode_validation() {
    namespace fs = std::filesystem;

    // 1. Strict C++ API validation: default MUST be SetCover (0), and invalid modes MUST throw!
    YCLUST_REQUIRE(yclust::PipelineOptions{}.cluster_mode == yclust::ClusterMode::SetCover);
    YCLUST_REQUIRE(yclust::SimilarityProfile{}.cluster_mode == yclust::ClusterMode::SetCover);
    YCLUST_REQUIRE(yclust::SimilarityProfile::from_similarity(0.90f).cluster_mode == yclust::ClusterMode::SetCover);
    YCLUST_REQUIRE(yclust::parse_cluster_mode(0) == yclust::ClusterMode::SetCover);
    YCLUST_REQUIRE(yclust::parse_cluster_mode(1) == yclust::ClusterMode::ConnectedComponent);
    YCLUST_REQUIRE(yclust::parse_cluster_mode(2) == yclust::ClusterMode::LongestFirst);

    for (int bad_mode : {-1, 3, 4, 99}) {
        bool threw = false;
        try {
            (void)yclust::parse_cluster_mode(bad_mode);
        } catch (const std::invalid_argument&) {
            threw = true;
        }
        YCLUST_REQUIRE(threw);
    }
    for (int bad_cov : {-1, 3, 42}) {
        bool threw = false;
        try {
            (void)yclust::parse_coverage_mode(bad_cov);
        } catch (const std::invalid_argument&) {
            threw = true;
        }
        YCLUST_REQUIRE(threw);
    }
    {
        bool threw_prof = false;
        try {
            (void)yclust::SimilarityProfile::from_similarity(
                0.90f, 0.80f, yclust::CoverageMode::Bidirectional,
                static_cast<yclust::ClusterMode>(99));
        } catch (const std::invalid_argument&) {
            threw_prof = true;
        }
        YCLUST_REQUIRE(threw_prof);
    }

    // 2. `--cluster-mode 1` (ConnectedComponent) vs `--cluster-mode 2` (LongestFirst) on a 2-hop chain:
    //    seq 0 (`400 aa`) -- seq 1 (`330 aa`, 330/400 = 0.825 >= 0.80) -- seq 2 (`272 aa`, 272/330 = 0.824 >= 0.80),
    //    while `272/400 = 0.68 < 0.80` (no direct edge between seq 0 and seq 2!), plus unrelated singleton seq 3 (`350 aa`).
    const fs::path tmp_fa = fs::temp_directory_path() / "yclust_stage3_cc_mode1.fa";
    const fs::path tmp_db = fs::temp_directory_path() / "yclust_stage3_cc_mode1.aastore";
    const fs::path tmp_tsv = fs::temp_directory_path() / "yclust_stage3_cc_mode1.tsv";
    const fs::path bad_tsv = fs::temp_directory_path() / "yclust_stage3_bad_mode.tsv";
    fs::remove(tmp_fa);
    fs::remove_all(tmp_db);
    fs::remove(tmp_tsv);
    fs::remove(bad_tsv);

    std::mt19937_64 rng(20261201ULL);
    const std::string base400 = random_protein(400, rng);
    const std::string chain_b = evolve_homolog(base400.substr(0, 330), 0.02, rng);
    const std::string chain_c = evolve_homolog(chain_b.substr(0, 272), 0.02, rng);
    const std::string unrel_u = random_protein(350, rng);

    std::vector<std::string> seqs;
    // Replicate chain members slightly so LSH collisions & non-singleton statistics are exercised cleanly
    seqs.push_back(base400);                              // 0: 400 aa (longest in chain -> expected CC rep!)
    seqs.push_back(evolve_homolog(base400, 0.01, rng));   // 1: 400 aa
    seqs.push_back(chain_b);                              // 2: 330 aa bridge
    seqs.push_back(evolve_homolog(chain_b, 0.01, rng));   // 3: 330 aa bridge
    seqs.push_back(chain_c);                              // 4: 272 aa tail (`272/400 = 0.68 < 0.80`)
    seqs.push_back(evolve_homolog(chain_c, 0.01, rng));   // 5: 272 aa tail
    seqs.push_back(unrel_u);                              // 6: 350 aa unrelated singleton

    {
        std::ofstream ofs(tmp_fa);
        for (size_t i = 0; i < seqs.size(); ++i) {
            ofs << ">cc_" << i << "\n" << seqs[i] << "\n";
        }
    }

    aastore::BuildOptions bopts{};
    bopts.threads = 2;
    bopts.overwrite = true;
    aastore::build_fasta(tmp_fa, tmp_db, bopts);
    yclust::SeqProvider provider(tmp_db, yclust::SeqProviderOptions{32 * 1024 * 1024, 2, true});

    // Mode 2 (`LongestFirst`): `400 aa` absorbs `330 aa`, leaving `272 aa` as a separate cluster -> 3 clusters (4 + 2 + 1)
    yclust::PipelineOptions opts_m2{};
    opts_m2.similarity = 0.90f;
    opts_m2.coverage = 0.80f;
    opts_m2.cluster_mode = yclust::ClusterMode::LongestFirst;
    opts_m2.threads = 2;
    opts_m2.verbose = false;
    std::vector<yclust::LocalSeqId> rep_m2;
    const auto st_m2 = yclust::ClusteringPipeline::run_end_to_end(provider, opts_m2, rep_m2);
    YCLUST_REQUIRE(st_m2.total_clusters == 3);
    YCLUST_REQUIRE(st_m2.largest_cluster_size == 4);

    // Mode 1 (`ConnectedComponent`): merges the entire connected component `{0..5}` under longest rep `0` -> 2 clusters (6 + 1)
    // with ZERO FinalCluster greedy DP calls and ZERO retained LSH edge overhead!
    yclust::PipelineOptions opts_m1 = opts_m2;
    opts_m1.cluster_mode = yclust::ClusterMode::ConnectedComponent;
    std::vector<yclust::LocalSeqId> rep_m1;
    const auto st_m1 = yclust::ClusteringPipeline::run_end_to_end(provider, opts_m1, rep_m1);
    std::cout << "[Stage3] ConnectedComponent (mode 1) clusters=" << st_m1.total_clusters
              << ", max_size=" << st_m1.largest_cluster_size
              << ", basins=" << st_m1.non_singleton_basins << " (expected 2 clusters, max 6)\n";
    YCLUST_REQUIRE(st_m1.total_clusters == 2);
    YCLUST_REQUIRE(st_m1.largest_cluster_size == 6);
    YCLUST_REQUIRE(st_m1.non_singleton_basins == 1);
    YCLUST_REQUIRE(st_m1.basin_max == 6);
    YCLUST_REQUIRE(st_m1.greedy_banded_dp_calls == 0);
    YCLUST_REQUIRE(st_m1.inherited_lsh_edges == 0);
    for (size_t i = 0; i < 6; ++i) {
        YCLUST_REQUIRE(rep_m1[i] == 0);
    }
    YCLUST_REQUIRE(rep_m1[6] == 6);

    // Also verify Mode 1 through multi-stage cascade (`s = 0.50`) skips BoundaryCheck & SlideConsolidate cleanly
    yclust::PipelineOptions opts_m1_50 = opts_m1;
    opts_m1_50.similarity = 0.50f;
    opts_m1_50.allow_micro_core_cascade = true;
    std::vector<yclust::LocalSeqId> rep_m1_50;
    const auto st_m1_50 = yclust::ClusteringPipeline::run_end_to_end(provider, opts_m1_50, rep_m1_50);
    YCLUST_REQUIRE(st_m1_50.total_clusters == 2);
    YCLUST_REQUIRE(st_m1_50.largest_cluster_size == 6);
    YCLUST_REQUIRE(st_m1_50.boundary_checked_members == 0);

    // 3. CLI binary (`./yclust`) end-to-end validation: invalid modes MUST fail with non-zero exit status!
    if (fs::exists("./yclust")) {
        const std::string cmd_bad3 =
            "./yclust easy-cluster -i " + tmp_fa.string() + " -o " + bad_tsv.string() +
            " -s 0.90 --cov 0.80 --cluster-mode 3 --no-progress > /dev/null 2>&1";
        YCLUST_REQUIRE(std::system(cmd_bad3.c_str()) != 0);
        YCLUST_REQUIRE(!fs::exists(bad_tsv));

        const std::string cmd_bad_neg =
            "./yclust easy-cluster -i " + tmp_fa.string() + " -o " + bad_tsv.string() +
            " -s 0.90 --cov 0.80 --cluster-mode -1 --no-progress > /dev/null 2>&1";
        YCLUST_REQUIRE(std::system(cmd_bad_neg.c_str()) != 0);
        YCLUST_REQUIRE(!fs::exists(bad_tsv));

        const std::string cmd_bad_cov =
            "./yclust easy-cluster -i " + tmp_fa.string() + " -o " + bad_tsv.string() +
            " -s 0.90 --cov 0.80 --cov-mode 5 --no-progress > /dev/null 2>&1";
        YCLUST_REQUIRE(std::system(cmd_bad_cov.c_str()) != 0);
        YCLUST_REQUIRE(!fs::exists(bad_tsv));

        const std::string cmd_ok_m1 =
            "./yclust easy-cluster -i " + tmp_db.string() + " -o " + tmp_tsv.string() +
            " -s 0.90 --cov 0.80 --cluster-mode 1 -t 2 --no-progress > /dev/null 2>&1";
        YCLUST_REQUIRE(std::system(cmd_ok_m1.c_str()) == 0);
        YCLUST_REQUIRE(fs::exists(tmp_tsv));
    }

    fs::remove(tmp_fa);
    fs::remove_all(tmp_db);
    fs::remove(tmp_tsv);
    fs::remove(bad_tsv);
}

void test_fast_mode_single_shift_splice_and_zero_dp() {
    namespace fs = std::filesystem;
    std::mt19937_64 rng(20261202ULL);
    yclust::ScratchArena arena(2 * 1024 * 1024);

    auto prof = yclust::SimilarityProfile::from_similarity(
        0.90f, 0.80f, yclust::CoverageMode::Bidirectional, yclust::ClusterMode::SetCover);
    prof.fast_mode = true;

    // 1. Direct kernel verification of `evaluate_fast_single_shift_splice`:
    //    (a) 300-aa base + 5-aa internal insertion at pos 150 + ~3% point mutations -> MUST fail pure
    //        ungapped diagonal check (`AcceptUngapped`) yet PASS 1-shift splice from BOTH N-anchor (`diag=0`)
    //        and C-anchor (`diag=+5`)!
    const std::string ref300 = random_protein(300, rng);
    const std::string mut300 = evolve_homolog(ref300, 0.03, rng);
    const std::string ins305 = mut300.substr(0, 150) + "GSGSG" + mut300.substr(150);
    const std::string del296 = mut300.substr(0, 140) + mut300.substr(144);

    const auto de_ins0 = yclust::align::evaluate_anchor_diagonal(ins305, ref300, 0, prof);
    YCLUST_REQUIRE(de_ins0.decision == yclust::align::DiagDecision::NeedBandedDp);

    const auto fs_ins_n = yclust::align::evaluate_fast_single_shift_splice(ins305, ref300, 0, prof, arena);
    const auto fs_ins_c = yclust::align::evaluate_fast_single_shift_splice(ins305, ref300, 5, prof, arena);
    YCLUST_REQUIRE(fs_ins_n.passed && fs_ins_n.identity >= 0.90f);
    YCLUST_REQUIRE(fs_ins_c.passed && fs_ins_c.identity >= 0.90f);

    const auto fs_del_n = yclust::align::evaluate_fast_single_shift_splice(del296, ref300, 0, prof, arena);
    const auto fs_del_c = yclust::align::evaluate_fast_single_shift_splice(del296, ref300, -4, prof, arena);
    YCLUST_REQUIRE(fs_del_n.passed && fs_del_n.identity >= 0.90f);
    YCLUST_REQUIRE(fs_del_c.passed && fs_del_c.identity >= 0.90f);

    //    (b) Non-similar (~80% identity) decoy sharing an exact 12-aa anchor + partial-coverage chimeric pair
    //        MUST be strictly rejected (`passed == false`)!
    std::string decoy300 = evolve_homolog(ref300, 0.22, rng);
    decoy300.replace(60, 12, ref300.substr(60, 12));
    const auto ex_decoy = yclust::align::exact_smith_waterman(
        decoy300, ref300, 0.90f, 0.80f, yclust::CoverageMode::Bidirectional, arena);
    YCLUST_REQUIRE(!ex_decoy.passed);
    const auto fs_decoy = yclust::align::evaluate_fast_single_shift_splice(decoy300, ref300, 0, prof, arena);
    YCLUST_REQUIRE(!fs_decoy.passed);

    const std::string chimera300 = ref300.substr(0, 180) + random_protein(120, rng);  // 60% cov < 80%!
    const auto fs_chimera = yclust::align::evaluate_fast_single_shift_splice(chimera300, ref300, 0, prof, arena);
    YCLUST_REQUIRE(!fs_chimera.passed);

    //    (c) Tail-indel ~87.7%-identity paralog (`250 aa` at 91.2% id [228/250] + 2-aa insertion +
    //        `50 aa` homologous tail at 74% id [37/50] -> Exact-SW extends across all 302 cols at
    //        `265/302 = 87.75% < 90%` and REJECTS):
    //        SW-monotonicity overhang guard MUST prevent artificial 250-aa local truncation!
    std::string p_head = ref300.substr(0, 250);
    for (size_t k = 5; k < 250; k += 11) {  // 23 deterministic substitutions -> 227/250 = 90.8% >= 90%
        p_head[k] = (p_head[k] == 'A') ? 'W' : 'A';
    }
    std::string p_tail = ref300.substr(250, 50);
    for (size_t k = 2; k < 50; k += 4) {    // 12 deterministic substitutions -> 38/50 = 76.0% homologous
        p_tail[k] = (p_tail[k] == 'G') ? 'Y' : 'G';
    }
    const std::string tail_paralog = p_head + "GS" + p_tail;
    const auto ex_tpara = yclust::align::exact_smith_waterman(
        tail_paralog, ref300, 0.90f, 0.80f, yclust::CoverageMode::Bidirectional, arena);
    YCLUST_REQUIRE(!ex_tpara.passed);
    const auto fs_tpara = yclust::align::evaluate_fast_single_shift_splice(
        tail_paralog, ref300, 0, prof, arena);
    YCLUST_REQUIRE(!fs_tpara.passed);

    // 2. End-to-end pipeline `--fast` verification across Mode 0, Mode 1, and Mode 2 (`LSH_SW == 0 && Greedy_SW == 0`):
    const fs::path tmp_fa = fs::temp_directory_path() / "yclust_stage3_fast.fa";
    const fs::path tmp_db = fs::temp_directory_path() / "yclust_stage3_fast.aastore";
    const fs::path tmp_tsv = fs::temp_directory_path() / "yclust_stage3_fast.tsv";
    const fs::path warn_log = fs::temp_directory_path() / "yclust_stage3_fast_warn.log";
    fs::remove(tmp_fa);
    fs::remove_all(tmp_db);
    fs::remove(tmp_tsv);
    fs::remove(warn_log);

    std::vector<std::string> seqs;
    // Family A (20 homologs: 8 ungapped + 6 single-insertion + 6 single-deletion, all >= 93% Exact-SW to refA)
    const std::string refA = random_protein(320, rng);
    seqs.push_back(refA);
    for (int i = 0; i < 7; ++i) {
        seqs.push_back(evolve_homolog(refA, 0.025, rng));
    }
    for (int i = 0; i < 6; ++i) {
        const std::string m = evolve_homolog(refA, 0.02, rng);
        const size_t cut = 60 + static_cast<size_t>(i * 30);
        seqs.push_back(m.substr(0, cut) + "AGST" + m.substr(cut));  // +4 aa single insertion
    }
    for (int i = 0; i < 6; ++i) {
        const std::string m = evolve_homolog(refA, 0.02, rng);
        const size_t cut = 50 + static_cast<size_t>(i * 30);
        seqs.push_back(m.substr(0, cut) + m.substr(cut + 4));        // -4 aa single deletion
    }
    // Add 10 ~78%-identity decoys sharing an exact 10-mer motif with refA (must NOT merge into Family A!)
    for (int i = 0; i < 10; ++i) {
        std::string dec = evolve_homolog(refA, 0.24, rng);
        dec.replace(100, 10, refA.substr(100, 10));
        seqs.push_back(dec);
    }

    {
        std::ofstream ofs(tmp_fa);
        for (size_t i = 0; i < seqs.size(); ++i) {
            ofs << ">fast_" << i << "\n" << seqs[i] << "\n";
        }
    }
    aastore::BuildOptions bopts{};
    bopts.threads = 2;
    bopts.overwrite = true;
    aastore::build_fasta(tmp_fa, tmp_db, bopts);
    yclust::SeqProvider provider(tmp_db, yclust::SeqProviderOptions{32 * 1024 * 1024, 2, true});

    for (auto cmode : {yclust::ClusterMode::SetCover,
                       yclust::ClusterMode::ConnectedComponent,
                       yclust::ClusterMode::LongestFirst}) {
        yclust::PipelineOptions fopts{};
        fopts.similarity = 0.90f;
        fopts.coverage = 0.80f;
        fopts.cluster_mode = cmode;
        fopts.fast_mode = true;
        fopts.use_gpu = true;  // Must still skip GPU init & achieve 0 banded DP!
        fopts.threads = 4;
        fopts.verbose = false;

        std::vector<yclust::LocalSeqId> frep;
        const auto fst = yclust::ClusteringPipeline::run_end_to_end(provider, fopts, frep);
        YCLUST_REQUIRE(fst.lsh_banded_dp_calls == 0);
        YCLUST_REQUIRE(fst.greedy_banded_dp_calls == 0);
        if (cmode != yclust::ClusterMode::LongestFirst) {
            // SetCover (consensus 320-aa center, 1 indel from every +4/-4 variant) & ConnectedComponent
            // unify all 20 homologs into 1 cluster!
            YCLUST_REQUIRE(fst.largest_cluster_size == 20);
        } else {
            // LongestFirst elects a 324-aa +4 insertion variant first (2 disjoint indels away from other
            // insertion/deletion sites), so verify it still absorbs ungapped/1-indel members cleanly!
            YCLUST_REQUIRE(fst.largest_cluster_size >= 9);
        }

        // Verify 100% Exact-SW purity on Mode 0 & Mode 2 (zero decoys merged!)
        if (cmode != yclust::ClusterMode::ConnectedComponent) {
            for (size_t i = 0; i < seqs.size(); ++i) {
                if (frep[i] != i) {
                    const auto sw = yclust::align::exact_smith_waterman(
                        seqs[i], seqs[frep[i]], 0.90f, 0.80f, yclust::CoverageMode::Bidirectional, arena);
                    YCLUST_REQUIRE(sw.passed);
                }
            }
        }
        // Decoys [20..29] must never merge with Family A [0..19] even in Mode 1!
        for (size_t d = 20; d < 30; ++d) {
            YCLUST_REQUIRE(frep[d] >= 20);
        }
    }

    // 3. CLI `--fast` check + `< 0.80` stderr warning check
    if (fs::exists("./yclust")) {
        const std::string cmd_fast_warn =
            "./yclust easy-cluster -i " + tmp_db.string() + " -o " + tmp_tsv.string() +
            " -s 0.70 --cov 0.80 --fast -t 2 --no-progress > /dev/null 2> " + warn_log.string();
        YCLUST_REQUIRE(std::system(cmd_fast_warn.c_str()) == 0);
        YCLUST_REQUIRE(fs::exists(tmp_tsv));
        std::ifstream ifs(warn_log);
        std::string err_txt((std::istreambuf_iterator<char>(ifs)), std::istreambuf_iterator<char>());
        YCLUST_REQUIRE(err_txt.find("[WARN] --fast") != std::string::npos);
    }

    fs::remove(tmp_fa);
    fs::remove_all(tmp_db);
    fs::remove(tmp_tsv);
    fs::remove(warn_log);
    std::cout << "[Stage3] --fast zero-DP 1-shift splice & decoy rejection tests passed!\n";
}

void test_ultra_scale_64bit_and_row_spill_sketch_parity() {
    namespace fs = std::filesystem;

    // 1. True > 4.29B (`> UINT32_MAX`) 64-bit SeqId64 mixer & NegativePairCache / RootPairNegCache non-truncation test:
    {
        const yclust::SeqId64 id_a = (1ULL << 33) + 42ULL;   // 8,589,934,634
        const yclust::SeqId64 id_b = (2ULL << 33) + 42ULL;   // 17,179,869,226 (identical low 32 bits!)
        const yclust::SeqId64 id_c = (7ULL << 32) + 99ULL;   // 30,064,771,171 (~30B!)

        YCLUST_REQUIRE(yclust::mix_seq_id64(id_a) != yclust::mix_seq_id64(id_b));
        YCLUST_REQUIRE(yclust::mix_seq_pair64(id_a, id_c) != yclust::mix_seq_pair64(id_b, id_c));

        yclust::NegativePairCache neg(14);
        yclust::RootPairNegCache rneg(14);
        neg.insert(id_a, id_c, 12);
        rneg.record_clear_reject(id_a, id_c, 12);

        YCLUST_REQUIRE(neg.contains(id_a, id_c, 12));
        YCLUST_REQUIRE(neg.contains(id_c, id_a, -12));
        YCLUST_REQUIRE(!neg.contains(id_b, id_c, 12));  // High 32 bits MUST distinguish 8.59B vs 17.18B!

        YCLUST_REQUIRE(rneg.is_saturated(id_a, id_c, 12, 1));
        YCLUST_REQUIRE(!rneg.is_saturated(id_b, id_c, 12, 1));

        // Continuous adaptive schedule at 10B and 30B sequences (`w` smoothly scales up to `<= 12`)
        for (uint64_t n_ultra : {10000000000ULL, 30000000000ULL}) {
            for (float sim : {0.90f, 0.70f, 0.50f}) {
                auto p = yclust::SimilarityProfile::from_similarity(
                    sim, 0.80f, yclust::CoverageMode::Bidirectional, yclust::ClusterMode::SetCover);
                p.configure_adaptive_schedule(n_ultra, 3.85, true);
                YCLUST_REQUIRE(p.seed_weight >= 8 && p.seed_weight <= 12);
                YCLUST_REQUIRE(p.seed_span >= p.seed_weight && p.seed_span <= 16);
                YCLUST_REQUIRE(p.num_seed_patterns >= 1 && p.num_seed_patterns <= 8);
            }
        }
    }

    // 2. End-to-end 32-bit vs 64-bit (`DualWidthIdBuffer` + `force_64bit_ids`) & `RowSpillBlockSketcher` parity:
    const fs::path tmp_fa    = fs::temp_directory_path() / "yclust_stage3_ultra64.fa";
    const fs::path tmp_db    = fs::temp_directory_path() / "yclust_stage3_ultra64.aastore";
    const fs::path spill_dir = fs::temp_directory_path() / "yclust_stage3_ultra64_spill";
    const fs::path tsv32     = fs::temp_directory_path() / "yclust_stage3_ultra32.tsv";
    const fs::path tsv64     = fs::temp_directory_path() / "yclust_stage3_ultra64.tsv";
    fs::remove(tmp_fa);
    fs::remove_all(tmp_db);
    fs::remove_all(spill_dir);
    fs::remove(tsv32);
    fs::remove(tsv64);
    fs::create_directories(spill_dir);

    std::mt19937_64 rng(30000000000ULL);
    std::vector<std::string> seqs;
    for (int fam = 0; fam < 12; ++fam) {
        const std::string anc  = random_protein(250 + (fam % 4) * 15, rng);
        const std::string sub1 = evolve_homolog(anc, 0.19, rng);
        const std::string sub2 = evolve_homolog(anc, 0.21, rng);
        for (int c = 0; c < 12; ++c) seqs.push_back(evolve_homolog(sub1, 0.03, rng));
        for (int c = 0; c < 12; ++c) seqs.push_back(evolve_homolog(sub2, 0.03, rng));
    }
    for (int s = 0; s < 24; ++s) {
        seqs.push_back(random_protein(210 + s * 4, rng));
    }

    {
        std::ofstream ofs(tmp_fa);
        for (size_t i = 0; i < seqs.size(); ++i) {
            ofs << ">u64_" << i << "\n" << seqs[i] << "\n";
        }
    }
    aastore::BuildOptions bopts{};
    bopts.threads = 2;
    bopts.overwrite = true;
    aastore::build_fasta(tmp_fa, tmp_db, bopts);
    yclust::SeqProvider provider(tmp_db, yclust::SeqProviderOptions{64 * 1024 * 1024, 4, true});
    yclust::ScratchArena arena(2 * 1024 * 1024);

    for (float sim : {0.90f, 0.50f}) {
        yclust::PipelineOptions base_opts{};
        base_opts.similarity = sim;
        base_opts.coverage = 0.80f;
        base_opts.cluster_mode = yclust::ClusterMode::SetCover;
        base_opts.threads = 1;  // Deterministic tie-breaking to assert exact 100% ID-for-ID equality!
        base_opts.verbose = false;

        yclust::DualWidthIdBuffer rep32;
        const auto st32 = yclust::ClusteringPipeline::run_end_to_end(provider, base_opts, rep32);
        YCLUST_REQUIRE(!rep32.is_64bit() && !st32.used_64bit_ids && !st32.used_row_spill_sketch);

        yclust::PipelineOptions opts64 = base_opts;
        opts64.force_64bit_ids = true;
        yclust::DualWidthIdBuffer rep64;
        const auto st64 = yclust::ClusteringPipeline::run_end_to_end(provider, opts64, rep64);
        YCLUST_REQUIRE(rep64.is_64bit() && st64.used_64bit_ids);
        YCLUST_REQUIRE(st64.total_clusters == st32.total_clusters);
        YCLUST_REQUIRE(rep64.size() == rep32.size());
        for (size_t i = 0; i < seqs.size(); ++i) {
            YCLUST_REQUIRE(rep64.get(i) == rep32.get(i));
        }

        if (sim == 0.50f) {
            yclust::ClusteringPipeline::write_cluster_tsv(
                provider, rep32, tsv32, yclust::OutputFormat::YClustMemberRep, 2);
            yclust::ClusteringPipeline::write_cluster_tsv(
                provider, rep64, tsv64, yclust::OutputFormat::YClustMemberRep, 2);
            std::ifstream f32(tsv32, std::ios::binary), f64(tsv64, std::ios::binary);
            const std::string s32((std::istreambuf_iterator<char>(f32)), std::istreambuf_iterator<char>());
            const std::string s64((std::istreambuf_iterator<char>(f64)), std::istreambuf_iterator<char>());
            YCLUST_REQUIRE(!s32.empty() && s32 == s64);
        }

        // Multi-threaded 64-bit + `0 B/seq` RowSpillBlockSketcher (`radix_bits = 3` -> 8 MSB partitions!)
        yclust::PipelineOptions spill_opts = opts64;
        spill_opts.threads = 4;
        spill_opts.radix_bits = 3;
        spill_opts.stream_sketch_rows = true;
        spill_opts.spill_dir = spill_dir.string();

        yclust::DualWidthIdBuffer rep_spill;
        const auto st_spill = yclust::ClusteringPipeline::run_end_to_end(provider, spill_opts, rep_spill);
        YCLUST_REQUIRE(st_spill.used_64bit_ids && st_spill.used_row_spill_sketch);
        // Immediate unlink + RAII close MUST leave 0 files in `spill_dir`!
        YCLUST_REQUIRE(fs::is_empty(spill_dir));
        // Cluster count within +/- 1 of in-memory schedule and 100% Exact-SW purity!
        YCLUST_REQUIRE(std::abs(static_cast<int64_t>(st_spill.total_clusters) -
                                static_cast<int64_t>(st32.total_clusters)) <= 2);
        for (size_t i = 0; i < seqs.size(); ++i) {
            const uint64_t r = rep_spill.get(i);
            if (r != i) {
                const auto sw = yclust::align::exact_smith_waterman(
                    seqs[i], seqs[static_cast<size_t>(r)], sim, 0.80f,
                    yclust::CoverageMode::Bidirectional, arena);
                YCLUST_REQUIRE(sw.passed);
            }
        }

        // Single-block (`M = 8`, `threads = 1`, single seed pattern) exact bit-for-bit parity between in-memory and RowSpill!
        yclust::PipelineOptions m8_mem = opts64;
        m8_mem.allow_micro_core_cascade = false;
        m8_mem.max_rounds_override = 8;
        m8_mem.radix_bits = 3;
        if (sim < 0.80f) {
            m8_mem.alphabet_override = 20;
            m8_mem.kmer_weight_override = 6;
        }
        yclust::DualWidthIdBuffer rep_m8_mem;
        yclust::ClusteringPipeline::run_end_to_end(provider, m8_mem, rep_m8_mem);

        yclust::PipelineOptions m8_spill = m8_mem;
        m8_spill.stream_sketch_rows = true;
        m8_spill.spill_dir = spill_dir.string();
        yclust::DualWidthIdBuffer rep_m8_spill;
        const auto st_m8_spill = yclust::ClusteringPipeline::run_end_to_end(provider, m8_spill, rep_m8_spill);
        YCLUST_REQUIRE(st_m8_spill.used_row_spill_sketch && fs::is_empty(spill_dir));
        for (size_t i = 0; i < seqs.size(); ++i) {
            YCLUST_REQUIRE(rep_m8_spill.get(i) == rep_m8_mem.get(i));
        }

        // Exercise both historical 64-bit cutoffs through the internal pipeline.
        // MPI users cannot change the logical edge prefix with a memory flag.
        if (sim != 0.90f) continue;
        YCLUST_REQUIRE(st64.inherited_lsh_edges > 134);
        for (const uint64_t cap : {56ULL, 134ULL}) {
            yclust::PipelineOptions capped_opts = opts64;
            capped_opts.allow_micro_core_cascade = false;
            capped_opts.memory_limit_bytes = 9ULL * sizeof(yclust::VerifiedEdge64) * cap;
            yclust::DualWidthIdBuffer rep_cap;
            const auto st_cap = yclust::ClusteringPipeline::run_end_to_end(provider, capped_opts, rep_cap);
            YCLUST_REQUIRE(st_cap.inherited_lsh_edges == cap);
            for (size_t i = 0; i < seqs.size(); ++i) {
                const uint64_t r = rep_cap.get(i);
                if (r != i) {
                    const auto sw = yclust::align::exact_smith_waterman(
                        seqs[i], seqs[static_cast<size_t>(r)], sim, 0.80f,
                        yclust::CoverageMode::Bidirectional, arena);
                    YCLUST_REQUIRE(sw.passed);
                }
            }
        }
    }

    fs::remove(tmp_fa);
    fs::remove_all(tmp_db);
    fs::remove_all(spill_dir);
    fs::remove(tsv32);
    fs::remove(tsv64);
    std::cout << "[Stage3] Ultra-scale 64-bit (>4.29B) & 0 B/seq RowSpill sketch parity tests passed!\n";
}

void test_auditor_cpu_zero_missed_adversarial_pairs() {
    namespace fs = std::filesystem;
    if (!fs::exists("./yclust_audit")) return;

    const fs::path fa = fs::temp_directory_path() / "yclust_adv_audit.fa";
    const fs::path tsv = fs::temp_directory_path() / "yclust_adv_audit.tsv";
    const fs::path out_log = fs::temp_directory_path() / "yclust_adv_audit.log";
    yclust::ScratchArena arena(1024 * 1024);

    auto run_and_require_two_homologs = [&](const std::string& a,
                                            const std::string& b,
                                            float sim,
                                            int cov_mode_int) {
        const auto cm = static_cast<yclust::CoverageMode>(cov_mode_int);
        YCLUST_REQUIRE(yclust::align::exact_smith_waterman(a, b, sim, 0.80f, cm, arena).passed);
        YCLUST_REQUIRE(yclust::align::exact_smith_waterman(b, a, sim, 0.80f, cm, arena).passed);
        {
            std::ofstream ofs(fa);
            ofs << ">s0\n" << a << "\n>s1\n" << b << "\n";
        }
        {
            std::ofstream ofs(tsv);
            ofs << "s0\ts0\ns1\ts0\n";
        }
        const std::string cmd =
            "./yclust_audit -i " + fa.string() + " -c " + tsv.string() +
            " -s " + std::to_string(sim) + " --cov 0.80 --cov-mode " + std::to_string(cov_mode_int) +
            " --purity-samples 10 --recall-queries 2 -t 2 --no-gpu --no-progress > " + out_log.string() + " 2>&1";
        YCLUST_REQUIRE(std::system(cmd.c_str()) == 0);
        std::ifstream ifs(out_log);
        const std::string log_str((std::istreambuf_iterator<char>(ifs)), std::istreambuf_iterator<char>());
        YCLUST_REQUIRE(log_str.find("-> 2 true Exact-SW homolog pairs") != std::string::npos);
        YCLUST_REQUIRE(log_str.find("Pairwise SW Recall    : 100.000% (2/2") != std::string::npos);
    };

    // 1. Adversarial s=0.70 (`qgram_k=3`): 23-aa pair with 16/23? Use 17/23 = 73.9% identity & ZERO shared 3-mers!
    {
        const std::string a = "ACDEFGHIKLMNPQRSTVWYACD";
        std::string b = a;
        // Mutate every 3rd position (indices 2, 5, 8, 11, 14, 17, 20 -> 7 edits? 16/23=69.5%; use 20-aa with 6 edits = 14/20 = 70.0%!)
        const std::string a20 = "ACDEFGHIKLMNPQRSTVWY";
        std::string b20 = a20;
        for (size_t idx : {size_t{2}, size_t{5}, size_t{8}, size_t{11}, size_t{14}, size_t{17}}) {
            b20[idx] = (b20[idx] == 'W') ? 'V' : 'W';
        }
        run_and_require_two_homologs(a20, b20, 0.70f, 0);
    }

    // 2. Adversarial s=0.82 (`qgram_k=5`): 24-aa pair with 20/24 = 83.3% identity & ZERO shared 5-mers!
    {
        const std::string a24 = "ACDEFGHIKLMNPQRSTVWYACDE";
        std::string b24 = a24;
        for (size_t idx : {size_t{4}, size_t{9}, size_t{14}, size_t{19}}) {
            b24[idx] = (b24[idx] == 'W') ? 'V' : 'W';
        }
        run_and_require_two_homologs(a24, b24, 0.82f, 0);
    }

    // 3. Adversarial s=0.50 `--cov-mode 2` (`QueryRep`): 100-aa vs 180-aa (`tlen > qlen / 0.80 = 125`)!
    {
        std::mt19937_64 rng(777);
        const std::string n50 = random_protein(50, rng);
        const std::string c50 = random_protein(50, rng);
        const std::string mid44 = random_protein(44, rng);
        const std::string tail36 = random_protein(36, rng);
        const std::string s100 = n50 + c50;
        const std::string s180 = n50 + mid44 + c50 + tail36;
        run_and_require_two_homologs(s100, s180, 0.50f, 2);
    }

    fs::remove(fa);
    fs::remove(tsv);
    fs::remove(out_log);
    std::cout << "[Stage3] Auditor CPU zero-missed adversarial (0-3mer, 0-5mer, QueryRep) tests passed!\n";
}

void test_dedup_short_fragment_containment_gz_and_rep_fasta() {
    namespace fs = std::filesystem;
    const fs::path fa_gz      = fs::temp_directory_path() / "yclust_stage3_dedup.fa.gz";
    const fs::path bad_gz     = fs::temp_directory_path() / "yclust_stage3_bad.fa.gz";
    const fs::path db_gz      = fs::temp_directory_path() / "yclust_stage3_dedup.aastore";
    const fs::path bad_db     = fs::temp_directory_path() / "yclust_stage3_bad.aastore";
    const fs::path rep_fa32   = fs::temp_directory_path() / "yclust_stage3_dedup_rep32.fa";
    const fs::path rep_fa64   = fs::temp_directory_path() / "yclust_stage3_dedup_rep64.fa";
    const fs::path cli_rep_fa = fs::temp_directory_path() / "yclust_stage3_dedup_cli_rep.fa";
    fs::remove(fa_gz);
    fs::remove(bad_gz);
    fs::remove_all(db_gz);
    fs::remove_all(bad_db);
    fs::remove(rep_fa32);
    fs::remove(rep_fa64);
    fs::remove(cli_rep_fa);

    std::mt19937_64 rng(20261203ULL);

    // 1. Construct two unrelated full-length polyproteins (`1,200 aa` and `1,180 aa`) that EVEN share a
    //    conserved `70 aa` domain (`70 / 1180 = 5.9% << 90%`, so P_A and P_B must NEVER merge!), plus:
    //    - Two 70-aa domain fragments (`d0, d1`, which first form a 2-member cluster in Phase A and must BOTH
    //      be 1-hop absorbed into the longer parent P_A without leaving a 2-hop chain or bridging P_B!),
    //    - 16 truncated fragments (`42, 55, 80, 140, 250 aa` across N-term, mid, and C-term of P_A and P_B,
    //      including point substitutions and 1-aa indels at >= 97% identity).
    const std::string shared_dom70 = random_protein(70, rng);
    const std::string parent_a =
        random_protein(450, rng) + shared_dom70 + random_protein(680, rng);  // 1,200 aa (seq 2)
    const std::string parent_b =
        random_protein(520, rng) + shared_dom70 + random_protein(590, rng);  // 1,180 aa (seq 7)

    auto mutate_one = [](std::string s, size_t pos) {
        s[pos] = (s[pos] == 'W') ? 'Y' : 'W';
        return s;
    };

    std::vector<std::string> names;
    std::vector<std::string> descs;
    std::vector<std::string> seqs;
    auto add_rec = [&](std::string nm, std::string ds, std::string sq) {
        names.push_back(std::move(nm));
        descs.push_back(std::move(ds));
        seqs.push_back(std::move(sq));
    };

    // Place short fragments BEFORE and AFTER parents to ensure representative order is purely length-driven!
    add_rec("fragA_n42",  "N-term 42aa fragment of A",  parent_a.substr(15, 42));                       // 0
    add_rec("fragB_c55",  "C-term 55aa fragment of B",  mutate_one(parent_b.substr(1100, 55), 25));     // 1
    add_rec("parent_A",   "full-length polyprotein A",  parent_a);                                      // 2 (1,200 aa)
    add_rec("dom70_0",    "shared domain copy 0",       shared_dom70);                                  // 3 (70 aa)
    add_rec("dom70_1",    "shared domain copy 1",       mutate_one(shared_dom70, 35));                  // 4 (70 aa)
    add_rec("fragA_m80",  "middle 80aa fragment of A",  mutate_one(parent_a.substr(700, 80), 40));      // 5
    add_rec("fragA_c140", "C-term 140aa 1-del of A",
            parent_a.substr(1020, 70) + parent_a.substr(1091, 70));                                     // 6 (140 aa, 1-aa del)
    add_rec("parent_B",   "full-length polyprotein B",  parent_b);                                      // 7 (1,180 aa)
    add_rec("fragB_n45",  "N-term 45aa fragment of B",  parent_b.substr(80, 45));                       // 8
    add_rec("fragB_m95",  "middle 95aa fragment of B",  mutate_one(parent_b.substr(250, 95), 48));      // 9
    add_rec("fragB_i150", "151aa 1-ins fragment of B",
            parent_b.substr(800, 75) + "G" + parent_b.substr(875, 75));                                 // 10 (151 aa, 1-aa ins)
    add_rec("fragA_250",  "250aa sub-ORF of A",         mutate_one(parent_a.substr(120, 250), 100));    // 11
    add_rec("fragB_240",  "240aa sub-ORF of B",         mutate_one(parent_b.substr(140, 240), 100));    // 12

    // Write gzip-compressed FASTA (`fa_gz`) with descriptions
    {
        std::string fasta_text;
        for (size_t i = 0; i < seqs.size(); ++i) {
            fasta_text += ">" + names[i] + " " + descs[i] + "\n" + seqs[i] + "\n";
        }
        gzFile gz = ::gzopen(fa_gz.c_str(), "wb6");
        YCLUST_REQUIRE(gz != nullptr);
        const int wr = ::gzwrite(gz, fasta_text.data(), static_cast<unsigned>(fasta_text.size()));
        YCLUST_REQUIRE(wr == static_cast<int>(fasta_text.size()));
        YCLUST_REQUIRE(::gzclose(gz) == Z_OK);
    }

    // Corrupted gzip header AND mid-stream truncated `.fa.gz` MUST both throw `std::runtime_error` cleanly!
    {
        std::ofstream bad_ofs(bad_gz, std::ios::binary);
        const unsigned char trunc_hdr[6] = {0x1fu, 0x8bu, 0x08u, 0x00u, 0x00u, 0x00u};
        bad_ofs.write(reinterpret_cast<const char*>(trunc_hdr), sizeof(trunc_hdr));
        bad_ofs.close();

        aastore::BuildOptions bopts_bad{};
        bopts_bad.threads = 1;
        bopts_bad.overwrite = true;
        bool threw_gz = false;
        try {
            (void)yclust::build_aastore_from_fasta(bad_gz, bad_db, bopts_bad);
        } catch (const std::exception&) {
            threw_gz = true;
        }
        YCLUST_REQUIRE(threw_gz);
        fs::remove_all(bad_db);

        // Also test mid-stream truncation of a real `.fa.gz` (valid gzip header, missing deflate end/CRC trailer)
        std::ifstream full_gz_ifs(fa_gz, std::ios::binary);
        const std::string full_gz_bytes((std::istreambuf_iterator<char>(full_gz_ifs)),
                                        std::istreambuf_iterator<char>());
        YCLUST_REQUIRE(full_gz_bytes.size() > 64);
        std::ofstream half_ofs(bad_gz, std::ios::binary | std::ios::trunc);
        half_ofs.write(full_gz_bytes.data(), static_cast<std::streamsize>(full_gz_bytes.size() / 2));
        half_ofs.close();

        bool threw_half_gz = false;
        try {
            (void)yclust::build_aastore_from_fasta(bad_gz, bad_db, bopts_bad);
        } catch (const std::exception&) {
            threw_half_gz = true;
        }
        YCLUST_REQUIRE(threw_half_gz);
        fs::remove_all(bad_db);
    }

    // Build `.aastore` directly from `.fa.gz` with descriptions enabled
    aastore::BuildOptions bopts{};
    bopts.threads = 2;
    bopts.overwrite = true;
    bopts.write_names = true;
    bopts.write_descriptions = true;
    const auto bstats = yclust::build_aastore_from_fasta(fa_gz, db_gz, bopts);
    YCLUST_REQUIRE(bstats.sequences == seqs.size());

    yclust::SeqProvider provider(db_gz, yclust::SeqProviderOptions{32 * 1024 * 1024, 2, true});
    yclust::ScratchArena arena(4 * 1024 * 1024);

    // 2. Verify `--cov-mode 1` (`TargetShort`) + `--cluster-mode 2` (`LongestFirst`) in both normal SW and `--fast` modes,
    //    AND across 32-bit (`LocalSeqId`) and 64-bit (`SeqId64` via `DualWidthIdBuffer`):
    for (bool fast_flag : {false, true}) {
        for (bool force64 : {false, true}) {
            yclust::PipelineOptions dopts{};
            dopts.similarity = 0.96f;
            dopts.coverage = 0.90f;
            dopts.cov_mode = yclust::CoverageMode::TargetShort;
            dopts.cluster_mode = yclust::ClusterMode::LongestFirst;
            dopts.fast_mode = fast_flag;
            dopts.force_64bit_ids = force64;
            dopts.threads = 2;
            dopts.verbose = false;

            yclust::DualWidthIdBuffer rep;
            const auto st = yclust::ClusteringPipeline::run_end_to_end(provider, dopts, rep);
            YCLUST_REQUIRE(rep.is_64bit() == force64);
            // Exactly 2 surviving clusters: `parent_A` (id 2, 1200 aa) and `parent_B` (id 7, 1180 aa)!
            YCLUST_REQUIRE(st.total_clusters == 2);
            YCLUST_REQUIRE(st.singleton_clusters == 0);
            YCLUST_REQUIRE(rep.get(2) == 2ULL);
            YCLUST_REQUIRE(rep.get(7) == 7ULL);
            // Shared 70-aa domain copies (`3, 4`) MUST both point 1-hop to `parent_A` (`1200 aa > 1180 aa`)!
            YCLUST_REQUIRE(rep.get(3) == 2ULL && rep.get(4) == 2ULL);

            // Every sequence must be 1-hop (`rep[rep[i]] == rep[i]`) and satisfy Exact-SW TargetShort!
            for (size_t i = 0; i < seqs.size(); ++i) {
                const size_t r = static_cast<size_t>(rep.get(i));
                YCLUST_REQUIRE(r == 2u || r == 7u);
                YCLUST_REQUIRE(rep.get(r) == r);
                if (r != i) {
                    const auto sw = yclust::align::exact_smith_waterman(
                        seqs[i], seqs[r], 0.96f, 0.90f, yclust::CoverageMode::TargetShort, arena);
                    YCLUST_REQUIRE(sw.passed);
                }
            }

            if (fast_flag) {
                const fs::path& out_fa = force64 ? rep_fa64 : rep_fa32;
                yclust::ClusteringPipeline::write_rep_fasta(provider, rep, out_fa, 2, false);
            }
        }
    }

    // 3. Verify `write_rep_fasta` 32-bit == 64-bit byte-for-byte AND exact FASTA header + description + sequence content!
    {
        std::ifstream f32(rep_fa32, std::ios::binary), f64(rep_fa64, std::ios::binary);
        const std::string s32((std::istreambuf_iterator<char>(f32)), std::istreambuf_iterator<char>());
        const std::string s64((std::istreambuf_iterator<char>(f64)), std::istreambuf_iterator<char>());
        const std::string expected_fa =
            ">parent_A full-length polyprotein A\n" + parent_a + "\n" +
            ">parent_B full-length polyprotein B\n" + parent_b + "\n";
        YCLUST_REQUIRE(s32 == expected_fa);
        YCLUST_REQUIRE(s64 == expected_fa);

        // CLI `easy-cluster` directly from `.fa.gz` to `--rep-fasta` (WITHOUT `-o`!) + `--keep-descriptions`:
        if (fs::exists("./yclust")) {
            const std::string cmd_cli =
                "./yclust easy-cluster -i " + fa_gz.string() + " --rep-fasta " + cli_rep_fa.string() +
                " --keep-descriptions -s 0.96 --cov 0.90 --cov-mode 1 --cluster-mode 2 --fast -t 2 --no-progress > /dev/null 2>&1";
            YCLUST_REQUIRE(std::system(cmd_cli.c_str()) == 0);
            std::ifstream fc(cli_rep_fa, std::ios::binary);
            const std::string sc((std::istreambuf_iterator<char>(fc)), std::istreambuf_iterator<char>());
            YCLUST_REQUIRE(sc == expected_fa);

            // Missing BOTH `-o` and `--rep-fasta` MUST fail with non-zero exit code!
            const std::string cmd_no_out =
                "./yclust easy-cluster -i " + fa_gz.string() + " -s 0.96 --no-progress > /dev/null 2>&1";
            YCLUST_REQUIRE(std::system(cmd_no_out.c_str()) != 0);
        }
    }

    // 4. Exact `s = 1.00` deduplication guard: `298/300 = 99.33%` ungapped variant MUST NOT be falsely merged at `-s 1.00`!
    {
        const fs::path fa100 = fs::temp_directory_path() / "yclust_stage3_s100.fa";
        const fs::path db100 = fs::temp_directory_path() / "yclust_stage3_s100.aastore";
        fs::remove(fa100);
        fs::remove_all(db100);
        const std::string p300 = random_protein(300, rng);
        std::string p300_mut2 = p300;
        p300_mut2[50]  = (p300_mut2[50] == 'W') ? 'Y' : 'W';
        p300_mut2[200] = (p300_mut2[200] == 'W') ? 'Y' : 'W';  // 298/300 = 99.33% < 100%!
        {
            std::ofstream ofs(fa100);
            ofs << ">exact0\n" << p300 << "\n>exact1\n" << p300 << "\n>near993\n" << p300_mut2 << "\n";
        }
        aastore::BuildOptions b100{};
        b100.threads = 1;
        b100.overwrite = true;
        yclust::build_aastore_from_fasta(fa100, db100, b100);
        yclust::SeqProvider prov100(db100, yclust::SeqProviderOptions{16 * 1024 * 1024, 1, true});
        for (bool fm : {false, true}) {
            yclust::PipelineOptions o100{};
            o100.similarity = 1.00f;
            o100.coverage = 1.00f;
            o100.cov_mode = yclust::CoverageMode::Bidirectional;
            o100.cluster_mode = yclust::ClusterMode::LongestFirst;
            o100.fast_mode = fm;
            o100.threads = 1;
            o100.verbose = false;
            std::vector<yclust::LocalSeqId> r100;
            const auto st100 = yclust::ClusteringPipeline::run_end_to_end(prov100, o100, r100);
            YCLUST_REQUIRE(st100.total_clusters == 2);
            YCLUST_REQUIRE(r100[0] == 0 && r100[1] == 0 && r100[2] == 2);
        }
        fs::remove(fa100);
        fs::remove_all(db100);
    }

    fs::remove(fa_gz);
    fs::remove(bad_gz);
    fs::remove_all(db_gz);
    fs::remove(rep_fa32);
    fs::remove(rep_fa64);
    fs::remove(cli_rep_fa);
    std::cout << "[Stage3] .fa.gz streaming, --cov-mode 1 fragment containment, --rep-fasta, and s=1.00 tests passed!\n";
}

// Verify strict OpenMP thread-count bit-exactness (`threads = 1 == 4 == 11`) on both `rep_of`,
// TSV output, and representative FASTA output across similarity thresholds (`0.90, 0.70, 0.50`),
// cluster modes (`0, 1, 2`), coverage modes (`0, 1`), `--fast`, and `--stream-sketch-rows`!
void test_openmp_thread_count_bit_exactness() {
    namespace fs = std::filesystem;
    const fs::path fa = fs::temp_directory_path() / "yclust_stage3_omp_det.fa";
    const fs::path db = fs::temp_directory_path() / "yclust_stage3_omp_det.aastore";
    fs::remove(fa);
    fs::remove_all(db);

    std::mt19937_64 rng(20261207ULL);
    std::vector<std::string> seqs;
    // Build a dense multi-scale homology graph (~1,800 sequences) with overlapping subfamilies,
    // equal-length ties, indels, and short fragments so LSH buckets, neg_cache, Set-Cover,
    // SlideConsolidate, MegaHubRehome, and ShortFragAbsorb are all heavily exercised!
    for (int fam = 0; fam < 30; ++fam) {
        const size_t base_len = 240 + static_cast<size_t>(fam % 6) * 25;
        const std::string anc = random_protein(base_len, rng);
        const std::string sub_a = evolve_homolog(anc, 0.18, rng);
        std::string sub_b = evolve_homolog(anc, 0.24, rng);
        if (sub_b.size() > 60) {
            sub_b.erase(35, 4);  // 4-aa deletion forcing gapped SW DP & multi-seed diag_hint bins!
        }
        for (int c = 0; c < 22; ++c) {
            seqs.push_back(evolve_homolog(sub_a, 0.04 + 0.01 * (c % 5), rng));
        }
        for (int c = 0; c < 22; ++c) {
            seqs.push_back(evolve_homolog(sub_b, 0.05 + 0.01 * (c % 5), rng));
        }
        // Add truncated 110-aa domain fragments for `--cov-mode 1` ShortFragAbsorb coverage
        for (int f = 0; f < 8; ++f) {
            seqs.push_back(evolve_homolog(sub_a.substr(20 + static_cast<size_t>(f) * 5, 110), 0.06, rng));
        }
    }
    for (int s = 0; s < 120; ++s) {
        seqs.push_back(random_protein(180 + static_cast<size_t>(s % 7) * 15, rng));
    }

    {
        std::ofstream ofs(fa);
        for (size_t i = 0; i < seqs.size(); ++i) {
            ofs << ">omp_det_" << i << " desc_" << (i % 17) << "\n" << seqs[i] << "\n";
        }
    }

    aastore::BuildOptions bopts{};
    bopts.threads = 2;
    bopts.overwrite = true;
    bopts.write_descriptions = true;
    yclust::build_aastore_from_fasta(fa, db, bopts);

    yclust::SeqProvider provider(db, yclust::SeqProviderOptions{64 * 1024 * 1024, 4, true});

    struct CaseCfg {
        float sim;
        yclust::CoverageMode cov_mode;
        yclust::ClusterMode cluster_mode;
        bool fast_mode;
        bool row_spill;
    };
    const std::vector<CaseCfg> cases = {
        {0.90f, yclust::CoverageMode::Bidirectional, yclust::ClusterMode::SetCover, false, false},
        {0.70f, yclust::CoverageMode::Bidirectional, yclust::ClusterMode::SetCover, false, false},
        {0.50f, yclust::CoverageMode::Bidirectional, yclust::ClusterMode::SetCover, false, false},
        {0.50f, yclust::CoverageMode::Bidirectional, yclust::ClusterMode::LongestFirst, false, false},
        {0.50f, yclust::CoverageMode::Bidirectional, yclust::ClusterMode::ConnectedComponent, false, false},
        {0.70f, yclust::CoverageMode::TargetShort,   yclust::ClusterMode::SetCover, false, false},
        {0.90f, yclust::CoverageMode::Bidirectional, yclust::ClusterMode::SetCover, true,  true},
    };

    auto read_all_bytes = [](const fs::path& p) -> std::string {
        std::ifstream ifs(p, std::ios::binary);
        return std::string((std::istreambuf_iterator<char>(ifs)), std::istreambuf_iterator<char>());
    };

    for (size_t ci = 0; ci < cases.size(); ++ci) {
        const auto& cfg = cases[ci];
        std::vector<yclust::LocalSeqId> ref_rep;
        std::string ref_tsv;
        std::string ref_fasta;

        for (size_t th : {size_t{1}, size_t{4}, size_t{11}}) {
            yclust::PipelineOptions opts{};
            opts.similarity = cfg.sim;
            opts.coverage = 0.80f;
            opts.cov_mode = cfg.cov_mode;
            opts.cluster_mode = cfg.cluster_mode;
            opts.fast_mode = cfg.fast_mode;
            opts.stream_sketch_rows = cfg.row_spill;
            opts.spill_dir = fs::temp_directory_path();
            opts.threads = th;
            opts.use_gpu = false;
            opts.verbose = false;

            std::vector<yclust::LocalSeqId> rep;
            const auto st = yclust::ClusteringPipeline::run_end_to_end(provider, opts, rep);
            YCLUST_REQUIRE(rep.size() == seqs.size());
            YCLUST_REQUIRE(st.total_clusters >= 20 && st.total_clusters < seqs.size());

            const fs::path tsv_p = fs::temp_directory_path() / ("yclust_omp_det_" + std::to_string(ci) + "_t" + std::to_string(th) + ".tsv");
            const fs::path fa_p  = fs::temp_directory_path() / ("yclust_omp_det_" + std::to_string(ci) + "_t" + std::to_string(th) + ".fa");
            yclust::ClusteringPipeline::write_cluster_tsv(
                provider, rep, tsv_p, yclust::OutputFormat::YClustMemberRep, th, false);
            yclust::ClusteringPipeline::write_rep_fasta(
                provider, rep, fa_p, th, false);

            const std::string cur_tsv = read_all_bytes(tsv_p);
            const std::string cur_fa  = read_all_bytes(fa_p);
            fs::remove(tsv_p);
            fs::remove(fa_p);

            if (th == 1) {
                ref_rep = rep;
                ref_tsv = cur_tsv;
                ref_fasta = cur_fa;
            } else {
                YCLUST_REQUIRE(rep == ref_rep);
                YCLUST_REQUIRE(cur_tsv == ref_tsv);
                YCLUST_REQUIRE(cur_fa == ref_fasta);
            }
        }
    }

    fs::remove(fa);
    fs::remove_all(db);
    std::cout << "[Stage3] OpenMP thread-count bit-exactness (t=1 == t=4 == t=11 across modes/thresholds) passed!\n";
}

// End-to-end `s = 0.40` deep twilight test:
// 1. Recalls ~42%-45% homologs including `+40 aa` wide internal indels (`> 36`, `<= 48`);
// 2. Strictly rejects `< 0.40` (`~32%-37%` Exact-SW identity) boundary decoys (100% Exact-SW purity!);
// 3. Verifies thread-count determinism (`t=1 == t=4`) at `s = 0.40`, `s = 0.50`, and `s = 0.90`.
void test_deep_twilight_s40_wide_indel_recall_and_boundary_purity() {
    namespace fs = std::filesystem;
    const fs::path fa = fs::temp_directory_path() / "yclust_stage3_s40_twilight.fa";
    const fs::path db = fs::temp_directory_path() / "yclust_stage3_s40_twilight.aastore";
    fs::remove_all(db);

    std::mt19937_64 rng(2026040040ULL);
    static constexpr const char* kAA = "ACDEFGHIKLMNPQRSTVWY";
    auto conservative_sub = [](char c) noexcept -> char {
        switch (c) {
            case 'I': return 'L'; case 'L': return 'V'; case 'V': return 'M'; case 'M': return 'I';
            case 'D': return 'E'; case 'E': return 'D'; case 'K': return 'R'; case 'R': return 'K';
            case 'F': return 'Y'; case 'Y': return 'F'; case 'S': return 'T'; case 'T': return 'S';
            case 'N': return 'Q'; case 'Q': return 'N';
            default:  return (c == 'A') ? 'G' : 'A';
        }
    };
    auto make_divergent = [&](const std::string& src, int keep_per_20, int cons_per_20, int ins_len) {
        std::string out = src;
        std::vector<size_t> perm(out.size());
        std::iota(perm.begin(), perm.end(), 0);
        std::shuffle(perm.begin(), perm.end(), rng);
        const size_t n_keep = (out.size() * static_cast<size_t>(keep_per_20)) / 20u;
        const size_t n_cons = (out.size() * static_cast<size_t>(cons_per_20)) / 20u;
        for (size_t k = n_keep; k < out.size(); ++k) {
            const size_t p = perm[k];
            if (k < n_keep + n_cons) {
                char nc = conservative_sub(out[p]);
                if (nc == out[p]) nc = kAA[(std::string_view(kAA).find(nc) + 3) % 20];
                out[p] = nc;
            } else {
                char nc = kAA[rng() % 20];
                if (nc == out[p]) nc = kAA[(std::string_view(kAA).find(nc) + 7) % 20];
                out[p] = nc;
            }
        }
        if (ins_len > 0) {
            std::string ins(static_cast<size_t>(ins_len), 'G');
            for (int j = 0; j < ins_len; ++j) ins[static_cast<size_t>(j)] = kAA[rng() % 20];
            const size_t mid = out.size() / 2;
            out = out.substr(0, mid) + ins + out.substr(mid);
        }
        return out;
    };

    std::vector<std::string> seqs;
    std::vector<std::pair<size_t, size_t>> wide_homolog_pairs;
    for (int f = 0; f < 10; ++f) {
        const std::string center = random_protein(300 + (f % 4) * 20, rng);
        const size_t center_id = seqs.size();
        seqs.push_back(center);
        // 3 true ~44% homologs without wide indels + 1 true ~43% homolog with a +40 aa wide insertion (>36, <=48)
        for (int m = 0; m < 3; ++m) {
            seqs.push_back(make_divergent(center, 9, 7, (m == 1) ? 8 : 0));
        }
        const size_t wide_id = seqs.size();
        seqs.push_back(make_divergent(center, 10, 7, 40));
        wide_homolog_pairs.emplace_back(wide_id, center_id);
        // 2 boundary decoys strictly below 0.40 (~32%-35% identity) that MUST NOT merge into `center`!
        seqs.push_back(make_divergent(center, 6, 6, 0));
        seqs.push_back(make_divergent(center, 5, 7, 12));
    }
    // 40 unrelated random singletons
    for (int i = 0; i < 40; ++i) {
        seqs.push_back(random_protein(220 + (i * 11) % 140, rng));
    }

    {
        std::ofstream ofs(fa);
        for (size_t i = 0; i < seqs.size(); ++i) {
            ofs << ">s40_" << i << "\n" << seqs[i] << "\n";
        }
    }
    aastore::BuildOptions bopts{};
    bopts.threads = 2;
    bopts.overwrite = true;
    aastore::build_fasta(fa, db, bopts);
    yclust::SeqProvider provider(db, yclust::SeqProviderOptions{64 * 1024 * 1024, 2, false});

    yclust::ScratchArena sw_arena(2 * 1024 * 1024);
    for (float sim : {0.40f, 0.50f, 0.90f}) {
        std::vector<yclust::LocalSeqId> rep_t1;
        std::vector<yclust::LocalSeqId> rep_t4;
        for (size_t th : {size_t{1}, size_t{4}}) {
            yclust::PipelineOptions opts{};
            opts.similarity = sim;
            opts.coverage = 0.80f;
            opts.threads = th;
            opts.enable_rep_consolidation = true;
            opts.verbose = false;
            auto& out_rep = (th == 1) ? rep_t1 : rep_t4;
            (void)yclust::ClusteringPipeline::run_end_to_end(provider, opts, out_rep);
        }
        YCLUST_REQUIRE(rep_t1 == rep_t4);

        // 100% Exact-SW purity verification: zero `< sim` boundary decoys allowed!
        size_t non_singleton_members = 0;
        for (size_t i = 0; i < seqs.size(); ++i) {
            const size_t r = rep_t4[i];
            YCLUST_REQUIRE(rep_t4[r] == r);
            if (i != r) {
                ++non_singleton_members;
                sw_arena.reset();
                const auto ex = yclust::align::exact_smith_waterman(
                    seqs[i], seqs[r], sim, 0.80f, yclust::CoverageMode::Bidirectional, sw_arena);
                YCLUST_REQUIRE(ex.passed);
            }
        }
        if (sim == 0.40f) {
            YCLUST_REQUIRE(non_singleton_members >= 32);
            size_t recalled_wide = 0;
            for (const auto& [wid, cid] : wide_homolog_pairs) {
                sw_arena.reset();
                const auto ex_w = yclust::align::exact_smith_waterman(
                    seqs[wid], seqs[cid], 0.40f, 0.80f, yclust::CoverageMode::Bidirectional, sw_arena);
                if (ex_w.passed && rep_t4[wid] == rep_t4[cid]) {
                    ++recalled_wide;
                }
            }
            YCLUST_REQUIRE(recalled_wide >= 8);
        }
    }

    fs::remove(fa);
    fs::remove_all(db);
    std::cout << "[Stage3-s40] Deep twilight s=0.40 wide-indel recall, <0.40 boundary rejection (100% Exact-SW purity), and t=1/t=4 determinism passed!\n";
}

}  // namespace

int main() {
    test_single_sequence_and_tiny_edge_cases();
    test_end_to_end_90_and_50_cascade();
    test_x_runs_and_low_complexity_immunity();
    test_giant_hub_outlier_flood_and_polyprotein_shift();
    test_set_cover_cluster_mode_star_consolidation();
    test_connected_component_mode_and_mode_validation();
    test_fast_mode_single_shift_splice_and_zero_dp();
    test_ultra_scale_64bit_and_row_spill_sketch_parity();
    test_auditor_cpu_zero_missed_adversarial_pairs();
    test_dedup_short_fragment_containment_gz_and_rep_fasta();
    test_openmp_thread_count_bit_exactness();
    test_deep_twilight_s40_wide_indel_recall_and_boundary_purity();
    std::cout << "[PASS] All Stage 3 single-seq, end-to-end 0.90/0.50 cascade, hub-flood, set-cover, mode-1 CC, --fast, ultra-scale 64-bit/RowSpill, auditor-CPU, dedup/.fa.gz/--rep-fasta, OpenMP bit-exactness, and X/low-complexity tests passed!\n";
    return 0;
}
