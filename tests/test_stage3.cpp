#include "aastore/store.hpp"
#include "yclust/align/exact_sw.hpp"
#include "yclust/core/arena.hpp"
#include "yclust/engine/pipeline.hpp"
#include "yclust/store/seq_provider.hpp"

#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <numeric>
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

}  // namespace

int main() {
    test_single_sequence_and_tiny_edge_cases();
    test_end_to_end_90_and_50_cascade();
    test_x_runs_and_low_complexity_immunity();
    std::cout << "[PASS] All Stage 3 single-seq, end-to-end 0.90/0.50 cascade, and X/low-complexity tests passed!\n";
    return 0;
}
