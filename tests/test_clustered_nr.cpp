#include "yclust/tools/clustered_nr_builder.hpp"

#include <zlib.h>

#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <unordered_map>
#include <vector>

#define YCLUST_REQUIRE(cond)                                                                 \
    do {                                                                                     \
        if (!(cond)) {                                                                       \
            std::cerr << "[FAIL] " << __FILE__ << ":" << __LINE__ << ": " #cond << "\n";     \
            std::exit(1);                                                                    \
        }                                                                                    \
    } while (0)

namespace {

std::string read_all(const std::filesystem::path& p) {
    std::ifstream ifs(p, std::ios::binary);
    return std::string((std::istreambuf_iterator<char>(ifs)), std::istreambuf_iterator<char>());
}

void write_gz_file(const std::filesystem::path& p, const std::string& content) {
    gzFile gz = gzopen(p.c_str(), "wb6");
    YCLUST_REQUIRE(gz != nullptr);
    const int wr = gzwrite(gz, content.data(), static_cast<unsigned>(content.size()));
    YCLUST_REQUIRE(wr == static_cast<int>(content.size()));
    YCLUST_REQUIRE(gzclose(gz) == Z_OK);
}

void test_defline_scoring_hierarchy() {
    using yclust::tools::score_ncbi_clustered_nr_defline;

    const int32_t sc_np_model =
        score_ncbi_clustered_nr_defline("NP_417811.1", "elongation factor Tu 1 [Escherichia coli str. K-12]");
    const int32_t sc_wp_multi =
        score_ncbi_clustered_nr_defline("WP_000123456.1", "MULTISPECIES: elongation factor Tu [Bacteria]");
    const int32_t sc_gb_func =
        score_ncbi_clustered_nr_defline("KAF987654.1", "elongation factor Tu [Klebsiella pneumoniae]");
    const int32_t sc_pdb_chain =
        score_ncbi_clustered_nr_defline("1EFC_A", "Chain A, Crystal structure of elongation factor Tu");
    const int32_t sc_np_hypo =
        score_ncbi_clustered_nr_defline("NP_999999.1", "hypothetical protein [Escherichia coli]");
    const int32_t sc_gb_hypo =
        score_ncbi_clustered_nr_defline("AAA00001.1", "unnamed protein product [uncultured bacterium]");

    YCLUST_REQUIRE(sc_np_model > sc_wp_multi);
    YCLUST_REQUIRE(sc_wp_multi > sc_gb_func);
    YCLUST_REQUIRE(sc_gb_func > sc_pdb_chain);
    // Informative GenBank functional title MUST beat even a RefSeq `hypothetical protein`!
    YCLUST_REQUIRE(sc_gb_func > sc_np_hypo);
    YCLUST_REQUIRE(sc_np_hypo > sc_gb_hypo);
}

void test_clustered_nr_end_to_end_modes() {
    namespace fs = std::filesystem;
    const fs::path work_dir = fs::temp_directory_path() / "yclust_test_clustered_nr";
    fs::remove_all(work_dir);
    fs::create_directories(work_dir / "sharded_tsv" / "group_0000");

    const std::string seq_c1_rep(175, 'A');   // > 160 aa -> wraps across 3 lines (80 + 80 + 15)
    const std::string seq_c1_mem(172, 'A');
    const std::string seq_c2_rep(95, 'G');    // 80 + 15
    const std::string seq_c2_mem1(93, 'G');
    const std::string seq_c2_mem2(92, 'G');
    const std::string seq_c3_sing(40, 'M');

    // Build synthetic raw NCBI `nr` FASTA containing Ctrl-A ('\x01') multi-deflines and edge cases
    std::ostringstream fa_ss;
    // Record 0 (Cluster 1 Rep): primary is uninformative GenBank, secondary Ctrl-A on SAME sequence is curated NP_!
    fa_ss << ">AAA00001.1 unnamed protein product [uncultured bacterium]\x01"
          << "NP_417811.1 elongation factor Tu 1 [Escherichia coli str. K-12]\x01"
          << "1EFC_A Chain A, EF-Tu\n"
          << seq_c1_rep << "\n";
    // Record 1 (Cluster 1 Member): lower-priority member with 2 Ctrl-A entries (including bare no-space before \x01)
    fa_ss << ">KAF11111.1\x01KAF11112.1 putative GTP-binding protein, partial [Klebsiella sp.]\n"
          << seq_c1_mem << "\n";
    // Record 2 (Cluster 2 Member 1, appears BEFORE Cluster 2 Rep!): has curated Homo sapiens NP_ functional title
    fa_ss << ">NP_000549.1 hemoglobin subunit alpha [Homo sapiens]\n"
          << seq_c2_mem1 << "\n";
    // Record 3 (Cluster 2 Rep): mathematical center sequence has ONLY a hypothetical WP_ title (no Ctrl-A!)
    fa_ss << ">WP_888888.1 hypothetical protein [Bacteria]\n"
          << seq_c2_rep << "\n";
    // Record 4 (Cluster 2 Member 2, appears AFTER Cluster 2 Rep): uncharacterized GenBank
    fa_ss << ">MBE22222.1 uncharacterized protein [environmental sample]\x01MBE22223.1 hypothetical protein\n"
          << seq_c2_mem2 << "\n";
    // Record 5 (Cluster 3 Singleton): reviewed Swiss-Prot
    fa_ss << ">P0A6N4.2 RecName: Full= Chaperonin GroEL [Escherichia coli]\n"
          << seq_c3_sing << "\n";

    const std::string fa_content = fa_ss.str();
    const fs::path fa_path = work_dir / "raw_nr.fasta";
    const fs::path fagz_path = work_dir / "raw_nr.fasta.gz";
    {
        std::ofstream ofs(fa_path, std::ios::binary);
        ofs << fa_content;
    }
    write_gz_file(fagz_path, fa_content);

    // 1. Write 2-part `--sharded-output` TSV directory matching exact record order `0..5`
    const std::string part0 =
        "AAA00001.1\tAAA00001.1\n"
        "KAF11111.1\tAAA00001.1\n"
        "NP_000549.1\tWP_888888.1\n";
    const std::string part1 =
        "WP_888888.1\tWP_888888.1\n"
        "MBE22222.1\tWP_888888.1\n"
        "P0A6N4.2\tP0A6N4.2\n";
    {
        std::ofstream p0(work_dir / "sharded_tsv" / "group_0000" / "part_000000.tsv", std::ios::binary);
        p0 << part0;
        std::ofstream p1(work_dir / "sharded_tsv" / "group_0000" / "part_000001.tsv", std::ios::binary);
        p1 << part1;
        std::ofstream mf(work_dir / "sharded_tsv" / "manifest.txt");
        mf << "magic YCLUST_SHARDED_OUTPUT_V1\n"
           << "kind cluster_tsv\n"
           << "num_parts 2\n"
           << "total_records 6\n"
           << "total_bytes " << (part0.size() + part1.size()) << "\n"
           << "part 0 3 " << part0.size() << " group_0000/part_000000.tsv\n"
           << "part 1 3 " << part1.size() << " group_0000/part_000001.tsv\n";
    }

    // Run `build_clustered_nr` with `-t 1` and `-t 4` on uncompressed FASTA + sharded TSV dir
    const fs::path out_fa_t1 = work_dir / "clustered_t1.fa";
    const fs::path out_mem_t1 = work_dir / "members_t1.tsv";
    const fs::path out_sum_t1 = work_dir / "summary_t1.tsv";

    yclust::tools::ClusteredNrOptions opts1{};
    opts1.input_fasta = fa_path;
    opts1.clusters_path = work_dir / "sharded_tsv";
    opts1.out_fasta = out_fa_t1;
    opts1.out_members_tsv = out_mem_t1;
    opts1.out_summary_tsv = out_sum_t1;
    opts1.threads = 1;
    opts1.line_width = 80;
    opts1.verbose = false;

    const auto st1 = yclust::tools::build_clustered_nr(opts1);
    YCLUST_REQUIRE(st1.used_ordered_fast_path);
    YCLUST_REQUIRE(st1.total_fasta_records == 6u);
    YCLUST_REQUIRE(st1.total_expanded_accessions == 10u);  // 3 + 2 + 1 + 1 + 2 + 1 = 10
    YCLUST_REQUIRE(st1.total_clusters == 3u);
    YCLUST_REQUIRE(st1.promoted_same_seq_rep_ids == 1u);   // AAA00001.1 -> NP_417811.1
    YCLUST_REQUIRE(st1.non_hypothetical_clusters == 3u);   // All 3 clusters now have clean functional titles!

    // Multi-threaded `-t 4` + `.fasta.gz` input + out-of-order MMseqs2-format TSV must produce 100% identical outputs!
    const fs::path unordered_mmseqs_tsv = work_dir / "unordered_mmseqs.tsv";
    {
        // Deliberately shuffled row order & `<rep>\t<member>` column order
        std::ofstream uofs(unordered_mmseqs_tsv);
        uofs << "P0A6N4.2\tP0A6N4.2\n"
             << "WP_888888.1\tMBE22222.1\n"
             << "WP_888888.1\tWP_888888.1\n"
             << "WP_888888.1\tNP_000549.1\n"
             << "AAA00001.1\tKAF11111.1\n"
             << "AAA00001.1\tAAA00001.1\n";
    }

    const fs::path out_fa_gz = work_dir / "clustered_gz.fa";
    const fs::path out_mem_gz = work_dir / "members_gz.tsv";
    yclust::tools::ClusteredNrOptions opts_gz{};
    opts_gz.input_fasta = fagz_path;
    opts_gz.clusters_path = unordered_mmseqs_tsv;
    opts_gz.out_fasta = out_fa_gz;
    opts_gz.out_members_tsv = out_mem_gz;
    opts_gz.mmseqs_tsv = true;
    opts_gz.threads = 4;
    opts_gz.line_width = 80;
    opts_gz.verbose = false;

    const auto st_gz = yclust::tools::build_clustered_nr(opts_gz);
    YCLUST_REQUIRE(!st_gz.used_ordered_fast_path);
    YCLUST_REQUIRE(read_all(out_fa_t1) == read_all(out_fa_gz));

    // Verify exact FASTA headers, zero Ctrl-A leakage, 80-col wrapping, and exact center sequences!
    const std::string fa_out = read_all(out_fa_t1);
    YCLUST_REQUIRE(fa_out.find('\x01') == std::string::npos);
    YCLUST_REQUIRE(fa_out.find(">NP_417811.1 elongation factor Tu 1 [Escherichia coli str. K-12]\n") != std::string::npos);
    YCLUST_REQUIRE(fa_out.find(">WP_888888.1 hemoglobin subunit alpha [Homo sapiens]\n") != std::string::npos);
    YCLUST_REQUIRE(fa_out.find(">P0A6N4.2 RecName: Full= Chaperonin GroEL [Escherichia coli]\n") != std::string::npos);

    // Verify 80-column wrapping & exact sequence preservation on `WP_888888.1` (`95` 'G's -> 80 + 15, NOT `NP_000549.1`'s 93!)
    const std::string expected_wp_block =
        ">WP_888888.1 hemoglobin subunit alpha [Homo sapiens]\n" +
        std::string(80, 'G') + "\n" + std::string(15, 'G') + "\n";
    YCLUST_REQUIRE(fa_out.find(expected_wp_block) != std::string::npos);

    // Verify all 10 expanded Ctrl-A accessions appear in `members_t1.tsv` mapped to promoted/canonical reps!
    std::unordered_map<std::string, std::string> mem_map;
    {
        std::ifstream mfs(out_mem_t1);
        std::string m, r;
        while (mfs >> m >> r) {
            mem_map[m] = r;
        }
    }
    YCLUST_REQUIRE(mem_map.size() == 10u);
    YCLUST_REQUIRE(mem_map["AAA00001.1"] == "NP_417811.1");
    YCLUST_REQUIRE(mem_map["NP_417811.1"] == "NP_417811.1");
    YCLUST_REQUIRE(mem_map["1EFC_A"] == "NP_417811.1");
    YCLUST_REQUIRE(mem_map["KAF11111.1"] == "NP_417811.1");
    YCLUST_REQUIRE(mem_map["KAF11112.1"] == "NP_417811.1");
    YCLUST_REQUIRE(mem_map["NP_000549.1"] == "WP_888888.1");
    YCLUST_REQUIRE(mem_map["WP_888888.1"] == "WP_888888.1");
    YCLUST_REQUIRE(mem_map["MBE22222.1"] == "WP_888888.1");
    YCLUST_REQUIRE(mem_map["MBE22223.1"] == "WP_888888.1");
    YCLUST_REQUIRE(mem_map["P0A6N4.2"] == "P0A6N4.2");

    fs::remove_all(work_dir);
}

void test_blastdbcmd_space_gt_multi_deflines() {
    namespace fs = std::filesystem;
    const fs::path work_dir = fs::temp_directory_path() / "yclust_test_clustered_nr_blastdbcmd";
    fs::remove_all(work_dir);
    fs::create_directories(work_dir);

    const std::string seq_c1_rep(105, 'V');
    const std::string seq_c1_mem(103, 'V');
    const std::string seq_c2_sing(60, 'L');

    // Simulate `blastdbcmd -entry all -outfmt "%f"` multi-defline output (`] >ACC ...`, `prf||...`, PDB `12GC_A`,
    // plus inline prose comparisons `"pH >7.5"` and `"mass >50kDa"` that MUST NOT be falsely split!)
    std::ostringstream fa_ss;
    fa_ss << ">12GC_A Chain A, Lysozyme C [Gallus gallus]"
          << " >prf||0907233A unnamed protein product [uncultured bacterium]"
          << " >NP_000509.1 enzyme active at pH >7.5 and mass >50kDa [Homo sapiens]"
          << " >CAA23774.1 beta-globin, partial [Homo sapiens]\n"
          << seq_c1_rep << "\n";
    fa_ss << ">WP_413685322.1 hypothetical protein [Proteus mirabilis]"
          << " >XNR99298.1 transposase [Proteus mirabilis]\n"
          << seq_c1_mem << "\n";
    fa_ss << ">KJX92028.1 decarboxylating dehydrogenase (length > 100 aa) [Escherichia coli]\n"
          << seq_c2_sing << "\n";

    const fs::path fa_path = work_dir / "nr_blastdbcmd.fasta";
    const fs::path tsv_path = work_dir / "clusters.tsv";
    {
        std::ofstream ofs(fa_path, std::ios::binary);
        ofs << fa_ss.str();
        std::ofstream tfs(tsv_path, std::ios::binary);
        tfs << "12GC_A\t12GC_A\n"
            << "WP_413685322.1\t12GC_A\n"
            << "KJX92028.1\tKJX92028.1\n";
    }

    yclust::tools::ClusteredNrOptions opts{};
    opts.input_fasta = fa_path;
    opts.clusters_path = tsv_path;
    opts.out_fasta = work_dir / "nr_cluster_seq.fasta";
    opts.out_members_tsv = work_dir / "nr_cluster_members.tsv";
    opts.out_summary_tsv = work_dir / "nr_cluster_summary.tsv";
    opts.threads = 2;
    opts.line_width = 80;
    opts.verbose = false;

    const auto st = yclust::tools::build_clustered_nr(opts);
    YCLUST_REQUIRE(st.used_ordered_fast_path);
    YCLUST_REQUIRE(st.total_fasta_records == 3u);
    YCLUST_REQUIRE(st.total_expanded_accessions == 7u);  // 4 + 2 + 1 = 7
    YCLUST_REQUIRE(st.total_clusters == 2u);
    YCLUST_REQUIRE(st.promoted_same_seq_rep_ids == 1u);  // 12GC_A -> NP_000509.1
    YCLUST_REQUIRE(st.non_hypothetical_clusters == 2u);

    const std::string fa_out = read_all(opts.out_fasta);
    // Inline `"pH >7.5 and mass >50kDa"` and `"(length > 100 aa)"` preserved intact, while all secondary ` >ACC` stripped!
    YCLUST_REQUIRE(
        fa_out.find(">NP_000509.1 enzyme active at pH >7.5 and mass >50kDa [Homo sapiens]\n") !=
        std::string::npos);
    YCLUST_REQUIRE(
        fa_out.find(">KJX92028.1 decarboxylating dehydrogenase (length > 100 aa) [Escherichia coli]\n") !=
        std::string::npos);
    YCLUST_REQUIRE(fa_out.find(" >prf||") == std::string::npos);
    YCLUST_REQUIRE(fa_out.find(" >CAA23774.1") == std::string::npos);

    std::unordered_map<std::string, std::string> mem_map;
    {
        std::ifstream mfs(opts.out_members_tsv);
        std::string m, r;
        while (mfs >> m >> r) {
            mem_map[m] = r;
        }
    }
    YCLUST_REQUIRE(mem_map.size() == 7u);
    YCLUST_REQUIRE(mem_map["12GC_A"] == "NP_000509.1");
    YCLUST_REQUIRE(mem_map["prf||0907233A"] == "NP_000509.1");
    YCLUST_REQUIRE(mem_map["NP_000509.1"] == "NP_000509.1");
    YCLUST_REQUIRE(mem_map["CAA23774.1"] == "NP_000509.1");
    YCLUST_REQUIRE(mem_map["WP_413685322.1"] == "NP_000509.1");
    YCLUST_REQUIRE(mem_map["XNR99298.1"] == "NP_000509.1");
    YCLUST_REQUIRE(mem_map["KJX92028.1"] == "KJX92028.1");

    fs::remove_all(work_dir);
}

}  // namespace

int main() {
    test_defline_scoring_hierarchy();
    test_clustered_nr_end_to_end_modes();
    test_blastdbcmd_space_gt_multi_deflines();
    std::cout << "[PASS] ClusteredNR Post-Processor Tests passed!\n";
    return 0;
}
