#pragma once

#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <string>
#include <string_view>

namespace yclust::tools {

struct ClusteredNrOptions {
    std::filesystem::path input_fasta;          // Raw NCBI nr.fasta / nr.fa.gz (supports \x01 multi-deflines)
    std::filesystem::path clusters_path;        // yclust single TSV file OR --sharded-output directory
    std::filesystem::path out_fasta;            // Output ClusteredNR representative FASTA (nr_cluster_seq.fa)
    std::filesystem::path out_members_tsv;      // Optional \x01-expanded full membership TSV (<member_acc>\t<rep_acc>)
    std::filesystem::path out_summary_tsv;      // Optional per-cluster summary TSV
    size_t threads = 1;                         // OpenMP worker threads
    uint32_t line_width = 80;                   // FASTA sequence wrap width (default 80 for NCBI BLAST+; 0 = unwrapped)
    bool mmseqs_tsv = false;                    // Interpret input/output TSV as <rep>\t<member> instead of <member>\t<rep>
    bool keep_raw_rep_id = false;               // Do not promote curated RefSeq/Swiss-Prot ID from rep's own \x01 line
    bool append_cluster_size = false;           // Append ` [members=N]` suffix to FASTA deflines
    bool members_with_title = false;            // Emit 3rd column `<member_title>` in --out-members TSV
    bool verbose = true;
};

struct ClusteredNrStats {
    uint64_t total_fasta_records = 0;
    uint64_t total_expanded_accessions = 0;
    uint64_t total_clusters = 0;
    uint64_t promoted_same_seq_rep_ids = 0;
    uint64_t upgraded_homolog_titles = 0;
    uint64_t non_hypothetical_clusters = 0;
    bool used_ordered_fast_path = true;
    double load_tsv_seconds = 0.0;
    double pass1_score_seconds = 0.0;
    double pass2_write_seconds = 0.0;
    double total_seconds = 0.0;
};

// Deterministic NCBI ClusteredNR (`nr_cluster_seq`) defline quality scorer:
// Prioritizes curated RefSeq (`NP_/YP_/AP_`) & reviewed Swiss-Prot > model RefSeq (`XP_`) > PGAP (`WP_`) > INSDC,
// rewards major model organisms & specific functional descriptions, and heavily penalizes `hypothetical` /
// `uncharacterized` / `unnamed` / `unknown` / `LOW QUALITY` / `partial` / `fragment` titles.
int32_t score_ncbi_clustered_nr_defline(std::string_view accession, std::string_view title) noexcept;

ClusteredNrStats build_clustered_nr(const ClusteredNrOptions& opts);

}  // namespace yclust::tools
