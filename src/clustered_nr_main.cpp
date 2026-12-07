#include "yclust/tools/clustered_nr_builder.hpp"

#include "CLI11.hpp"

#include <exception>
#include <iostream>
#include <string>

int main(int argc, char** argv) {
    try {
        CLI::App app{
            "yclust_clustered_nr — Official NCBI ClusteredNR (nr_cluster_seq) Post-Processor\n"
            "Builds zero-split, annotation-prioritized ClusteredNR FASTA (RefSeq/Swiss-Prot title selection,\n"
            "Ctrl-A multi-defline stripping, 80-col BLAST+ wrapping) and Ctrl-A expanded membership TSVs."};

        yclust::tools::ClusteredNrOptions opts{};
        std::string in_fasta;
        std::string in_clusters;
        std::string out_fasta;
        std::string out_members;
        std::string out_summary;
        bool quiet = false;

        app.add_option("-i,--input", in_fasta,
                       "Input raw NCBI nr FASTA or FASTA.gz file (supports Ctrl-A multi-deflines)")
            ->required();
        app.add_option("-c,--clusters", in_clusters,
                       "Input cluster TSV file OR yclust --sharded-output directory (with manifest.txt)")
            ->required();
        app.add_option("-o,--out-fasta", out_fasta,
                       "Output NCBI ClusteredNR representative FASTA path (e.g. nr_cluster_seq.fasta)")
            ->required();
        app.add_option("-m,--out-members", out_members,
                       "Optional output Ctrl-A expanded full membership TSV (<member_acc>\\t<rep_acc>)");
        app.add_option("--out-summary", out_summary,
                       "Optional output per-cluster summary TSV (<rep>\\t<records>\\t<accessions>\\t<len>\\t<title_src>\\t<title>)");
        app.add_option("-t,--threads", opts.threads,
                       "Number of OpenMP worker threads (default 1)");
        app.add_option("--line-width", opts.line_width,
                       "FASTA sequence line wrap width (default 80 for NCBI makeblastdb; 0 = single-line)");
        app.add_flag("--mmseqs-tsv", opts.mmseqs_tsv,
                     "Read/write <rep>\\t<member> TSV column order instead of <member>\\t<rep>");
        app.add_flag("--keep-raw-rep-id", opts.keep_raw_rep_id,
                     "Keep primary FASTA accession as rep ID without promoting curated RefSeq/Swiss-Prot on same Ctrl-A line");
        app.add_flag("--append-cluster-size", opts.append_cluster_size,
                     "Append ' [members=N]' cluster size tag to output FASTA deflines");
        app.add_flag("--members-with-title", opts.members_with_title,
                     "Include 3rd column <member_title> in --out-members TSV");
        app.add_flag("-q,--quiet", quiet, "Suppress summary output to stderr");

        CLI11_PARSE(app, argc, argv);

        opts.input_fasta = in_fasta;
        opts.clusters_path = in_clusters;
        opts.out_fasta = out_fasta;
        opts.out_members_tsv = out_members;
        opts.out_summary_tsv = out_summary;
        opts.verbose = !quiet;

        (void)yclust::tools::build_clustered_nr(opts);
        return 0;
    } catch (const std::exception& ex) {
        std::cerr << "[yclust_clustered_nr ERROR] " << ex.what() << "\n";
        return 1;
    }
}
