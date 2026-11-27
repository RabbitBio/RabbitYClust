#include "CLI11.hpp"
#include "kseq.h"
#include "yclust/align/cuda_aligner.hpp"
#include "yclust/align/exact_sw.hpp"
#include "yclust/core/arena.hpp"
#include "yclust/core/types.hpp"

#include <zlib.h>
#include <omp.h>

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <random>
#include <sstream>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>

KSEQ_INIT(gzFile, gzread)

namespace {

struct FastaDB {
    std::vector<std::string> names;
    std::vector<std::string> seqs;
    std::unordered_map<std::string, uint32_t> name_to_id;
};

FastaDB load_fasta(const std::string& path, uint32_t min_len) {
    FastaDB db;
    gzFile fp = gzopen(path.c_str(), "r");
    if (!fp) {
        throw std::runtime_error("Failed to open FASTA: " + path);
    }
    kseq_t* ks = kseq_init(fp);
    while (kseq_read(ks) >= 0) {
        if (ks->seq.l < min_len) continue;
        std::string name(ks->name.s, ks->name.l);
        if (!name.empty() && name[0] == '>') name.erase(0, 1);
        const uint32_t id = static_cast<uint32_t>(db.seqs.size());
        db.name_to_id[name] = id;
        db.names.push_back(std::move(name));
        db.seqs.emplace_back(ks->seq.s, ks->seq.l);
    }
    kseq_destroy(ks);
    gzclose(fp);
    return db;
}

std::string strip_gt(std::string s) {
    if (!s.empty() && s[0] == '>') s.erase(0, 1);
    return s;
}

// Parse cluster assignments into `rep_of[seq_id] = rep_seq_id`.
// Supports formats:
// - "yclust"  : `<member_name> <rep_name>` (whitespace separated)
// - "mmseqs"  : `<rep_name>\t<member_name>` (TSV)
// - "cdhit"   : CD-HIT `.clstr` file
std::vector<uint32_t> load_clusters(const std::string& path,
                                    const std::string& format,
                                    const FastaDB& db) {
    const uint32_t n = static_cast<uint32_t>(db.seqs.size());
    std::vector<uint32_t> rep_of(n, yclust::kInvalidLocalId);

    std::ifstream ifs(path);
    if (!ifs) {
        throw std::runtime_error("Failed to open cluster file: " + path);
    }

    std::string fmt = format;
    if (fmt == "auto" && path.size() >= 6 && path.substr(path.size() - 6) == ".clstr") {
        fmt = "cdhit";
    }

    auto resolve_token = [&](const std::string& tok) -> uint32_t {
        const std::string clean = strip_gt(tok);
        auto it = db.name_to_id.find(clean);
        if (it != db.name_to_id.end()) return it->second;
        // Fallback: numeric 0-based seq_id
        bool all_digits = !clean.empty() && std::all_of(clean.begin(), clean.end(), ::isdigit);
        if (all_digits) {
            uint64_t idx = std::stoull(clean);
            if (idx < n) return static_cast<uint32_t>(idx);
        }
        return yclust::kInvalidLocalId;
    };

    if (fmt == "cdhit") {
        std::vector<uint32_t> cur_members;
        uint32_t cur_rep = yclust::kInvalidLocalId;
        auto flush_cluster = [&]() {
            if (cur_members.empty()) return;
            if (cur_rep == yclust::kInvalidLocalId) cur_rep = cur_members[0];
            for (uint32_t m : cur_members) rep_of[m] = cur_rep;
            cur_members.clear();
            cur_rep = yclust::kInvalidLocalId;
        };

        std::string line;
        while (std::getline(ifs, line)) {
            if (line.empty()) continue;
            if (line[0] == '>') {
                flush_cluster();
                continue;
            }
            const auto gt_pos = line.find('>');
            const auto dots_pos = line.find("...", gt_pos == std::string::npos ? 0 : gt_pos);
            if (gt_pos != std::string::npos && dots_pos != std::string::npos && dots_pos > gt_pos + 1) {
                const std::string name = line.substr(gt_pos + 1, dots_pos - gt_pos - 1);
                const uint32_t id = resolve_token(name);
                if (id != yclust::kInvalidLocalId) {
                    cur_members.push_back(id);
                    if (line.find('*') != std::string::npos) {
                        cur_rep = id;
                    }
                }
            }
        }
        flush_cluster();
    } else {
        std::vector<std::pair<uint32_t, uint32_t>> raw_pairs;
        raw_pairs.reserve(n);
        std::string line;
        while (std::getline(ifs, line)) {
            if (line.empty() || line[0] == '#') continue;
            std::istringstream iss(line);
            std::string col1, col2;
            if (!(iss >> col1 >> col2)) continue;
            const uint32_t id1 = resolve_token(col1);
            const uint32_t id2 = resolve_token(col2);
            if (id1 == yclust::kInvalidLocalId || id2 == yclust::kInvalidLocalId) continue;
            raw_pairs.emplace_back(id1, id2);
        }

        if (fmt == "auto") {
            // Auto-detect `<member>\t<rep>` (yclust) vs `<rep>\t<member>` (mmseqs):
            // In any partition, each member appears once on the member column, whereas cluster
            // representatives appear >= 2 times on the rep column (and len(rep) >= len(member)).
            std::vector<uint32_t> freq1(n, 0), freq2(n, 0);
            uint64_t dup1 = 0, dup2 = 0;
            uint64_t col1_longer = 0, col2_longer = 0;
            for (const auto& [id1, id2] : raw_pairs) {
                if (++freq1[id1] == 2) ++dup1;
                if (++freq2[id2] == 2) ++dup2;
                if (id1 != id2) {
                    if (db.seqs[id1].size() > db.seqs[id2].size()) ++col1_longer;
                    else if (db.seqs[id2].size() > db.seqs[id1].size()) ++col2_longer;
                }
            }
            if (dup1 != dup2) {
                fmt = (dup1 > dup2) ? "mmseqs" : "yclust";
            } else {
                fmt = (col1_longer > col2_longer) ? "mmseqs" : "yclust";
            }
        }

        for (const auto& [id1, id2] : raw_pairs) {
            if (fmt == "mmseqs") {
                rep_of[id2] = id1;
            } else {
                rep_of[id1] = id2;
            }
        }
    }

    // Any unassigned sequence defaults to singleton representative of itself
    for (uint32_t i = 0; i < n; ++i) {
        if (rep_of[i] == yclust::kInvalidLocalId) rep_of[i] = i;
    }
    return rep_of;
}

// Compute Normalized Mutual Information (NMI) between two labelings in O(N).
double compute_nmi(const std::vector<uint32_t>& labels_a,
                   const std::vector<uint32_t>& labels_b) {
    const size_t n = labels_a.size();
    if (n == 0 || labels_b.size() != n) return 0.0;

    std::unordered_map<uint32_t, uint64_t> count_a;
    std::unordered_map<uint32_t, uint64_t> count_b;
    std::unordered_map<uint64_t, uint64_t> joint;
    count_a.reserve(n / 2 + 1);
    count_b.reserve(n / 2 + 1);
    joint.reserve(n);

    for (size_t i = 0; i < n; ++i) {
        ++count_a[labels_a[i]];
        ++count_b[labels_b[i]];
        const uint64_t key = (static_cast<uint64_t>(labels_a[i]) << 32) | labels_b[i];
        ++joint[key];
    }

    const double inv_n = 1.0 / static_cast<double>(n);
    double h_a = 0.0;
    for (const auto& [_, c] : count_a) {
        const double p = static_cast<double>(c) * inv_n;
        h_a -= p * std::log(p);
    }
    double h_b = 0.0;
    for (const auto& [_, c] : count_b) {
        const double p = static_cast<double>(c) * inv_n;
        h_b -= p * std::log(p);
    }
    if (h_a + h_b == 0.0) return 1.0;

    double mi = 0.0;
    for (const auto& [key, c_ij] : joint) {
        const uint32_t a = static_cast<uint32_t>(key >> 32);
        const uint32_t b = static_cast<uint32_t>(key & 0xFFFFFFFFu);
        const double p_ij = static_cast<double>(c_ij) * inv_n;
        const double p_i = static_cast<double>(count_a[a]) * inv_n;
        const double p_j = static_cast<double>(count_b[b]) * inv_n;
        mi += p_ij * std::log(p_ij / (p_i * p_j));
    }
    return (2.0 * mi) / (h_a + h_b);
}

}  // namespace

int main(int argc, char* argv[]) {
    CLI::App app{"yclust_audit — Exact Affine-Gap BLOSUM62 Smith-Waterman Clustering Auditor"};

    std::string fasta_path;
    std::string clstr_path;
    std::string clstr_format = "auto";
    std::string ref_clstr_path;
    std::string ref_format = "auto";
    float similarity = 0.90f;
    float coverage = 0.80f;
    int cov_mode_int = 0;
    uint32_t min_len = 0;
    uint32_t purity_samples = 50000;
    uint32_t recall_queries = 500;
    int threads = omp_get_max_threads();
    uint64_t seed = 42;
    bool no_gpu = false;

    app.add_option("-i,--input", fasta_path, "Input FASTA / FASTA.gz file")->required();
    app.add_option("-c,--clusters", clstr_path, "Evaluated clustering result file")->required();
    app.add_option("--format", clstr_format, "Cluster format: auto | yclust | mmseqs | cdhit");
    app.add_option("--ref-clusters", ref_clstr_path, "Optional reference cluster file for NMI comparison");
    app.add_option("--ref-format", ref_format, "Reference format: auto | yclust | mmseqs | cdhit");
    app.add_option("-s,--similarity", similarity, "Target sequence identity threshold (default 0.90)");
    app.add_option("--cov", coverage, "Target alignment coverage threshold (default 0.80)");
    app.add_option("--cov-mode", cov_mode_int, "Coverage mode: 0=bidirectional, 1=short, 2=rep");
    app.add_option("--min-len", min_len, "Minimum sequence length filter matching clustering run");
    app.add_option("--purity-samples", purity_samples, "Max <member, rep> pairs to audit for purity");
    app.add_option("--recall-queries", recall_queries, "Stratified queries for exhaustive all-vs-all SW recall");
    app.add_option("-t,--threads", threads, "OpenMP thread count");
    app.add_option("--seed", seed, "Random seed for stratified sampling");
    app.add_flag("--no-gpu", no_gpu, "Force CPU OpenMP execution even when CUDA GPUs are available");

    CLI11_PARSE(app, argc, argv);

    omp_set_num_threads(std::max(1, threads));
    const auto cov_mode = static_cast<yclust::CoverageMode>(std::clamp(cov_mode_int, 0, 2));

    const auto t0 = std::chrono::steady_clock::now();
    const FastaDB db = load_fasta(fasta_path, min_len);
    const uint32_t n = static_cast<uint32_t>(db.seqs.size());
    if (n == 0) {
        std::cerr << "Error: 0 sequences loaded from " << fasta_path << "\n";
        return 1;
    }

    const std::vector<uint32_t> rep_of = load_clusters(clstr_path, clstr_format, db);

    // 1. Cluster size distribution
    std::unordered_map<uint32_t, std::vector<uint32_t>> clusters;
    clusters.reserve(n / 2 + 1);
    std::vector<uint32_t> non_rep_members;
    non_rep_members.reserve(n);

    for (uint32_t i = 0; i < n; ++i) {
        clusters[rep_of[i]].push_back(i);
        if (rep_of[i] != i) {
            non_rep_members.push_back(i);
        }
    }

    std::vector<uint32_t> reps;
    std::vector<size_t> cluster_sizes;
    reps.reserve(clusters.size());
    cluster_sizes.reserve(clusters.size());
    size_t singletons = 0;
    for (const auto& [rep_id, members] : clusters) {
        reps.push_back(rep_id);
        cluster_sizes.push_back(members.size());
        if (members.size() == 1) ++singletons;
    }
    std::sort(cluster_sizes.begin(), cluster_sizes.end(), std::greater<size_t>());

    std::cout << "================ RabbitYClust Exact SW Audit Report ================\n"
              << "Sequences (N)         : " << n << "\n"
              << "Total Clusters        : " << clusters.size() << "\n"
              << "Singleton Clusters    : " << singletons << " ("
              << std::fixed << std::setprecision(2) << (100.0 * singletons / clusters.size()) << "%)\n"
              << "Largest Cluster Size  : " << (cluster_sizes.empty() ? 0 : cluster_sizes[0]) << "\n";

    // 2. Member-to-Representative Purity (Precision) Audit
    std::mt19937_64 rng(seed);
    if (non_rep_members.size() > purity_samples && purity_samples > 0) {
        std::shuffle(non_rep_members.begin(), non_rep_members.end(), rng);
        non_rep_members.resize(purity_samples);
    }

    std::unique_ptr<yclust::IBatchAligner> gpu_aligner;
#ifdef YCLUST_HAS_CUDA
    if (!no_gpu && yclust::CudaBatchAligner::available_gpu_count() > 0) {
        gpu_aligner = std::make_unique<yclust::CudaBatchAligner>(
            db.seqs, similarity, coverage, cov_mode);
        std::cout << "Audit Backend         : " << gpu_aligner->backend_name() << "\n";
    }
#endif

    uint64_t purity_passed = 0;
    double sum_member_identity = 0.0;
    const size_t eval_members = (purity_samples == 0) ? 0 : non_rep_members.size();

    if (eval_members > 0) {
        if (gpu_aligner) {
            std::vector<yclust::AlignPairTask> ptasks(eval_members);
            std::vector<yclust::AlignPairResult> pres(eval_members);
            for (size_t idx = 0; idx < eval_members; ++idx) {
                const uint32_t m = non_rep_members[idx];
                ptasks[idx] = yclust::AlignPairTask{m, rep_of[m], 0, 0};  // band_width=0 -> exact unbanded SW!
            }
            gpu_aligner->align_batch(ptasks.data(), pres.data(), eval_members);
            for (size_t idx = 0; idx < eval_members; ++idx) {
                sum_member_identity += pres[idx].identity;
                if (pres[idx].passed) ++purity_passed;
            }
        } else {
            #pragma omp parallel reduction(+:purity_passed, sum_member_identity)
            {
                yclust::ScratchArena arena(2ULL * 1024 * 1024);
                #pragma omp for schedule(dynamic, 32)
                for (size_t idx = 0; idx < eval_members; ++idx) {
                    const uint32_t m = non_rep_members[idx];
                    const uint32_t r = rep_of[m];
                    const auto sw = yclust::align::exact_smith_waterman(
                        db.seqs[m], db.seqs[r], similarity, coverage, cov_mode, arena);
                    sum_member_identity += sw.identity;
                    if (sw.passed) ++purity_passed;
                }
            }
        }
        std::cout << "Member->Rep Purity    : " << std::fixed << std::setprecision(3)
                  << (100.0 * purity_passed / eval_members) << "% ("
                  << purity_passed << "/" << eval_members
                  << ", mean_id=" << (sum_member_identity / eval_members) << ")\n";
    } else {
        std::cout << "Member->Rep Purity    : N/A (0 non-singleton members)\n";
    }

    // 3. Stratified All-vs-All Exact Smith-Waterman Recall & Over-Splitting Audit
    if (recall_queries > 0) {
        std::vector<uint32_t> all_ids(n);
        std::iota(all_ids.begin(), all_ids.end(), 0u);
        // Sort by length so stride sampling stratifies evenly across protein lengths!
        std::sort(all_ids.begin(), all_ids.end(), [&](uint32_t a, uint32_t b) {
            return db.seqs[a].size() != db.seqs[b].size()
                       ? db.seqs[a].size() < db.seqs[b].size()
                       : a < b;
        });

        const uint32_t q_count = std::min<uint32_t>(n, recall_queries);
        std::vector<uint32_t> queries;
        queries.reserve(q_count);
        for (uint32_t k = 0; k < q_count; ++k) {
            const size_t pos = (static_cast<size_t>(k) * n) / q_count;
            queries.push_back(all_ids[pos]);
        }

        // Precompute 26-letter uppercase residue histograms (32 x uint16_t) for 100% lossless
        // composition upper-bound pruning: in ANY alignment, exact matches <= sum_c min(cnt_q[c], cnt_t[c]).
        struct Hist32 {
            uint16_t c[32];
        };
        std::vector<Hist32> hists(n);
        #pragma omp parallel for schedule(static)
        for (uint32_t i = 0; i < n; ++i) {
            Hist32 h{};
            for (char ch : db.seqs[i]) {
                const unsigned char u = (static_cast<unsigned char>(ch) & ~0x20u);
                if (u >= 'A' && u <= 'Z' && u != 'X') {
                    const size_t slot = u & 31u;
                    if (h.c[slot] < 65535u) ++h.c[slot];
                }
            }
            hists[i] = h;
        }

        // Build candidate (qi, t) pairs surviving lossless length gate + lossless composition bound,
        // using binary search on `all_ids` (which is sorted by ascending sequence length).
        struct AuditPair {
            uint32_t qi;
            uint32_t target_id;
        };
        std::vector<std::vector<AuditPair>> thread_cands(static_cast<size_t>( std::max(1, threads) ));

        #pragma omp parallel
        {
            const int tid = omp_get_thread_num();
            auto& local_out = thread_cands[static_cast<size_t>(tid)];

            #pragma omp for schedule(dynamic, 1)
            for (uint32_t qi = 0; qi < q_count; ++qi) {
                const uint32_t q = queries[qi];
                const uint32_t qlen = static_cast<uint32_t>(db.seqs[q].size());
                const Hist32& hq = hists[q];

                // Tight length bounds for Bidirectional / QueryRep; full range for TargetShort
                size_t lo_idx = 0;
                size_t hi_idx = n;
                if (cov_mode != yclust::CoverageMode::TargetShort && coverage > 0.0f) {
                    const uint32_t min_tlen = static_cast<uint32_t>(
                        std::floor(static_cast<double>(qlen) * static_cast<double>(coverage) - 1e-4));
                    const uint32_t max_tlen = static_cast<uint32_t>(
                        std::ceil(static_cast<double>(qlen) / static_cast<double>(coverage) + 1e-4));
                    lo_idx = static_cast<size_t>(std::lower_bound(
                        all_ids.begin(), all_ids.end(), min_tlen,
                        [&](uint32_t id, uint32_t val) { return db.seqs[id].size() < val; }) - all_ids.begin());
                    hi_idx = static_cast<size_t>(std::upper_bound(
                        all_ids.begin(), all_ids.end(), max_tlen,
                        [&](uint32_t val, uint32_t id) { return val < db.seqs[id].size(); }) - all_ids.begin());
                }

                for (size_t pos = lo_idx; pos < hi_idx; ++pos) {
                    const uint32_t t = all_ids[pos];
                    if (t == q) continue;
                    const uint32_t tlen = static_cast<uint32_t>(db.seqs[t].size());
                    if (!yclust::pass_length_gate(qlen, tlen, coverage, cov_mode)) continue;

                    uint32_t min_req_cols = 0;
                    if (cov_mode == yclust::CoverageMode::TargetShort) {
                        min_req_cols = static_cast<uint32_t>(
                            std::floor(static_cast<double>(std::min(qlen, tlen)) * coverage - 1e-4));
                    } else {
                        min_req_cols = static_cast<uint32_t>(
                            std::floor(static_cast<double>(std::max(qlen, tlen)) * coverage - 1e-4));
                    }
                    const uint32_t req_matches = static_cast<uint32_t>(
                        std::floor(static_cast<double>(min_req_cols) * similarity - 1e-4));

                    const Hist32& ht = hists[t];
                    uint32_t max_possible_matches = 0;
                    for (int k = 0; k < 32; ++k) {
                        max_possible_matches += std::min(hq.c[k], ht.c[k]);
                    }
                    if (max_possible_matches >= req_matches) {
                        local_out.push_back(AuditPair{qi, t});
                    }
                }
            }
        }

        size_t total_cands = 0;
        for (const auto& v : thread_cands) total_cands += v.size();
        std::vector<AuditPair> cand_pairs;
        cand_pairs.reserve(total_cands);
        for (auto& v : thread_cands) {
            cand_pairs.insert(cand_pairs.end(), v.begin(), v.end());
            std::vector<AuditPair>().swap(v);
        }

        // Sort candidate pairs descending by `len(q) * len(t)` so longest exact SW pairs start first (zero stragglers!)
        std::sort(cand_pairs.begin(), cand_pairs.end(), [&](const AuditPair& a, const AuditPair& b) {
            const uint64_t wa = static_cast<uint64_t>(db.seqs[queries[a.qi]].size()) * db.seqs[a.target_id].size();
            const uint64_t wb = static_cast<uint64_t>(db.seqs[queries[b.qi]].size()) * db.seqs[b.target_id].size();
            return wa > wb;
        });

        uint64_t gt_homolog_pairs = 0;
        uint64_t recalled_same_cluster = 0;
        std::vector<std::atomic<uint8_t>> q_has_other_rep(q_count);
        std::vector<std::atomic<uint8_t>> q_has_longer(q_count);
        for (uint32_t qi = 0; qi < q_count; ++qi) {
            q_has_other_rep[qi].store(0, std::memory_order_relaxed);
            q_has_longer[qi].store(0, std::memory_order_relaxed);
        }

        if (gpu_aligner && !cand_pairs.empty()) {
            // Execute exact unbanded SW (`band_width = 0`) in 500k-pair batches across all GPUs!
            constexpr size_t kGpuBatch = 524288;
            std::vector<yclust::AlignPairTask> gtasks;
            std::vector<yclust::AlignPairResult> gres;
            for (size_t start = 0; start < cand_pairs.size(); start += kGpuBatch) {
                const size_t cnt = std::min<size_t>(kGpuBatch, cand_pairs.size() - start);
                gtasks.resize(cnt);
                gres.resize(cnt);
                #pragma omp parallel for schedule(static)
                for (size_t k = 0; k < cnt; ++k) {
                    const auto& cp = cand_pairs[start + k];
                    gtasks[k] = yclust::AlignPairTask{queries[cp.qi], cp.target_id, 0, 0};
                }
                gpu_aligner->align_batch(gtasks.data(), gres.data(), cnt);

                for (size_t k = 0; k < cnt; ++k) {
                    if (gres[k].passed) {
                        const uint32_t qi = cand_pairs[start + k].qi;
                        const uint32_t q  = queries[qi];
                        const uint32_t t  = cand_pairs[start + k].target_id;
                        ++gt_homolog_pairs;
                        if (rep_of[q] == rep_of[t]) ++recalled_same_cluster;
                        if (db.seqs[t].size() > db.seqs[q].size() ||
                            (db.seqs[t].size() == db.seqs[q].size() && t < q)) {
                            q_has_longer[qi].store(1, std::memory_order_relaxed);
                        }
                        if (rep_of[q] == q && rep_of[t] == t) {
                            q_has_other_rep[qi].store(1, std::memory_order_relaxed);
                        }
                    }
                }
            }
        } else {
            #pragma omp parallel reduction(+:gt_homolog_pairs, recalled_same_cluster)
            {
                yclust::ScratchArena arena(4ULL * 1024 * 1024);
                #pragma omp for schedule(dynamic, 16)
                for (size_t idx = 0; idx < cand_pairs.size(); ++idx) {
                    const uint32_t qi = cand_pairs[idx].qi;
                    const uint32_t q = queries[qi];
                    const uint32_t t = cand_pairs[idx].target_id;

                    const auto sw = yclust::align::exact_smith_waterman(
                        db.seqs[q], db.seqs[t], similarity, coverage, cov_mode, arena);
                    if (sw.passed) {
                        ++gt_homolog_pairs;
                        if (rep_of[q] == rep_of[t]) {
                            ++recalled_same_cluster;
                        }
                        if (db.seqs[t].size() > db.seqs[q].size() ||
                            (db.seqs[t].size() == db.seqs[q].size() && t < q)) {
                            q_has_longer[qi].store(1, std::memory_order_relaxed);
                        }
                        if (rep_of[q] == q && rep_of[t] == t) {
                            q_has_other_rep[qi].store(1, std::memory_order_relaxed);
                        }
                    }
                }
            }
        }

        uint64_t queries_with_longer_homolog = 0;
        uint64_t queries_properly_absorbed = 0;
        uint64_t sampled_reps = 0;
        uint64_t redundant_reps = 0;
        for (uint32_t qi = 0; qi < q_count; ++qi) {
            const uint32_t q = queries[qi];
            const bool q_is_rep = (rep_of[q] == q);
            if (q_has_longer[qi].load(std::memory_order_relaxed)) {
                ++queries_with_longer_homolog;
                if (!q_is_rep) ++queries_properly_absorbed;
            }
            if (q_is_rep) {
                ++sampled_reps;
                if (q_has_other_rep[qi].load(std::memory_order_relaxed)) ++redundant_reps;
            }
        }

        if (gt_homolog_pairs > 0) {
            std::cout << "Pairwise SW Recall    : " << std::fixed << std::setprecision(3)
                      << (100.0 * recalled_same_cluster / gt_homolog_pairs) << "% ("
                      << recalled_same_cluster << "/" << gt_homolog_pairs
                      << " across " << q_count << " stratified queries)\n";
        } else {
            std::cout << "Pairwise SW Recall    : 100.000% (0 true non-self homologs in sample)\n";
        }
        if (queries_with_longer_homolog > 0) {
            std::cout << "Greedy Cluster Recall : " << std::fixed << std::setprecision(3)
                      << (100.0 * queries_properly_absorbed / queries_with_longer_homolog) << "% ("
                      << queries_properly_absorbed << "/" << queries_with_longer_homolog
                      << " non-maximal homologs absorbed)\n";
        }
        if (sampled_reps > 0) {
            std::cout << "Rep Over-Splitting    : " << std::fixed << std::setprecision(3)
                      << (100.0 * redundant_reps / sampled_reps) << "% ("
                      << redundant_reps << "/" << sampled_reps << " sampled reps redundant)\n";
        }
    }

    // 4. Optional NMI vs reference clustering
    if (!ref_clstr_path.empty()) {
        const std::vector<uint32_t> ref_rep = load_clusters(ref_clstr_path, ref_format, db);
        const double nmi = compute_nmi(ref_rep, rep_of);
        std::cout << "NMI vs Reference      : " << std::fixed << std::setprecision(6) << nmi << "\n";
    }

    const double elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    std::cout << "Audit Elapsed Time    : " << std::fixed << std::setprecision(3) << elapsed << " s\n"
              << "====================================================================\n";
    return 0;
}
