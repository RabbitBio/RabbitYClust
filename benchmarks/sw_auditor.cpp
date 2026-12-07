#include "CLI11.hpp"
#include "ips2ra.hpp"
#include "kseq.h"
#ifdef YCLUST_HAS_CUDA
#include "cuda_allpairs_gt.hpp"
#endif
#include "yclust/align/cuda_aligner.hpp"
#include "yclust/align/exact_sw.hpp"
#include "yclust/core/arena.hpp"
#include "yclust/core/progress.hpp"
#include "yclust/core/types.hpp"
#include "yclust/store/seq_provider.hpp"

#include <zlib.h>
#include <omp.h>
#if defined(__unix__) || defined(__APPLE__)
#include <fcntl.h>
#include <unistd.h>
#endif

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <random>
#include <sstream>
#include <string>
#include <string_view>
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

template <size_t W>
inline int32_t eval_bitpal_lcs20_reg(const uint64_t* __restrict__ q_pm,
                                     const std::string& st,
                                     const uint8_t (&aa20_lut)[256],
                                     int32_t req_matches) noexcept {
    uint64_t V[W];
    for (size_t w = 0; w < W; ++w) V[w] = ~0ULL;
    const uint32_t tlen = static_cast<uint32_t>(st.size());
    const uint32_t chk1 = (tlen >= 96u) ? (tlen >> 1) : UINT32_MAX;
    const uint32_t chk2 = (tlen >= 96u) ? ((tlen * 3u) >> 2) : UINT32_MAX;
    for (uint32_t j = 0; j < tlen; ++j) {
        const uint8_t c = aa20_lut[static_cast<unsigned char>(st[j])];
        if (c < 20) {
            const uint64_t* __restrict__ pm = q_pm + static_cast<size_t>(c) * W;
            uint64_t carry = 0ULL;
            for (size_t w = 0; w < W; ++w) {
                const uint64_t vw = V[w];
                const uint64_t pw = pm[w];
                const uint64_t xw = vw & pw;
                const uint64_t s1 = vw + xw;
                const uint64_t c1 = (s1 < vw) ? 1ULL : 0ULL;
                const uint64_t s2 = s1 + carry;
                const uint64_t c2 = (s2 < s1) ? 1ULL : 0ULL;
                carry = c1 | c2;
                V[w] = s2 | (vw & ~pw);
            }
        }
        if (j == chk1 || j == chk2) {
            int32_t cur_lcs = static_cast<int32_t>(64u * W);
            for (size_t w = 0; w < W; ++w) cur_lcs -= __builtin_popcountll(V[w]);
            if (cur_lcs + static_cast<int32_t>(tlen - j - 1u) < req_matches) {
                return -1;
            }
        }
    }
    int32_t lcs_val = static_cast<int32_t>(64u * W);
    for (size_t w = 0; w < W; ++w) lcs_val -= __builtin_popcountll(V[w]);
    return lcs_val;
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

inline uint64_t hash64_name(std::string_view s) noexcept {
    uint64_t h = 14695981039346656037ULL;
    for (unsigned char c : s) {
        h ^= c;
        h *= 1099511628211ULL;
    }
    h ^= (h >> 33);
    h *= 0xff51afd7ed558ccdULL;
    h ^= (h >> 33);
    h *= 0xc4ceb9fe1a85ec53ULL;
    h ^= (h >> 33);
    return h;
}

FastaDB load_aastore_into_fastadb(const std::string& db_path, uint32_t min_len, int threads) {
    yclust::SeqProvider provider(
        db_path, yclust::SeqProviderOptions{64ULL * 1024 * 1024 * 1024, static_cast<size_t>(std::max(1, threads)), true});
    const auto& store = provider.raw_store();
    const uint64_t total_n = provider.num_sequences();

    FastaDB db;
    db.names.reserve(static_cast<size_t>(total_n));
    db.seqs.reserve(static_cast<size_t>(total_n));
    db.name_to_id.reserve(static_cast<size_t>(total_n));

    std::vector<aastore::SequenceId> cids;
    constexpr uint64_t kChunk = 65536;
    aastore::ReadOptions ro{};
    ro.threads = static_cast<size_t>(std::max(1, threads));
    ro.input_sorted = true;
    yclust::ScratchArena arena(32ULL * 1024 * 1024);
    std::vector<aastore::SequenceId> id_sc;
    std::vector<std::string_view> views;

    for (uint64_t b0 = 0; b0 < total_n; b0 += kChunk) {
        const uint64_t b1 = std::min<uint64_t>(total_n, b0 + kChunk);
        const size_t cnt = static_cast<size_t>(b1 - b0);
        cids.resize(cnt);
        std::vector<yclust::LocalSeqId> lids(cnt);
        size_t chars = 0;
        for (size_t k = 0; k < cnt; ++k) {
            cids[k] = b0 + k;
            lids[k] = static_cast<yclust::LocalSeqId>(b0 + k);
            chars += provider.length(lids[k]);
        }
        arena.reset();
        arena.ensure_capacity(chars + cnt * sizeof(char*) + 65536);
        views.resize(cnt);
        provider.fetch_into_arena(lids.data(), cnt, arena, views.data(), id_sc, true, ro.threads);
        const auto names = store.has_names()
                               ? store.batch_get_records(cids, aastore::RecordFields::Name, ro)
                               : aastore::RecordBatch{};

        for (size_t k = 0; k < cnt; ++k) {
            if (views[k].size() < min_len) continue;
            const uint32_t id = static_cast<uint32_t>(db.seqs.size());
            std::string nm = store.has_names() ? std::string(names.name_view(k)) : std::to_string(b0 + k);
            if (!nm.empty() && nm[0] == '>') nm.erase(0, 1);
            db.name_to_id[nm] = id;
            db.names.push_back(std::move(nm));
            db.seqs.emplace_back(views[k]);
        }
    }
    return db;
}

// Zero-OOM Streaming `.aastore` Auditor for 1M .. 707M+ sequences (`--recall-queries 0`):
// Streams TSV once (`< 8 GiB` RAM on 707M!), auto-detects `<member>\t<rep>` vs `<rep>\t<member>`,
// computes exact cluster counts / N*HHI / Top10 / 11-bin histogram via IPS2Ra parallel radix sort,
// resolves sampled sequence IDs in parallel AAStore chunks, and runs Exact Unbanded SW on Multi-GPU / OpenMP!
int run_streaming_aastore_audit(const std::string& db_path,
                                const std::vector<std::string>& clstr_paths,
                                const std::string& clstr_format,
                                float similarity,
                                float coverage,
                                yclust::CoverageMode cov_mode,
                                uint32_t purity_samples,
                                int threads,
                                uint64_t seed,
                                bool no_gpu,
                                bool show_progress) {
    const auto t0 = std::chrono::steady_clock::now();
    const int nthreads = std::max(1, threads);
    yclust::SeqProvider provider(db_path, yclust::SeqProviderOptions{0ULL, static_cast<size_t>(nthreads), false});
    const auto& store = provider.raw_store();
    const uint64_t total_n = store.size();

    std::unique_ptr<yclust::IBatchAligner> gpu_aligner;
#ifdef YCLUST_HAS_CUDA
    if (!no_gpu && yclust::CudaBatchAligner::available_gpu_count() > 0) {
        gpu_aligner = std::make_unique<yclust::CudaBatchAligner>(
            provider, similarity, coverage, cov_mode, 0, /*force_streaming=*/(total_n > 20000000ULL));
        std::cout << "Audit Backend         : " << gpu_aligner->backend_name() << "\n";
    }
#endif

    for (const std::string& tsv_path : clstr_paths) {
        const auto tc0 = std::chrono::steady_clock::now();
        FILE* fp = std::fopen(tsv_path.c_str(), "rb");
        if (!fp) {
            std::cerr << "Error opening cluster file: " << tsv_path << "\n";
            return 2;
        }
        std::vector<char> fbuf(32 * 1024 * 1024);
        std::setvbuf(fp, fbuf.data(), _IOFBF, fbuf.size());

        std::string fmt = clstr_format;
        std::vector<std::pair<std::string, std::string>> head_lines;
        char line[8192];
        if (fmt == "auto") {
            std::unordered_set<uint64_t> seen1, seen2;
            uint64_t dup1 = 0, dup2 = 0;
            while (head_lines.size() < 8192 && std::fgets(line, sizeof(line), fp)) {
                if (line[0] == '#' || line[0] == '\n' || line[0] == '\r') continue;
                char* sep = std::strpbrk(line, "\t ");
                if (!sep) continue;
                *sep = '\0';
                char* c2 = sep + 1;
                while (*c2 == '\t' || *c2 == ' ') ++c2;
                size_t l2 = std::strlen(c2);
                while (l2 > 0 && (c2[l2 - 1] == '\n' || c2[l2 - 1] == '\r' || c2[l2 - 1] == ' ')) c2[--l2] = '\0';
                std::string s1 = strip_gt(line);
                std::string s2 = strip_gt(std::string(c2, l2));
                if (!seen1.insert(hash64_name(s1)).second) ++dup1;
                if (!seen2.insert(hash64_name(s2)).second) ++dup2;
                head_lines.emplace_back(std::move(s1), std::move(s2));
            }
            fmt = (dup1 > dup2) ? "mmseqs" : "yclust";
        }

        std::vector<uint64_t> rep_hashes;
        rep_hashes.reserve(static_cast<size_t>(total_n + 1024));
        std::vector<std::pair<std::string, std::string>> sampled;
        sampled.reserve(purity_samples);
        std::mt19937_64 rng(seed);
        uint64_t non_singletons = 0;

        yclust::ProgressBar sbar("Stream Cluster TSV", total_n, show_progress);
        auto ingest_pair = [&](std::string_view c1, std::string_view c2) {
            const std::string_view mem = (fmt == "mmseqs") ? c2 : c1;
            const std::string_view rep = (fmt == "mmseqs") ? c1 : c2;
            rep_hashes.push_back(hash64_name(rep));
            if (mem == rep) return;
            ++non_singletons;
            if (purity_samples == 0) return;
            if (sampled.size() < purity_samples) {
                sampled.emplace_back(std::string(mem), std::string(rep));
            } else {
                const uint64_t j = rng() % non_singletons;
                if (j < purity_samples) {
                    sampled[static_cast<size_t>(j)] = {std::string(mem), std::string(rep)};
                }
            }
        };

        for (const auto& kv : head_lines) {
            ingest_pair(kv.first, kv.second);
        }
        sbar.add(head_lines.size());
        std::vector<std::pair<std::string, std::string>>().swap(head_lines);

        uint64_t batch_prog = 0;
        while (std::fgets(line, sizeof(line), fp)) {
            if (line[0] == '#' || line[0] == '\n' || line[0] == '\r') continue;
            char* sep = std::strpbrk(line, "\t ");
            if (!sep) continue;
            *sep = '\0';
            char* c2 = sep + 1;
            while (*c2 == '\t' || *c2 == ' ') ++c2;
            size_t l2 = std::strlen(c2);
            while (l2 > 0 && (c2[l2 - 1] == '\n' || c2[l2 - 1] == '\r' || c2[l2 - 1] == ' ')) c2[--l2] = '\0';
            std::string_view sv1(line);
            if (!sv1.empty() && sv1.front() == '>') sv1.remove_prefix(1);
            std::string_view sv2(c2, l2);
            if (!sv2.empty() && sv2.front() == '>') sv2.remove_prefix(1);
            ingest_pair(sv1, sv2);
            if (++batch_prog == 65536) {
                sbar.add(65536);
                batch_prog = 0;
            }
        }
        if (batch_prog > 0) sbar.add(batch_prog);
        sbar.finish();
        std::fclose(fp);

        const uint64_t total_rows = rep_hashes.size();
        ips2ra::parallel::sort(
            rep_hashes.begin(), rep_hashes.end(), [](uint64_t x) noexcept { return x; }, nthreads);

        constexpr size_t kBinLo[11] = {1, 2, 3, 5, 9, 17, 33, 65, 129, 513, 2049};
        constexpr size_t kBinHi[11] = {1, 2, 4, 8, 16, 32, 64, 128, 512, 2048, SIZE_MAX};
        constexpr const char* kBinLbl[11] = {
            "1", "2", "3-4", "5-8", "9-16", "17-32", "33-64", "65-128", "129-512", "513-2k", ">2k"};
        uint64_t b_cl[11] = {};
        uint64_t b_sq[11] = {};
        uint64_t total_clusters = 0, singletons = 0;
        double sum_sq = 0.0;
        std::vector<std::pair<uint64_t, uint64_t>> top10;

        size_t s = 0;
        while (s < rep_hashes.size()) {
            size_t e = s + 1;
            while (e < rep_hashes.size() && rep_hashes[e] == rep_hashes[s]) ++e;
            const uint64_t sz = e - s;
            ++total_clusters;
            if (sz == 1) ++singletons;
            sum_sq += static_cast<double>(sz) * static_cast<double>(sz);
            for (int b = 0; b < 11; ++b) {
                if (sz >= kBinLo[b] && sz <= kBinHi[b]) {
                    ++b_cl[b];
                    b_sq[b] += sz;
                    break;
                }
            }
            if (top10.size() < 10 || sz > top10.back().first) {
                top10.emplace_back(sz, rep_hashes[s]);
                std::sort(top10.begin(), top10.end(),
                          [](const auto& a, const auto& b) { return a.first > b.first; });
                if (top10.size() > 10) top10.resize(10);
            }
            s = e;
        }
        std::vector<uint64_t>().swap(rep_hashes);

        // Resolve sampled member/rep names AND Top-10 representative names in parallel AAStore chunks
        constexpr size_t kBloomBits = 1ULL << 23;
        std::vector<uint64_t> bloom(kBloomBits / 64, 0ULL);
        std::unordered_map<std::string, std::atomic<uint32_t>> needed;
        needed.reserve(sampled.size() * 2 + 1024);
        for (const auto& kv : sampled) {
            needed[kv.first].store(UINT32_MAX, std::memory_order_relaxed);
            needed[kv.second].store(UINT32_MAX, std::memory_order_relaxed);
            const uint64_t h1 = hash64_name(kv.first) & (kBloomBits - 1);
            const uint64_t h2 = hash64_name(kv.second) & (kBloomBits - 1);
            bloom[h1 >> 6] |= (1ULL << (h1 & 63));
            bloom[h2 >> 6] |= (1ULL << (h2 & 63));
        }
        std::vector<std::string> top10_names(top10.size(), "?");

        if (store.has_names()) {
            constexpr uint64_t kNameChunk = 4194304;
            const uint64_t num_chunks = (total_n + kNameChunk - 1) / kNameChunk;
            aastore::ReadOptions ro{};
            ro.threads = static_cast<size_t>(nthreads);
            ro.input_sorted = true;
            yclust::ProgressBar nbar("Resolve AAStore IDs", total_n, show_progress);

            for (uint64_t c = 0; c < num_chunks; ++c) {
                const uint64_t b0 = c * kNameChunk;
                const uint64_t b1 = std::min<uint64_t>(total_n, b0 + kNameChunk);
                const size_t cnt = static_cast<size_t>(b1 - b0);
                std::vector<aastore::SequenceId> cids(cnt);
                #pragma omp parallel for schedule(static) num_threads(nthreads)
                for (size_t k = 0; k < cnt; ++k) cids[k] = b0 + k;
                const auto names = store.batch_get_records(cids, aastore::RecordFields::Name, ro);

                #pragma omp parallel for schedule(static) num_threads(nthreads)
                for (size_t k = 0; k < cnt; ++k) {
                    std::string_view sv = names.name_view(k);
                    if (!sv.empty() && sv.front() == '>') sv.remove_prefix(1);
                    const uint64_t hfull = hash64_name(sv);
                    for (size_t ti = 0; ti < top10.size(); ++ti) {
                        if (top10[ti].second == hfull) {
                            #pragma omp critical
                            { top10_names[ti] = std::string(sv); }
                        }
                    }
                    const uint64_t hb = hfull & (kBloomBits - 1);
                    if ((bloom[hb >> 6] & (1ULL << (hb & 63))) == 0) continue;
                    auto it = needed.find(std::string(sv));
                    if (it != needed.end()) {
                        it->second.store(static_cast<uint32_t>(b0 + k), std::memory_order_relaxed);
                    }
                }
                nbar.add(cnt);
            }
            nbar.finish();
        } else {
            for (auto& kv : needed) {
                if (!kv.first.empty() && std::all_of(kv.first.begin(), kv.first.end(), ::isdigit)) {
                    const uint64_t idx = std::stoull(kv.first);
                    if (idx < total_n) kv.second.store(static_cast<uint32_t>(idx), std::memory_order_relaxed);
                }
            }
        }

        std::vector<yclust::AlignPairTask> ptasks;
        ptasks.reserve(sampled.size());
        for (const auto& kv : sampled) {
            const uint32_t mid = needed[kv.first].load(std::memory_order_relaxed);
            const uint32_t rid = needed[kv.second].load(std::memory_order_relaxed);
            if (mid != UINT32_MAX && rid != UINT32_MAX) {
                ptasks.push_back(yclust::AlignPairTask{mid, rid, 0, 0});
            }
        }

        uint64_t passed = 0;
        const size_t valid_pairs = ptasks.size();
        double sum_id = 0.0;
        if (valid_pairs > 0) {
            if (gpu_aligner) {
                std::vector<yclust::AlignPairResult> pres(valid_pairs);
                gpu_aligner->align_batch(ptasks.data(), pres.data(), valid_pairs);
                for (size_t k = 0; k < valid_pairs; ++k) {
                    sum_id += pres[k].identity;
                    if (pres[k].passed) ++passed;
                }
            } else {
                #pragma omp parallel num_threads(nthreads) reduction(+:passed, sum_id)
                {
                    yclust::ScratchArena arena(16ULL * 1024 * 1024);
                    std::vector<aastore::SequenceId> sc;
                    #pragma omp for schedule(dynamic, 16)
                    for (size_t k = 0; k < valid_pairs; ++k) {
                        const uint32_t mid = ptasks[k].query_id;
                        const uint32_t rid = ptasks[k].target_id;
                        arena.reset();
                        arena.ensure_capacity(provider.length(mid) + provider.length(rid) + (4ULL * 1024 * 1024));
                        yclust::LocalSeqId pids[2] = {mid, rid};
                        std::string_view views[2];
                        provider.fetch_into_arena(pids, 2, arena, views, sc, false);
                        const auto sw = yclust::align::exact_smith_waterman(
                            views[0], views[1], similarity, coverage, cov_mode, arena);
                        sum_id += sw.identity;
                        if (sw.passed) ++passed;
                    }
                }
            }
        }

        const double file_sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - tc0).count();
        std::cout << "================ Audit: " << tsv_path << " ================\n"
                  << "Sequences (N)         : " << total_rows << "\n"
                  << "Total Clusters        : " << total_clusters << "\n"
                  << "Singleton Clusters    : " << singletons << " ("
                  << std::fixed << std::setprecision(2)
                  << (total_clusters ? (100.0 * singletons / total_clusters) : 0.0) << "%)\n"
                  << "Largest Cluster Size  : " << (top10.empty() ? 0 : top10[0].first)
                  << " (" << (top10_names.empty() ? "?" : top10_names[0]) << ")\n"
                  << "N*HHI Concentration   : " << std::setprecision(2)
                  << (total_rows ? (sum_sq / total_rows) : 0.0) << "\n"
                  << "Top10Clusters         :";
        for (size_t ti = 0; ti < top10.size(); ++ti) {
            std::cout << " " << top10_names[ti] << "=" << top10[ti].first;
        }
        std::cout << "\nSizeHistogram (bin:clusters:seqs):";
        for (int b = 0; b < 11; ++b) {
            std::cout << " " << kBinLbl[b] << ":" << b_cl[b] << ":" << b_sq[b];
        }
        std::cout << "\n";
        if (valid_pairs > 0) {
            std::cout << "Member->Rep Purity    : " << std::fixed << std::setprecision(3)
                      << (100.0 * passed / valid_pairs) << "% ("
                      << passed << "/" << valid_pairs
                      << ", mean_id=" << std::setprecision(4) << (sum_id / valid_pairs) << ")\n";
        } else {
            std::cout << "Member->Rep Purity    : N/A (0 non-singleton members)\n";
        }
        std::cout << "File Audit Time       : " << std::setprecision(2) << file_sec << " s\n";
    }

    const double elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    std::cout << "Audit Elapsed Time    : " << std::fixed << std::setprecision(3) << elapsed << " s\n"
              << "====================================================================\n";
    return 0;
}

// Zero-OOM Streaming Raw FASTA Auditor for multi-hundred-GB FASTAs (e.g. `707M nr-2024.fasta`, `--recall-queries 0`):
// Streams TSV once (`< 6 GiB` RAM on 707M!), computes exact cluster statistics via IPS2Ra parallel radix sort,
// reservoir-samples `purity_samples` `<member, rep>` pairs, resolves ONLY the `<= 2 * purity_samples` needed
// sequences via parallel 128 MiB `pread` windows + L3 Bloom filter (`< 10 GiB` total RSS!), and runs Exact Unbanded SW!
int run_streaming_fasta_audit(const std::string& fasta_path,
                              const std::vector<std::string>& clstr_paths,
                              const std::string& clstr_format,
                              float similarity,
                              float coverage,
                              yclust::CoverageMode cov_mode,
                              uint32_t purity_samples,
                              int threads,
                              uint64_t seed,
                              bool no_gpu,
                              bool show_progress) {
    const auto t0 = std::chrono::steady_clock::now();
    const int nthreads = std::max(1, threads);

    for (const std::string& tsv_path : clstr_paths) {
        const auto tc0 = std::chrono::steady_clock::now();
        FILE* fp = std::fopen(tsv_path.c_str(), "rb");
        if (!fp) {
            std::cerr << "Error opening cluster file: " << tsv_path << "\n";
            return 2;
        }
        std::vector<char> fbuf(32 * 1024 * 1024);
        std::setvbuf(fp, fbuf.data(), _IOFBF, fbuf.size());

        std::string fmt = clstr_format;
        std::vector<std::pair<std::string, std::string>> head_lines;
        char line[8192];
        if (fmt == "auto") {
            std::unordered_set<uint64_t> seen1, seen2;
            uint64_t dup1 = 0, dup2 = 0;
            while (head_lines.size() < 8192 && std::fgets(line, sizeof(line), fp)) {
                if (line[0] == '#' || line[0] == '\n' || line[0] == '\r') continue;
                char* sep = std::strpbrk(line, "\t ");
                if (!sep) continue;
                *sep = '\0';
                char* c2 = sep + 1;
                while (*c2 == '\t' || *c2 == ' ') ++c2;
                size_t l2 = std::strlen(c2);
                while (l2 > 0 && (c2[l2 - 1] == '\n' || c2[l2 - 1] == '\r' || c2[l2 - 1] == ' ')) c2[--l2] = '\0';
                std::string s1 = strip_gt(line);
                std::string s2 = strip_gt(std::string(c2, l2));
                if (!seen1.insert(hash64_name(s1)).second) ++dup1;
                if (!seen2.insert(hash64_name(s2)).second) ++dup2;
                head_lines.emplace_back(std::move(s1), std::move(s2));
            }
            fmt = (dup1 > dup2) ? "mmseqs" : "yclust";
        }

        std::vector<uint64_t> rep_hashes;
        rep_hashes.reserve(1ULL << 24);
        std::vector<std::pair<std::string, std::string>> sampled;
        sampled.reserve(purity_samples);
        std::mt19937_64 rng(seed);
        uint64_t non_singletons = 0;

        auto ingest_pair = [&](std::string_view c1, std::string_view c2) {
            const std::string_view mem = (fmt == "mmseqs") ? c2 : c1;
            const std::string_view rep = (fmt == "mmseqs") ? c1 : c2;
            rep_hashes.push_back(hash64_name(rep));
            if (mem == rep) return;
            ++non_singletons;
            if (purity_samples == 0) return;
            if (sampled.size() < purity_samples) {
                sampled.emplace_back(std::string(mem), std::string(rep));
            } else {
                const uint64_t j = rng() % non_singletons;
                if (j < purity_samples) {
                    sampled[static_cast<size_t>(j)] = {std::string(mem), std::string(rep)};
                }
            }
        };

        for (const auto& kv : head_lines) ingest_pair(kv.first, kv.second);
        std::vector<std::pair<std::string, std::string>>().swap(head_lines);

        while (std::fgets(line, sizeof(line), fp)) {
            if (line[0] == '#' || line[0] == '\n' || line[0] == '\r') continue;
            char* sep = std::strpbrk(line, "\t ");
            if (!sep) continue;
            *sep = '\0';
            char* c2 = sep + 1;
            while (*c2 == '\t' || *c2 == ' ') ++c2;
            size_t l2 = std::strlen(c2);
            while (l2 > 0 && (c2[l2 - 1] == '\n' || c2[l2 - 1] == '\r' || c2[l2 - 1] == ' ')) c2[--l2] = '\0';
            std::string_view sv1(line);
            if (!sv1.empty() && sv1.front() == '>') sv1.remove_prefix(1);
            std::string_view sv2(c2, l2);
            if (!sv2.empty() && sv2.front() == '>') sv2.remove_prefix(1);
            ingest_pair(sv1, sv2);
        }
        std::fclose(fp);

        const uint64_t total_rows = rep_hashes.size();
        ips2ra::parallel::sort(
            rep_hashes.begin(), rep_hashes.end(), [](uint64_t x) noexcept { return x; }, nthreads);

        constexpr size_t kBinLo[11] = {1, 2, 3, 5, 9, 17, 33, 65, 129, 513, 2049};
        constexpr size_t kBinHi[11] = {1, 2, 4, 8, 16, 32, 64, 128, 512, 2048, SIZE_MAX};
        constexpr const char* kBinLbl[11] = {
            "1", "2", "3-4", "5-8", "9-16", "17-32", "33-64", "65-128", "129-512", "513-2k", ">2k"};
        uint64_t b_cl[11] = {};
        uint64_t b_sq[11] = {};
        uint64_t total_clusters = 0, singletons = 0;
        double sum_sq = 0.0;
        std::vector<std::pair<uint64_t, uint64_t>> top10;

        size_t s = 0;
        while (s < rep_hashes.size()) {
            size_t e = s + 1;
            while (e < rep_hashes.size() && rep_hashes[e] == rep_hashes[s]) ++e;
            const uint64_t sz = e - s;
            ++total_clusters;
            if (sz == 1) ++singletons;
            sum_sq += static_cast<double>(sz) * static_cast<double>(sz);
            for (int b = 0; b < 11; ++b) {
                if (sz >= kBinLo[b] && sz <= kBinHi[b]) {
                    ++b_cl[b];
                    b_sq[b] += sz;
                    break;
                }
            }
            if (top10.size() < 10 || sz > top10.back().first) {
                top10.emplace_back(sz, rep_hashes[s]);
                std::sort(top10.begin(), top10.end(),
                          [](const auto& a, const auto& b) { return a.first > b.first; });
                if (top10.size() > 10) top10.resize(10);
            }
            s = e;
        }
        std::vector<uint64_t>().swap(rep_hashes);

        // Build read-only `needed_map` + L3-resident 2 MiB Bloom filter over sampled `<member, rep>` names
        constexpr size_t kBloomBits = 1ULL << 24;
        std::vector<uint64_t> bloom(kBloomBits / 64, 0ULL);
        std::unordered_map<std::string, uint32_t> needed_map;
        needed_map.reserve(sampled.size() * 2 + 1024);
        auto reg_needed = [&](const std::string& nm) {
            if (needed_map.find(nm) == needed_map.end()) {
                const uint32_t id = static_cast<uint32_t>(needed_map.size());
                needed_map.emplace(nm, id);
                const uint64_t hb = hash64_name(nm) & (kBloomBits - 1);
                bloom[hb >> 6] |= (1ULL << (hb & 63));
            }
        };
        for (const auto& kv : sampled) {
            reg_needed(kv.first);
            reg_needed(kv.second);
        }
        const size_t num_needed = needed_map.size();
        std::vector<std::string> needed_seqs(num_needed);
        std::unique_ptr<std::atomic<uint8_t>[]> slot_claimed(new std::atomic<uint8_t>[num_needed]());
        std::vector<std::string> top10_names(top10.size(), "?");

        bool used_parallel_pread = false;
#if defined(__unix__) || defined(__APPLE__)
        const int fd = ::open(fasta_path.c_str(), O_RDONLY);
        if (fd >= 0) {
            unsigned char magic2[2] = {0, 0};
            const ssize_t mr = ::pread(fd, magic2, 2, 0);
            const bool is_gz = (mr == 2 && magic2[0] == 0x1fu && magic2[1] == 0x8bu);
            const uint64_t file_bytes = std::filesystem::file_size(fasta_path);
            if (!is_gz && file_bytes > 0) {
                used_parallel_pread = true;
                auto pread_exact_into = [&](char* dst, size_t len, uint64_t off) {
                    size_t done = 0;
                    while (done < len) {
                        const ssize_t r = ::pread(fd, dst + done, len - done, static_cast<off_t>(off + done));
                        if (r <= 0) break;
                        done += static_cast<size_t>(r);
                    }
                    return done;
                };

                constexpr uint64_t kWinBytes = 128ULL << 20;
                const uint64_t num_wins = (file_bytes + kWinBytes - 1ULL) / kWinBytes;
                yclust::ProgressBar fbar("Scan FASTA Windows", num_wins, show_progress);

                #pragma omp parallel num_threads(nthreads)
                {
                    std::vector<char> wbuf;
                    wbuf.reserve(static_cast<size_t>(kWinBytes) + (1ULL << 20));
                    std::string clean_seq;
                    clean_seq.reserve(4096);

                    #pragma omp for schedule(dynamic, 1)
                    for (uint64_t w = 0; w < num_wins; ++w) {
                        const uint64_t w_beg = w * kWinBytes;
                        const uint64_t w_end = std::min<uint64_t>(file_bytes, w_beg + kWinBytes);
                        const uint64_t read_beg = (w_beg > 0ULL) ? (w_beg - 1ULL) : 0ULL;
                        const size_t init_len = static_cast<size_t>(w_end - read_beg);
                        wbuf.resize(init_len);
                        size_t valid_len = pread_exact_into(wbuf.data(), init_len, read_beg);
                        const size_t own_end = valid_len;

                        size_t pos = own_end;
                        if (w_beg == 0ULL) {
                            for (size_t k = 0; k < own_end; ++k) {
                                if (wbuf[k] == '>' && (k == 0 || wbuf[k - 1] == '\n')) {
                                    pos = k;
                                    break;
                                }
                            }
                        } else {
                            for (size_t k = 1; k < own_end; ++k) {
                                if (wbuf[k] == '>' && wbuf[k - 1] == '\n') {
                                    pos = k;
                                    break;
                                }
                            }
                        }

                        while (pos < own_end) {
                            // Locate next `\n>` record boundary (appending continuation chunks if last record crosses `w_end`)
                            size_t next_rec = std::string_view::npos;
                            size_t sp = pos + 1u;
                            while (true) {
                                std::string_view cur_sv(wbuf.data(), valid_len);
                                while (sp < valid_len) {
                                    const size_t nl = cur_sv.find('\n', sp);
                                    if (nl == std::string_view::npos) {
                                        sp = valid_len;
                                        break;
                                    }
                                    if (nl + 1u < valid_len) {
                                        if (wbuf[nl + 1u] == '>') {
                                            next_rec = nl + 1u;
                                            break;
                                        }
                                        sp = nl + 1u;
                                    } else {
                                        sp = nl;  // Need 1 more byte past `nl` to test `>`!
                                        break;
                                    }
                                }
                                if (next_rec != std::string_view::npos || (read_beg + valid_len) >= file_bytes) {
                                    break;
                                }
                                const uint64_t rem_file = file_bytes - (read_beg + valid_len);
                                const size_t extra = static_cast<size_t>(std::min<uint64_t>(rem_file, 65536ULL));
                                const size_t old_v = valid_len;
                                wbuf.resize(old_v + extra);
                                const size_t got = pread_exact_into(wbuf.data() + old_v, extra, read_beg + old_v);
                                if (got == 0) break;
                                valid_len += got;
                            }

                            const size_t rec_end = (next_rec == std::string_view::npos) ? valid_len : next_rec;
                            std::string_view rec(wbuf.data() + pos, rec_end - pos);
                            const size_t nl = rec.find('\n');
                            std::string_view hdr =
                                (nl == std::string_view::npos) ? rec.substr(1) : rec.substr(1, nl - 1);
                            if (!hdr.empty() && hdr.back() == '\r') hdr.remove_suffix(1);
                            size_t hsp = 0;
                            while (hsp < hdr.size() && static_cast<unsigned char>(hdr[hsp]) > 32u) ++hsp;
                            const std::string_view sv = hdr.substr(0, hsp);

                            const uint64_t hfull = hash64_name(sv);
                            for (size_t ti = 0; ti < top10.size(); ++ti) {
                                if (top10[ti].second == hfull) {
                                    #pragma omp critical
                                    { top10_names[ti] = std::string(sv); }
                                }
                            }
                            const uint64_t hb = hfull & (kBloomBits - 1);
                            if (((bloom[hb >> 6] >> (hb & 63)) & 1ULL) != 0ULL) {
                                const auto it = needed_map.find(std::string(sv));
                                if (it != needed_map.end()) {
                                    const uint32_t slot = it->second;
                                    uint8_t exp = 0;
                                    if (slot_claimed[slot].compare_exchange_strong(
                                            exp, 1u, std::memory_order_acq_rel)) {
                                        clean_seq.clear();
                                        if (nl != std::string_view::npos) {
                                            for (char ch : rec.substr(nl + 1)) {
                                                if (static_cast<unsigned char>(ch) > 32u) clean_seq.push_back(ch);
                                            }
                                        }
                                        needed_seqs[slot] = clean_seq;
                                    }
                                }
                            }
                            pos = rec_end;
                        }
                        fbar.add(1);
                    }
                }
                fbar.finish();
            }
            ::close(fd);
        }
#endif
        if (!used_parallel_pread) {
            gzFile gz = gzopen(fasta_path.c_str(), "r");
            if (!gz) {
                std::cerr << "Failed opening FASTA: " << fasta_path << "\n";
                return 2;
            }
            kseq_t* ks = kseq_init(gz);
            while (kseq_read(ks) >= 0) {
                std::string_view sv(ks->name.s, ks->name.l);
                if (!sv.empty() && sv.front() == '>') sv.remove_prefix(1);
                const uint64_t hfull = hash64_name(sv);
                for (size_t ti = 0; ti < top10.size(); ++ti) {
                    if (top10[ti].second == hfull) top10_names[ti] = std::string(sv);
                }
                const uint64_t hb = hfull & (kBloomBits - 1);
                if (((bloom[hb >> 6] >> (hb & 63)) & 1ULL) == 0ULL) continue;
                const auto it = needed_map.find(std::string(sv));
                if (it != needed_map.end() && needed_seqs[it->second].empty()) {
                    needed_seqs[it->second].assign(ks->seq.s, ks->seq.l);
                }
            }
            kseq_destroy(ks);
            gzclose(gz);
        }

        std::vector<yclust::AlignPairTask> ptasks;
        ptasks.reserve(sampled.size());
        for (const auto& kv : sampled) {
            const auto it_m = needed_map.find(kv.first);
            const auto it_r = needed_map.find(kv.second);
            if (it_m != needed_map.end() && it_r != needed_map.end() &&
                !needed_seqs[it_m->second].empty() && !needed_seqs[it_r->second].empty()) {
                ptasks.push_back(yclust::AlignPairTask{it_m->second, it_r->second, 0, 0});
            }
        }

        uint64_t passed = 0;
        const size_t valid_pairs = ptasks.size();
        double sum_id = 0.0;
        if (valid_pairs > 0) {
            bool ran_gpu = false;
#ifdef YCLUST_HAS_CUDA
            if (!no_gpu && yclust::CudaBatchAligner::available_gpu_count() > 0) {
                yclust::CudaBatchAligner gpu_al(needed_seqs, similarity, coverage, cov_mode);
                std::cout << "Audit Backend         : " << gpu_al.backend_name() << "\n";
                std::vector<yclust::AlignPairResult> pres(valid_pairs);
                gpu_al.align_batch(ptasks.data(), pres.data(), valid_pairs);
                for (size_t k = 0; k < valid_pairs; ++k) {
                    sum_id += pres[k].identity;
                    if (pres[k].passed) ++passed;
                }
                ran_gpu = true;
            }
#endif
            if (!ran_gpu) {
                #pragma omp parallel num_threads(nthreads) reduction(+:passed, sum_id)
                {
                    yclust::ScratchArena arena(16ULL * 1024 * 1024);
                    #pragma omp for schedule(dynamic, 16)
                    for (size_t k = 0; k < valid_pairs; ++k) {
                        const uint32_t mid = ptasks[k].query_id;
                        const uint32_t rid = ptasks[k].target_id;
                        const auto sw = yclust::align::exact_smith_waterman(
                            needed_seqs[mid], needed_seqs[rid], similarity, coverage, cov_mode, arena);
                        sum_id += sw.identity;
                        if (sw.passed) ++passed;
                    }
                }
            }
        }

        const double file_sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - tc0).count();
        std::cout << "================ Audit: " << tsv_path << " ================\n"
                  << "Sequences (N)         : " << total_rows << "\n"
                  << "Total Clusters        : " << total_clusters << "\n"
                  << "Singleton Clusters    : " << singletons << " ("
                  << std::fixed << std::setprecision(2)
                  << (total_clusters ? (100.0 * singletons / total_clusters) : 0.0) << "%)\n"
                  << "Largest Cluster Size  : " << (top10.empty() ? 0 : top10[0].first)
                  << " (" << (top10_names.empty() ? "?" : top10_names[0]) << ")\n"
                  << "N*HHI Concentration   : " << std::setprecision(2)
                  << (total_rows ? (sum_sq / total_rows) : 0.0) << "\n"
                  << "Top10Clusters         :";
        for (size_t ti = 0; ti < top10.size(); ++ti) {
            std::cout << " " << top10_names[ti] << "=" << top10[ti].first;
        }
        std::cout << "\nSizeHistogram (bin:clusters:seqs):";
        for (int b = 0; b < 11; ++b) {
            std::cout << " " << kBinLbl[b] << ":" << b_cl[b] << ":" << b_sq[b];
        }
        std::cout << "\n";
        if (valid_pairs > 0) {
            std::cout << "Member->Rep Purity    : " << std::fixed << std::setprecision(3)
                      << (100.0 * passed / valid_pairs) << "% ("
                      << passed << "/" << valid_pairs
                      << ", mean_id=" << std::setprecision(4) << (sum_id / valid_pairs) << ")\n";
        } else {
            std::cout << "Member->Rep Purity    : N/A (0 non-singleton members)\n";
        }
        std::cout << "File Audit Time       : " << std::setprecision(2) << file_sec << " s\n";
    }

    const double elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    std::cout << "Audit Elapsed Time    : " << std::fixed << std::setprecision(3) << elapsed << " s\n"
              << "====================================================================\n";
    return 0;
}

}  // namespace

int main(int argc, char* argv[]) {
    CLI::App app{"yclust_audit — Exact Affine-Gap BLOSUM62 Smith-Waterman Clustering Auditor"};

    std::string fasta_path;
    std::vector<std::string> clstr_paths;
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
    std::string gt_cache_path;
    bool no_gpu = false;
    bool no_progress = false;

    app.add_option("-i,--input", fasta_path, "Input FASTA / FASTA.gz file OR .aastore directory")->required();
    app.add_option("-c,--clusters", clstr_paths, "One or more evaluated clustering result files")->required();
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
    app.add_option("--gt-cache", gt_cache_path, "Optional binary cache file for Exact-SW recall ground truth");
    app.add_flag("--no-gpu", no_gpu, "Force CPU OpenMP execution even when CUDA GPUs are available");
    app.add_flag("--no-progress", no_progress, "Disable runtime progress bars");

    CLI11_PARSE(app, argc, argv);

    omp_set_num_threads(std::max(1, threads));
    const auto cov_mode = static_cast<yclust::CoverageMode>(std::clamp(cov_mode_int, 0, 2));
    const bool is_aastore_dir = std::filesystem::is_directory(fasta_path);

    if (is_aastore_dir && recall_queries == 0 && ref_clstr_path.empty() && min_len == 0) {
        return run_streaming_aastore_audit(
            fasta_path, clstr_paths, clstr_format, similarity, coverage, cov_mode,
            purity_samples, threads, seed, no_gpu, !no_progress);
    }
    if (!is_aastore_dir && recall_queries == 0 && ref_clstr_path.empty() && min_len == 0 &&
        std::filesystem::exists(fasta_path) && std::filesystem::file_size(fasta_path) >= (1ULL << 30)) {
        return run_streaming_fasta_audit(
            fasta_path, clstr_paths, clstr_format, similarity, coverage, cov_mode,
            purity_samples, threads, seed, no_gpu, !no_progress);
    }

    const auto t0 = std::chrono::steady_clock::now();
    const FastaDB db = is_aastore_dir ? load_aastore_into_fastadb(fasta_path, min_len, threads)
                                      : load_fasta(fasta_path, min_len);
    const uint32_t n = static_cast<uint32_t>(db.seqs.size());
    if (n == 0) {
        std::cerr << "Error: 0 sequences loaded from " << fasta_path << "\n";
        return 1;
    }

    std::unique_ptr<yclust::IBatchAligner> gpu_aligner;
#ifdef YCLUST_HAS_CUDA
    if (!no_gpu && yclust::CudaBatchAligner::available_gpu_count() > 0) {
        gpu_aligner = std::make_unique<yclust::CudaBatchAligner>(
            db.seqs, similarity, coverage, cov_mode);
        std::cout << "Audit Backend         : " << gpu_aligner->backend_name() << "\n";
    }
#endif

    // Precompute shared Exact-SW ground-truth homolog pairs ONCE across all `-c` cluster files!
    struct GtHomolog {
        uint32_t qi;
        uint32_t target_id;
        float identity;
    };
    std::vector<uint32_t> queries;
    std::vector<GtHomolog> gt_homologs;

    bool loaded_gt_cache = false;
    constexpr uint64_t kGtCacheMagic = 0x5943475456310001ULL;
    if (recall_queries > 0 && !gt_cache_path.empty() && std::filesystem::exists(gt_cache_path)) {
        std::ifstream cfs(gt_cache_path, std::ios::binary);
        uint64_t magic = 0, q_cnt = 0, gt_cnt = 0;
        uint32_t cn = 0, crq = 0;
        float csim = 0.0f, ccov = 0.0f;
        int32_t ccm = 0;
        if (cfs.read(reinterpret_cast<char*>(&magic), sizeof(magic)) && magic == kGtCacheMagic &&
            cfs.read(reinterpret_cast<char*>(&cn), sizeof(cn)) && cn == n &&
            cfs.read(reinterpret_cast<char*>(&csim), sizeof(csim)) && std::abs(csim - similarity) < 1e-6f &&
            cfs.read(reinterpret_cast<char*>(&ccov), sizeof(ccov)) && std::abs(ccov - coverage) < 1e-6f &&
            cfs.read(reinterpret_cast<char*>(&ccm), sizeof(ccm)) && ccm == cov_mode_int &&
            cfs.read(reinterpret_cast<char*>(&crq), sizeof(crq)) && crq == recall_queries &&
            cfs.read(reinterpret_cast<char*>(&q_cnt), sizeof(q_cnt)) &&
            cfs.read(reinterpret_cast<char*>(&gt_cnt), sizeof(gt_cnt))) {
            queries.resize(static_cast<size_t>(q_cnt));
            gt_homologs.resize(static_cast<size_t>(gt_cnt));
            if ((q_cnt == 0 || cfs.read(reinterpret_cast<char*>(queries.data()), q_cnt * sizeof(uint32_t))) &&
                (gt_cnt == 0 || cfs.read(reinterpret_cast<char*>(gt_homologs.data()), gt_cnt * sizeof(GtHomolog)))) {
                loaded_gt_cache = true;
                std::cout << "[GroundTruth] Loaded " << gt_cnt << " cached Exact-SW homolog pairs across "
                          << q_cnt << " queries from " << gt_cache_path << "\n";
            }
        }
    }

    if (recall_queries > 0 && !loaded_gt_cache) {
        std::vector<uint32_t> all_ids(n);
        std::iota(all_ids.begin(), all_ids.end(), 0u);
        std::sort(all_ids.begin(), all_ids.end(), [&](uint32_t a, uint32_t b) {
            return db.seqs[a].size() != db.seqs[b].size()
                       ? db.seqs[a].size() < db.seqs[b].size()
                       : a < b;
        });

        const uint32_t q_count = std::min<uint32_t>(n, recall_queries);
        queries.reserve(q_count);
        for (uint32_t k = 0; k < q_count; ++k) {
            const size_t pos = (static_cast<size_t>(k) * n) / q_count;
            queries.push_back(all_ids[pos]);
        }

        // Canonical 20-AA LUT matching Exact-SW (`exact_sw.hpp` / `cuda_aligner.cu`)
        uint8_t aa20_lut[256];
        std::fill(std::begin(aa20_lut), std::end(aa20_lut), uint8_t{255});
        constexpr const char* kOrder20 = "ARNDCQEGHILKMFPSTWYV";
        for (uint8_t idx = 0; idx < 20; ++idx) {
            const unsigned char up = static_cast<unsigned char>(kOrder20[idx]);
            aa20_lut[up] = idx;
            aa20_lut[up + ('a' - 'A')] = idx;
        }

        struct Hist20 {
            uint16_t c[20];
        };
        std::vector<Hist20> hists(n);
        #pragma omp parallel for schedule(static)
        for (uint32_t i = 0; i < n; ++i) {
            Hist20 h{};
            for (unsigned char ch : db.seqs[i]) {
                const uint8_t code = aa20_lut[ch];
                if (code < 20 && h.c[code] < 65535u) ++h.c[code];
            }
            hists[i] = h;
        }

        struct DimerHist {
            uint16_t d[400];
        };
        auto build_dimer_hist = [&](const std::string& seq, DimerHist& dh) noexcept {
            dh = DimerHist{};
            uint8_t prev = 255;
            for (unsigned char ch : seq) {
                const uint8_t cur = aa20_lut[ch];
                if (cur < 20 && prev < 20) {
                    const uint32_t idx = static_cast<uint32_t>(prev) * 20u + cur;
                    if (dh.d[idx] < 65535u) ++dh.d[idx];
                }
                prev = cur;
            }
        };
        std::vector<DimerHist> q_dimers;
        if (q_count <= 32768u) {
            q_dimers.resize(q_count);
            #pragma omp parallel for schedule(static)
            for (uint32_t qi = 0; qi < q_count; ++qi) {
                build_dimer_hist(db.seqs[queries[qi]], q_dimers[qi]);
            }
        }

        struct AuditPair {
            uint32_t qi;
            uint32_t target_id;
        };
        std::vector<std::vector<AuditPair>> thread_cands(static_cast<size_t>(std::max(1, threads)));

        const bool use_bayardo_prefix6 =
            (similarity >= 0.86f && cov_mode == yclust::CoverageMode::Bidirectional && q_count >= 1024u);

        auto pass_hist_and_dimer = [&](uint32_t qi,
                                       uint32_t q,
                                       uint32_t t,
                                       uint32_t qlen,
                                       uint32_t tlen,
                                       const Hist20& ht,
                                       bool& has_t_di,
                                       DimerHist& t_di) noexcept -> bool {
            const uint32_t min_req_cols = (cov_mode != yclust::CoverageMode::TargetShort)
                ? static_cast<uint32_t>(std::floor(static_cast<double>(std::max(qlen, tlen)) * coverage - 1e-4))
                : static_cast<uint32_t>(std::floor(static_cast<double>(std::min(qlen, tlen)) * coverage - 1e-4));
            const uint32_t max_err = static_cast<uint32_t>(
                std::ceil(static_cast<double>(min_req_cols) * (1.0 - similarity) + 1e-4));
            const uint32_t req_matches = static_cast<uint32_t>(
                std::floor(static_cast<double>(min_req_cols) * similarity - 1e-4));

            const Hist20& hq = hists[q];
            uint32_t max_possible_matches = 0;
            for (int k = 0; k < 20; ++k) max_possible_matches += std::min(hq.c[k], ht.c[k]);
            if (max_possible_matches < req_matches) return false;

            const int64_t req_dimers =
                static_cast<int64_t>(min_req_cols) - 1 - 2 * static_cast<int64_t>(max_err);
            if (req_dimers > 0) {
                if (!has_t_di) {
                    build_dimer_hist(db.seqs[t], t_di);
                    has_t_di = true;
                }
                DimerHist local_qd;
                const DimerHist* qd_ptr = nullptr;
                if (!q_dimers.empty()) {
                    qd_ptr = &q_dimers[qi];
                } else {
                    build_dimer_hist(db.seqs[q], local_qd);
                    qd_ptr = &local_qd;
                }
                uint32_t di_inter = 0;
                for (int k = 0; k < 400; ++k) di_inter += std::min(qd_ptr->d[k], t_di.d[k]);
                if (static_cast<int64_t>(di_inter) < req_dimers) return false;
            }
            return true;
        };

        std::vector<AuditPair> cand_pairs;
        bool used_gpu_cand_gen = false;
#ifdef YCLUST_HAS_CUDA
        if (!use_bayardo_prefix6 && gpu_aligner != nullptr &&
            cov_mode == yclust::CoverageMode::Bidirectional && q_count >= 256u) {
            std::vector<yclust::audit::GpuQueryTargetPair> gpu_cands;
            if (yclust::audit::generate_lossless_bidirectional_candidates_cuda(
                    db.seqs, queries, similarity, coverage, threads, gpu_cands)) {
                cand_pairs.resize(gpu_cands.size());
                #pragma omp parallel for schedule(static)
                for (size_t k = 0; k < gpu_cands.size(); ++k) {
                    cand_pairs[k] = AuditPair{gpu_cands[k].qi, gpu_cands[k].target_id};
                }
                std::vector<yclust::audit::GpuQueryTargetPair>().swap(gpu_cands);
                used_gpu_cand_gen = true;
            }
        }
#endif

        if (used_gpu_cand_gen) {
            // `cand_pairs` already populated losslessly on GPU via Stage-1 BitPal LCS23 + Stage-2 Linear-Gap DP
        } else if (use_bayardo_prefix6) {
            // 100% mathematically lossless Two-Sided Bayardo Rarest-6mer Prefix Filter (WWW 2007):
            // Any Bidirectional alignment with identity >= s_safe = s - 1e-5 and cols >= C0 = floor(L * cov - 1e-4)
            // has E <= floor(C * (1 - s_safe)) non-matches and <= ambig_cnt non-standard residues, preserving at least
            // W_pres >= floor(C0 * (1 - 6 * (1 - s_safe))) - 6 - 6 * ambig_cnt contiguous 20-AA 6-mer windows, and hence
            // at least R = W_pres - D distinct 6-mers (where D = P - |U| is exact intra-sequence 6-mer repeats).
            // Ordering U_q and U_t by global (df[km], km) ascending guarantees Pref(q) intersect Pref(t) != empty
            // whenever R_q >= 1 and R_t >= 1; sequences with R <= 0 are routed through exact length+Hist20 fallback!
            constexpr uint32_t kNumCodes6 = 64000000u;
            constexpr uint32_t kModTop6   = 3200000u;
            const double s_safe = static_cast<double>(similarity) - 1e-5;
            const double slope6 = 1.0 - 6.0 * (1.0 - s_safe);

            auto extract_u6_and_R = [&](const std::string& seq, std::vector<uint32_t>& u6) -> int64_t {
                u6.clear();
                int64_t ambig_cnt = 0;
                uint32_t code = 0;
                int run = 0;
                for (unsigned char ch : seq) {
                    const uint8_t a = aa20_lut[ch];
                    if (a >= 20) {
                        ++ambig_cnt;
                        run = 0;
                        code = 0;
                        continue;
                    }
                    code = (code % kModTop6) * 20u + a;
                    if (++run >= 6) u6.push_back(code);
                }
                const int64_t pos_cnt = static_cast<int64_t>(u6.size());
                std::sort(u6.begin(), u6.end());
                u6.erase(std::unique(u6.begin(), u6.end()), u6.end());
                const int64_t dup_cnt = pos_cnt - static_cast<int64_t>(u6.size());
                const int64_t c0 = static_cast<int64_t>(
                    std::floor(static_cast<double>(seq.size()) * static_cast<double>(coverage) - 1e-4));
                if (c0 < 6 || slope6 <= 0.0) return 0;
                const int64_t w_pres = static_cast<int64_t>(std::floor(static_cast<double>(c0) * slope6)) -
                                       6 - 6 * ambig_cnt;
                return w_pres - dup_cnt;
            };

            std::vector<uint32_t> df6(kNumCodes6, 0u);
            #pragma omp parallel
            {
                std::vector<uint32_t> u6;
                u6.reserve(2048);
                #pragma omp for schedule(dynamic, 256)
                for (uint32_t i = 0; i < n; ++i) {
                    extract_u6_and_R(db.seqs[i], u6);
                    for (uint32_t km : u6) {
                        __atomic_fetch_add(&df6[km], 1u, __ATOMIC_RELAXED);
                    }
                }
            }

            std::vector<uint8_t> is_fb_q(q_count, 0u);
            std::vector<std::vector<uint32_t>> q_prefs(q_count);
            std::vector<uint32_t> csr_off(kNumCodes6 + 1u, 0u);

            #pragma omp parallel
            {
                std::vector<uint32_t> u6;
                u6.reserve(2048);
                #pragma omp for schedule(dynamic, 256)
                for (uint32_t qi = 0; qi < q_count; ++qi) {
                    const int64_t rq = extract_u6_and_R(db.seqs[queries[qi]], u6);
                    if (rq <= 0 || u6.empty()) {
                        is_fb_q[qi] = 1u;
                        continue;
                    }
                    std::sort(u6.begin(), u6.end(), [&](uint32_t a, uint32_t b) {
                        const uint32_t da = df6[a];
                        const uint32_t db_v = df6[b];
                        return da != db_v ? da < db_v : a < b;
                    });
                    const size_t pref_len = (static_cast<size_t>(rq) <= u6.size())
                                                ? (u6.size() - static_cast<size_t>(rq) + 1u)
                                                : 1u;
                    u6.resize(pref_len);
                    for (uint32_t km : u6) {
                        __atomic_fetch_add(&csr_off[km + 1u], 1u, __ATOMIC_RELAXED);
                    }
                    q_prefs[qi].assign(u6.begin(), u6.end());
                }
            }

            for (uint32_t k = 0; k < kNumCodes6; ++k) {
                csr_off[k + 1u] += csr_off[k];
            }
            std::vector<uint32_t> csr_val(csr_off[kNumCodes6]);
            {
                std::vector<uint32_t> csr_wr = csr_off;
                #pragma omp parallel for schedule(dynamic, 256)
                for (uint32_t qi = 0; qi < q_count; ++qi) {
                    for (uint32_t km : q_prefs[qi]) {
                        const uint32_t pos = __atomic_fetch_add(&csr_wr[km], 1u, __ATOMIC_RELAXED);
                        csr_val[pos] = qi;
                    }
                    std::vector<uint32_t>().swap(q_prefs[qi]);
                }
            }
            std::vector<std::vector<uint32_t>>().swap(q_prefs);

            std::vector<std::vector<uint32_t>> th_fb_t(static_cast<size_t>(std::max(1, threads)));
            #pragma omp parallel
            {
                const int tid = omp_get_thread_num();
                auto& local_out = thread_cands[static_cast<size_t>(tid)];
                auto& local_fb_t = th_fb_t[static_cast<size_t>(tid)];
                std::vector<uint32_t> seen_stamp(q_count, 0u);
                std::vector<uint32_t> u6_t;
                u6_t.reserve(2048);

                #pragma omp for schedule(dynamic, 64)
                for (uint32_t t = 0; t < n; ++t) {
                    const std::string& st = db.seqs[t];
                    const uint32_t tlen = static_cast<uint32_t>(st.size());
                    const int64_t rt = extract_u6_and_R(st, u6_t);
                    if (rt <= 0 || u6_t.empty()) {
                        local_fb_t.push_back(t);
                        continue;
                    }
                    std::sort(u6_t.begin(), u6_t.end(), [&](uint32_t a, uint32_t b) {
                        const uint32_t da = df6[a];
                        const uint32_t db_v = df6[b];
                        return da != db_v ? da < db_v : a < b;
                    });
                    const size_t pref_t = (static_cast<size_t>(rt) <= u6_t.size())
                                              ? (u6_t.size() - static_cast<size_t>(rt) + 1u)
                                              : 1u;

                    const uint32_t stamp = t + 1u;
                    const Hist20& ht = hists[t];
                    bool has_t_di = false;
                    DimerHist t_di{};

                    for (size_t idx = 0; idx < pref_t; ++idx) {
                        const uint32_t km = u6_t[idx];
                        const uint32_t p_end = csr_off[km + 1u];
                        for (uint32_t p = csr_off[km]; p < p_end; ++p) {
                            const uint32_t qi = csr_val[p];
                            if (seen_stamp[qi] == stamp) continue;
                            seen_stamp[qi] = stamp;
                            const uint32_t q = queries[qi];
                            if (q == t) continue;
                            const uint32_t qlen = static_cast<uint32_t>(db.seqs[q].size());
                            if (!yclust::pass_length_gate(qlen, tlen, coverage, cov_mode)) continue;
                            if (pass_hist_and_dimer(qi, q, t, qlen, tlen, ht, has_t_di, t_di)) {
                                local_out.push_back(AuditPair{qi, t});
                            }
                        }
                    }
                }
            }
            std::vector<uint32_t>().swap(df6);
            std::vector<uint32_t>().swap(csr_off);
            std::vector<uint32_t>().swap(csr_val);

            // Exact fallback for short / repeat / X-rich sequences (`R <= 0`) — disjoint 3-way partition!
            std::vector<uint32_t> fb_qis;
            for (uint32_t qi = 0; qi < q_count; ++qi) {
                if (is_fb_q[qi]) fb_qis.push_back(qi);
            }
            std::vector<uint32_t> fb_targets;
            for (const auto& v : th_fb_t) fb_targets.insert(fb_targets.end(), v.begin(), v.end());

            if (!fb_qis.empty()) {
                #pragma omp parallel
                {
                    const int tid = omp_get_thread_num();
                    auto& local_out = thread_cands[static_cast<size_t>(tid)];
                    #pragma omp for schedule(dynamic, 4)
                    for (size_t fi = 0; fi < fb_qis.size(); ++fi) {
                        const uint32_t qi = fb_qis[fi];
                        const uint32_t q = queries[qi];
                        const uint32_t qlen = static_cast<uint32_t>(db.seqs[q].size());
                        const uint32_t min_tlen = static_cast<uint32_t>(
                            std::floor(static_cast<double>(qlen) * static_cast<double>(coverage) - 1e-4));
                        const uint32_t max_tlen = static_cast<uint32_t>(
                            std::ceil(static_cast<double>(qlen) / static_cast<double>(coverage) + 1e-4));
                        const size_t lo_idx = static_cast<size_t>(std::lower_bound(
                            all_ids.begin(), all_ids.end(), min_tlen,
                            [&](uint32_t id, uint32_t val) { return db.seqs[id].size() < val; }) - all_ids.begin());
                        const size_t hi_idx = static_cast<size_t>(std::upper_bound(
                            all_ids.begin(), all_ids.end(), max_tlen,
                            [&](uint32_t val, uint32_t id) { return val < db.seqs[id].size(); }) - all_ids.begin());
                        for (size_t pos = lo_idx; pos < hi_idx; ++pos) {
                            const uint32_t t = all_ids[pos];
                            if (t == q) continue;
                            const uint32_t tlen = static_cast<uint32_t>(db.seqs[t].size());
                            if (!yclust::pass_length_gate(qlen, tlen, coverage, cov_mode)) continue;
                            bool has_t_di = false;
                            DimerHist t_di{};
                            if (pass_hist_and_dimer(qi, q, t, qlen, tlen, hists[t], has_t_di, t_di)) {
                                local_out.push_back(AuditPair{qi, t});
                            }
                        }
                    }
                }
            }

            if (!fb_targets.empty()) {
                std::vector<uint32_t> qis_by_len(q_count);
                std::iota(qis_by_len.begin(), qis_by_len.end(), 0u);
                std::sort(qis_by_len.begin(), qis_by_len.end(), [&](uint32_t a, uint32_t b) {
                    const size_t la = db.seqs[queries[a]].size();
                    const size_t lb = db.seqs[queries[b]].size();
                    return la != lb ? la < lb : a < b;
                });
                #pragma omp parallel
                {
                    const int tid = omp_get_thread_num();
                    auto& local_out = thread_cands[static_cast<size_t>(tid)];
                    #pragma omp for schedule(dynamic, 4)
                    for (size_t ti = 0; ti < fb_targets.size(); ++ti) {
                        const uint32_t t = fb_targets[ti];
                        const uint32_t tlen = static_cast<uint32_t>(db.seqs[t].size());
                        const Hist20& ht = hists[t];
                        bool has_t_di = false;
                        DimerHist t_di{};
                        const uint32_t min_qlen = static_cast<uint32_t>(
                            std::floor(static_cast<double>(tlen) * static_cast<double>(coverage) - 1e-4));
                        const uint32_t max_qlen = static_cast<uint32_t>(
                            std::ceil(static_cast<double>(tlen) / static_cast<double>(coverage) + 1e-4));
                        const size_t lo_idx = static_cast<size_t>(std::lower_bound(
                            qis_by_len.begin(), qis_by_len.end(), min_qlen,
                            [&](uint32_t qi_id, uint32_t val) { return db.seqs[queries[qi_id]].size() < val; }) - qis_by_len.begin());
                        const size_t hi_idx = static_cast<size_t>(std::upper_bound(
                            qis_by_len.begin(), qis_by_len.end(), max_qlen,
                            [&](uint32_t val, uint32_t qi_id) { return val < db.seqs[queries[qi_id]].size(); }) - qis_by_len.begin());
                        for (size_t pos = lo_idx; pos < hi_idx; ++pos) {
                            const uint32_t qi = qis_by_len[pos];
                            if (is_fb_q[qi]) continue;  // Already evaluated in `fb_qis` pass!
                            const uint32_t q = queries[qi];
                            if (q == t) continue;
                            const uint32_t qlen = static_cast<uint32_t>(db.seqs[q].size());
                            if (!yclust::pass_length_gate(qlen, tlen, coverage, cov_mode)) continue;
                            if (pass_hist_and_dimer(qi, q, t, qlen, tlen, ht, has_t_di, t_di)) {
                                local_out.push_back(AuditPair{qi, t});
                            }
                        }
                    }
                }
            }
        } else {
            // Jokinen-Ukkonen 5-mer inverted index (`k=5` for s>=0.82); register-resident BitPal LCS20 + LinearGap for s<0.82!
            const int qgram_k = (similarity >= 0.82f) ? 5 : 0;
            const uint32_t qgram_buckets = (qgram_k == 5) ? 3200000u : 1u;
            std::vector<uint32_t> qg_head;
            struct QGramPost { uint32_t qi; uint32_t next; };
            std::vector<QGramPost> qg_pool;
            if (qgram_k > 0) {
                qg_head.assign(qgram_buckets, UINT32_MAX);
                qg_pool.reserve(static_cast<size_t>(q_count) * 400);
                for (uint32_t qi = 0; qi < q_count; ++qi) {
                    const std::string& sq = db.seqs[queries[qi]];
                    if (static_cast<int>(sq.size()) < qgram_k) continue;
                    uint32_t code = 0;
                    int run = 0;
                    const uint32_t mod_top = (qgram_k == 5) ? 160000u : 400u;
                    for (unsigned char ch : sq) {
                        const uint8_t a = aa20_lut[ch];
                        if (a >= 20) { run = 0; code = 0; continue; }
                        code = (code % mod_top) * 20u + a;
                        if (++run >= qgram_k) {
                            if (qg_head[code] != UINT32_MAX && qg_pool[qg_head[code]].qi == qi) continue;
                            const uint32_t id = static_cast<uint32_t>(qg_pool.size());
                            qg_pool.push_back(QGramPost{qi, qg_head[code]});
                            qg_head[code] = id;
                        }
                    }
                }
            }

            if (qgram_k > 0) {
                // Exact minimum alignment columns `min_safe_cols` guaranteeing `req_qgrams(c) >= 1` for ALL `c >= min_safe_cols`.
                // Scanning downward from 4096 checks every integer around the ceiling boundary individually!
                uint32_t min_safe_cols = 4096u;
                while (min_safe_cols > 0u) {
                    const uint32_t c_try = min_safe_cols - 1u;
                    const uint32_t me = static_cast<uint32_t>(
                        std::ceil(static_cast<double>(c_try) * (1.0 - static_cast<double>(similarity)) + 1e-4));
                    const int64_t rq = static_cast<int64_t>(c_try) - qgram_k + 1 -
                                       static_cast<int64_t>(qgram_k) * static_cast<int64_t>(me);
                    if (rq < 1) break;
                    min_safe_cols = c_try;
                }
                auto is_short_for_qgram = [&](uint32_t len) noexcept -> bool {
                    if (static_cast<int>(len) < qgram_k) return true;
                    const uint32_t c0 = static_cast<uint32_t>(
                        std::floor(static_cast<double>(len) * static_cast<double>(coverage) - 1e-4));
                    return c0 < min_safe_cols;
                };

                #pragma omp parallel
                {
                    const int tid = omp_get_thread_num();
                    auto& local_out = thread_cands[static_cast<size_t>(tid)];
                    std::vector<uint16_t> q_hits(q_count, 0);
                    std::vector<uint32_t> touched_q;
                    touched_q.reserve(256);
                    std::vector<uint32_t> unique_t_kmers;
                    unique_t_kmers.reserve(2048);
                    const uint32_t mod_top = (qgram_k == 5) ? 160000u : 400u;

                    #pragma omp for schedule(dynamic, 64)
                    for (uint32_t t = 0; t < n; ++t) {
                        const std::string& st = db.seqs[t];
                        const uint32_t tlen = static_cast<uint32_t>(st.size());
                        if (static_cast<int>(tlen) < qgram_k) continue;

                        unique_t_kmers.clear();
                        uint32_t code = 0;
                        int run = 0;
                        for (unsigned char ch : st) {
                            const uint8_t a = aa20_lut[ch];
                            if (a >= 20) { run = 0; code = 0; continue; }
                            code = (code % mod_top) * 20u + a;
                            if (++run >= qgram_k) unique_t_kmers.push_back(code);
                        }
                        touched_q.clear();
                        for (uint32_t km : unique_t_kmers) {
                            for (uint32_t e = qg_head[km]; e != UINT32_MAX; e = qg_pool[e].next) {
                                const uint32_t qi = qg_pool[e].qi;
                                if (q_hits[qi] == 0) touched_q.push_back(qi);
                                if (q_hits[qi] < 65535u) ++q_hits[qi];
                            }
                        }

                        const Hist20& ht = hists[t];
                        bool has_t_di = false;
                        DimerHist t_di{};
                        for (uint32_t qi : touched_q) {
                            const uint16_t hits = q_hits[qi];
                            q_hits[qi] = 0;
                            const uint32_t q = queries[qi];
                            if (q == t) continue;
                            const uint32_t qlen = static_cast<uint32_t>(db.seqs[q].size());
                            if (!yclust::pass_length_gate(qlen, tlen, coverage, cov_mode)) continue;

                            const uint32_t min_req_cols = (cov_mode != yclust::CoverageMode::TargetShort)
                                ? static_cast<uint32_t>(std::floor(static_cast<double>(std::max(qlen, tlen)) * coverage - 1e-4))
                                : static_cast<uint32_t>(std::floor(static_cast<double>(std::min(qlen, tlen)) * coverage - 1e-4));
                            // Pairs with `min_req_cols < min_safe_cols` can have `req_qgrams <= 0` (0 shared k-mers);
                            // skip them here and evaluate them losslessly in the disjoint short-sequence fallback below!
                            if (min_req_cols < min_safe_cols) continue;

                            const uint32_t max_err = static_cast<uint32_t>(
                                std::ceil(static_cast<double>(min_req_cols) * (1.0 - similarity) + 1e-4));
                            const int64_t req_qgrams = static_cast<int64_t>(min_req_cols) - qgram_k + 1 -
                                                       static_cast<int64_t>(qgram_k) * static_cast<int64_t>(max_err);
                            if (static_cast<int64_t>(hits) < req_qgrams) continue;

                            if (pass_hist_and_dimer(qi, q, t, qlen, tlen, ht, has_t_di, t_di)) {
                                local_out.push_back(AuditPair{qi, t});
                            }
                        }
                    }
                }

                // Exact disjoint fallback for short sequences where `min_req_cols < min_safe_cols` (`req_qgrams <= 0`)
                std::vector<uint8_t> is_short_q(q_count, 0u);
                std::vector<uint32_t> short_qis;
                for (uint32_t qi = 0; qi < q_count; ++qi) {
                    if (is_short_for_qgram(static_cast<uint32_t>(db.seqs[queries[qi]].size()))) {
                        is_short_q[qi] = 1u;
                        short_qis.push_back(qi);
                    }
                }
                size_t short_t_end = 0;
                while (short_t_end < n &&
                       is_short_for_qgram(static_cast<uint32_t>(db.seqs[all_ids[short_t_end]].size()))) {
                    ++short_t_end;
                }

                if (cov_mode != yclust::CoverageMode::TargetShort) {
                    // `min_req_cols = floor(max(qlen, tlen) * cov) < min_safe_cols` iff BOTH `q` and `t` are short!
                    if (!short_qis.empty() && short_t_end > 0) {
                        #pragma omp parallel
                        {
                            const int tid = omp_get_thread_num();
                            auto& local_out = thread_cands[static_cast<size_t>(tid)];
                            #pragma omp for schedule(dynamic, 4)
                            for (size_t si = 0; si < short_qis.size(); ++si) {
                                const uint32_t qi = short_qis[si];
                                const uint32_t q = queries[qi];
                                const uint32_t qlen = static_cast<uint32_t>(db.seqs[q].size());
                                for (size_t pos = 0; pos < short_t_end; ++pos) {
                                    const uint32_t t = all_ids[pos];
                                    if (t == q) continue;
                                    const uint32_t tlen = static_cast<uint32_t>(db.seqs[t].size());
                                    if (!yclust::pass_length_gate(qlen, tlen, coverage, cov_mode)) continue;
                                    bool has_t_di = false;
                                    DimerHist t_di{};
                                    if (pass_hist_and_dimer(qi, q, t, qlen, tlen, hists[t], has_t_di, t_di)) {
                                        local_out.push_back(AuditPair{qi, t});
                                    }
                                }
                            }
                        }
                    }
                } else {
                    // `TargetShort`: `min_req_cols = floor(min(qlen, tlen) * cov) < min_safe_cols` iff EITHER is short!
                    if (!short_qis.empty()) {
                        #pragma omp parallel
                        {
                            const int tid = omp_get_thread_num();
                            auto& local_out = thread_cands[static_cast<size_t>(tid)];
                            #pragma omp for schedule(dynamic, 4)
                            for (size_t si = 0; si < short_qis.size(); ++si) {
                                const uint32_t qi = short_qis[si];
                                const uint32_t q = queries[qi];
                                const uint32_t qlen = static_cast<uint32_t>(db.seqs[q].size());
                                for (uint32_t t = 0; t < n; ++t) {
                                    if (t == q) continue;
                                    const uint32_t tlen = static_cast<uint32_t>(db.seqs[t].size());
                                    bool has_t_di = false;
                                    DimerHist t_di{};
                                    if (pass_hist_and_dimer(qi, q, t, qlen, tlen, hists[t], has_t_di, t_di)) {
                                        local_out.push_back(AuditPair{qi, t});
                                    }
                                }
                            }
                        }
                    }
                    if (short_t_end > 0) {
                        #pragma omp parallel
                        {
                            const int tid = omp_get_thread_num();
                            auto& local_out = thread_cands[static_cast<size_t>(tid)];
                            #pragma omp for schedule(dynamic, 4)
                            for (size_t pos = 0; pos < short_t_end; ++pos) {
                                const uint32_t t = all_ids[pos];
                                const uint32_t tlen = static_cast<uint32_t>(db.seqs[t].size());
                                const Hist20& ht = hists[t];
                                bool has_t_di = false;
                                DimerHist t_di{};
                                for (uint32_t qi = 0; qi < q_count; ++qi) {
                                    if (is_short_q[qi]) continue;
                                    const uint32_t q = queries[qi];
                                    if (q == t) continue;
                                    const uint32_t qlen = static_cast<uint32_t>(db.seqs[q].size());
                                    if (pass_hist_and_dimer(qi, q, t, qlen, tlen, ht, has_t_di, t_di)) {
                                        local_out.push_back(AuditPair{qi, t});
                                    }
                                }
                            }
                        }
                    }
                }
            } else {
                // Pure-CPU lossless filter (`s < 0.82`):
                // Stage 0 (Exact Length Window + Hist20) -> Stage 1 (Register Bit-Parallel 20-AA LCS) -> Stage 2 (int32 Linear-Gap DP)
                const double sim_safe = std::max(0.01, static_cast<double>(similarity) - 1e-5);
                int32_t lin_sm = 5;
                int32_t lin_sp = 4;
                if (similarity >= 0.80f) {
                    lin_sm = 1;
                    lin_sp = 3;
                } else if (similarity >= 0.68f) {
                    lin_sm = 2;
                    lin_sp = 3;
                } else if (similarity >= 0.48f) {
                    lin_sm = 5;
                    lin_sp = 4;
                } else {
                    lin_sp = 4;
                    lin_sm = static_cast<int32_t>(std::ceil(4.0 * (1.0 - sim_safe) / sim_safe) + 1.0);
                }
                const double lin_slope = static_cast<double>(lin_sm + lin_sp) * sim_safe - static_cast<double>(lin_sp);

                #pragma omp parallel
                {
                    const int tid = omp_get_thread_num();
                    auto& local_out = thread_cands[static_cast<size_t>(tid)];
                    std::vector<uint64_t> q_pm;
                    std::vector<uint64_t> dyn_V;
                    std::vector<int32_t> lin_H;

                    #pragma omp for schedule(dynamic, 1)
                    for (uint32_t qi = 0; qi < q_count; ++qi) {
                        const uint32_t q = queries[qi];
                        const std::string& sq = db.seqs[q];
                        const uint32_t qlen = static_cast<uint32_t>(sq.size());
                        if (qlen == 0) continue;
                        const Hist20& hq = hists[q];

                        const size_t raw_W = (static_cast<size_t>(qlen) + 63u) >> 6;
                        const size_t W =
                            (raw_W <= 1u) ? 1u :
                            (raw_W <= 2u) ? 2u :
                            (raw_W <= 3u) ? 3u :
                            (raw_W <= 4u) ? 4u :
                            (raw_W <= 6u) ? 6u :
                            (raw_W <= 8u) ? 8u :
                            (raw_W <= 12u) ? 12u :
                            (raw_W <= 16u) ? 16u : raw_W;
                        q_pm.assign(20u * W, 0ULL);
                        for (uint32_t pos = 0; pos < qlen; ++pos) {
                            const uint8_t a = aa20_lut[static_cast<unsigned char>(sq[pos])];
                            if (a < 20) {
                                q_pm[static_cast<size_t>(a) * W + (pos >> 6)] |= (1ULL << (pos & 63u));
                            }
                        }

                        size_t lo_idx = 0;
                        size_t hi_idx = n;
                        if (cov_mode == yclust::CoverageMode::Bidirectional && coverage > 0.0f) {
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
                        } else if (cov_mode == yclust::CoverageMode::QueryRep &&
                                   coverage > 0.0f && similarity > 0.0f) {
                            const double prod = std::max(1e-4, static_cast<double>(coverage) * sim_safe);
                            const uint32_t min_tlen = static_cast<uint32_t>(
                                std::floor(static_cast<double>(qlen) * prod - 1e-4));
                            const uint32_t max_tlen = static_cast<uint32_t>(
                                std::ceil(static_cast<double>(qlen) / prod + 1e-4));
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
                            const std::string& st = db.seqs[t];
                            const uint32_t tlen = static_cast<uint32_t>(st.size());
                            if (!yclust::pass_length_gate(qlen, tlen, coverage, cov_mode)) continue;

                            const uint32_t min_req_cols = (cov_mode == yclust::CoverageMode::TargetShort)
                                ? static_cast<uint32_t>(std::floor(static_cast<double>(std::min(qlen, tlen)) * coverage - 1e-4))
                                : static_cast<uint32_t>(std::floor(static_cast<double>(std::max(qlen, tlen)) * coverage - 1e-4));
                            const uint32_t req_matches = static_cast<uint32_t>(
                                std::floor(static_cast<double>(min_req_cols) * sim_safe - 1e-4));

                            const Hist20& ht = hists[t];
                            uint32_t max_possible_matches = 0;
                            for (int k = 0; k < 20; ++k) {
                                max_possible_matches += std::min(hq.c[k], ht.c[k]);
                            }
                            if (max_possible_matches < req_matches) continue;

                            // Stage 1: Exact Register-Resident 20-AA Bit-Parallel LCS (`LCS20(q, t) >= matches >= req_matches`)
                            if (req_matches > 0 && qlen <= 65535u && tlen <= 65535u) {
                                int32_t lcs_val = 0;
                                const int32_t rm_i32 = static_cast<int32_t>(req_matches);
                                switch (W) {
                                    case 1u:  lcs_val = eval_bitpal_lcs20_reg<1>(q_pm.data(), st, aa20_lut, rm_i32); break;
                                    case 2u:  lcs_val = eval_bitpal_lcs20_reg<2>(q_pm.data(), st, aa20_lut, rm_i32); break;
                                    case 3u:  lcs_val = eval_bitpal_lcs20_reg<3>(q_pm.data(), st, aa20_lut, rm_i32); break;
                                    case 4u:  lcs_val = eval_bitpal_lcs20_reg<4>(q_pm.data(), st, aa20_lut, rm_i32); break;
                                    case 6u:  lcs_val = eval_bitpal_lcs20_reg<6>(q_pm.data(), st, aa20_lut, rm_i32); break;
                                    case 8u:  lcs_val = eval_bitpal_lcs20_reg<8>(q_pm.data(), st, aa20_lut, rm_i32); break;
                                    case 12u: lcs_val = eval_bitpal_lcs20_reg<12>(q_pm.data(), st, aa20_lut, rm_i32); break;
                                    case 16u: lcs_val = eval_bitpal_lcs20_reg<16>(q_pm.data(), st, aa20_lut, rm_i32); break;
                                    default: {
                                        dyn_V.assign(W, ~0ULL);
                                        const uint32_t chk1 = (tlen >= 96u) ? (tlen >> 1) : UINT32_MAX;
                                        const uint32_t chk2 = (tlen >= 96u) ? ((tlen * 3u) >> 2) : UINT32_MAX;
                                        bool rej = false;
                                        for (uint32_t j = 0; j < tlen; ++j) {
                                            const uint8_t c = aa20_lut[static_cast<unsigned char>(st[j])];
                                            if (c < 20) {
                                                const uint64_t* pm = q_pm.data() + static_cast<size_t>(c) * W;
                                                uint64_t carry = 0ULL;
                                                for (size_t w = 0; w < W; ++w) {
                                                    const uint64_t vw = dyn_V[w];
                                                    const uint64_t pw = pm[w];
                                                    const uint64_t xw = vw & pw;
                                                    const uint64_t s1 = vw + xw;
                                                    const uint64_t c1 = (s1 < vw) ? 1ULL : 0ULL;
                                                    const uint64_t s2 = s1 + carry;
                                                    const uint64_t c2 = (s2 < s1) ? 1ULL : 0ULL;
                                                    carry = c1 | c2;
                                                    dyn_V[w] = s2 | (vw & ~pw);
                                                }
                                            }
                                            if (j == chk1 || j == chk2) {
                                                int32_t cur_lcs = static_cast<int32_t>(64u * W);
                                                for (size_t w = 0; w < W; ++w) cur_lcs -= __builtin_popcountll(dyn_V[w]);
                                                if (cur_lcs + static_cast<int32_t>(tlen - j - 1u) < rm_i32) {
                                                    rej = true;
                                                    break;
                                                }
                                            }
                                        }
                                        if (rej) {
                                            lcs_val = -1;
                                        } else {
                                            lcs_val = static_cast<int32_t>(64u * W);
                                            for (size_t w = 0; w < W; ++w) lcs_val -= __builtin_popcountll(dyn_V[w]);
                                        }
                                        break;
                                    }
                                }
                                if (lcs_val < rm_i32) continue;

                                // Stage 2: Exact int32 Linear-Gap Local DP Screen
                                const int32_t s_min = static_cast<int32_t>(
                                    std::floor(lin_slope * static_cast<double>(min_req_cols) - 1e-4));
                                if (s_min >= 1) {
                                    lin_H.assign(static_cast<size_t>(tlen) + 1u, 0);
                                    int32_t best_lin = 0;
                                    bool lin_ok = false;
                                    for (uint32_t i = 0; i < qlen; ++i) {
                                        const uint8_t qs = aa20_lut[static_cast<unsigned char>(sq[i])];
                                        int32_t prev_diag = 0;
                                        int32_t left = 0;
                                        for (uint32_t j = 1; j <= tlen; ++j) {
                                            const uint8_t ts = aa20_lut[static_cast<unsigned char>(st[j - 1u])];
                                            const int32_t up = lin_H[j];
                                            const int32_t sub = (qs == ts && qs < 20) ? lin_sm : -lin_sp;
                                            const int32_t cur = std::max(0, std::max(prev_diag + sub,
                                                                                     std::max(up - lin_sp, left - lin_sp)));
                                            prev_diag = up;
                                            left = cur;
                                            lin_H[j] = cur;
                                            if (cur > best_lin) best_lin = cur;
                                        }
                                        if (best_lin >= s_min) {
                                            lin_ok = true;
                                            break;
                                        }
                                    }
                                    if (!lin_ok) continue;
                                }
                            }
                            local_out.push_back(AuditPair{qi, t});
                        }
                    }
                }
            }
        }

        if (!used_gpu_cand_gen) {
            size_t total_cands = 0;
            for (const auto& v : thread_cands) total_cands += v.size();
            cand_pairs.reserve(total_cands);
            for (auto& v : thread_cands) {
                cand_pairs.insert(cand_pairs.end(), v.begin(), v.end());
                std::vector<AuditPair>().swap(v);
            }
        }

        if (cand_pairs.size() <= 16000000ULL) {
            std::sort(cand_pairs.begin(), cand_pairs.end(), [&](const AuditPair& a, const AuditPair& b) {
                const uint64_t wa = static_cast<uint64_t>(db.seqs[queries[a.qi]].size()) * db.seqs[a.target_id].size();
                const uint64_t wb = static_cast<uint64_t>(db.seqs[queries[b.qi]].size()) * db.seqs[b.target_id].size();
                return wa > wb;
            });
        }

        if (gpu_aligner && !cand_pairs.empty()) {
            constexpr size_t kGpuBatch = 2097152;
            std::vector<yclust::AlignPairTask> gtasks;
            std::vector<yclust::AlignPairResult> gres;
            size_t batch_no = 0;
            const size_t total_batches = (cand_pairs.size() + kGpuBatch - 1) / kGpuBatch;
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
                        gt_homologs.push_back(GtHomolog{
                            cand_pairs[start + k].qi, cand_pairs[start + k].target_id, gres[k].identity});
                    }
                }
                ++batch_no;
                if (total_batches >= 4 && (batch_no % 4 == 0 || batch_no == total_batches)) {
                    std::cout << "  [ExactSW] Batch " << batch_no << "/" << total_batches
                              << " done (gt_homologs=" << gt_homologs.size() << ")...\n" << std::flush;
                }
            }
        } else if (!cand_pairs.empty()) {
            #pragma omp parallel
            {
                yclust::ScratchArena arena(4ULL * 1024 * 1024);
                std::vector<GtHomolog> local_gt;
                #pragma omp for schedule(dynamic, 16)
                for (size_t idx = 0; idx < cand_pairs.size(); ++idx) {
                    const uint32_t qi = cand_pairs[idx].qi;
                    const uint32_t q = queries[qi];
                    const uint32_t t = cand_pairs[idx].target_id;
                    const auto sw = yclust::align::exact_smith_waterman(
                        db.seqs[q], db.seqs[t], similarity, coverage, cov_mode, arena);
                    if (sw.passed) {
                        local_gt.push_back(GtHomolog{qi, t, sw.identity});
                    }
                }
                if (!local_gt.empty()) {
                    #pragma omp critical
                    {
                        gt_homologs.insert(gt_homologs.end(), local_gt.begin(), local_gt.end());
                    }
                }
            }
        }
        std::cout << "[GroundTruth] Evaluated " << cand_pairs.size()
                  << " lossless-filtered candidate pairs across " << q_count
                  << " queries -> " << gt_homologs.size() << " true Exact-SW homolog pairs\n";
        if (!gt_cache_path.empty()) {
            const std::string tmp_path = gt_cache_path + ".tmp";
            std::ofstream ofs(tmp_path, std::ios::binary | std::ios::trunc);
            const uint64_t q_cnt  = queries.size();
            const uint64_t gt_cnt = gt_homologs.size();
            const int32_t ccm     = cov_mode_int;
            ofs.write(reinterpret_cast<const char*>(&kGtCacheMagic), sizeof(kGtCacheMagic));
            ofs.write(reinterpret_cast<const char*>(&n), sizeof(n));
            ofs.write(reinterpret_cast<const char*>(&similarity), sizeof(similarity));
            ofs.write(reinterpret_cast<const char*>(&coverage), sizeof(coverage));
            ofs.write(reinterpret_cast<const char*>(&ccm), sizeof(ccm));
            ofs.write(reinterpret_cast<const char*>(&recall_queries), sizeof(recall_queries));
            ofs.write(reinterpret_cast<const char*>(&q_cnt), sizeof(q_cnt));
            ofs.write(reinterpret_cast<const char*>(&gt_cnt), sizeof(gt_cnt));
            if (q_cnt > 0) ofs.write(reinterpret_cast<const char*>(queries.data()), q_cnt * sizeof(uint32_t));
            if (gt_cnt > 0) ofs.write(reinterpret_cast<const char*>(gt_homologs.data()), gt_cnt * sizeof(GtHomolog));
            ofs.close();
            if (ofs) {
                std::error_code ec;
                std::filesystem::rename(tmp_path, gt_cache_path, ec);
            }
        }
    }

    std::vector<uint32_t> ref_rep;
    if (!ref_clstr_path.empty()) {
        ref_rep = load_clusters(ref_clstr_path, ref_format, db);
    }

    for (const std::string& clstr_path : clstr_paths) {
        const std::vector<uint32_t> rep_of = load_clusters(clstr_path, clstr_format, db);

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

        std::vector<size_t> cluster_sizes;
        cluster_sizes.reserve(clusters.size());
        size_t singletons = 0;
        for (const auto& [rep_id, members] : clusters) {
            cluster_sizes.push_back(members.size());
            if (members.size() == 1) ++singletons;
        }
        std::sort(cluster_sizes.begin(), cluster_sizes.end(), std::greater<size_t>());

        std::cout << "================ Audit: " << clstr_path << " ================\n"
                  << "Sequences (N)         : " << n << "\n"
                  << "Total Clusters        : " << clusters.size() << "\n"
                  << "Singleton Clusters    : " << singletons << " ("
                  << std::fixed << std::setprecision(2) << (100.0 * singletons / clusters.size()) << "%)\n"
                  << "Largest Cluster Size  : " << (cluster_sizes.empty() ? 0 : cluster_sizes[0]) << "\n";

        {
            constexpr size_t kBinLo[11] = {1, 2, 3, 5, 9, 17, 33, 65, 129, 513, 2049};
            constexpr size_t kBinHi[11] = {1, 2, 4, 8, 16, 32, 64, 128, 512, 2048, SIZE_MAX};
            constexpr const char* kBinLbl[11] = {
                "1", "2", "3-4", "5-8", "9-16", "17-32", "33-64", "65-128", "129-512", "513-2k", ">2k"};
            uint64_t b_cl[11] = {};
            uint64_t b_sq[11] = {};
            double sum_sq = 0.0;
            for (size_t sz : cluster_sizes) {
                sum_sq += static_cast<double>(sz) * static_cast<double>(sz);
                for (int b = 0; b < 11; ++b) {
                    if (sz >= kBinLo[b] && sz <= kBinHi[b]) {
                        ++b_cl[b];
                        b_sq[b] += sz;
                        break;
                    }
                }
            }
            std::cout << "N*HHI Concentration   : " << std::fixed << std::setprecision(2) << (sum_sq / n) << "\n"
                      << "SizeHistogram (bin:clusters:seqs):";
            for (int b = 0; b < 11; ++b) {
                std::cout << " " << kBinLbl[b] << ":" << b_cl[b] << ":" << b_sq[b];
            }
            std::cout << "\n";
        }

        // Member-to-Representative Purity (Precision) Audit
        std::mt19937_64 rng(seed);
        if (non_rep_members.size() > purity_samples && purity_samples > 0) {
            std::shuffle(non_rep_members.begin(), non_rep_members.end(), rng);
            non_rep_members.resize(purity_samples);
        }
        uint64_t purity_passed = 0;
        double sum_member_identity = 0.0;
        const size_t eval_members = (purity_samples == 0) ? 0 : non_rep_members.size();
        if (eval_members > 0) {
            if (gpu_aligner) {
                std::vector<yclust::AlignPairTask> ptasks(eval_members);
                std::vector<yclust::AlignPairResult> pres(eval_members);
                for (size_t idx = 0; idx < eval_members; ++idx) {
                    const uint32_t m = non_rep_members[idx];
                    ptasks[idx] = yclust::AlignPairTask{m, rep_of[m], 0, 0};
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

        // Score against shared Exact-SW ground truth
        if (!queries.empty()) {
            const uint32_t q_count = static_cast<uint32_t>(queries.size());
            const uint64_t gt_homolog_pairs = gt_homologs.size();
            uint64_t recalled_same_cluster = 0;
            uint64_t band_gt[5] = {};
            uint64_t band_rec[5] = {};
            std::vector<uint8_t> q_has_any_homolog(q_count, 0);
            std::vector<uint8_t> q_has_other_rep(q_count, 0);
            std::vector<uint8_t> q_has_longer(q_count, 0);
            std::vector<uint32_t> q_gt_cnt(q_count, 0u);
            std::vector<uint32_t> q_rec_cnt(q_count, 0u);
            const float span = std::max(0.01f, 1.0f - similarity);

            for (const auto& gh : gt_homologs) {
                const uint32_t qi = gh.qi;
                const uint32_t q = queries[qi];
                const uint32_t t = gh.target_id;
                q_has_any_homolog[qi] = 1;
                ++q_gt_cnt[qi];
                const int bi = std::clamp(static_cast<int>(((gh.identity - similarity) / span) * 5.0f), 0, 4);
                ++band_gt[bi];
                if (rep_of[q] == rep_of[t]) {
                    ++recalled_same_cluster;
                    ++q_rec_cnt[qi];
                    ++band_rec[bi];
                }
                if (db.seqs[t].size() > db.seqs[q].size() ||
                    (db.seqs[t].size() == db.seqs[q].size() && t < q)) {
                    q_has_longer[qi] = 1;
                }
                if (rep_of[q] == q && rep_of[t] == t) {
                    q_has_other_rep[qi] = 1;
                }
            }

            uint64_t queries_with_any_homolog = 0;
            uint64_t queries_in_non_singleton = 0;
            uint64_t queries_with_longer_homolog = 0;
            uint64_t queries_properly_absorbed = 0;
            uint64_t sampled_reps = 0;
            uint64_t redundant_reps = 0;
            double sum_macro_recall = 0.0;
            for (uint32_t qi = 0; qi < q_count; ++qi) {
                const uint32_t q = queries[qi];
                const bool q_is_rep = (rep_of[q] == q);
                if (q_has_any_homolog[qi]) {
                    ++queries_with_any_homolog;
                    if (clusters[rep_of[q]].size() > 1) ++queries_in_non_singleton;
                    sum_macro_recall += static_cast<double>(q_rec_cnt[qi]) / static_cast<double>(q_gt_cnt[qi]);
                }
                if (q_has_longer[qi]) {
                    ++queries_with_longer_homolog;
                    if (!q_is_rep) ++queries_properly_absorbed;
                }
                if (q_is_rep) {
                    ++sampled_reps;
                    if (q_has_other_rep[qi]) ++redundant_reps;
                }
            }

            if (gt_homolog_pairs > 0) {
                std::cout << "Pairwise SW Recall    : " << std::fixed << std::setprecision(3)
                          << (100.0 * recalled_same_cluster / gt_homolog_pairs) << "% ("
                          << recalled_same_cluster << "/" << gt_homolog_pairs
                          << " across " << q_count << " stratified queries)\n";
                if (queries_with_any_homolog > 0) {
                    std::cout << "Macro Query SW Recall : " << std::fixed << std::setprecision(3)
                              << (100.0 * sum_macro_recall / queries_with_any_homolog) << "% (across "
                              << queries_with_any_homolog << " homolog-bearing queries)\n";
                }
                std::cout << "RecallByIdentityBand  :";
                for (int b = 0; b < 5; ++b) {
                    const float lo = similarity + span * (static_cast<float>(b) / 5.0f);
                    const float hi = similarity + span * (static_cast<float>(b + 1) / 5.0f);
                    const double pct = band_gt[b] > 0 ? (100.0 * band_rec[b] / band_gt[b]) : 100.0;
                    std::cout << " [" << std::setprecision(2) << lo << "-" << hi << "]="
                              << std::setprecision(1) << pct << "%(" << band_rec[b] << "/" << band_gt[b] << ")";
                }
                std::cout << "\n";
            } else {
                std::cout << "Pairwise SW Recall    : 100.000% (0 true non-self homologs in sample)\n";
            }
            if (queries_with_any_homolog > 0) {
                std::cout << "Homolog Seq Recall    : " << std::fixed << std::setprecision(3)
                          << (100.0 * queries_in_non_singleton / queries_with_any_homolog) << "% ("
                          << queries_in_non_singleton << "/" << queries_with_any_homolog
                          << " homolog-bearing seqs clustered)\n";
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

        if (!ref_rep.empty()) {
            const double nmi = compute_nmi(ref_rep, rep_of);
            std::cout << "NMI vs Reference      : " << std::fixed << std::setprecision(6) << nmi << "\n";
        }
    }

    const double elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    std::cout << "Audit Elapsed Time    : " << std::fixed << std::setprecision(3) << elapsed << " s\n"
              << "====================================================================\n";
    return 0;
}
