#include "yclust/cluster/greedy_clusterer.hpp"
#include "ips2ra.hpp"
#include "yclust/align/banded_align.hpp"
#include "yclust/align/diag_filter.hpp"

#include <omp.h>

#include <algorithm>
#include <cmath>

namespace yclust {

namespace {

// Compute a 128-bit (2 x 64-bit) 3-mer Bloom signature using the active profile's alphabet
inline void compute_sig128(std::string_view seq,
                           const uint8_t* lut,
                           uint64_t& out_lo,
                           uint64_t& out_hi) noexcept {
    out_lo = 0;
    out_hi = 0;
    if (seq.size() < 3) return;
    uint32_t win = 0;
    uint32_t run = 0;
    for (char ch : seq) {
        const uint8_t c = lut[static_cast<unsigned char>(ch)];
        if (c == kInvalidResidue) {
            run = 0;
            win = 0;
            continue;
        }
        win = ((win << 5) | c) & 0x7FFFu;
        if (++run >= 3) {
            const uint32_t h = (win * 2654435761u) >> 25;  // 0..127
            if (h < 64) {
                out_lo |= (1ULL << h);
            } else {
                out_hi |= (1ULL << (h - 64));
            }
        }
    }
}

}  // namespace

GreedyClusterStats LocalGreedyClusterer::cluster_group(
    const LocalSeqId* member_ids,
    size_t count,
    GreedyClusterWorkspace& ws,
    std::vector<std::pair<LocalSeqId, LocalSeqId>>& out_assignments) const {
    GreedyClusterStats st{};
    if (count == 0) return st;
    if (count == 1) {
        out_assignments.emplace_back(member_ids[0], member_ids[0]);
        st.groups_clustered = 1;
        st.sequences_clustered = 1;
        st.output_clusters = 1;
        return st;
    }

    // 1. Sort strictly by descending sequence length (tie-broken by ascending SeqId -> 100% deterministic!)
    ws.sorted_ids.assign(member_ids, member_ids + count);
    std::sort(ws.sorted_ids.begin(), ws.sorted_ids.end(), [&](LocalSeqId a, LocalSeqId b) {
        const uint32_t la = provider_.length(a);
        const uint32_t lb = provider_.length(b);
        return (la != lb) ? (la > lb) : (a < b);
    });

    // 2. Batch-decode all group sequences into ScratchArena in a single zero-malloc call
    ws.arena.reset();
    size_t total_chars = 0;
    for (size_t i = 0; i < count; ++i) {
        total_chars += provider_.length(ws.sorted_ids[i]);
    }
    ws.arena.ensure_capacity(total_chars + count * sizeof(char*) + count * sizeof(std::string_view) +
                             (8ULL * 1024 * 1024));

    std::string_view* views = ws.arena.allocate<std::string_view>(count);
    provider_.fetch_into_arena(
        ws.sorted_ids.data(), count, ws.arena, views, ws.aastore_id_scratch, /*input_sorted=*/false);

    st.groups_clustered = 1;
    st.sequences_clustered = count;
    const bool use_set_cover = (profile_.cluster_mode == ClusterMode::SetCover &&
                                profile_.cov_mode != CoverageMode::TargetShort);

    if (use_set_cover && count <= 64 && total_chars <= 65536) {
        cluster_micro_set_cover(ws.sorted_ids.data(), views, count, ws, st, out_assignments);
    } else if (count <= kMicroGroupThreshold && total_chars <= kMicroMaxResidues) {
        cluster_micro_group(ws.sorted_ids.data(), views, count, ws, st, out_assignments);
    } else {
        if (use_set_cover) {
            reorder_by_centrality(ws.sorted_ids.data(), views, count, 1, ws);
        }
        cluster_macro_group(ws.sorted_ids.data(), views, count, ws, st, out_assignments);
    }

    return st;
}

GreedyClusterStats LocalGreedyClusterer::cluster_predecoded(
    const LocalSeqId* sorted_ids,
    const std::string_view* views,
    size_t count,
    GreedyClusterWorkspace& ws,
    std::vector<std::pair<LocalSeqId, LocalSeqId>>& out_assignments) const {
    GreedyClusterStats st{};
    if (count == 0) return st;
    if (count == 1) {
        out_assignments.emplace_back(sorted_ids[0], sorted_ids[0]);
        st.groups_clustered = 1;
        st.sequences_clustered = 1;
        st.output_clusters = 1;
        return st;
    }

    ws.arena.reset();
    st.groups_clustered = 1;
    st.sequences_clustered = count;
    const bool use_set_cover = (profile_.cluster_mode == ClusterMode::SetCover &&
                                profile_.cov_mode != CoverageMode::TargetShort);

    size_t total_chars = 0;
    if (count <= 64) {
        for (size_t i = 0; i < count; ++i) total_chars += views[i].size();
    }

    if (use_set_cover && count <= 64 && total_chars <= 65536) {
        cluster_micro_set_cover(sorted_ids, views, count, ws, st, out_assignments);
    } else if (count <= kMicroGroupThreshold && total_chars <= kMicroMaxResidues) {
        cluster_micro_group(sorted_ids, views, count, ws, st, out_assignments);
    } else {
        cluster_macro_group(sorted_ids, views, count, ws, st, out_assignments);
    }
    return st;
}

void LocalGreedyClusterer::cluster_micro_group(
    const LocalSeqId* sorted_ids,
    const std::string_view* views,
    size_t count,
    GreedyClusterWorkspace& ws,
    GreedyClusterStats& st,
    std::vector<std::pair<LocalSeqId, LocalSeqId>>& out_assignments) const {
    ws.sig_lo.resize(count);
    ws.sig_hi.resize(count);
    ws.rep_indices.clear();

    for (size_t i = 0; i < count; ++i) {
        compute_sig128(views[i], profile_.alphabet_lut, ws.sig_lo[i], ws.sig_hi[i]);
    }

    // Minimum required 128-bit Bloom overlap ratio (very conservative so zero true homologs missed!)
    const float min_sig_ratio = (profile_.similarity >= 0.85f) ? 0.25f : 0.10f;

    for (size_t i = 0; i < count; ++i) {
        const std::string_view seq_i = views[i];
        const uint32_t len_i = static_cast<uint32_t>(seq_i.size());
        const int bits_i = __builtin_popcountll(ws.sig_lo[i]) + __builtin_popcountll(ws.sig_hi[i]);

        LocalSeqId assigned_rep = kInvalidLocalId;

        for (uint32_t r_idx : ws.rep_indices) {
            const std::string_view seq_r = views[r_idx];
            const uint32_t len_r = static_cast<uint32_t>(seq_r.size());
            if (!pass_length_gate(len_i, len_r, profile_.coverage, profile_.cov_mode)) {
                continue;
            }

            if (bits_i >= 8) {
                const int inter = __builtin_popcountll(ws.sig_lo[i] & ws.sig_lo[r_idx]) +
                                  __builtin_popcountll(ws.sig_hi[i] & ws.sig_hi[r_idx]);
                if (static_cast<float>(inter) < min_sig_ratio * static_cast<float>(bits_i)) {
                    continue;
                }
            }

            const int32_t diag = align::estimate_best_diagonal(seq_i, seq_r, ws.arena, profile_.alphabet_lut);
            const auto diag_eval = align::evaluate_anchor_diagonal(seq_i, seq_r, diag, profile_);
            if (diag_eval.decision == align::DiagDecision::AcceptUngapped) {
                assigned_rep = sorted_ids[r_idx];
                break;
            }
            if (diag_eval.decision == align::DiagDecision::NeedBandedDp) {
                ++st.banded_alignments;
                const auto sw = align::banded_smith_waterman(
                    seq_i, seq_r, diag, profile_.band_width,
                    profile_.similarity, profile_.coverage, profile_.cov_mode, ws.arena);
                if (sw.passed) {
                    assigned_rep = sorted_ids[r_idx];
                    break;
                }
            }
        }

        if (assigned_rep == kInvalidLocalId) {
            ws.rep_indices.push_back(static_cast<uint32_t>(i));
            assigned_rep = sorted_ids[i];
            ++st.output_clusters;
        }
        out_assignments.emplace_back(sorted_ids[i], assigned_rep);
    }
}

void LocalGreedyClusterer::cluster_micro_set_cover(
    const LocalSeqId* sorted_ids,
    const std::string_view* views,
    size_t count,
    GreedyClusterWorkspace& ws,
    GreedyClusterStats& st,
    std::vector<std::pair<LocalSeqId, LocalSeqId>>& out_assignments) const {
    ws.sig_lo.resize(count);
    ws.sig_hi.resize(count);
    for (size_t i = 0; i < count; ++i) {
        compute_sig128(views[i], profile_.alphabet_lut, ws.sig_lo[i], ws.sig_hi[i]);
    }

    const float min_sig_ratio = (profile_.similarity >= 0.85f) ? 0.25f : 0.10f;
    uint64_t adj[64] = {};
    for (size_t i = 0; i < count; ++i) adj[i] = (1ULL << i);

    for (size_t i = 0; i < count; ++i) {
        const std::string_view seq_i = views[i];
        const uint32_t len_i = static_cast<uint32_t>(seq_i.size());
        const int bits_i = __builtin_popcountll(ws.sig_lo[i]) + __builtin_popcountll(ws.sig_hi[i]);

        for (size_t j = i + 1; j < count; ++j) {
            const std::string_view seq_j = views[j];
            const uint32_t len_j = static_cast<uint32_t>(seq_j.size());
            if (!pass_length_gate(len_j, len_i, profile_.coverage, profile_.cov_mode)) {
                // `views` is sorted descending by length (`len_i >= len_j >= len_{j+1}`), so in Bidirectional
                // mode all subsequent `k > j` also fail the length gate!
                if (profile_.cov_mode == CoverageMode::Bidirectional) break;
                continue;
            }
            const int bits_j = __builtin_popcountll(ws.sig_lo[j]) + __builtin_popcountll(ws.sig_hi[j]);
            const int min_bits = std::min(bits_i, bits_j);
            if (min_bits >= 8) {
                const int inter = __builtin_popcountll(ws.sig_lo[i] & ws.sig_lo[j]) +
                                  __builtin_popcountll(ws.sig_hi[i] & ws.sig_hi[j]);
                if (static_cast<float>(inter) < min_sig_ratio * static_cast<float>(min_bits)) {
                    continue;
                }
            }

            const size_t cp = ws.arena.checkpoint();
            const int32_t diag = align::estimate_best_diagonal(seq_j, seq_i, ws.arena, profile_.alphabet_lut);
            const auto de = align::evaluate_anchor_diagonal(seq_j, seq_i, diag, profile_);
            bool ok = (de.decision == align::DiagDecision::AcceptUngapped);
            if (!ok && de.decision == align::DiagDecision::NeedBandedDp) {
                ++st.banded_alignments;
                const auto sw = align::banded_smith_waterman(
                    seq_j, seq_i, diag, profile_.band_width,
                    profile_.similarity, profile_.coverage, profile_.cov_mode, ws.arena);
                ok = sw.passed;
            }
            ws.arena.rewind(cp);

            if (ok) {
                adj[i] |= (1ULL << j);
                adj[j] |= (1ULL << i);
            }
        }
    }

    // Exact greedy maximum-degree Set-Cover via hardware CTZ + POPCNT
    // (subtree-weighted & length-span-safe when refining multi-stage cascade centroids!)
    uint64_t uncovered = (count == 64) ? ~0ULL : ((1ULL << count) - 1ULL);
    LocalSeqId assigned[64];
    while (uncovered != 0) {
        size_t best_r = 0;
        int64_t best_score = -1;
        uint64_t rem = uncovered;
        while (rem != 0) {
            const size_t r = static_cast<size_t>(__builtin_ctzll(rem));
            rem &= (rem - 1ULL);
            const uint64_t cov_mask = adj[r] & uncovered;
            int64_t score = 0;
            if (subtree_meta_ == nullptr) {
                score = static_cast<int64_t>(__builtin_popcountll(cov_mask));
            } else {
                const uint32_t len_r = static_cast<uint32_t>(views[r].size());
                const uint32_t self_w = std::max<uint32_t>(1u, subtree_meta_[sorted_ids[r]].weight);
                uint64_t cm = cov_mask;
                while (cm != 0) {
                    const size_t m = static_cast<size_t>(__builtin_ctzll(cm));
                    cm &= (cm - 1ULL);
                    if (m == r) {
                        score += static_cast<int64_t>(self_w) * 1024LL + static_cast<int64_t>(self_w - 1u);
                    } else {
                        const auto& meta_m = subtree_meta_[sorted_ids[m]];
                        const uint32_t wm = std::max<uint32_t>(1u, meta_m.weight);
                        if (wm == 1u ||
                            (pass_length_gate(meta_m.min_len, len_r, profile_.coverage, profile_.cov_mode) &&
                             pass_length_gate(meta_m.max_len, len_r, profile_.coverage, profile_.cov_mode))) {
                            score += static_cast<int64_t>(wm) * 1024LL;
                        } else {
                            // Subtree extremes of `m` would violate `r`'s length gate in BoundaryCheck
                            score += 1024LL;
                        }
                    }
                }
            }
            if (score > best_score) {
                best_score = score;
                best_r = r;
            }
        }
        const uint64_t cov_now = adj[best_r] & uncovered;
        uint64_t m_bits = cov_now;
        while (m_bits != 0) {
            const size_t m = static_cast<size_t>(__builtin_ctzll(m_bits));
            m_bits &= (m_bits - 1ULL);
            assigned[m] = sorted_ids[best_r];
        }
        uncovered &= ~cov_now;
        ++st.output_clusters;
    }

    for (size_t i = 0; i < count; ++i) {
        out_assignments.emplace_back(sorted_ids[i], assigned[i]);
    }
}

void LocalGreedyClusterer::reorder_by_centrality(
    LocalSeqId* ids,
    std::string_view* views,
    size_t count,
    int nthreads,
    GreedyClusterWorkspace& ws) const {
    if (count <= 2) return;

    // 1. Exact O(count) monotonic two-pointer scan for compatible-length neighborhood weight `len_deg[i]`
    // (`views[0..count-1]` enters sorted by descending length!)
    std::vector<uint64_t> prefix_w(count + 1, 0);
    for (size_t i = 0; i < count; ++i) {
        const uint32_t wi = (subtree_meta_ != nullptr)
                                ? std::max<uint32_t>(1u, subtree_meta_[ids[i]].weight)
                                : 1u;
        prefix_w[i + 1] = prefix_w[i] + wi;
    }
    const uint64_t total_w = std::max<uint64_t>(1ULL, prefix_w[count]);
    std::vector<uint64_t> len_deg(count, total_w);
    if (profile_.cov_mode == CoverageMode::Bidirectional) {
        size_t left = 0;
        size_t right = 0;
        for (size_t i = 0; i < count; ++i) {
            const uint32_t li = static_cast<uint32_t>(views[i].size());
            while (left < i && !pass_length_gate(li, static_cast<uint32_t>(views[left].size()),
                                                 profile_.coverage, CoverageMode::Bidirectional)) {
                ++left;
            }
            if (right <= i) right = i + 1;
            while (right < count && pass_length_gate(li, static_cast<uint32_t>(views[right].size()),
                                                     profile_.coverage, CoverageMode::Bidirectional)) {
                ++right;
            }
            len_deg[i] = prefix_w[right] - prefix_w[left];
        }
    }

    // 2. L2-resident 65,536-slot sampled k-mer consensus multiplicity score (`256 KiB`, O(count) linear time!)
    constexpr size_t kFreqTab = 65536;
    ws.centrality_freq.assign(kFreqTab, 0);

    const bool use_spaced6 = (profile_.alphabet_size <= 16);
    const uint8_t index_span = use_spaced6 ? 8 : 5;
    const uint8_t bits_per_aa = use_spaced6 ? 4 : 5;
    const uint64_t win_mask = (1ULL << (index_span * bits_per_aa)) - 1ULL;
    const uint8_t* lut = profile_.alphabet_lut;

    auto extract_key = [&](uint64_t w) noexcept -> uint32_t {
        if (!use_spaced6) return static_cast<uint32_t>(w);
        return static_cast<uint32_t>(
            (w & 0xFFFu) | (((w >> 16) & 0xFu) << 12) | (((w >> 24) & 0xFFu) << 16));
    };

    if (nthreads > 1 && count >= 4096) {
        #pragma omp parallel for schedule(static) num_threads(nthreads)
        for (size_t i = 0; i < count; ++i) {
            const std::string_view seq = views[i];
            if (seq.size() < index_span) continue;
            const uint32_t mult = (subtree_meta_ != nullptr)
                                      ? std::min<uint32_t>(32u, std::max<uint32_t>(1u, subtree_meta_[ids[i]].weight))
                                      : 1u;
            const size_t step = std::max<size_t>(1, (seq.size() - index_span + 1) / 64);
            size_t next_emit = 0;
            uint64_t raw_win = 0;
            uint32_t run = 0;
            for (size_t p = 0; p < seq.size(); ++p) {
                const uint8_t c = lut[static_cast<unsigned char>(seq[p])];
                if (c == kInvalidResidue) { run = 0; raw_win = 0; continue; }
                raw_win = ((raw_win << bits_per_aa) | c) & win_mask;
                if (++run >= index_span) {
                    const size_t sp = p + 1 - index_span;
                    if (sp >= next_emit) {
                        next_emit = sp + step;
                        const uint32_t h16 = static_cast<uint32_t>(
                            (static_cast<uint64_t>(extract_key(raw_win)) * 11400714819323198485ULL) >> 48);
                        __atomic_fetch_add(&ws.centrality_freq[h16], mult, __ATOMIC_RELAXED);
                    }
                }
            }
        }
    } else {
        for (size_t i = 0; i < count; ++i) {
            const std::string_view seq = views[i];
            if (seq.size() < index_span) continue;
            const uint32_t mult = (subtree_meta_ != nullptr)
                                      ? std::min<uint32_t>(32u, std::max<uint32_t>(1u, subtree_meta_[ids[i]].weight))
                                      : 1u;
            const size_t step = std::max<size_t>(1, (seq.size() - index_span + 1) / 64);
            size_t next_emit = 0;
            uint64_t raw_win = 0;
            uint32_t run = 0;
            for (size_t p = 0; p < seq.size(); ++p) {
                const uint8_t c = lut[static_cast<unsigned char>(seq[p])];
                if (c == kInvalidResidue) { run = 0; raw_win = 0; continue; }
                raw_win = ((raw_win << bits_per_aa) | c) & win_mask;
                if (++run >= index_span) {
                    const size_t sp = p + 1 - index_span;
                    if (sp >= next_emit) {
                        next_emit = sp + step;
                        const uint32_t h16 = static_cast<uint32_t>(
                            (static_cast<uint64_t>(extract_key(raw_win)) * 11400714819323198485ULL) >> 48);
                        ws.centrality_freq[h16] += mult;
                    }
                }
            }
        }
    }

    struct CentralityItem {
        uint64_t desc_score_key;
        uint32_t orig_idx;
        uint32_t pad;
    };
    std::vector<CentralityItem> ranked(count);
    const double inv_cnt = 1.0 / static_cast<double>(total_w);

    auto compute_item = [&](size_t i) noexcept -> CentralityItem {
        const std::string_view seq = views[i];
        const uint32_t self_mult = (subtree_meta_ != nullptr)
                                       ? std::min<uint32_t>(32u, std::max<uint32_t>(1u, subtree_meta_[ids[i]].weight))
                                       : 1u;
        uint64_t sum_f = 0;
        uint32_t cnt_f = 0;
        if (seq.size() >= index_span) {
            const size_t step = std::max<size_t>(1, (seq.size() - index_span + 1) / 64);
            size_t next_emit = 0;
            uint64_t raw_win = 0;
            uint32_t run = 0;
            for (size_t p = 0; p < seq.size(); ++p) {
                const uint8_t c = lut[static_cast<unsigned char>(seq[p])];
                if (c == kInvalidResidue) { run = 0; raw_win = 0; continue; }
                raw_win = ((raw_win << bits_per_aa) | c) & win_mask;
                if (++run >= index_span) {
                    const size_t sp = p + 1 - index_span;
                    if (sp >= next_emit) {
                        next_emit = sp + step;
                        const uint32_t h16 = static_cast<uint32_t>(
                            (static_cast<uint64_t>(extract_key(raw_win)) * 11400714819323198485ULL) >> 48);
                        const uint32_t fv = ws.centrality_freq[h16];
                        if (fv > self_mult) sum_f += (fv - self_mult);
                        ++cnt_f;
                    }
                }
            }
        }
        const double avg_f = (cnt_f > 0) ? (static_cast<double>(sum_f) / static_cast<double>(cnt_f)) : 0.0;
        const double deg_ratio = static_cast<double>(len_deg[i]) * inv_cnt;
        const uint32_t full_w = (subtree_meta_ != nullptr)
                                    ? std::max<uint32_t>(1u, subtree_meta_[ids[i]].weight)
                                    : 1u;
        const double hub_boost = (full_w > 1u) ? (1.0 + 0.30 * std::log2(static_cast<double>(full_w))) : 1.0;
        // Quantize centrality into upper 32 bits (descending), tie-broken by original index ascending!
        const uint32_t qscore = static_cast<uint32_t>(
            std::min<double>(4294967294.0, (avg_f * deg_ratio * 1024.0 + deg_ratio * 64.0) * hub_boost));
        const uint64_t key = (static_cast<uint64_t>(UINT32_MAX - qscore) << 32) | static_cast<uint32_t>(i);
        return CentralityItem{key, static_cast<uint32_t>(i), 0};
    };

    if (nthreads > 1 && count >= 4096) {
        #pragma omp parallel for schedule(static) num_threads(nthreads)
        for (size_t i = 0; i < count; ++i) ranked[i] = compute_item(i);
        ips2ra::parallel::sort(
            ranked.begin(), ranked.end(),
            [](const CentralityItem& it) noexcept { return it.desc_score_key; }, nthreads);
    } else {
        for (size_t i = 0; i < count; ++i) ranked[i] = compute_item(i);
        std::sort(ranked.begin(), ranked.end(), [](const CentralityItem& a, const CentralityItem& b) {
            return a.desc_score_key < b.desc_score_key;
        });
    }

    std::vector<LocalSeqId> new_ids(count);
    std::vector<std::string_view> new_views(count);
    for (size_t i = 0; i < count; ++i) {
        const uint32_t src = ranked[i].orig_idx;
        new_ids[i] = ids[src];
        new_views[i] = views[src];
    }
    std::copy(new_ids.begin(), new_ids.end(), ids);
    std::copy(new_views.begin(), new_views.end(), views);
}

void LocalGreedyClusterer::cluster_macro_group(
    const LocalSeqId* sorted_ids,
    const std::string_view* views,
    size_t count,
    GreedyClusterWorkspace& ws,
    GreedyClusterStats& st,
    std::vector<std::pair<LocalSeqId, LocalSeqId>>& out_assignments) const {
    // Size open-addressed k-mer hash table from actual sequence residues with strict <= 0.50 load factor
    // and dynamic doubling `rehash_double()` so `index_table` can NEVER fill up or degrade!
    size_t total_est_kmers = 0;
    for (size_t i = 0; i < count; ++i) {
        const size_t L = views[i].size();
        if (L > 4096) total_est_kmers += L / 4;
        else if (L > 1024) total_est_kmers += L / 2;
        else total_est_kmers += L;
    }
    const size_t init_target = std::min<size_t>(
        1ULL << 21,
        std::max<size_t>(4096, (profile_.similarity < 0.75f) ? (total_est_kmers * 2) : (total_est_kmers / 2)));
    size_t tab_cap = 4096;
    while (tab_cap < init_target) tab_cap <<= 1;
    size_t tab_mask = tab_cap - 1;

    if (ws.index_table.size() < tab_cap) {
        ws.index_table.assign(tab_cap, GreedyClusterWorkspace::HashBucket{});
    } else {
        for (uint32_t slot : ws.dirty_slots) {
            ws.index_table[slot] = GreedyClusterWorkspace::HashBucket{};
        }
    }
    ws.dirty_slots.clear();
    ws.posting_nodes.clear();
    ws.rep_indices.clear();
    ws.rep_member_counts.assign(count, 0);
    ws.rep_tier.assign(count, 0);
    ws.rep_hit_counts.assign(count, 0);
    ws.rep_diag_votes.assign(count, 0);
    ws.rep_anchor_diag.assign(count, 0);

    constexpr uint32_t kHubPromoteMembers  = 4;
    constexpr uint32_t kMegaPromoteMembers = 64;
    constexpr int kMaxMegaSteps   = 512;
    constexpr int kMaxHubSteps    = 128;
    constexpr int kMaxRecentSteps = 64;

    // Adaptive spaced/contiguous k-mer index matching alphabet entropy:
    // - 20-AA alphabet (s >= 0.75): contiguous 5-mer (20^5 = 3.2M space)
    // - 15-class reduced alphabet (s < 0.75): spaced weight-6 seed `11010111` over span 8 (15^6 = 11.4M space!)
    //   Spaced positions survive 50% divergence 2.5x better than contiguous 7-mers without hydrophobic blowup!
    const bool use_spaced6 = (profile_.alphabet_size <= 16);
    const uint8_t index_span = use_spaced6 ? 8 : 5;
    const uint8_t bits_per_aa = use_spaced6 ? 4 : 5;
    const uint64_t win_mask = (1ULL << (index_span * bits_per_aa)) - 1ULL;
    const int32_t colinear_tol = std::max<int32_t>(16, profile_.band_width);
    const uint8_t* lut = profile_.alphabet_lut;

    auto extract_index_key = [&](uint64_t w) noexcept -> uint32_t {
        if (!use_spaced6) return static_cast<uint32_t>(w);
        // Pattern `11010111` (bits 7,6,4,2,1,0 of 8-slot 4-bit window -> 24-bit key)
        return static_cast<uint32_t>(
            (w & 0xFFFu) |                          // slots 2,1,0 (12 bits)
            (((w >> 16) & 0xFu) << 12) |            // slot 4 (4 bits)
            (((w >> 24) & 0xFFu) << 16));           // slots 7,6 (8 bits)
    };
    auto pass_window_complexity = [&](uint64_t w) noexcept -> bool {
        if (!use_spaced6) return true;
        uint32_t m = 0;
        for (int s = 0; s < 8; ++s) m |= (1u << ((w >> (s * 4)) & 0xFu));
        return __builtin_popcount(m) >= 4;
    };
    // Translation-invariant nested dyadic hash-sampling bits (uncorrelated with bucket hash!):
    // Ensures 1-aa N-terminal shifts/indels on >1024aa / >4096aa proteins NEVER miss shared k-mers!
    auto kmer_sample_bits = [](uint32_t win) noexcept -> uint32_t {
        return static_cast<uint32_t>((static_cast<uint64_t>(win) * 0x9E3779B97F4A7C15ULL) >> 62);
    };

    auto rehash_double = [&]() {
        std::vector<GreedyClusterWorkspace::HashBucket> saved;
        saved.reserve(ws.dirty_slots.size());
        for (uint32_t slot : ws.dirty_slots) {
            saved.push_back(ws.index_table[slot]);
            ws.index_table[slot] = GreedyClusterWorkspace::HashBucket{};
        }
        ws.dirty_slots.clear();

        tab_cap <<= 1;
        tab_mask = tab_cap - 1;
        if (ws.index_table.size() < tab_cap) {
            ws.index_table.resize(tab_cap, GreedyClusterWorkspace::HashBucket{});
        }

        for (const auto& entry : saved) {
            size_t rh = ((static_cast<uint64_t>(entry.kmer_key) * 11400714819323198485ULL) >> 32) & tab_mask;
            while (ws.index_table[rh].kmer_key != UINT32_MAX) {
                rh = (rh + 1) & tab_mask;
            }
            ws.index_table[rh] = entry;
            ws.dirty_slots.push_back(static_cast<uint32_t>(rh));
        }
    };

    auto insert_into_tier = [&](uint32_t rep_slot_idx, std::string_view seq, uint8_t tier) {
        ws.rep_tier[rep_slot_idx] = tier;
        const uint16_t rep_stride = (seq.size() > 4096) ? 4u : ((seq.size() > 1024) ? 2u : 1u);
        const uint32_t sample_mask = rep_stride - 1u;
        uint64_t raw_win = 0;
        uint32_t run = 0;
        for (size_t p = 0; p < seq.size(); ++p) {
            const uint8_t c = lut[static_cast<unsigned char>(seq[p])];
            if (c == kInvalidResidue) {
                run = 0;
                raw_win = 0;
                continue;
            }
            raw_win = ((raw_win << bits_per_aa) | c) & win_mask;
            if (++run >= index_span) {
                if (!pass_window_complexity(raw_win)) continue;
                const uint32_t win = extract_index_key(raw_win);
                if ((kmer_sample_bits(win) & sample_mask) != 0) continue;
                const size_t start_pos = p + 1 - index_span;

                size_t h = ((static_cast<uint64_t>(win) * 11400714819323198485ULL) >> 32) & tab_mask;
                while (ws.index_table[h].kmer_key != UINT32_MAX &&
                       ws.index_table[h].kmer_key != win) {
                    h = (h + 1) & tab_mask;
                }
                if (ws.index_table[h].kmer_key == UINT32_MAX) {
                    if ((ws.dirty_slots.size() + 1) * 2 >= tab_cap) {
                        rehash_double();
                        h = ((static_cast<uint64_t>(win) * 11400714819323198485ULL) >> 32) & tab_mask;
                        while (ws.index_table[h].kmer_key != UINT32_MAX) {
                            h = (h + 1) & tab_mask;
                        }
                    }
                    ws.index_table[h].kmer_key = win;
                    ws.dirty_slots.push_back(static_cast<uint32_t>(h));
                }
                auto& bkt = ws.index_table[h];
                uint32_t& head_ref = (tier == 2) ? bkt.mega_head
                                                 : ((tier == 1) ? bkt.hub_head : bkt.recent_head);
                if (head_ref != UINT32_MAX && ws.posting_nodes[head_ref].rep_idx == rep_slot_idx) {
                    continue;
                }
                const uint32_t node_id = static_cast<uint32_t>(ws.posting_nodes.size());
                ws.posting_nodes.push_back(GreedyClusterWorkspace::PostingNode{
                    rep_slot_idx,
                    static_cast<uint16_t>(std::min<size_t>(65534, start_pos)),
                    rep_stride,
                    head_ref});
                head_ref = node_id;
            }
        }
    };

    const bool is_set_cover = (profile_.cluster_mode == ClusterMode::SetCover &&
                               profile_.cov_mode != CoverageMode::TargetShort);

    for (size_t i = 0; i < count; ++i) {
        const std::string_view seq_i = views[i];
        const uint32_t len_i = static_cast<uint32_t>(seq_i.size());
        uint32_t assigned_r_slot = UINT32_MAX;

        if (!ws.rep_indices.empty() && len_i >= index_span) {
            ws.touched_reps.clear();
            const uint16_t q_stride = (len_i > 4096) ? 4u : ((len_i > 2048) ? 2u : 1u);
            const uint32_t q_sample_mask = q_stride - 1u;
            uint64_t raw_win = 0;
            uint32_t run = 0;

            auto accumulate_tier_list = [&](uint32_t head_idx,
                                            uint8_t expected_tier,
                                            int max_steps,
                                            int32_t q_pos) {
                uint32_t node_idx = head_idx;
                int steps = 0;
                while (node_idx != UINT32_MAX && steps < max_steps) {
                    const auto& nd = ws.posting_nodes[node_idx];
                    const uint32_t r_slot = nd.rep_idx;
                    if (ws.rep_tier[r_slot] != expected_tier) {
                        node_idx = nd.next;
                        continue;
                    }
                    const uint32_t len_r = static_cast<uint32_t>(views[r_slot].size());
                    if (!pass_length_gate(len_i, len_r, profile_.coverage, profile_.cov_mode)) {
                        if (!is_set_cover && profile_.cov_mode != CoverageMode::TargetShort) {
                            if (expected_tier == 0 ||
                                !pass_length_gate(len_i,
                                                  static_cast<uint32_t>(static_cast<float>(len_r) * profile_.coverage),
                                                  profile_.coverage, profile_.cov_mode)) {
                                break;
                            }
                        }
                        node_idx = nd.next;
                        continue;
                    }
                    const uint16_t eff_w = std::max<uint16_t>(nd.weight, q_stride);
                    const int32_t d = q_pos - static_cast<int32_t>(nd.pos16);
                    if (ws.rep_hit_counts[r_slot] == 0) {
                        ws.touched_reps.push_back(r_slot);
                        ws.rep_anchor_diag[r_slot] = d;
                        ws.rep_diag_votes[r_slot] = 1;
                        ws.rep_hit_counts[r_slot] = eff_w;
                    } else if (std::abs(d - ws.rep_anchor_diag[r_slot]) <= colinear_tol) {
                        if (ws.rep_diag_votes[r_slot] < 65535) ++ws.rep_diag_votes[r_slot];
                        ws.rep_hit_counts[r_slot] = static_cast<uint16_t>(
                            std::min<uint32_t>(65535u, static_cast<uint32_t>(ws.rep_hit_counts[r_slot]) + eff_w));
                    } else if (ws.rep_diag_votes[r_slot] <= 1) {
                        ws.rep_anchor_diag[r_slot] = d;
                        ws.rep_diag_votes[r_slot] = 1;
                    } else {
                        --ws.rep_diag_votes[r_slot];
                    }
                    node_idx = nd.next;
                    ++steps;
                }
            };

            for (size_t p = 0; p < seq_i.size(); ++p) {
                const uint8_t c = lut[static_cast<unsigned char>(seq_i[p])];
                if (c == kInvalidResidue) {
                    run = 0;
                    raw_win = 0;
                    continue;
                }
                raw_win = ((raw_win << bits_per_aa) | c) & win_mask;
                if (++run >= index_span) {
                    if (!pass_window_complexity(raw_win)) continue;
                    const uint32_t win = extract_index_key(raw_win);
                    if ((kmer_sample_bits(win) & q_sample_mask) != 0) continue;
                    const int32_t q_pos = static_cast<int32_t>(p + 1 - index_span);

                    size_t h = ((static_cast<uint64_t>(win) * 11400714819323198485ULL) >> 32) & tab_mask;
                    while (ws.index_table[h].kmer_key != UINT32_MAX) {
                        if (ws.index_table[h].kmer_key == win) {
                            const auto& bkt = ws.index_table[h];
                            accumulate_tier_list(bkt.mega_head, 2, kMaxMegaSteps, q_pos);
                            accumulate_tier_list(bkt.hub_head, 1, kMaxHubSteps, q_pos);
                            accumulate_tier_list(bkt.recent_head, 0, kMaxRecentSteps, q_pos);
                            break;
                        }
                        h = (h + 1) & tab_mask;
                    }
                }
            }

            // Minimum co-linear k-mer hits required to consider a candidate representative
            const uint16_t min_hits = (profile_.similarity >= 0.85f)
                                          ? static_cast<uint16_t>(std::clamp<int>(static_cast<int>(len_i) / 60, 1, 8))
                                          : uint16_t{1};

            ws.candidates.clear();
            for (uint32_t r_slot : ws.touched_reps) {
                const uint16_t hits = ws.rep_hit_counts[r_slot];
                ws.rep_hit_counts[r_slot] = 0;
                ws.rep_diag_votes[r_slot] = 0;
                if (hits >= min_hits) {
                    ws.candidates.push_back(GreedyClusterWorkspace::CandHit{
                        r_slot, hits, static_cast<int16_t>(std::clamp(ws.rep_anchor_diag[r_slot], -32767, 32767))});
                }
            }

            if (!ws.candidates.empty()) {
                constexpr size_t kMaxCands = 8;
                if (ws.candidates.size() > kMaxCands) {
                    std::partial_sort(ws.candidates.begin(), ws.candidates.begin() + kMaxCands, ws.candidates.end(),
                                      [](const GreedyClusterWorkspace::CandHit& a,
                                         const GreedyClusterWorkspace::CandHit& b) {
                                          return (a.hits != b.hits) ? (a.hits > b.hits) : (a.rep_idx < b.rep_idx);
                                      });
                    ws.candidates.resize(kMaxCands);
                } else {
                    std::sort(ws.candidates.begin(), ws.candidates.end(),
                              [](const GreedyClusterWorkspace::CandHit& a,
                                 const GreedyClusterWorkspace::CandHit& b) {
                                  return (a.hits != b.hits) ? (a.hits > b.hits) : (a.rep_idx < b.rep_idx);
                              });
                }
                const uint32_t best_hits = ws.candidates[0].hits;
                auto is_strong_cand = [&](const GreedyClusterWorkspace::CandHit& c) noexcept -> bool {
                    return (static_cast<uint32_t>(c.hits) * 4u >= best_hits * 3u) ||
                           (ws.rep_tier[c.rep_idx] == 2 && static_cast<uint32_t>(c.hits) * 2u >= best_hits);
                };
                std::sort(ws.candidates.begin(), ws.candidates.end(),
                          [&](const GreedyClusterWorkspace::CandHit& a,
                             const GreedyClusterWorkspace::CandHit& b) {
                              const bool sa = is_strong_cand(a);
                              const bool sb = is_strong_cand(b);
                              if (sa != sb) return sa;
                              if (sa) return a.rep_idx < b.rep_idx;
                              return (a.hits != b.hits) ? (a.hits > b.hits) : (a.rep_idx < b.rep_idx);
                          });

                for (const auto& ch : ws.candidates) {
                    const uint32_t r_slot = ch.rep_idx;
                    const std::string_view seq_r = views[r_slot];
                    const int32_t diag = ws.rep_anchor_diag[r_slot];

                    const auto diag_eval = align::evaluate_anchor_diagonal(seq_i, seq_r, diag, profile_);
                    if (diag_eval.decision == align::DiagDecision::AcceptUngapped) {
                        assigned_r_slot = r_slot;
                        break;
                    }
                    if (diag_eval.decision == align::DiagDecision::Reject &&
                        ch.hits < std::max<uint32_t>(5u, len_i / 100u)) {
                        continue;
                    }
                    ++st.banded_alignments;
                    const size_t cp = ws.arena.checkpoint();
                    const auto sw = align::banded_smith_waterman(
                        seq_i, seq_r, diag, profile_.band_width,
                        profile_.similarity, profile_.coverage, profile_.cov_mode, ws.arena);
                    ws.arena.rewind(cp);
                    if (sw.passed) {
                        assigned_r_slot = r_slot;
                        break;
                    }
                }
            }
        }

        if (assigned_r_slot == UINT32_MAX) {
            const uint32_t my_slot = static_cast<uint32_t>(i);
            ws.rep_indices.push_back(my_slot);
            ws.rep_member_counts[my_slot] = 1;
            insert_into_tier(my_slot, seq_i, 0);
            assigned_r_slot = my_slot;
            ++st.output_clusters;
        } else {
            const uint32_t mc = ++ws.rep_member_counts[assigned_r_slot];
            if (mc >= kMegaPromoteMembers && ws.rep_tier[assigned_r_slot] < 2) {
                insert_into_tier(assigned_r_slot, views[assigned_r_slot], 2);
            } else if (mc >= kHubPromoteMembers && ws.rep_tier[assigned_r_slot] < 1) {
                insert_into_tier(assigned_r_slot, views[assigned_r_slot], 1);
            }
        }
        out_assignments.emplace_back(sorted_ids[i], sorted_ids[assigned_r_slot]);
    }
}

GreedyClusterStats LocalGreedyClusterer::cluster_group_parallel(
    const LocalSeqId* member_ids,
    size_t count,
    size_t threads,
    GreedyClusterWorkspace& ws,
    std::vector<std::pair<LocalSeqId, LocalSeqId>>& out_assignments,
    ProgressBar* progress) const {
    if (count < 256 || threads <= 1) {
        const auto st = cluster_group(member_ids, count, ws, out_assignments);
        if (progress != nullptr) progress->add(count);
        return st;
    }

    GreedyClusterStats st{};
    st.groups_clustered = 1;
    st.sequences_clustered = count;
    const int nthreads = static_cast<int>(threads);

    // 1. Sort strictly by descending sequence length (tie-broken by ascending SeqId -> 100% deterministic!)
    if (count >= 4096) {
        struct LenIdKey {
            uint64_t sort_key;
            LocalSeqId id;
            uint32_t pad;
        };
        std::vector<LenIdKey> keyed(count);
        #pragma omp parallel for schedule(static) num_threads(nthreads)
        for (size_t i = 0; i < count; ++i) {
            const LocalSeqId id = member_ids[i];
            const uint32_t len = provider_.length(id);
            keyed[i] = LenIdKey{(static_cast<uint64_t>(UINT32_MAX - len) << 32) | id, id, 0};
        }
        ips2ra::parallel::sort(
            keyed.begin(), keyed.end(),
            [](const LenIdKey& k) noexcept { return k.sort_key; }, nthreads);
        ws.sorted_ids.resize(count);
        #pragma omp parallel for schedule(static) num_threads(nthreads)
        for (size_t i = 0; i < count; ++i) {
            ws.sorted_ids[i] = keyed[i].id;
        }
    } else {
        ws.sorted_ids.assign(member_ids, member_ids + count);
        std::sort(ws.sorted_ids.begin(), ws.sorted_ids.end(), [&](LocalSeqId a, LocalSeqId b) {
            const uint32_t la = provider_.length(a);
            const uint32_t lb = provider_.length(b);
            return (la != lb) ? (la > lb) : (a < b);
        });
    }

    // 2. Parallel batch-decode all basin sequences into ws.arena across `threads`
    ws.arena.reset();
    size_t total_chars = 0;
    for (size_t i = 0; i < count; ++i) {
        total_chars += provider_.length(ws.sorted_ids[i]);
    }
    ws.arena.ensure_capacity(total_chars + count * sizeof(char*) + count * sizeof(std::string_view) +
                             (4ULL * 1024 * 1024));
    std::string_view* views = ws.arena.allocate<std::string_view>(count);
    provider_.fetch_into_arena(
        ws.sorted_ids.data(), count, ws.arena, views, ws.aastore_id_scratch, /*input_sorted=*/false, threads);

    const bool is_set_cover = (profile_.cluster_mode == ClusterMode::SetCover &&
                               profile_.cov_mode != CoverageMode::TargetShort);
    if (is_set_cover) {
        reorder_by_centrality(ws.sorted_ids.data(), views, count, nthreads, ws);
    }

    // 3. Parallel 128-bit 3-mer Bloom signatures for fallback / short-sequence pruning
    ws.sig_lo.resize(count);
    ws.sig_hi.resize(count);
    #pragma omp parallel for schedule(static) num_threads(nthreads)
    for (size_t i = 0; i < count; ++i) {
        compute_sig128(views[i], profile_.alphabet_lut, ws.sig_lo[i], ws.sig_hi[i]);
    }

    // 4. Initialize shared representative k-mer inverted index (`<= 0.50` load factor + doubling rehash)
    size_t total_est_kmers = 0;
    for (size_t i = 0; i < count; ++i) {
        const size_t L = views[i].size();
        if (L > 4096) total_est_kmers += L / 4;
        else if (L > 1024) total_est_kmers += L / 2;
        else total_est_kmers += L;
    }
    const size_t init_target = std::min<size_t>(
        1ULL << 24,
        std::max<size_t>(4096, (profile_.similarity < 0.75f) ? (total_est_kmers * 2) : (total_est_kmers / 2)));
    size_t tab_cap = 4096;
    while (tab_cap < init_target) tab_cap <<= 1;
    size_t tab_mask = tab_cap - 1;

    if (ws.index_table.size() < tab_cap) {
        ws.index_table.assign(tab_cap, GreedyClusterWorkspace::HashBucket{});
    } else if (ws.dirty_slots.size() >= 16384) {
        #pragma omp parallel for schedule(static) num_threads(nthreads)
        for (size_t k = 0; k < ws.dirty_slots.size(); ++k) {
            ws.index_table[ws.dirty_slots[k]] = GreedyClusterWorkspace::HashBucket{};
        }
    } else {
        for (uint32_t slot : ws.dirty_slots) {
            ws.index_table[slot] = GreedyClusterWorkspace::HashBucket{};
        }
    }
    ws.dirty_slots.clear();
    ws.posting_nodes.clear();
    ws.rep_indices.clear();
    ws.rep_member_counts.assign(count, 0);
    ws.rep_tier.assign(count, 0);

    constexpr uint32_t kHubPromoteMembers  = 4;
    constexpr uint32_t kMegaPromoteMembers = 64;
    constexpr int kMaxMegaSteps   = 512;
    constexpr int kMaxHubSteps    = 128;
    constexpr int kMaxRecentSteps = 64;

    const bool use_spaced6 = (profile_.alphabet_size <= 16);
    const uint8_t index_span = use_spaced6 ? 8 : 5;
    const uint8_t bits_per_aa = use_spaced6 ? 4 : 5;
    const uint64_t win_mask = (1ULL << (index_span * bits_per_aa)) - 1ULL;
    const int32_t colinear_tol = std::max<int32_t>(16, profile_.band_width);
    const uint8_t* lut = profile_.alphabet_lut;
    const float min_sig_ratio = (profile_.similarity >= 0.85f) ? 0.45f : 0.20f;

    auto extract_index_key = [&](uint64_t w) noexcept -> uint32_t {
        if (!use_spaced6) return static_cast<uint32_t>(w);
        return static_cast<uint32_t>(
            (w & 0xFFFu) | (((w >> 16) & 0xFu) << 12) | (((w >> 24) & 0xFFu) << 16));
    };
    auto pass_window_complexity = [&](uint64_t w) noexcept -> bool {
        if (!use_spaced6) return true;
        uint32_t m = 0;
        for (int s = 0; s < 8; ++s) m |= (1u << ((w >> (s * 4)) & 0xFu));
        return __builtin_popcount(m) >= 4;
    };
    auto kmer_sample_bits = [](uint32_t win) noexcept -> uint32_t {
        return static_cast<uint32_t>((static_cast<uint64_t>(win) * 0x9E3779B97F4A7C15ULL) >> 62);
    };

    auto rehash_double = [&]() {
        std::vector<GreedyClusterWorkspace::HashBucket> saved;
        saved.reserve(ws.dirty_slots.size());
        for (uint32_t slot : ws.dirty_slots) {
            saved.push_back(ws.index_table[slot]);
            ws.index_table[slot] = GreedyClusterWorkspace::HashBucket{};
        }
        ws.dirty_slots.clear();
        tab_cap <<= 1;
        tab_mask = tab_cap - 1;
        if (ws.index_table.size() < tab_cap) {
            ws.index_table.resize(tab_cap, GreedyClusterWorkspace::HashBucket{});
        }
        for (const auto& entry : saved) {
            size_t rh = ((static_cast<uint64_t>(entry.kmer_key) * 11400714819323198485ULL) >> 32) & tab_mask;
            while (ws.index_table[rh].kmer_key != UINT32_MAX) rh = (rh + 1) & tab_mask;
            ws.index_table[rh] = entry;
            ws.dirty_slots.push_back(static_cast<uint32_t>(rh));
        }
    };

    auto insert_into_tier = [&](uint32_t rep_slot_idx, std::string_view seq, uint8_t tier) {
        ws.rep_tier[rep_slot_idx] = tier;
        const uint16_t rep_stride = (seq.size() > 4096) ? 4u : ((seq.size() > 1024) ? 2u : 1u);
        const uint32_t sample_mask = rep_stride - 1u;
        uint64_t raw_win = 0;
        uint32_t run = 0;
        for (size_t p = 0; p < seq.size(); ++p) {
            const uint8_t c = lut[static_cast<unsigned char>(seq[p])];
            if (c == kInvalidResidue) { run = 0; raw_win = 0; continue; }
            raw_win = ((raw_win << bits_per_aa) | c) & win_mask;
            if (++run >= index_span) {
                if (!pass_window_complexity(raw_win)) continue;
                const uint32_t win = extract_index_key(raw_win);
                if ((kmer_sample_bits(win) & sample_mask) != 0) continue;
                const size_t start_pos = p + 1 - index_span;

                size_t h = ((static_cast<uint64_t>(win) * 11400714819323198485ULL) >> 32) & tab_mask;
                while (ws.index_table[h].kmer_key != UINT32_MAX && ws.index_table[h].kmer_key != win) {
                    h = (h + 1) & tab_mask;
                }
                if (ws.index_table[h].kmer_key == UINT32_MAX) {
                    if ((ws.dirty_slots.size() + 1) * 2 >= tab_cap) {
                        rehash_double();
                        h = ((static_cast<uint64_t>(win) * 11400714819323198485ULL) >> 32) & tab_mask;
                        while (ws.index_table[h].kmer_key != UINT32_MAX) h = (h + 1) & tab_mask;
                    }
                    ws.index_table[h].kmer_key = win;
                    ws.dirty_slots.push_back(static_cast<uint32_t>(h));
                }
                auto& bkt = ws.index_table[h];
                uint32_t& head_ref = (tier == 2) ? bkt.mega_head
                                                 : ((tier == 1) ? bkt.hub_head : bkt.recent_head);
                if (head_ref != UINT32_MAX && ws.posting_nodes[head_ref].rep_idx == rep_slot_idx) continue;
                const uint32_t node_id = static_cast<uint32_t>(ws.posting_nodes.size());
                ws.posting_nodes.push_back(GreedyClusterWorkspace::PostingNode{
                    rep_slot_idx,
                    static_cast<uint16_t>(std::min<size_t>(65534, start_pos)),
                    rep_stride,
                    head_ref});
                head_ref = node_id;
            }
        }
    };

    auto match_pair_direct = [&](uint32_t qi, uint32_t r_slot, ScratchArena& arena, uint64_t& dp_cnt) -> bool {
        const std::string_view seq_i = views[qi];
        const std::string_view seq_r = views[r_slot];
        if (!pass_length_gate(static_cast<uint32_t>(seq_i.size()),
                              static_cast<uint32_t>(seq_r.size()),
                              profile_.coverage, profile_.cov_mode)) {
            return false;
        }
        const int bits_i = __builtin_popcountll(ws.sig_lo[qi]) + __builtin_popcountll(ws.sig_hi[qi]);
        const int bits_r = __builtin_popcountll(ws.sig_lo[r_slot]) + __builtin_popcountll(ws.sig_hi[r_slot]);
        const int min_bits = std::min(bits_i, bits_r);
        if (min_bits >= 8) {
            const int inter = __builtin_popcountll(ws.sig_lo[qi] & ws.sig_lo[r_slot]) +
                              __builtin_popcountll(ws.sig_hi[qi] & ws.sig_hi[r_slot]);
            if (static_cast<float>(inter) < min_sig_ratio * static_cast<float>(min_bits)) return false;
        }
        const size_t cp = arena.checkpoint();
        const int32_t diag = align::estimate_best_diagonal(seq_i, seq_r, arena, lut);
        const auto de = align::evaluate_anchor_diagonal(seq_i, seq_r, diag, profile_);
        if (de.decision == align::DiagDecision::AcceptUngapped) {
            arena.rewind(cp);
            return true;
        }
        if (de.decision == align::DiagDecision::NeedBandedDp) {
            ++dp_cnt;
            const auto sw = align::banded_smith_waterman(
                seq_i, seq_r, diag, profile_.band_width,
                profile_.similarity, profile_.coverage, profile_.cov_mode, arena);
            arena.rewind(cp);
            return sw.passed;
        }
        arena.rewind(cp);
        return false;
    };

    if (ws.par_threads.size() < static_cast<size_t>(nthreads)) {
        ws.par_threads.resize(static_cast<size_t>(nthreads));
    }
    #pragma omp parallel num_threads(nthreads)
    {
        ws.par_threads[static_cast<size_t>(omp_get_thread_num())].ensure_size(count);
    }

    std::vector<uint32_t> assigned_slot(count, UINT32_MAX);
    std::vector<uint32_t> survivors;
    survivors.reserve(1024);
    std::vector<uint32_t> first_intra_hit;
    std::vector<uint8_t> intra_is_rep;
    ScratchArena fallback_arena(512ULL * 1024);

    // L2-resident intra-tile k-mer mini-index for Phase B (eliminates O(num_surv^2) diagonal estimation!)
    constexpr size_t kSurvTabSize = 8192;
    struct SurvNode {
        uint16_t sj;
        uint16_t pos16;
        uint32_t kmer_key;
        uint32_t next;
    };
    std::vector<uint32_t> surv_head(kSurvTabSize, UINT32_MAX);
    std::vector<uint32_t> surv_dirty;
    surv_dirty.reserve(kSurvTabSize);
    std::vector<SurvNode> surv_nodes;
    surv_nodes.reserve(65536);

    const size_t tile_size = (count >= 16384) ? 512 : 256;
    uint64_t total_dp = 0;

    for (size_t b_start = 0; b_start < count; b_start += tile_size) {
        const size_t b_end = std::min<size_t>(count, b_start + tile_size);
        const size_t tile_n = b_end - b_start;

        // Phase A: All `nthreads` query `[b_start .. b_end)` against established reps `< b_start` in read-only index
        if (!ws.rep_indices.empty()) {
            #pragma omp parallel num_threads(nthreads) reduction(+:total_dp)
            {
                auto& tw = ws.par_threads[static_cast<size_t>(omp_get_thread_num())];
                #pragma omp for schedule(dynamic, 4)
                for (size_t k = 0; k < tile_n; ++k) {
                    const size_t i = b_start + k;
                    const std::string_view seq_i = views[i];
                    const uint32_t len_i = static_cast<uint32_t>(seq_i.size());
                    if (len_i < index_span) continue;

                    tw.touched.clear();
                    const uint16_t q_stride = (len_i > 4096) ? 4u : ((len_i > 2048) ? 2u : 1u);
                    const uint32_t q_sample_mask = q_stride - 1u;
                    uint64_t raw_win = 0;
                    uint32_t run = 0;

                    auto accumulate_tier_list = [&](uint32_t head_idx,
                                                    uint8_t expected_tier,
                                                    int max_steps,
                                                    int32_t q_pos) {
                        uint32_t node_idx = head_idx;
                        int steps = 0;
                        while (node_idx != UINT32_MAX && steps < max_steps) {
                            const auto& nd = ws.posting_nodes[node_idx];
                            const uint32_t r_slot = nd.rep_idx;
                            if (ws.rep_tier[r_slot] != expected_tier) {
                                node_idx = nd.next;
                                continue;
                            }
                            const uint32_t len_r = static_cast<uint32_t>(views[r_slot].size());
                            if (!pass_length_gate(len_i, len_r, profile_.coverage, profile_.cov_mode)) {
                                if (!is_set_cover && profile_.cov_mode != CoverageMode::TargetShort) {
                                    if (expected_tier == 0 ||
                                        !pass_length_gate(
                                            len_i,
                                            static_cast<uint32_t>(static_cast<float>(len_r) * profile_.coverage),
                                            profile_.coverage, profile_.cov_mode)) {
                                        break;
                                    }
                                }
                                node_idx = nd.next;
                                continue;
                            }
                            const uint16_t eff_w = std::max<uint16_t>(nd.weight, q_stride);
                            const int32_t d = q_pos - static_cast<int32_t>(nd.pos16);
                            if (tw.hit_counts[r_slot] == 0) {
                                tw.touched.push_back(r_slot);
                                tw.anchor_diag[r_slot] = d;
                                tw.diag_votes[r_slot] = 1;
                                tw.hit_counts[r_slot] = eff_w;
                            } else if (std::abs(d - tw.anchor_diag[r_slot]) <= colinear_tol) {
                                if (tw.diag_votes[r_slot] < 65535) ++tw.diag_votes[r_slot];
                                tw.hit_counts[r_slot] = static_cast<uint16_t>(
                                    std::min<uint32_t>(65535u, static_cast<uint32_t>(tw.hit_counts[r_slot]) + eff_w));
                            } else if (tw.diag_votes[r_slot] <= 1) {
                                tw.anchor_diag[r_slot] = d;
                                tw.diag_votes[r_slot] = 1;
                            } else {
                                --tw.diag_votes[r_slot];
                            }
                            node_idx = nd.next;
                            ++steps;
                        }
                    };

                    for (size_t p = 0; p < seq_i.size(); ++p) {
                        const uint8_t c = lut[static_cast<unsigned char>(seq_i[p])];
                        if (c == kInvalidResidue) { run = 0; raw_win = 0; continue; }
                        raw_win = ((raw_win << bits_per_aa) | c) & win_mask;
                        if (++run >= index_span) {
                            if (!pass_window_complexity(raw_win)) continue;
                            const uint32_t win = extract_index_key(raw_win);
                            if ((kmer_sample_bits(win) & q_sample_mask) != 0) continue;
                            const int32_t q_pos = static_cast<int32_t>(p + 1 - index_span);

                            size_t h = ((static_cast<uint64_t>(win) * 11400714819323198485ULL) >> 32) & tab_mask;
                            while (ws.index_table[h].kmer_key != UINT32_MAX) {
                                if (ws.index_table[h].kmer_key == win) {
                                    const auto& bkt = ws.index_table[h];
                                    accumulate_tier_list(bkt.mega_head, 2, kMaxMegaSteps, q_pos);
                                    accumulate_tier_list(bkt.hub_head, 1, kMaxHubSteps, q_pos);
                                    accumulate_tier_list(bkt.recent_head, 0, kMaxRecentSteps, q_pos);
                                    break;
                                }
                                h = (h + 1) & tab_mask;
                            }
                        }
                    }

                    const uint16_t min_hits = (profile_.similarity >= 0.85f)
                                                  ? static_cast<uint16_t>(std::clamp<int>(static_cast<int>(len_i) / 35, 1, 16))
                                                  : uint16_t{2};
                    tw.cands.clear();
                    for (uint32_t r_slot : tw.touched) {
                        const uint16_t hits = tw.hit_counts[r_slot];
                        tw.hit_counts[r_slot] = 0;
                        tw.diag_votes[r_slot] = 0;
                        if (hits >= min_hits) {
                            tw.cands.push_back(GreedyClusterWorkspace::CandHit{
                                r_slot, hits, static_cast<int16_t>(std::clamp(tw.anchor_diag[r_slot], -32767, 32767))});
                        }
                    }
                    if (tw.cands.empty()) continue;

                    constexpr size_t kMaxCands = 8;
                    if (tw.cands.size() > kMaxCands) {
                        std::partial_sort(tw.cands.begin(), tw.cands.begin() + kMaxCands, tw.cands.end(),
                                          [](const GreedyClusterWorkspace::CandHit& a,
                                             const GreedyClusterWorkspace::CandHit& b) {
                                              return (a.hits != b.hits) ? (a.hits > b.hits) : (a.rep_idx < b.rep_idx);
                                          });
                        tw.cands.resize(kMaxCands);
                    } else {
                        std::sort(tw.cands.begin(), tw.cands.end(),
                                  [](const GreedyClusterWorkspace::CandHit& a,
                                     const GreedyClusterWorkspace::CandHit& b) {
                                      return (a.hits != b.hits) ? (a.hits > b.hits) : (a.rep_idx < b.rep_idx);
                                  });
                    }
                    const uint32_t best_hits = tw.cands[0].hits;
                    auto is_strong_cand = [&](const GreedyClusterWorkspace::CandHit& c) noexcept -> bool {
                        return (static_cast<uint32_t>(c.hits) * 4u >= best_hits * 3u) ||
                               (ws.rep_tier[c.rep_idx] == 2 && static_cast<uint32_t>(c.hits) * 2u >= best_hits);
                    };
                    std::sort(tw.cands.begin(), tw.cands.end(),
                              [&](const GreedyClusterWorkspace::CandHit& a,
                                 const GreedyClusterWorkspace::CandHit& b) {
                                  const bool sa = is_strong_cand(a);
                                  const bool sb = is_strong_cand(b);
                                  if (sa != sb) return sa;
                                  if (sa) return a.rep_idx < b.rep_idx;
                                  return (a.hits != b.hits) ? (a.hits > b.hits) : (a.rep_idx < b.rep_idx);
                              });

                    for (const auto& ch : tw.cands) {
                        const uint32_t r_slot = ch.rep_idx;
                        const std::string_view seq_r = views[r_slot];
                        const int32_t diag = tw.anchor_diag[r_slot];
                        const auto de = align::evaluate_anchor_diagonal(seq_i, seq_r, diag, profile_);
                        if (de.decision == align::DiagDecision::AcceptUngapped) {
                            assigned_slot[i] = r_slot;
                            break;
                        }
                        if (de.decision == align::DiagDecision::Reject &&
                            ch.hits < std::max<uint32_t>(5u, len_i / 100u)) {
                            continue;
                        }
                        ++total_dp;
                        const size_t cp = tw.arena.checkpoint();
                        const auto sw = align::banded_smith_waterman(
                            seq_i, seq_r, diag, profile_.band_width,
                            profile_.similarity, profile_.coverage, profile_.cov_mode, tw.arena);
                        tw.arena.rewind(cp);
                        if (sw.passed) {
                            assigned_slot[i] = r_slot;
                            break;
                        }
                    }
                }
            }
        }

        // Phase B: Tally Phase-A hub absorptions (deterministic!), promote any newly qualified hubs/mega-hubs,
        // and collect unabsorbed survivors in `[b_start .. b_end)` for intra-tile resolution.
        survivors.clear();
        for (size_t i = b_start; i < b_end; ++i) {
            const uint32_t r_slot = assigned_slot[i];
            if (r_slot == UINT32_MAX) {
                survivors.push_back(static_cast<uint32_t>(i));
            } else {
                const uint32_t mc = ++ws.rep_member_counts[r_slot];
                if (mc >= kMegaPromoteMembers && ws.rep_tier[r_slot] < 2) {
                    insert_into_tier(r_slot, views[r_slot], 2);
                } else if (mc >= kHubPromoteMembers && ws.rep_tier[r_slot] < 1) {
                    insert_into_tier(r_slot, views[r_slot], 1);
                }
            }
        }
        const size_t num_surv = survivors.size();
        if (num_surv == 0) {
            if (progress != nullptr) progress->add(tile_n);
            continue;
        }

        first_intra_hit.assign(num_surv, UINT32_MAX);
        intra_is_rep.assign(num_surv, 0);

        if (num_surv > 1 && num_surv <= 16) {
            #pragma omp parallel num_threads(nthreads) reduction(+:total_dp)
            {
                auto& tw = ws.par_threads[static_cast<size_t>(omp_get_thread_num())];
                #pragma omp for schedule(dynamic, 1)
                for (size_t si = 1; si < num_surv; ++si) {
                    const uint32_t qi = survivors[si];
                    uint64_t local_dp = 0;
                    for (size_t sj = 0; sj < si; ++sj) {
                        if (match_pair_direct(qi, survivors[sj], tw.arena, local_dp)) {
                            first_intra_hit[si] = static_cast<uint32_t>(sj);
                            break;
                        }
                    }
                    total_dp += local_dp;
                }
            }
        } else if (num_surv > 16) {
            // Build L2-resident intra-tile k-mer index in reverse `sj` order (`num_surv - 2` down to `0`)
            // so each bucket's linked list is strictly sorted by ascending `sj` (`0 < 1 < ...`)!
            for (uint32_t sl : surv_dirty) surv_head[sl] = UINT32_MAX;
            surv_dirty.clear();
            surv_nodes.clear();

            for (size_t rev = num_surv - 1; rev > 0; --rev) {
                const uint16_t sj = static_cast<uint16_t>(rev - 1);
                const std::string_view seq_s = views[survivors[sj]];
                const uint32_t s_sample_mask = (seq_s.size() > 4096) ? 3u : ((seq_s.size() > 1024) ? 1u : 0u);
                uint64_t raw_win = 0;
                uint32_t run = 0;
                for (size_t p = 0; p < seq_s.size(); ++p) {
                    const uint8_t c = lut[static_cast<unsigned char>(seq_s[p])];
                    if (c == kInvalidResidue) { run = 0; raw_win = 0; continue; }
                    raw_win = ((raw_win << bits_per_aa) | c) & win_mask;
                    if (++run >= index_span) {
                        if (!pass_window_complexity(raw_win)) continue;
                        const uint32_t win = extract_index_key(raw_win);
                        if ((kmer_sample_bits(win) & s_sample_mask) != 0) continue;
                        const size_t sp = p + 1 - index_span;
                        const size_t h = ((static_cast<uint64_t>(win) * 11400714819323198485ULL) >> 32) &
                                         (kSurvTabSize - 1);
                        const uint32_t cur_h = surv_head[h];
                        if (cur_h == UINT32_MAX) surv_dirty.push_back(static_cast<uint32_t>(h));
                        if (cur_h != UINT32_MAX &&
                            surv_nodes[cur_h].sj == sj &&
                            surv_nodes[cur_h].kmer_key == win) {
                            continue;
                        }
                        const uint32_t nid = static_cast<uint32_t>(surv_nodes.size());
                        surv_nodes.push_back(SurvNode{
                            sj, static_cast<uint16_t>(std::min<size_t>(65534, sp)), win, cur_h});
                        surv_head[h] = nid;
                    }
                }
            }

            #pragma omp parallel num_threads(nthreads) reduction(+:total_dp)
            {
                auto& tw = ws.par_threads[static_cast<size_t>(omp_get_thread_num())];
                #pragma omp for schedule(dynamic, 2)
                for (size_t si = 1; si < num_surv; ++si) {
                    const uint32_t qi = survivors[si];
                    const std::string_view seq_i = views[qi];
                    const uint32_t len_i = static_cast<uint32_t>(seq_i.size());
                    if (len_i < index_span) {
                        uint64_t local_dp = 0;
                        for (size_t sj = 0; sj < si; ++sj) {
                            if (match_pair_direct(qi, survivors[sj], tw.arena, local_dp)) {
                                first_intra_hit[si] = static_cast<uint32_t>(sj);
                                break;
                            }
                        }
                        total_dp += local_dp;
                        continue;
                    }

                    tw.touched.clear();
                    const uint32_t q_sample_mask = (len_i > 4096) ? 3u : ((len_i > 2048) ? 1u : 0u);
                    uint64_t raw_win = 0;
                    uint32_t run = 0;
                    for (size_t p = 0; p < seq_i.size(); ++p) {
                        const uint8_t c = lut[static_cast<unsigned char>(seq_i[p])];
                        if (c == kInvalidResidue) { run = 0; raw_win = 0; continue; }
                        raw_win = ((raw_win << bits_per_aa) | c) & win_mask;
                        if (++run >= index_span) {
                            if (!pass_window_complexity(raw_win)) continue;
                            const uint32_t win = extract_index_key(raw_win);
                            if ((kmer_sample_bits(win) & q_sample_mask) != 0) continue;
                            const int32_t q_pos = static_cast<int32_t>(p + 1 - index_span);
                            const size_t h = ((static_cast<uint64_t>(win) * 11400714819323198485ULL) >> 32) &
                                             (kSurvTabSize - 1);

                            uint32_t nid = surv_head[h];
                            int steps = 0;
                            while (nid != UINT32_MAX && steps < 128) {
                                const SurvNode& nd = surv_nodes[nid];
                                if (nd.sj >= si) break;  // Strictly ascending `sj` -> instant cutoff!
                                if (nd.kmer_key == win) {
                                    const uint32_t r_slot = survivors[nd.sj];
                                    const uint32_t len_r = static_cast<uint32_t>(views[r_slot].size());
                                    if (pass_length_gate(len_i, len_r, profile_.coverage, profile_.cov_mode)) {
                                        const uint16_t w = (len_r > 4096) ? 4u : ((len_r > 1024) ? 2u : 1u);
                                        const int32_t d = q_pos - static_cast<int32_t>(nd.pos16);
                                        if (tw.hit_counts[nd.sj] == 0) {
                                            tw.touched.push_back(nd.sj);
                                            tw.anchor_diag[nd.sj] = d;
                                            tw.diag_votes[nd.sj] = 1;
                                            tw.hit_counts[nd.sj] = w;
                                        } else if (std::abs(d - tw.anchor_diag[nd.sj]) <= colinear_tol) {
                                            if (tw.diag_votes[nd.sj] < 65535) ++tw.diag_votes[nd.sj];
                                            tw.hit_counts[nd.sj] = static_cast<uint16_t>(
                                                std::min<uint32_t>(65535u, static_cast<uint32_t>(tw.hit_counts[nd.sj]) + w));
                                        } else if (tw.diag_votes[nd.sj] <= 1) {
                                            tw.anchor_diag[nd.sj] = d;
                                            tw.diag_votes[nd.sj] = 1;
                                        } else {
                                            --tw.diag_votes[nd.sj];
                                        }
                                    }
                                }
                                nid = nd.next;
                                ++steps;
                            }
                        }
                    }

                    const uint16_t min_hits = (profile_.similarity >= 0.85f)
                                                  ? static_cast<uint16_t>(std::clamp<int>(static_cast<int>(len_i) / 35, 1, 16))
                                                  : uint16_t{2};
                    tw.cands.clear();
                    for (uint32_t sj : tw.touched) {
                        const uint16_t hits = tw.hit_counts[sj];
                        tw.hit_counts[sj] = 0;
                        tw.diag_votes[sj] = 0;
                        if (hits >= min_hits) {
                            tw.cands.push_back(GreedyClusterWorkspace::CandHit{
                                sj, hits, static_cast<int16_t>(std::clamp(tw.anchor_diag[sj], -32767, 32767))});
                        }
                    }
                    if (tw.cands.empty()) continue;

                    if (tw.cands.size() > 8) {
                        std::partial_sort(tw.cands.begin(), tw.cands.begin() + 8, tw.cands.end(),
                                          [](const GreedyClusterWorkspace::CandHit& a,
                                             const GreedyClusterWorkspace::CandHit& b) {
                                              return (a.hits != b.hits) ? (a.hits > b.hits) : (a.rep_idx < b.rep_idx);
                                          });
                        tw.cands.resize(8);
                    }
                    // Test qualifying candidates in ascending `sj` (longest-first greedy order!)
                    std::sort(tw.cands.begin(), tw.cands.end(),
                              [](const GreedyClusterWorkspace::CandHit& a,
                                 const GreedyClusterWorkspace::CandHit& b) {
                                  return a.rep_idx < b.rep_idx;
                              });

                    for (const auto& ch : tw.cands) {
                        const uint32_t sj = ch.rep_idx;
                        const std::string_view seq_r = views[survivors[sj]];
                        const int32_t diag = tw.anchor_diag[sj];
                        const auto de = align::evaluate_anchor_diagonal(seq_i, seq_r, diag, profile_);
                        if (de.decision == align::DiagDecision::AcceptUngapped) {
                            first_intra_hit[si] = sj;
                            break;
                        }
                        if (de.decision == align::DiagDecision::Reject && ch.hits < 5) continue;
                        ++total_dp;
                        const auto sw = align::banded_smith_waterman(
                            seq_i, seq_r, diag, profile_.band_width,
                            profile_.similarity, profile_.coverage, profile_.cov_mode, tw.arena);
                        if (sw.passed) {
                            first_intra_hit[si] = sj;
                            break;
                        }
                    }
                }
            }
        }

        for (size_t si = 0; si < num_surv; ++si) {
            const uint32_t qi = survivors[si];
            const uint32_t hit_sj = first_intra_hit[si];
            uint32_t chosen_slot = UINT32_MAX;

            if (hit_sj != UINT32_MAX) {
                if (intra_is_rep[hit_sj]) {
                    chosen_slot = survivors[hit_sj];
                } else {
                    // `survivors[hit_sj]` was absorbed by an earlier intra-tile rep: test true intra-tile reps `< si`
                    for (size_t rk = 0; rk < si; ++rk) {
                        if (intra_is_rep[rk] &&
                            match_pair_direct(qi, survivors[rk], fallback_arena, total_dp)) {
                            chosen_slot = survivors[rk];
                            break;
                        }
                    }
                }
            }

            if (chosen_slot == UINT32_MAX) {
                intra_is_rep[si] = 1;
                chosen_slot = qi;
                ws.rep_member_counts[qi] = 1;
                ++st.output_clusters;
            } else {
                ++ws.rep_member_counts[chosen_slot];
            }
            assigned_slot[qi] = chosen_slot;
        }

        // Insert newly established intra-tile representatives directly into their earned tier
        // (e.g., if `survivors[0]` already absorbed >= 64 sequences in Tile 0, it enters `mega_head` directly!)
        for (size_t si = 0; si < num_surv; ++si) {
            if (intra_is_rep[si]) {
                const uint32_t qi = survivors[si];
                const uint32_t mc = ws.rep_member_counts[qi];
                const uint8_t init_tier = (mc >= kMegaPromoteMembers) ? 2 : ((mc >= kHubPromoteMembers) ? 1 : 0);
                ws.rep_indices.push_back(qi);
                insert_into_tier(qi, views[qi], init_tier);
            }
        }

        if (progress != nullptr) progress->add(tile_n);
    }

    st.banded_alignments = total_dp;
    out_assignments.reserve(out_assignments.size() + count);
    for (size_t i = 0; i < count; ++i) {
        out_assignments.emplace_back(ws.sorted_ids[i], ws.sorted_ids[assigned_slot[i]]);
    }
    return st;
}

}  // namespace yclust
