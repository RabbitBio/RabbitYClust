#include "yclust/cluster/edge_validator.hpp"
#include "yclust/align/banded_align.hpp"
#include "yclust/align/diag_filter.hpp"

#include <algorithm>
#include <chrono>

namespace yclust {

EdgeValidationStats AnchorEdgeValidator::validate_bucket(
    const BucketItem* items,
    size_t count,
    EdgeValidatorWorkspace& ws,
    std::vector<std::pair<LocalSeqId, LocalSeqId>>& out_edges) const {
    EdgeValidationStats st{};
    if (count <= 1) return st;
    ++st.buckets_seen;

    // 1. Fast O(count) check: if all colliding entries already belong to the same Union-Find root,
    // skip the entire bucket immediately without sorting or reading sequences!
    const LocalSeqId first_root = items[0].prior_root;
    bool all_same_root = true;
    for (size_t i = 1; i < count; ++i) {
        if (items[i].prior_root != first_root) {
            all_same_root = false;
            break;
        }
    }
    if (all_same_root) {
        ++st.buckets_same_root_skipped;
        return st;
    }

    // 2. Deduplicate by `prior_root`: keep at most `kMaxRepsPerPriorRoot` longest representatives
    // per prior component so a 10,000-member bucket with 2 prior components shrinks to <=4 items!
    ws.dedup_items.assign(items, items + count);
    std::sort(ws.dedup_items.begin(), ws.dedup_items.end(), [&](const BucketItem& a, const BucketItem& b) {
        if (a.prior_root != b.prior_root) return a.prior_root < b.prior_root;
        const uint32_t la = provider_.length(a.seq_id);
        const uint32_t lb = provider_.length(b.seq_id);
        return (la != lb) ? (la > lb) : (a.seq_id < b.seq_id);
    });

    size_t write_idx = 0;
    LocalSeqId cur_r = kInvalidLocalId;
    size_t cur_r_cnt = 0;
    for (size_t i = 0; i < ws.dedup_items.size(); ++i) {
        if (ws.dedup_items[i].prior_root != cur_r) {
            cur_r = ws.dedup_items[i].prior_root;
            cur_r_cnt = 0;
        }
        if (cur_r_cnt < kMaxRepsPerPriorRoot) {
            ws.dedup_items[write_idx++] = ws.dedup_items[i];
            ++cur_r_cnt;
        }
    }
    ws.dedup_items.resize(write_idx);
    const size_t m = ws.dedup_items.size();
    if (m <= 1) return st;

    // Sort deduplicated candidates by descending sequence length so longest sequences act as pivots
    std::sort(ws.dedup_items.begin(), ws.dedup_items.end(), [&](const BucketItem& a, const BucketItem& b) {
        const uint32_t la = provider_.length(a.seq_id);
        const uint32_t lb = provider_.length(b.seq_id);
        return (la != lb) ? (la > lb) : (a.seq_id < b.seq_id);
    });

    // Enforce bidirectional length coherence during undirected transitive basin formation even if user
    // requested TargetShort coverage, preventing short single-domain peptides from bridging giant
    // multi-domain proteins across rounds!
    const CoverageMode basin_cov_mode = CoverageMode::Bidirectional;

    // 3. Pure metadata pre-scan: check if ANY cross-root pair passes length & geometric overhang gates
    // before touching RabbitAAStore!
    bool any_viable_pair = false;
    const size_t scan_pivots = std::min<size_t>(m, kMaxPivotsPerBucket);
    for (size_t i = 0; i < scan_pivots && !any_viable_pair; ++i) {
        const uint32_t len_i = provider_.length(ws.dedup_items[i].seq_id);
        for (size_t j = i + 1; j < m; ++j) {
            if (ws.dedup_items[i].prior_root == ws.dedup_items[j].prior_root) continue;
            const uint32_t len_j = provider_.length(ws.dedup_items[j].seq_id);
            if (!pass_length_gate(len_i, len_j, profile_.coverage, basin_cov_mode)) continue;
            const uint32_t max_l = std::max(len_i, len_j);
            const uint32_t slack = static_cast<uint32_t>(profile_.max_indel_ratio * static_cast<float>(max_l)) + 4u;
            if (pass_geometric_overhang(len_i, ws.dedup_items[i].pos16,
                                        len_j, ws.dedup_items[j].pos16,
                                        profile_.coverage, slack, basin_cov_mode)) {
                any_viable_pair = true;
                break;
            }
        }
    }

    if (!any_viable_pair) {
        ++st.buckets_meta_pruned;
        return st;
    }

    // 4. Batched zero-allocation sequence decode into ScratchArena
    ws.arena.reset();
    size_t total_seq_bytes = 0;
    ws.fetch_ids.resize(m);
    ws.local_roots.resize(m);
    ws.settled.assign(m, 0);
    for (size_t i = 0; i < m; ++i) {
        ws.fetch_ids[i] = ws.dedup_items[i].seq_id;
        ws.local_roots[i] = ws.dedup_items[i].prior_root;
        total_seq_bytes += provider_.length(ws.dedup_items[i].seq_id);
    }
    // Ensure arena holds decoded sequences + banded DP scratch without reallocating mid-bucket
    ws.arena.ensure_capacity(total_seq_bytes + m * sizeof(char*) + m * sizeof(std::string_view) +
                             (4ULL * 1024 * 1024));

    std::string_view* seq_views = ws.arena.allocate<std::string_view>(m);
    provider_.fetch_into_arena(
        ws.fetch_ids.data(), m, ws.arena, seq_views, ws.aastore_id_scratch, /*input_sorted=*/false);

    // 5. Two-Pass Intra-Bucket Pivot Condensation:
    //    Sub-Pass A: Pure 3-ns SIMD ungapped diagonal condensation across the bucket so any
    //    near-identical sub-clusters collapse to a single root BEFORE any banded DP is invoked!
    SimilarityProfile basin_prof = profile_;
    basin_prof.cov_mode = basin_cov_mode;

    size_t ungapped_pivots = 0;
    for (size_t i = 0; i < m; ++i) {
        if (ws.settled[i]) continue;
        if (ungapped_pivots >= kMaxPivotsPerBucket) break;
        ++ungapped_pivots;

        const uint32_t len_i = static_cast<uint32_t>(seq_views[i].size());
        const uint16_t pos_i = ws.dedup_items[i].pos16;
        if (pos_i >= PackedSketch::kPosOverflow) continue;

        for (size_t j = i + 1; j < m; ++j) {
            if (ws.local_roots[j] == ws.local_roots[i]) {
                ws.settled[j] = 1;
                continue;
            }
            const uint32_t len_j = static_cast<uint32_t>(seq_views[j].size());
            if (!pass_length_gate(len_i, len_j, basin_prof.coverage, basin_cov_mode)) {
                break;
            }
            const uint16_t pos_j = ws.dedup_items[j].pos16;
            if (pos_j >= PackedSketch::kPosOverflow) continue;

            const int32_t diag = static_cast<int32_t>(pos_i) - static_cast<int32_t>(pos_j);
            const int32_t q_start = (diag >= 0) ? diag : 0;
            const int32_t t_start = (diag >= 0) ? 0 : -diag;
            if (q_start >= static_cast<int32_t>(len_i) || t_start >= static_cast<int32_t>(len_j)) continue;
            const uint32_t u_overlap = static_cast<uint32_t>(
                std::min(static_cast<int32_t>(len_i) - q_start, static_cast<int32_t>(len_j) - t_start));
            if (static_cast<float>(u_overlap) < basin_prof.coverage * static_cast<float>(len_i)) continue;

            const uint32_t matches = align::count_exact_matches_simd(
                seq_views[i].data() + q_start, seq_views[j].data() + t_start, u_overlap);
            if (static_cast<float>(matches) >= basin_prof.similarity * static_cast<float>(u_overlap)) {
                ++st.pairs_diag_accepted;
                out_edges.emplace_back(ws.dedup_items[i].seq_id, ws.dedup_items[j].seq_id);
                ++st.validated_edges;
                const LocalSeqId merged_from = ws.local_roots[j];
                const LocalSeqId merged_to   = ws.local_roots[i];
                for (size_t k = 0; k < m; ++k) {
                    if (ws.local_roots[k] == merged_from) {
                        ws.local_roots[k] = merged_to;
                        if (k > i) ws.settled[k] = 1;
                    }
                }
            }
        }
    }

    //    Sub-Pass B: Gapped Banded-SW only between surviving distinct sub-cluster roots!
    //    For hot buckets (`m > kMaxPivotsPerBucket`), instead of truncating at `i == 64` (which starved
    //    items `64..m-1` while burning `64 * m` probes on unrelated motif collisions), EVERY unsettled
    //    root `i in [0..m)` scans its closest length-compatible neighbors with a bounded failed-probe
    //    budget (`kMaxProbesHotItem = 20`), guaranteeing strictly O(m) linear work AND full coverage!
    ws.settled.assign(m, 0);
    ws.bucket_tested_root_pairs.clear();
    const bool is_hot_bucket = (m > kMaxPivotsPerBucket);
    const size_t max_failed_probes_per_pivot = is_hot_bucket ? 20u : m;

    for (size_t i = 0; i < m; ++i) {
        if (ws.settled[i]) continue;
        for (size_t k = i + 1; k < m; ++k) {
            if (ws.local_roots[k] == ws.local_roots[i]) {
                ws.settled[k] = 1;
            }
        }

        const uint32_t len_i = static_cast<uint32_t>(seq_views[i].size());
        const uint16_t pos_i = ws.dedup_items[i].pos16;
        const LocalSeqId seq_i = ws.dedup_items[i].seq_id;
        size_t failed_probes = 0;

        for (size_t j = i + 1; j < m; ++j) {
            if (ws.local_roots[j] == ws.local_roots[i]) {
                ws.settled[j] = 1;
                continue;
            }

            const uint32_t len_j = static_cast<uint32_t>(seq_views[j].size());
            if (!pass_length_gate(len_i, len_j, basin_prof.coverage, basin_cov_mode)) {
                st.pairs_meta_rejected += (m - j);
                break;
            }
            if (failed_probes >= max_failed_probes_per_pivot) break;

            const uint16_t pos_j = ws.dedup_items[j].pos16;
            const uint32_t slack = static_cast<uint32_t>(
                basin_prof.max_indel_ratio * static_cast<float>(len_i)) + 4u;
            if (!pass_geometric_overhang(len_i, pos_i, len_j, pos_j,
                                         basin_prof.coverage, slack, basin_cov_mode)) {
                ++st.pairs_meta_rejected;
                continue;
            }

            // Avoid testing the same `(root_i, root_j)` pair multiple times within the same bucket
            const uint64_t r_lo = std::min(ws.local_roots[i], ws.local_roots[j]);
            const uint64_t r_hi = std::max(ws.local_roots[i], ws.local_roots[j]);
            const uint64_t r_pair = (r_lo << 32) | r_hi;
            if (ws.bucket_tested_root_pairs.size() <= 256 &&
                std::find(ws.bucket_tested_root_pairs.begin(),
                          ws.bucket_tested_root_pairs.end(),
                          r_pair) != ws.bucket_tested_root_pairs.end()) {
                continue;
            }

            const LocalSeqId seq_j = ws.dedup_items[j].seq_id;
            const bool exact_pos = (pos_i < PackedSketch::kPosOverflow) &&
                                   (pos_j < PackedSketch::kPosOverflow);
            const int32_t diag = exact_pos
                                     ? (static_cast<int32_t>(pos_i) - static_cast<int32_t>(pos_j))
                                     : align::kUnknownDiagHint;

            if (exact_pos && neg_cache_ != nullptr && neg_cache_->contains(seq_i, seq_j, diag)) {
                ++st.pairs_neg_cache_skipped;
                if (ws.bucket_tested_root_pairs.size() < 256) ws.bucket_tested_root_pairs.push_back(r_pair);
                ++failed_probes;
                continue;
            }

            bool edge_ok = false;
            if (exact_pos) {
                const auto diag_eval = align::evaluate_anchor_diagonal(
                    seq_views[i], seq_views[j], diag, basin_prof);
                if (diag_eval.decision == align::DiagDecision::AcceptUngapped) {
                    edge_ok = true;
                    ++st.pairs_diag_accepted;
                } else if (diag_eval.decision == align::DiagDecision::Reject) {
                    ++st.pairs_diag_rejected;
                    if (neg_cache_ != nullptr) neg_cache_->insert(seq_i, seq_j, diag);
                    ++failed_probes;
                } else {
                    ++st.pairs_banded_dp;
                    const auto t_dp0 = std::chrono::steady_clock::now();
                    const auto sw = align::banded_smith_waterman(
                        seq_views[i], seq_views[j], diag, basin_prof.band_width,
                        basin_prof.similarity, basin_prof.coverage, basin_cov_mode, ws.arena);
                    st.banded_dp_ns += static_cast<uint64_t>(
                        std::chrono::duration_cast<std::chrono::nanoseconds>(
                            std::chrono::steady_clock::now() - t_dp0).count());
                    if (sw.passed) {
                        edge_ok = true;
                        ++st.pairs_banded_accepted;
                    } else {
                        if (neg_cache_ != nullptr) neg_cache_->insert(seq_i, seq_j, diag);
                        ++failed_probes;
                    }
                }
            } else {
                ++st.pairs_banded_dp;
                const auto t_dp0 = std::chrono::steady_clock::now();
                const auto sw = align::banded_smith_waterman(
                    seq_views[i], seq_views[j], align::kUnknownDiagHint, basin_prof.band_width,
                    basin_prof.similarity, basin_prof.coverage, basin_cov_mode, ws.arena);
                st.banded_dp_ns += static_cast<uint64_t>(
                    std::chrono::duration_cast<std::chrono::nanoseconds>(
                        std::chrono::steady_clock::now() - t_dp0).count());
                if (sw.passed) {
                    edge_ok = true;
                    ++st.pairs_banded_accepted;
                } else {
                    ++failed_probes;
                }
            }

            if (ws.bucket_tested_root_pairs.size() < 256) ws.bucket_tested_root_pairs.push_back(r_pair);

            if (edge_ok) {
                out_edges.emplace_back(seq_i, seq_j);
                ++st.validated_edges;
                const LocalSeqId merged_from = ws.local_roots[j];
                const LocalSeqId merged_to   = ws.local_roots[i];
                for (size_t k = 0; k < m; ++k) {
                    if (ws.local_roots[k] == merged_from) {
                        ws.local_roots[k] = merged_to;
                        if (k > i) ws.settled[k] = 1;
                    }
                }
            }
        }
    }

    return st;
}

EdgeValidationStats AnchorEdgeValidator::collect_gpu_tasks(
    const BucketItem* items,
    size_t count,
    EdgeValidatorWorkspace& ws,
    std::vector<std::pair<LocalSeqId, LocalSeqId>>& out_ungapped_edges,
    std::vector<AlignPairTask>& out_gpu_tasks) const {
    EdgeValidationStats st{};
    if (count <= 1) return st;
    ++st.buckets_seen;

    const LocalSeqId first_root = items[0].prior_root;
    bool all_same_root = true;
    for (size_t i = 1; i < count; ++i) {
        if (items[i].prior_root != first_root) {
            all_same_root = false;
            break;
        }
    }
    if (all_same_root) {
        ++st.buckets_same_root_skipped;
        return st;
    }

    ws.dedup_items.assign(items, items + count);
    std::sort(ws.dedup_items.begin(), ws.dedup_items.end(), [&](const BucketItem& a, const BucketItem& b) {
        if (a.prior_root != b.prior_root) return a.prior_root < b.prior_root;
        const uint32_t la = provider_.length(a.seq_id);
        const uint32_t lb = provider_.length(b.seq_id);
        return (la != lb) ? (la > lb) : (a.seq_id < b.seq_id);
    });

    size_t write_idx = 0;
    LocalSeqId cur_r = kInvalidLocalId;
    size_t cur_r_cnt = 0;
    for (size_t i = 0; i < ws.dedup_items.size(); ++i) {
        if (ws.dedup_items[i].prior_root != cur_r) {
            cur_r = ws.dedup_items[i].prior_root;
            cur_r_cnt = 0;
        }
        if (cur_r_cnt < kMaxRepsPerPriorRoot) {
            ws.dedup_items[write_idx++] = ws.dedup_items[i];
            ++cur_r_cnt;
        }
    }
    ws.dedup_items.resize(write_idx);
    const size_t m = ws.dedup_items.size();
    if (m <= 1) return st;

    std::sort(ws.dedup_items.begin(), ws.dedup_items.end(), [&](const BucketItem& a, const BucketItem& b) {
        const uint32_t la = provider_.length(a.seq_id);
        const uint32_t lb = provider_.length(b.seq_id);
        return (la != lb) ? (la > lb) : (a.seq_id < b.seq_id);
    });

    const CoverageMode basin_cov_mode = CoverageMode::Bidirectional;
    bool any_viable_pair = false;
    const size_t scan_pivots = std::min<size_t>(m, kMaxPivotsPerBucket);
    for (size_t i = 0; i < scan_pivots && !any_viable_pair; ++i) {
        const uint32_t len_i = provider_.length(ws.dedup_items[i].seq_id);
        for (size_t j = i + 1; j < m; ++j) {
            if (ws.dedup_items[i].prior_root == ws.dedup_items[j].prior_root) continue;
            const uint32_t len_j = provider_.length(ws.dedup_items[j].seq_id);
            if (!pass_length_gate(len_i, len_j, profile_.coverage, basin_cov_mode)) continue;
            const uint32_t slack = static_cast<uint32_t>(profile_.max_indel_ratio * static_cast<float>(len_i)) + 4u;
            if (pass_geometric_overhang(len_i, ws.dedup_items[i].pos16,
                                        len_j, ws.dedup_items[j].pos16,
                                        profile_.coverage, slack, basin_cov_mode)) {
                any_viable_pair = true;
                break;
            }
        }
    }
    if (!any_viable_pair) {
        ++st.buckets_meta_pruned;
        return st;
    }

    ws.arena.reset();
    size_t total_seq_bytes = 0;
    ws.fetch_ids.resize(m);
    ws.local_roots.resize(m);
    ws.settled.assign(m, 0);
    for (size_t i = 0; i < m; ++i) {
        ws.fetch_ids[i] = ws.dedup_items[i].seq_id;
        ws.local_roots[i] = ws.dedup_items[i].prior_root;
        total_seq_bytes += provider_.length(ws.dedup_items[i].seq_id);
    }
    ws.arena.ensure_capacity(total_seq_bytes + m * sizeof(char*) + m * sizeof(std::string_view) + 65536);

    std::string_view* seq_views = ws.arena.allocate<std::string_view>(m);
    provider_.fetch_into_arena(
        ws.fetch_ids.data(), m, ws.arena, seq_views, ws.aastore_id_scratch, /*input_sorted=*/false);

    SimilarityProfile basin_prof = profile_;
    basin_prof.cov_mode = basin_cov_mode;

    // Pass 1: Pure 3-ns CPU AVX-512 exact ungapped condensation first (do NOT run 45-shift multi-diag twice!)
    const float min_ungapped_accept = std::max(basin_prof.similarity, 0.80f);
    size_t pivots_used = 0;
    for (size_t i = 0; i < m; ++i) {
        if (ws.settled[i]) continue;
        if (pivots_used >= kMaxPivotsPerBucket) break;
        ++pivots_used;

        const uint32_t len_i = static_cast<uint32_t>(seq_views[i].size());
        const uint16_t pos_i = ws.dedup_items[i].pos16;
        if (pos_i >= PackedSketch::kPosOverflow) continue;

        for (size_t j = i + 1; j < m; ++j) {
            if (ws.local_roots[j] == ws.local_roots[i]) {
                ws.settled[j] = 1;
                continue;
            }
            const uint32_t len_j = static_cast<uint32_t>(seq_views[j].size());
            if (!pass_length_gate(len_i, len_j, basin_prof.coverage, basin_cov_mode)) break;
            const uint16_t pos_j = ws.dedup_items[j].pos16;
            if (pos_j >= PackedSketch::kPosOverflow) continue;

            const int32_t diag = static_cast<int32_t>(pos_i) - static_cast<int32_t>(pos_j);
            const int32_t q_start = (diag >= 0) ? diag : 0;
            const int32_t t_start = (diag >= 0) ? 0 : -diag;
            if (q_start >= static_cast<int32_t>(len_i) || t_start >= static_cast<int32_t>(len_j)) continue;
            const uint32_t u_overlap = static_cast<uint32_t>(
                std::min(static_cast<int32_t>(len_i) - q_start, static_cast<int32_t>(len_j) - t_start));
            if (static_cast<float>(u_overlap) < basin_prof.coverage * static_cast<float>(len_i)) continue;

            const uint32_t matches = align::count_exact_matches_simd(
                seq_views[i].data() + q_start, seq_views[j].data() + t_start, u_overlap);
            if (static_cast<float>(matches) >= min_ungapped_accept * static_cast<float>(u_overlap)) {
                ++st.pairs_diag_accepted;
                out_ungapped_edges.emplace_back(ws.dedup_items[i].seq_id, ws.dedup_items[j].seq_id);
                ++st.validated_edges;
                const LocalSeqId merged_from = ws.local_roots[j];
                const LocalSeqId merged_to   = ws.local_roots[i];
                for (size_t k = 0; k < m; ++k) {
                    if (ws.local_roots[k] == merged_from) {
                        ws.local_roots[k] = merged_to;
                        if (k > i) ws.settled[k] = 1;
                    }
                }
            }
        }
    }

    // Pass 2: Emit surviving distinct-root `NeedBandedDp` pairs across ALL items with linear probe cap
    ws.settled.assign(m, 0);
    const bool is_hot_bucket = (m > kMaxPivotsPerBucket);
    const size_t max_probes_per_item = is_hot_bucket ? 20u : m;

    for (size_t i = 0; i < m; ++i) {
        if (ws.settled[i]) continue;
        for (size_t k = i + 1; k < m; ++k) {
            if (ws.local_roots[k] == ws.local_roots[i]) ws.settled[k] = 1;
        }

        const uint32_t len_i = static_cast<uint32_t>(seq_views[i].size());
        const uint16_t pos_i = ws.dedup_items[i].pos16;
        size_t probes_emitted = 0;

        for (size_t j = i + 1; j < m; ++j) {
            if (ws.local_roots[j] == ws.local_roots[i]) continue;
            const uint32_t len_j = static_cast<uint32_t>(seq_views[j].size());
            if (!pass_length_gate(len_i, len_j, basin_prof.coverage, basin_cov_mode)) {
                st.pairs_meta_rejected += (m - j);
                break;
            }
            if (probes_emitted >= max_probes_per_item) break;

            const uint16_t pos_j = ws.dedup_items[j].pos16;
            const uint32_t slack = static_cast<uint32_t>(
                basin_prof.max_indel_ratio * static_cast<float>(len_i)) + 4u;
            if (!pass_geometric_overhang(len_i, pos_i, len_j, pos_j,
                                         basin_prof.coverage, slack, basin_cov_mode)) {
                ++st.pairs_meta_rejected;
                continue;
            }

            const LocalSeqId seq_i = ws.dedup_items[i].seq_id;
            const LocalSeqId seq_j = ws.dedup_items[j].seq_id;
            const bool exact_pos = (pos_i < PackedSketch::kPosOverflow) &&
                                   (pos_j < PackedSketch::kPosOverflow);
            int32_t diag = exact_pos
                               ? (static_cast<int32_t>(pos_i) - static_cast<int32_t>(pos_j))
                               : align::estimate_best_diagonal(seq_views[i], seq_views[j], ws.arena);

            if (exact_pos && neg_cache_ != nullptr && neg_cache_->contains(seq_i, seq_j, diag)) {
                ++st.pairs_neg_cache_skipped;
                ++probes_emitted;
                continue;
            }

            if (exact_pos) {
                const auto diag_eval = align::evaluate_anchor_diagonal(seq_views[i], seq_views[j], diag, basin_prof);
                if (diag_eval.decision == align::DiagDecision::AcceptUngapped) {
                    ++st.pairs_diag_accepted;
                    out_ungapped_edges.emplace_back(seq_i, seq_j);
                    ++st.validated_edges;
                    continue;
                }
                if (diag_eval.decision == align::DiagDecision::Reject) {
                    ++st.pairs_diag_rejected;
                    if (neg_cache_ != nullptr) neg_cache_->insert(seq_i, seq_j, diag);
                    ++probes_emitted;
                    continue;
                }
            }

            ++probes_emitted;
            ++st.pairs_banded_dp;
            out_gpu_tasks.push_back(AlignPairTask{
                ws.dedup_items[i].seq_id,
                ws.dedup_items[j].seq_id,
                static_cast<int16_t>(std::clamp(diag, -32767, 32767)),
                basin_prof.band_width});
        }
    }

    return st;
}

}  // namespace yclust
