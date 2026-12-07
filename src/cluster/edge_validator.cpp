#include "yclust/cluster/edge_validator.hpp"
#include "yclust/align/banded_align.hpp"
#include "yclust/align/diag_filter.hpp"

#include <algorithm>
#include <chrono>

namespace yclust {

template <typename IdT>
EdgeValidationStats AnchorEdgeValidatorT<IdT>::validate_bucket(
    const BucketItemT<IdT>* items,
    size_t count,
    EdgeValidatorWorkspaceT<IdT>& ws,
    std::vector<std::pair<IdT, IdT>>& out_edges) const {
    using Item = BucketItemT<IdT>;
    constexpr IdT kInvId = invalid_seq_id<IdT>();
    EdgeValidationStats st{};
    if (count <= 1) return st;
    ++st.buckets_seen;

    const IdT first_root = items[0].prior_root;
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
    std::sort(ws.dedup_items.begin(), ws.dedup_items.end(), [&](const Item& a, const Item& b) {
        if (a.prior_root != b.prior_root) return a.prior_root < b.prior_root;
        const uint32_t la = provider_.length(a.seq_id);
        const uint32_t lb = provider_.length(b.seq_id);
        return (la != lb) ? (la > lb) : (a.seq_id < b.seq_id);
    });

    ws.group_orig_root.clear();
    size_t write_idx = 0;
    IdT cur_r = kInvId;
    size_t cur_r_cnt = 0;
    uint32_t num_prior_groups = 0;
    for (size_t i = 0; i < ws.dedup_items.size(); ++i) {
        if (ws.dedup_items[i].prior_root != cur_r) {
            cur_r = ws.dedup_items[i].prior_root;
            ws.group_orig_root.push_back(cur_r);
            cur_r_cnt = 0;
            ++num_prior_groups;
        }
        if (cur_r_cnt < kMaxRepsPerPriorRoot) {
            Item it = ws.dedup_items[i];
            it.prior_root = static_cast<IdT>(num_prior_groups - 1);
            ws.dedup_items[write_idx++] = it;
            ++cur_r_cnt;
        }
    }
    ws.dedup_items.resize(write_idx);
    const size_t m = ws.dedup_items.size();
    if (m <= 1 || num_prior_groups <= 1) return st;

    std::sort(ws.dedup_items.begin(), ws.dedup_items.end(), [&](const Item& a, const Item& b) {
        const uint32_t la = provider_.length(a.seq_id);
        const uint32_t lb = provider_.length(b.seq_id);
        return (la != lb) ? (la > lb) : (a.seq_id < b.seq_id);
    });

    const CoverageMode basin_cov_mode =
        (profile_.cluster_mode == ClusterMode::ConnectedComponent)
            ? profile_.cov_mode
            : CoverageMode::Bidirectional;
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

    ws.arena.reset();
    size_t total_seq_bytes = 0;
    ws.fetch_ids.resize(m);
    ws.local_uf.resize(num_prior_groups);
    for (uint32_t g = 0; g < num_prior_groups; ++g) ws.local_uf[g] = g;
    ws.settled.assign(m, 0);
    for (size_t i = 0; i < m; ++i) {
        ws.fetch_ids[i] = ws.dedup_items[i].seq_id;
        total_seq_bytes += provider_.length(ws.dedup_items[i].seq_id);
    }
    auto local_find = [&](uint32_t g) noexcept -> uint32_t {
        while (ws.local_uf[g] != g) {
            ws.local_uf[g] = ws.local_uf[ws.local_uf[g]];
            g = ws.local_uf[g];
        }
        return g;
    };
    ws.arena.ensure_capacity(total_seq_bytes + m * sizeof(char*) + m * sizeof(std::string_view) +
                             (4ULL * 1024 * 1024));

    std::string_view* seq_views = ws.arena.template allocate<std::string_view>(m);
    provider_.fetch_into_arena(
        ws.fetch_ids.data(), m, ws.arena, seq_views, ws.aastore_id_scratch, /*input_sorted=*/false);

    SimilarityProfile basin_prof = profile_;
    basin_prof.cov_mode = basin_cov_mode;

    const float min_ungapped_accept = std::max(basin_prof.similarity, 0.80f);
    size_t ungapped_pivots = 0;
    for (size_t i = 0; i < m; ++i) {
        if (ws.settled[i]) continue;
        if (ungapped_pivots >= kMaxPivotsPerBucket) break;
        ++ungapped_pivots;

        const uint32_t ri = local_find(static_cast<uint32_t>(ws.dedup_items[i].prior_root));
        const uint32_t len_i = static_cast<uint32_t>(seq_views[i].size());
        const uint16_t pos_i = ws.dedup_items[i].pos16;
        if (pos_i >= PackedSketch::kPosOverflow) continue;

        for (size_t j = i + 1; j < m; ++j) {
            const uint32_t rj = local_find(static_cast<uint32_t>(ws.dedup_items[j].prior_root));
            if (rj == ri) {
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
            const uint32_t req_u_len = (basin_cov_mode == CoverageMode::TargetShort) ? len_j : len_i;
            if (static_cast<float>(u_overlap) < basin_prof.coverage * static_cast<float>(req_u_len)) continue;

            const uint32_t matches = align::count_exact_matches_simd(
                seq_views[i].data() + q_start, seq_views[j].data() + t_start, u_overlap);
            if (static_cast<float>(matches) >= min_ungapped_accept * static_cast<float>(u_overlap)) {
                ++st.pairs_diag_accepted;
                out_edges.emplace_back(ws.dedup_items[i].seq_id, ws.dedup_items[j].seq_id);
                ++st.validated_edges;
                ws.local_uf[rj] = ri;
                ws.settled[j] = 1;
            }
        }
    }

    ws.settled.assign(m, 0);
    ws.bucket_tested_root_pairs.clear();
    const bool is_hot_bucket = (m > kMaxPivotsPerBucket);
    const size_t max_failed_probes_per_pivot = is_hot_bucket ? 20u : m;

    for (size_t i = 0; i < m; ++i) {
        if (ws.settled[i]) continue;
        const uint32_t ri = local_find(static_cast<uint32_t>(ws.dedup_items[i].prior_root));
        const IdT orig_ri = ws.group_orig_root[static_cast<size_t>(ws.dedup_items[i].prior_root)];

        const uint32_t len_i = static_cast<uint32_t>(seq_views[i].size());
        const uint16_t pos_i = ws.dedup_items[i].pos16;
        const IdT seq_i = ws.dedup_items[i].seq_id;
        size_t failed_probes = 0;

        for (size_t j = i + 1; j < m; ++j) {
            const uint32_t rj = local_find(static_cast<uint32_t>(ws.dedup_items[j].prior_root));
            if (rj == ri) {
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

            const uint64_t r_lo = std::min(ri, rj);
            const uint64_t r_hi = std::max(ri, rj);
            const uint64_t r_pair = (r_lo << 32) | r_hi;
            if (is_hot_bucket && ws.bucket_tested_root_pairs.size() <= 256 &&
                std::find(ws.bucket_tested_root_pairs.begin(),
                          ws.bucket_tested_root_pairs.end(),
                          r_pair) != ws.bucket_tested_root_pairs.end()) {
                continue;
            }

            const IdT seq_j = ws.dedup_items[j].seq_id;
            const IdT orig_rj = ws.group_orig_root[static_cast<size_t>(ws.dedup_items[j].prior_root)];
            const bool exact_pos = (pos_i < PackedSketch::kPosOverflow) &&
                                   (pos_j < PackedSketch::kPosOverflow);
            const int32_t diag = exact_pos
                                     ? (static_cast<int32_t>(pos_i) - static_cast<int32_t>(pos_j))
                                     : align::kUnknownDiagHint;

            if (exact_pos && neg_cache_ != nullptr && neg_cache_->contains(seq_i, seq_j, diag)) {
                ++st.pairs_neg_cache_skipped;
                continue;
            }
            if (exact_pos && root_neg_cache_ != nullptr &&
                root_neg_cache_->is_saturated(orig_ri, orig_rj, diag)) {
                ++st.pairs_root_neg_skipped;
                continue;
            }

            bool edge_ok = false;
            bool dp_tested = false;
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
                } else if (basin_prof.fast_mode) {
                    dp_tested = true;
                    const auto fs = align::evaluate_fast_single_shift_splice(
                        seq_views[i], seq_views[j], diag, basin_prof, ws.arena);
                    if (fs.passed) {
                        edge_ok = true;
                        ++st.pairs_diag_accepted;
                    } else {
                        ++st.pairs_diag_rejected;
                        if (neg_cache_ != nullptr) neg_cache_->insert(seq_i, seq_j, diag);
                        ++failed_probes;
                    }
                } else {
                    dp_tested = true;
                    ++st.pairs_banded_dp;
                    const auto t_dp0 = std::chrono::steady_clock::now();
                    const auto sw = align::banded_smith_waterman(
                        seq_views[i], seq_views[j], diag, basin_prof.band_width,
                        basin_prof.similarity, basin_prof.coverage, basin_cov_mode, ws.arena,
                        root_neg_cache_ != nullptr);
                    st.banded_dp_ns += static_cast<uint64_t>(
                        std::chrono::duration_cast<std::chrono::nanoseconds>(
                            std::chrono::steady_clock::now() - t_dp0).count());
                    if (sw.passed) {
                        edge_ok = true;
                        ++st.pairs_banded_accepted;
                    } else {
                        if (neg_cache_ != nullptr) neg_cache_->insert(seq_i, seq_j, diag);
                        const float min_c = std::min(
                            static_cast<float>(sw.q_aligned_span) / static_cast<float>(len_i),
                            static_cast<float>(sw.t_aligned_span) / static_cast<float>(len_j));
                        if (root_neg_cache_ != nullptr &&
                            (sw.identity < basin_prof.similarity - 0.22f ||
                             min_c < basin_prof.coverage - 0.22f)) {
                            root_neg_cache_->record_clear_reject(orig_ri, orig_rj, diag);
                        }
                        ++failed_probes;
                    }
                }
            } else if (basin_prof.fast_mode) {
                dp_tested = true;
                const int32_t est_d = align::estimate_best_diagonal(
                    seq_views[i], seq_views[j], ws.arena, basin_prof.alphabet_lut);
                const auto fs = align::evaluate_fast_single_shift_splice(
                    seq_views[i], seq_views[j], est_d, basin_prof, ws.arena);
                if (fs.passed) {
                    edge_ok = true;
                    ++st.pairs_diag_accepted;
                } else {
                    ++st.pairs_diag_rejected;
                    ++failed_probes;
                }
            } else {
                dp_tested = true;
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

            if (is_hot_bucket && (edge_ok || dp_tested) && ws.bucket_tested_root_pairs.size() < 256) {
                ws.bucket_tested_root_pairs.push_back(r_pair);
            }

            if (edge_ok) {
                out_edges.emplace_back(seq_i, seq_j);
                ++st.validated_edges;
                ws.local_uf[rj] = ri;
                ws.settled[j] = 1;
            }
        }
    }

    return st;
}

template <typename IdT>
EdgeValidationStats AnchorEdgeValidatorT<IdT>::collect_gpu_tasks(
    const BucketItemT<IdT>* items,
    size_t count,
    EdgeValidatorWorkspaceT<IdT>& ws,
    std::vector<VerifiedEdgeT<IdT>>& out_ungapped_edges,
    std::vector<AlignPairTaskT<IdT>>& out_gpu_tasks) const {
    using Item = BucketItemT<IdT>;
    using Edge = VerifiedEdgeT<IdT>;
    using Task = AlignPairTaskT<IdT>;
    constexpr IdT kInvId = invalid_seq_id<IdT>();
    EdgeValidationStats st{};
    if (count <= 1) return st;
    ++st.buckets_seen;

    const IdT first_root = items[0].prior_root;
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
    std::sort(ws.dedup_items.begin(), ws.dedup_items.end(), [&](const Item& a, const Item& b) {
        if (a.prior_root != b.prior_root) return a.prior_root < b.prior_root;
        const uint32_t la = provider_.length(a.seq_id);
        const uint32_t lb = provider_.length(b.seq_id);
        return (la != lb) ? (la > lb) : (a.seq_id < b.seq_id);
    });

    ws.group_orig_root.clear();
    size_t write_idx = 0;
    IdT cur_r = kInvId;
    size_t cur_r_cnt = 0;
    uint32_t num_prior_groups = 0;
    for (size_t i = 0; i < ws.dedup_items.size(); ++i) {
        if (ws.dedup_items[i].prior_root != cur_r) {
            cur_r = ws.dedup_items[i].prior_root;
            ws.group_orig_root.push_back(cur_r);
            cur_r_cnt = 0;
            ++num_prior_groups;
        }
        if (cur_r_cnt < kMaxRepsPerPriorRoot) {
            Item it = ws.dedup_items[i];
            it.prior_root = static_cast<IdT>(num_prior_groups - 1);
            ws.dedup_items[write_idx++] = it;
            ++cur_r_cnt;
        }
    }
    ws.dedup_items.resize(write_idx);
    const size_t m = ws.dedup_items.size();
    if (m <= 1 || num_prior_groups <= 1) return st;

    std::sort(ws.dedup_items.begin(), ws.dedup_items.end(), [&](const Item& a, const Item& b) {
        const uint32_t la = provider_.length(a.seq_id);
        const uint32_t lb = provider_.length(b.seq_id);
        return (la != lb) ? (la > lb) : (a.seq_id < b.seq_id);
    });

    const CoverageMode basin_cov_mode =
        (profile_.cluster_mode == ClusterMode::ConnectedComponent)
            ? profile_.cov_mode
            : CoverageMode::Bidirectional;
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
    ws.local_uf.resize(num_prior_groups);
    for (uint32_t g = 0; g < num_prior_groups; ++g) ws.local_uf[g] = g;
    ws.settled.assign(m, 0);
    for (size_t i = 0; i < m; ++i) {
        ws.fetch_ids[i] = ws.dedup_items[i].seq_id;
        total_seq_bytes += provider_.length(ws.dedup_items[i].seq_id);
    }
    auto local_find = [&](uint32_t g) noexcept -> uint32_t {
        while (ws.local_uf[g] != g) {
            ws.local_uf[g] = ws.local_uf[ws.local_uf[g]];
            g = ws.local_uf[g];
        }
        return g;
    };
    ws.arena.ensure_capacity(total_seq_bytes + m * sizeof(char*) + m * sizeof(std::string_view) + 65536);

    std::string_view* seq_views = ws.arena.template allocate<std::string_view>(m);
    provider_.fetch_into_arena(
        ws.fetch_ids.data(), m, ws.arena, seq_views, ws.aastore_id_scratch, /*input_sorted=*/false);

    SimilarityProfile basin_prof = profile_;
    basin_prof.cov_mode = basin_cov_mode;

    // Pass 1: Pure 3-ns CPU AVX-512 exact ungapped condensation with O(1) local UF union!
    const float min_ungapped_accept = std::max(basin_prof.similarity, 0.80f);
    size_t pivots_used = 0;
    for (size_t i = 0; i < m; ++i) {
        if (ws.settled[i]) continue;
        if (pivots_used >= kMaxPivotsPerBucket) break;
        ++pivots_used;

        const uint32_t ri = local_find(static_cast<uint32_t>(ws.dedup_items[i].prior_root));
        const uint32_t len_i = static_cast<uint32_t>(seq_views[i].size());
        const uint16_t pos_i = ws.dedup_items[i].pos16;
        if (pos_i >= PackedSketch::kPosOverflow) continue;

        for (size_t j = i + 1; j < m; ++j) {
            const uint32_t rj = local_find(static_cast<uint32_t>(ws.dedup_items[j].prior_root));
            if (rj == ri) {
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
            const uint32_t req_u_len = (basin_cov_mode == CoverageMode::TargetShort) ? len_j : len_i;
            if (static_cast<float>(u_overlap) < basin_prof.coverage * static_cast<float>(req_u_len)) continue;

            const uint32_t matches = align::count_exact_matches_simd(
                seq_views[i].data() + q_start, seq_views[j].data() + t_start, u_overlap);
            const float uid = static_cast<float>(matches) / static_cast<float>(u_overlap);
            if (uid >= min_ungapped_accept) {
                ++st.pairs_diag_accepted;
                out_ungapped_edges.push_back(Edge{
                    ws.dedup_items[i].seq_id,
                    ws.dedup_items[j].seq_id,
                    pack_identity_q15(uid),
                    0});
                ++st.validated_edges;
                ws.local_uf[rj] = ri;
                ws.settled[j] = 1;
            }
        }
    }

    // Pass 2: Emit surviving distinct-root `NeedBandedDp` pairs across ALL items with linear probe cap
    ws.settled.assign(m, 0);
    ws.bucket_tested_root_pairs.clear();
    const bool is_hot_bucket = (m > kMaxPivotsPerBucket);
    const size_t max_probes_per_item = is_hot_bucket ? 20u : m;

    for (size_t i = 0; i < m; ++i) {
        if (ws.settled[i]) continue;
        const uint32_t ri = local_find(static_cast<uint32_t>(ws.dedup_items[i].prior_root));
        const IdT orig_ri = ws.group_orig_root[static_cast<size_t>(ws.dedup_items[i].prior_root)];

        const uint32_t len_i = static_cast<uint32_t>(seq_views[i].size());
        const uint16_t pos_i = ws.dedup_items[i].pos16;
        size_t probes_emitted = 0;

        for (size_t j = i + 1; j < m; ++j) {
            const uint32_t rj = local_find(static_cast<uint32_t>(ws.dedup_items[j].prior_root));
            if (rj == ri) {
                ws.settled[j] = 1;
                continue;
            }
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

            const uint64_t r_lo = std::min(ri, rj);
            const uint64_t r_hi = std::max(ri, rj);
            const uint64_t r_pair = (r_lo << 32) | r_hi;
            if (is_hot_bucket && ws.bucket_tested_root_pairs.size() <= 256 &&
                std::find(ws.bucket_tested_root_pairs.begin(),
                          ws.bucket_tested_root_pairs.end(),
                          r_pair) != ws.bucket_tested_root_pairs.end()) {
                continue;
            }

            const IdT seq_i = ws.dedup_items[i].seq_id;
            const IdT seq_j = ws.dedup_items[j].seq_id;
            const IdT orig_rj = ws.group_orig_root[static_cast<size_t>(ws.dedup_items[j].prior_root)];
            const bool exact_pos = (pos_i < PackedSketch::kPosOverflow) &&
                                   (pos_j < PackedSketch::kPosOverflow);
            int32_t diag = exact_pos
                               ? (static_cast<int32_t>(pos_i) - static_cast<int32_t>(pos_j))
                               : align::estimate_best_diagonal(seq_views[i], seq_views[j], ws.arena);

            if (exact_pos && neg_cache_ != nullptr && neg_cache_->contains(seq_i, seq_j, diag)) {
                ++st.pairs_neg_cache_skipped;
                continue;
            }
            if (exact_pos && root_neg_cache_ != nullptr &&
                root_neg_cache_->is_saturated(orig_ri, orig_rj, diag)) {
                ++st.pairs_root_neg_skipped;
                continue;
            }

            if (exact_pos) {
                const auto diag_eval = align::evaluate_anchor_diagonal(seq_views[i], seq_views[j], diag, basin_prof);
                if (diag_eval.decision == align::DiagDecision::AcceptUngapped) {
                    ++st.pairs_diag_accepted;
                    out_ungapped_edges.push_back(Edge{
                        seq_i, seq_j, pack_identity_q15(diag_eval.ungapped_identity), 0});
                    ++st.validated_edges;
                    ws.local_uf[rj] = ri;
                    ws.settled[j] = 1;
                    if (is_hot_bucket && ws.bucket_tested_root_pairs.size() < 256) {
                        ws.bucket_tested_root_pairs.push_back(r_pair);
                    }
                    continue;
                }
                if (diag_eval.decision == align::DiagDecision::Reject) {
                    ++st.pairs_diag_rejected;
                    if (neg_cache_ != nullptr) {
                        if (ws.defer_neg_cache_writes) {
                            const uint64_t ord = (static_cast<uint64_t>(ws.cur_bucket_ord) << 32) |
                                                 static_cast<uint64_t>(ws.cur_local_neg_seq++);
                            ws.deferred_neg_updates.push_back(
                                DeferredNegCacheUpdateT<IdT>{ord, seq_i, seq_j, diag, 0});
                        } else {
                            neg_cache_->insert(seq_i, seq_j, diag);
                        }
                    }
                    ++probes_emitted;
                    continue;
                }
            }

            if (is_hot_bucket && ws.bucket_tested_root_pairs.size() < 256) {
                ws.bucket_tested_root_pairs.push_back(r_pair);
            }
            ++probes_emitted;

            if (basin_prof.fast_mode) {
                const auto fs = align::evaluate_fast_single_shift_splice(
                    seq_views[i], seq_views[j], diag, basin_prof, ws.arena);
                if (fs.passed) {
                    ++st.pairs_diag_accepted;
                    out_ungapped_edges.push_back(Edge{
                        seq_i, seq_j, pack_identity_q15(fs.identity), 0});
                    ++st.validated_edges;
                    ws.local_uf[rj] = ri;
                    ws.settled[j] = 1;
                } else {
                    ++st.pairs_diag_rejected;
                    if (exact_pos && neg_cache_ != nullptr) {
                        if (ws.defer_neg_cache_writes) {
                            const uint64_t ord = (static_cast<uint64_t>(ws.cur_bucket_ord) << 32) |
                                                 static_cast<uint64_t>(ws.cur_local_neg_seq++);
                            ws.deferred_neg_updates.push_back(
                                DeferredNegCacheUpdateT<IdT>{ord, seq_i, seq_j, diag, 0});
                        } else {
                            neg_cache_->insert(seq_i, seq_j, diag);
                        }
                    }
                    if (exact_pos && root_neg_cache_ != nullptr) {
                        const float min_c = std::min(
                            static_cast<float>(fs.q_aligned_span) / static_cast<float>(len_i),
                            static_cast<float>(fs.t_aligned_span) / static_cast<float>(len_j));
                        if (fs.identity < basin_prof.similarity - 0.22f ||
                            min_c < basin_prof.coverage - 0.22f) {
                            if (ws.defer_neg_cache_writes && orig_ri != orig_rj) {
                                const uint64_t ord = (static_cast<uint64_t>(ws.cur_bucket_ord) << 32) |
                                                     static_cast<uint64_t>(ws.cur_local_neg_seq++);
                                ws.deferred_neg_updates.push_back(
                                    DeferredNegCacheUpdateT<IdT>{ord, orig_ri, orig_rj, diag, 1});
                            } else {
                                root_neg_cache_->record_clear_reject(orig_ri, orig_rj, diag);
                            }
                        }
                    }
                }
                continue;
            }

            ++st.pairs_banded_dp;
            out_gpu_tasks.push_back(Task{
                ws.dedup_items[i].seq_id,
                ws.dedup_items[j].seq_id,
                static_cast<int16_t>(std::clamp(diag, -32767, 32767)),
                basin_prof.band_width});
        }
    }

    return st;
}

template class AnchorEdgeValidatorT<uint32_t>;
template class AnchorEdgeValidatorT<uint64_t>;

}  // namespace yclust
