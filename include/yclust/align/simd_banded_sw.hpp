#pragma once

#include "yclust/align/banded_align.hpp"
#include "yclust/align/batch_aligner.hpp"
#include "yclust/align/exact_sw.hpp"
#include "yclust/core/arena.hpp"
#include "yclust/core/profile.hpp"
#include "yclust/core/types.hpp"
#include "yclust/store/seq_provider.hpp"

#include <omp.h>

#if defined(__x86_64__) || defined(_M_X64)
#include <immintrin.h>
#endif

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <string_view>
#include <utility>
#include <vector>

namespace yclust {

// Controls whether Stage-A narrow-register screening must preserve exact aligned spans on failing pairs:
// - `None`:         only `res.passed` (and `res.identity` when `passed`) is consumed (`FinalCluster`, `BoundaryCheck`, LSH w/o `root_neg_cache`)
// - `RootNegOnly`:  LSH `root_neg_cache != nullptr` inspects `(identity, min_cov)` on failed pairs
// - `SlideRetry`:   `SlideConsolidate` (`s < 0.80 && bw < 96`) inspects `q_aligned_span` & `identity` on failed pairs
enum class FailSpanMode : uint8_t {
    None        = 0,
    RootNegOnly = 1,
    SlideRetry  = 2,
};

}  // namespace yclust

namespace yclust::align {

namespace detail {

constexpr int16_t kSimdNegInf  = -32000;
constexpr int16_t kSimdNegHalf = -16000;
constexpr int32_t kSimdMaxLen  = 2800;  // 2800 * 11 = 30800 < 32767 (zero int16 overflow!)

inline uint8_t simd_pack_aa_byte(unsigned char ch, const SubstitutionMatrix& mat) noexcept {
    const uint8_t idx = mat.ascii_to_idx[ch];
    const unsigned char up = static_cast<unsigned char>(ch & ~0x20u);
    uint8_t tag = 0;
    if (up == 'J') tag = 0x20u;
    else if (up == 'U') tag = 0x40u;
    else if (up == 'O') tag = 0x60u;
    return static_cast<uint8_t>(idx | tag);
}

struct SimdBlosumTables {
    alignas(64) int8_t sym384[384];
    alignas(64) int32_t flat768[24 * 32];
    alignas(64) uint8_t pack256[256];
};

inline const SimdBlosumTables& simd_blosum_tables() noexcept {
    static const SimdBlosumTables tabs = []() {
        SimdBlosumTables t{};
        const auto& mat = blosum62_matrix();
        for (int a = 0; a < 24; ++a) {
            for (int b = 0; b < 24; ++b) {
                const int8_t sc = mat.score[a][b];
                t.flat768[(a << 5) | b] = static_cast<int32_t>(sc);
                const int u = (a < b) ? a : b;
                const int v = (a < b) ? b : a;
                const int r = (u < 12) ? u : (23 - u);
                const int c = (u < 12) ? (v + 1) : (23 - v);
                t.sym384[(r << 5) | c] = sc;
            }
        }
        for (int ch = 0; ch < 256; ++ch) {
            t.pack256[ch] = simd_pack_aa_byte(static_cast<unsigned char>(ch), mat);
        }
        return t;
    }();
    return tabs;
}

inline uint32_t compute_lossless_gate_matches(int32_t qlen,
                                              int32_t tlen,
                                              float min_sim,
                                              float min_cov,
                                              CoverageMode cov_mode,
                                              FailSpanMode fail_mode,
                                              uint32_t& out_min_req_cols,
                                              uint32_t& out_min_req_matches) noexcept {
    const uint32_t min_len = static_cast<uint32_t>(std::min(qlen, tlen));
    const uint32_t max_len = static_cast<uint32_t>(std::max(qlen, tlen));
    out_min_req_cols = (cov_mode == CoverageMode::TargetShort)
                           ? static_cast<uint32_t>(static_cast<float>(min_len) * min_cov - 1e-3f)
                           : static_cast<uint32_t>(static_cast<float>(max_len) * min_cov - 1e-3f);
    out_min_req_matches = static_cast<uint32_t>(static_cast<float>(out_min_req_cols) * min_sim - 1e-3f);

    uint32_t gate = out_min_req_matches;
    if (fail_mode == FailSpanMode::RootNegOnly) {
        const float rn_cov = std::max(0.0f, min_cov - 0.22f);
        const float rn_sim = std::max(0.0f, min_sim - 0.22f);
        const uint32_t rn_gate = static_cast<uint32_t>(rn_cov * rn_sim * static_cast<float>(max_len) - 1e-3f);
        gate = std::min(gate, rn_gate);
    } else if (fail_mode == FailSpanMode::SlideRetry && min_sim < 0.80f) {
        const float req_q = static_cast<float>(qlen) * min_cov - 1e-3f;
        const uint32_t slide_gate =
            static_cast<uint32_t>((std::max(0.0f, req_q) / 3.0f) * (min_sim * 0.94f) - 1e-3f);
        gate = std::min(gate, slide_gate);
    }
    return (gate == 0) ? 1u : gate;
}

struct PacketItem {
    std::string_view qv;
    std::string_view tv;
    int32_t diag = 0;
    int32_t bw = 16;
    size_t out_idx = 0;
};

inline void finalize_exact_lane_result(const PacketItem& item,
                                       int32_t best_score,
                                       int32_t best_qe,
                                       int32_t best_te,
                                       int32_t best_m,
                                       int32_t best_c,
                                       int32_t best_qs,
                                       int32_t best_ts,
                                       float min_sim,
                                       float min_cov,
                                       CoverageMode cov_mode,
                                       bool allow_escalation,
                                       bool mark_escalated,
                                       AlignPairResult* results,
                                       std::vector<PacketItem>* esc_out) {
    AlignPairResult res{};
    res.escalated = mark_escalated;
    const int32_t qlen = static_cast<int32_t>(item.qv.size());
    const int32_t tlen = static_cast<int32_t>(item.tv.size());
    const int32_t bw   = std::max<int32_t>(8, item.bw);

    if (best_score > 0 && best_c > 0) {
        const uint16_t q_span = static_cast<uint16_t>(best_qe - best_qs);
        const uint16_t t_span = static_cast<uint16_t>(best_te - best_ts);
        const float identity = static_cast<float>(best_m) / static_cast<float>(best_c);
        const float q_cov = static_cast<float>(q_span) / static_cast<float>(qlen);
        const float t_cov = static_cast<float>(t_span) / static_cast<float>(tlen);

        bool cov_ok = false;
        switch (cov_mode) {
            case CoverageMode::Bidirectional:
                cov_ok = (q_cov >= min_cov) && (t_cov >= min_cov);
                break;
            case CoverageMode::TargetShort:
                cov_ok = (qlen <= tlen) ? (q_cov >= min_cov) : (t_cov >= min_cov);
                break;
            case CoverageMode::QueryRep:
                cov_ok = (qlen >= tlen) ? (q_cov >= min_cov) : (t_cov >= min_cov);
                break;
        }

        res.score          = best_score;
        res.matches        = static_cast<uint16_t>(best_m);
        res.aligned_cols   = static_cast<uint16_t>(best_c);
        res.q_aligned_span = q_span;
        res.t_aligned_span = t_span;
        res.identity       = identity;
        res.passed         = (identity >= min_sim) && cov_ok;
    }

    if (allow_escalation && !res.passed && min_sim < 0.80f && bw < 96) {
        const uint32_t min_req_cols =
            (cov_mode == CoverageMode::TargetShort)
                ? static_cast<uint32_t>(static_cast<float>(std::min(qlen, tlen)) * min_cov - 1e-3f)
                : static_cast<uint32_t>(static_cast<float>(std::max(qlen, tlen)) * min_cov - 1e-3f);
        const uint32_t min_req_matches =
            static_cast<uint32_t>(static_cast<float>(min_req_cols) * min_sim - 1e-3f);
        const int32_t esc_min_score =
            std::max<int32_t>(90, static_cast<int32_t>(min_req_matches) * 2);
        if (best_score >= esc_min_score &&
            static_cast<uint32_t>(res.q_aligned_span) * 3u >= min_req_cols &&
            esc_out != nullptr) {
            const int32_t bw_wide =
                std::min<int32_t>(192, std::max<int32_t>(96, std::max(qlen, tlen) / 4));
            esc_out->push_back(PacketItem{item.qv, item.tv, item.diag, bw_wide, item.out_idx});
            return;
        }
    }

    results[item.out_idx] = res;
}

#if defined(__AVX512BW__)
// 32-Pair Inter-Sequence AVX-512BW (`epi16`) Stage-A Banded Gotoh Screen (`100%` mathematically lossless!):
// Returns a 32-bit survivor bitmask of lanes `[0..batch_n-1]` that reached `gate_matches` or `<0.80` escalation score.
inline uint32_t screen_packet_avx512_32(const PacketItem* items,
                                        size_t batch_n,
                                        int32_t bw,
                                        float min_sim,
                                        float min_cov,
                                        CoverageMode cov_mode,
                                        FailSpanMode fail_mode,
                                        ScratchArena& arena) {
    const auto& btabs = simd_blosum_tables();
    const int32_t W = 2 * bw + 1;
    const bool check_esc = (min_sim < 0.80f && bw < 96);

    int32_t max_eff_qlen = 0;
    alignas(64) int16_t qlen_arr[32] = {};
    alignas(64) int16_t eff_qlen_arr[32] = {};
    alignas(64) int16_t gate_m_arr[32];
    alignas(64) int16_t min_req_m_arr[32];
    alignas(64) int16_t esc_sc_arr[32];
    alignas(64) int16_t i_j1_b0_arr[32];
    for (int p = 0; p < 32; ++p) {
        i_j1_b0_arr[p]   = -1;
        gate_m_arr[p]    = 32000;
        min_req_m_arr[p] = 32000;
        esc_sc_arr[p]    = 32000;
    }

    for (size_t p = 0; p < batch_n; ++p) {
        const int32_t ql = static_cast<int32_t>(items[p].qv.size());
        const int32_t tl = static_cast<int32_t>(items[p].tv.size());
        const int32_t d  = items[p].diag;
        const int32_t eff_ql = std::min<int32_t>(ql, std::max<int32_t>(0, tl + d + bw));
        qlen_arr[p]     = static_cast<int16_t>(ql);
        eff_qlen_arr[p] = static_cast<int16_t>(eff_ql);
        if (eff_ql > max_eff_qlen) max_eff_qlen = eff_ql;

        uint32_t req_cols = 0;
        uint32_t req_m    = 0;
        const uint32_t gm = compute_lossless_gate_matches(
            ql, tl, min_sim, min_cov, cov_mode, fail_mode, req_cols, req_m);
        gate_m_arr[p]    = static_cast<int16_t>(std::min<uint32_t>(32000u, gm));
        min_req_m_arr[p] = static_cast<int16_t>(std::min<uint32_t>(32000u, req_m));
        esc_sc_arr[p]    = static_cast<int16_t>(std::min<int32_t>(32000, std::max<int32_t>(90, static_cast<int32_t>(req_m) * 2)));

        const int64_t i_j1 = static_cast<int64_t>(d) + bw + 1;
        if (i_j1 >= 1 && i_j1 <= eff_ql) {
            i_j1_b0_arr[p] = static_cast<int16_t>(i_j1);
        }
    }

    if (max_eff_qlen <= 0) return 0u;

    const size_t cp = arena.checkpoint();
    const size_t u_len = static_cast<size_t>(max_eff_qlen + W - 1);

    uint8_t* raw_mem = arena.allocate<uint8_t>(
        (static_cast<size_t>(max_eff_qlen) + u_len) * 32u +
        static_cast<size_t>(W + 1) * 4u * 64u + 256u);
    uintptr_t aligned_ptr = (reinterpret_cast<uintptr_t>(raw_mem) + 63u) & ~uintptr_t{63u};

    uint8_t* q_soa = reinterpret_cast<uint8_t*>(aligned_ptr);
    aligned_ptr += ((static_cast<size_t>(max_eff_qlen) * 32u + 63u) & ~size_t{63u});
    uint8_t* t_soa = reinterpret_cast<uint8_t*>(aligned_ptr);
    aligned_ptr += ((u_len * 32u + 63u) & ~size_t{63u});

    __m512i* H_band  = reinterpret_cast<__m512i*>(aligned_ptr); aligned_ptr += static_cast<size_t>(W + 1) * 64u;
    __m512i* Hm_band = reinterpret_cast<__m512i*>(aligned_ptr); aligned_ptr += static_cast<size_t>(W + 1) * 64u;
    __m512i* F_band  = reinterpret_cast<__m512i*>(aligned_ptr); aligned_ptr += static_cast<size_t>(W + 1) * 64u;
    __m512i* Fm_band = reinterpret_cast<__m512i*>(aligned_ptr);

    // L1-buffered 16-row block transpose into `q_soa` and `t_soa` using branchless `pack256` LUT
    {
        const uint8_t* plut = btabs.pack256;
        std::memset(q_soa, 0xFF, static_cast<size_t>(max_eff_qlen) * 32u);
        std::memset(t_soa, 0xFF, u_len * 32u);

        for (size_t p = 0; p < batch_n; ++p) {
            const int32_t eff_ql = eff_qlen_arr[p];
            const unsigned char* qptr = reinterpret_cast<const unsigned char*>(items[p].qv.data());
            for (int32_t r = 0; r < eff_ql; ++r) {
                q_soa[static_cast<size_t>(r) * 32u + p] = plut[qptr[r]];
            }
            const int32_t tl          = static_cast<int32_t>(items[p].tv.size());
            const unsigned char* tptr = reinterpret_cast<const unsigned char*>(items[p].tv.data());
            const int32_t base_j      = 1 - items[p].diag - bw;
            const int32_t u_max_p     = eff_ql + W - 1;
            const int32_t u_zero      = -base_j;
            if (u_zero >= 0 && u_zero < u_max_p) {
                t_soa[static_cast<size_t>(u_zero) * 32u + p] = 0x80u;
            }
            const int32_t u_lo = std::max<int32_t>(0, 1 - base_j);
            const int32_t u_hi = std::min<int32_t>(u_max_p - 1, tl - base_j);
            for (int32_t u = u_lo; u <= u_hi; ++u) {
                t_soa[static_cast<size_t>(u) * 32u + p] = plut[tptr[base_j + u - 1]];
            }
        }
    }

    const __m512i v_zero    = _mm512_setzero_si512();
    const __m512i v_neginf  = _mm512_set1_epi16(kSimdNegInf);
    const __m512i v_neghalf = _mm512_set1_epi16(kSimdNegHalf);
    const __m512i c_gap_o   = _mm512_set1_epi16(11);
    const __m512i c_gap_e   = _mm512_set1_epi16(1);
    const __m512i c_1       = _mm512_set1_epi16(1);
    const __m512i c_20      = _mm512_set1_epi16(20);
    const __m512i c_0x1F    = _mm512_set1_epi16(0x001F);
    const __m512i c_0x80    = _mm512_set1_epi16(0x0080);

    alignas(64) int16_t h0_tmp[32];
    for (int32_t b = 0; b < W; ++b) {
        for (int p = 0; p < 32; ++p) {
            if (static_cast<size_t>(p) < batch_n) {
                const int32_t tl = static_cast<int32_t>(items[p].tv.size());
                const int32_t j0 = b - items[p].diag - bw;
                h0_tmp[p] = (j0 >= 0 && j0 <= tl) ? 0 : kSimdNegInf;
            } else {
                h0_tmp[p] = kSimdNegInf;
            }
        }
        _mm512_store_si512(&H_band[b], _mm512_load_si512(h0_tmp));
        _mm512_store_si512(&Hm_band[b], v_zero);
        _mm512_store_si512(&F_band[b], v_neginf);
        _mm512_store_si512(&Fm_band[b], v_zero);
    }
    _mm512_store_si512(&H_band[W], v_neginf);
    _mm512_store_si512(&Hm_band[W], v_zero);
    _mm512_store_si512(&F_band[W], v_neginf);
    _mm512_store_si512(&Fm_band[W], v_zero);

    const __m512i v_qlen      = _mm512_load_si512(qlen_arr);
    const __m512i v_eff_qlen  = _mm512_load_si512(eff_qlen_arr);
    const __m512i v_gate_m    = _mm512_load_si512(gate_m_arr);
    const __m512i v_min_req_m = _mm512_load_si512(min_req_m_arr);
    const __m512i v_esc_sc    = _mm512_load_si512(esc_sc_arr);
    const __m512i v_i_j1_b0   = _mm512_load_si512(i_j1_b0_arr);

#if defined(__AVX512VBMI__)
    const __m512i tbl0 = _mm512_load_si512(btabs.sym384 + 0);
    const __m512i tbl1 = _mm512_load_si512(btabs.sym384 + 64);
    const __m512i tbl2 = _mm512_load_si512(btabs.sym384 + 128);
    const __m512i tbl3 = _mm512_load_si512(btabs.sym384 + 192);
    const __m512i tbl4 = _mm512_load_si512(btabs.sym384 + 256);
    const __m512i tbl5 = _mm512_load_si512(btabs.sym384 + 320);
    const __m512i c_12    = _mm512_set1_epi16(12);
    const __m512i c_23    = _mm512_set1_epi16(23);
    const __m512i c_0x100 = _mm512_set1_epi16(0x0100);
#endif

    __m512i v_max_score = v_zero;
    __m512i v_max_m     = v_zero;
    uint32_t active_mask = (batch_n == 32) ? 0xFFFFFFFFu : ((1u << batch_n) - 1u);
    uint32_t surv_mask   = 0u;

    for (int32_t i = 1; i <= max_eff_qlen && active_mask != 0u; ++i) {
        const __m512i v_i = _mm512_set1_epi16(static_cast<int16_t>(i));
        const __m256i q8  = _mm256_load_si256(reinterpret_cast<const __m256i*>(q_soa + static_cast<size_t>(i - 1) * 32u));
        const __m512i v_qraw = _mm512_cvtepu8_epi16(q8);
        const __m512i v_qe   = _mm512_and_si512(v_qraw, c_0x1F);
        const __mmask32 m_q_active  = static_cast<__mmask32>(active_mask) & _mm512_cmplt_epu16_mask(v_qraw, c_0x80);
        const __mmask32 m_q_canon20 = m_q_active & _mm512_cmplt_epu16_mask(v_qe, c_20);
#if !defined(__AVX512VBMI__)
        const __m512i v_q_off16 = _mm512_slli_epi16(v_qe, 5);
#endif

        const __mmask32 m_j1_b0 = m_q_active & _mm512_cmpeq_epi16_mask(v_i, v_i_j1_b0);
        __m512i v_left_H  = _mm512_mask_mov_epi16(v_neginf, m_j1_b0, v_zero);
        __m512i v_left_Hm = v_zero;
        __m512i v_E       = v_neginf;
        __m512i v_Em      = v_zero;
        __m512i v_row_max_m = v_zero;
        uint32_t row_nonempty_mask = 0u;

        // Register-forward `(H_band[b], Hm_band[b])` from previous iteration's `b + 1` load!
        __m512i v_prev_H_reg  = _mm512_load_si512(&H_band[0]);
        __m512i v_prev_Hm_reg = _mm512_load_si512(&Hm_band[0]);

        const uint8_t* t_row_base = t_soa + static_cast<size_t>(i - 1) * 32u;
        for (int32_t b = 0; b < W; ++b) {
            const __m256i t8 = _mm256_load_si256(reinterpret_cast<const __m256i*>(t_row_base + static_cast<size_t>(b) * 32u));
            const __m512i v_traw = _mm512_cvtepu8_epi16(t8);
            const __mmask32 m_t_valid = m_q_active & _mm512_cmplt_epu16_mask(v_traw, c_0x80);
            const __mmask32 m_t_zero  = m_q_active & _mm512_cmpeq_epi16_mask(v_traw, c_0x80);
            row_nonempty_mask |= static_cast<uint32_t>(m_t_valid);

            // Horizontal gap E
            const __mmask32 m_lH_ok = m_t_valid & _mm512_cmpgt_epi16_mask(v_left_H, v_neghalf);
            const __m512i v_open_E  = _mm512_sub_epi16(v_left_H, c_gap_o);
            const __mmask32 m_lE_ok = _mm512_cmpgt_epi16_mask(v_E, v_neghalf);
            const __m512i v_ext_E   = _mm512_mask_sub_epi16(v_neginf, m_lE_ok, v_E, c_gap_e);
            const __mmask32 m_oe_ge = _mm512_cmpge_epi16_mask(v_open_E, v_ext_E);
            const __m512i v_cur_E   = _mm512_mask_mov_epi16(v_neginf, m_lH_ok, _mm512_max_epi16(v_open_E, v_ext_E));
            const __m512i v_cur_Em  = _mm512_maskz_mov_epi16(m_lH_ok, _mm512_mask_blend_epi16(m_oe_ge, v_Em, v_left_Hm));

            // Vertical gap F (from `b + 1` on row `i - 1`)
            const __m512i v_up_H    = _mm512_load_si512(&H_band[b + 1]);
            const __m512i v_up_Hm   = _mm512_load_si512(&Hm_band[b + 1]);
            const __m512i v_up_F    = _mm512_load_si512(&F_band[b + 1]);
            const __m512i v_up_Fm   = _mm512_load_si512(&Fm_band[b + 1]);
            const __mmask32 m_uH_ok = m_t_valid & _mm512_cmpgt_epi16_mask(v_up_H, v_neghalf);
            const __m512i v_open_F  = _mm512_sub_epi16(v_up_H, c_gap_o);
            const __mmask32 m_uF_ok = _mm512_cmpgt_epi16_mask(v_up_F, v_neghalf);
            const __m512i v_ext_F   = _mm512_mask_sub_epi16(v_neginf, m_uF_ok, v_up_F, c_gap_e);
            const __mmask32 m_of_ge = _mm512_cmpge_epi16_mask(v_open_F, v_ext_F);
            const __m512i v_cur_F   = _mm512_mask_mov_epi16(v_neginf, m_uH_ok, _mm512_max_epi16(v_open_F, v_ext_F));
            const __m512i v_cur_Fm  = _mm512_maskz_mov_epi16(m_uH_ok, _mm512_mask_blend_epi16(m_of_ge, v_up_Fm, v_up_Hm));

            // Diagonal match/mismatch (from register-forwarded `b` on row `i - 1`)
            const __mmask32 m_pos_prev = _mm512_cmpgt_epi16_mask(v_prev_H_reg, v_zero);
            const __m512i v_prev_H  = _mm512_maskz_mov_epi16(m_pos_prev, v_prev_H_reg);
            __m512i v_diag_Hm       = _mm512_maskz_mov_epi16(m_pos_prev, v_prev_Hm_reg);
            v_prev_H_reg  = v_up_H;
            v_prev_Hm_reg = v_up_Hm;

            const __mmask32 m_exact = m_q_canon20 & _mm512_cmpeq_epi16_mask(v_qraw, v_traw);
            v_diag_Hm = _mm512_mask_add_epi16(v_diag_Hm, m_exact, v_diag_Hm, c_1);

            const __m512i v_te = _mm512_and_si512(v_traw, c_0x1F);
#if defined(__AVX512VBMI__)
            const __m512i v_u = _mm512_min_epu16(v_qe, v_te);
            const __m512i v_v = _mm512_max_epu16(v_qe, v_te);
            const __mmask32 m_ge12 = _mm512_cmpge_epu16_mask(v_u, c_12);
            const __m512i v_r = _mm512_mask_sub_epi16(v_u, m_ge12, c_23, v_u);
            const __m512i v_c = _mm512_mask_sub_epi16(_mm512_add_epi16(v_v, c_1), m_ge12, c_23, v_v);
            const __m512i v_idx = _mm512_or_si512(_mm512_slli_epi16(v_r, 5), v_c);
            const __m512i p01 = _mm512_permutex2var_epi8(tbl0, v_idx, tbl1);
            const __m512i p23 = _mm512_permutex2var_epi8(tbl2, v_idx, tbl3);
            const __m512i p45 = _mm512_permutex2var_epi8(tbl4, v_idx, tbl5);
            __m512i v_sc = _mm512_mask_blend_epi16(_mm512_test_epi16_mask(v_idx, c_0x80), p01, p23);
            v_sc = _mm512_mask_blend_epi16(_mm512_test_epi16_mask(v_idx, c_0x100), v_sc, p45);
            const __m512i v_sub_sc = _mm512_srai_epi16(_mm512_slli_epi16(v_sc, 8), 8);
#else
            const __m512i v_idx = _mm512_or_si512(v_q_off16, v_te);
            const __m512i idx_lo = _mm512_cvtepu16_epi32(_mm512_castsi512_si256(v_idx));
            const __m512i idx_hi = _mm512_cvtepu16_epi32(_mm512_extracti64x4_epi64(v_idx, 1));
            const __m512i sc_lo32 = _mm512_i32gather_epi32(idx_lo, btabs.flat768, 4);
            const __m512i sc_hi32 = _mm512_i32gather_epi32(idx_hi, btabs.flat768, 4);
            const __m256i sc_lo16 = _mm512_cvtsepi32_epi16(sc_lo32);
            const __m256i sc_hi16 = _mm512_cvtsepi32_epi16(sc_hi32);
            const __m512i v_sub_sc = _mm512_inserti64x4(_mm512_castsi256_si512(sc_lo16), sc_hi16, 1);
#endif
            const __m512i v_diag_sc = _mm512_add_epi16(v_prev_H, v_sub_sc);

            // Exact `(0, diag, E, F)` tie-breaking
            __m512i v_cur_H  = v_zero;
            __m512i v_cur_Hm = v_zero;
            const __mmask32 m_d = _mm512_cmpgt_epi16_mask(v_diag_sc, v_cur_H);
            v_cur_H  = _mm512_mask_mov_epi16(v_cur_H,  m_d, v_diag_sc);
            v_cur_Hm = _mm512_mask_mov_epi16(v_cur_Hm, m_d, v_diag_Hm);

            const __mmask32 m_e = _mm512_cmpgt_epi16_mask(v_cur_E, v_cur_H);
            v_cur_H  = _mm512_mask_mov_epi16(v_cur_H,  m_e, v_cur_E);
            v_cur_Hm = _mm512_mask_mov_epi16(v_cur_Hm, m_e, v_cur_Em);

            const __mmask32 m_f = _mm512_cmpgt_epi16_mask(v_cur_F, v_cur_H);
            v_cur_H  = _mm512_mask_mov_epi16(v_cur_H,  m_f, v_cur_F);
            v_cur_Hm = _mm512_mask_mov_epi16(v_cur_Hm, m_f, v_cur_Fm);

            const __m512i v_st_H  = _mm512_mask_mov_epi16(
                v_neginf, m_t_valid | m_t_zero, _mm512_maskz_mov_epi16(m_t_valid, v_cur_H));
            const __m512i v_st_Hm = _mm512_maskz_mov_epi16(m_t_valid, v_cur_Hm);

            _mm512_store_si512(&H_band[b], v_st_H);
            _mm512_store_si512(&Hm_band[b], v_st_Hm);
            _mm512_store_si512(&F_band[b], v_cur_F);
            _mm512_store_si512(&Fm_band[b], v_cur_Fm);

            v_left_H  = v_st_H;
            v_left_Hm = v_st_Hm;
            v_E       = v_cur_E;
            v_Em      = v_cur_Em;

            v_max_score = _mm512_mask_max_epi16(v_max_score, m_t_valid, v_max_score, v_cur_H);
            const __mmask32 m_pos_cur = m_t_valid & _mm512_cmpgt_epi16_mask(v_cur_H, v_zero);
            v_row_max_m = _mm512_mask_max_epi16(v_row_max_m, m_pos_cur, v_row_max_m, v_cur_Hm);
        }

        v_max_m = _mm512_max_epi16(v_max_m, v_row_max_m);

        uint32_t qual_now = static_cast<uint32_t>(_mm512_cmpge_epi16_mask(v_max_m, v_gate_m));
        if (check_esc) {
            qual_now |= static_cast<uint32_t>(_mm512_cmpge_epi16_mask(v_max_score, v_esc_sc));
        }
        qual_now &= active_mask;
        surv_mask |= qual_now;
        active_mask &= ~qual_now;

        const uint32_t done_len = static_cast<uint32_t>(_mm512_cmpge_epi16_mask(v_i, v_eff_qlen));
        active_mask &= ~done_len;

        const __m512i v_rem = _mm512_max_epi16(v_zero, _mm512_sub_epi16(v_qlen, v_i));
        const uint32_t hopeless =
            row_nonempty_mask &
            static_cast<uint32_t>(_mm512_cmplt_epi16_mask(_mm512_add_epi16(v_row_max_m, v_rem), v_min_req_m));
        active_mask &= ~hopeless;
    }

    arena.rewind(cp);
    return surv_mask;
}

// 32-Pair Inter-Sequence AVX-512BW (`epi16`) Stage-B Exact Metadata Banded Gotoh Kernel!
// Supports BOTH uniform-`bw` Stage-B packets AND heterogeneous-`bw_wide` `< 0.80` escalation packets,
// producing `100%` bit-for-bit identical `AlignPairResult`s to `banded_smith_waterman`.
inline void exec_exact_packet_avx512_32(const PacketItem* items,
                                        size_t batch_n,
                                        float min_sim,
                                        float min_cov,
                                        CoverageMode cov_mode,
                                        bool allow_escalation,
                                        bool mark_escalated,
                                        AlignPairResult* results,
                                        std::vector<PacketItem>* esc_out,
                                        ScratchArena& arena) {
    if (batch_n == 0) return;
    const auto& btabs = simd_blosum_tables();

    int32_t max_W        = 0;
    int32_t min_W        = 100000;
    int32_t max_eff_qlen = 0;
    int32_t max_u_len    = 0;

    alignas(64) int16_t qlen_arr[32] = {};
    alignas(64) int16_t eff_qlen_arr[32] = {};
    alignas(64) int16_t W_arr[32] = {};
    alignas(64) int16_t base_j_arr[32] = {};
    alignas(64) int16_t min_req_m_arr[32];
    alignas(64) int16_t i_j1_b0_arr[32];
    for (int p = 0; p < 32; ++p) {
        min_req_m_arr[p] = 32000;
        i_j1_b0_arr[p]   = -1;
    }

    for (size_t p = 0; p < batch_n; ++p) {
        const int32_t ql   = static_cast<int32_t>(items[p].qv.size());
        const int32_t tl   = static_cast<int32_t>(items[p].tv.size());
        const int32_t d    = items[p].diag;
        const int32_t bw_p = std::max<int32_t>(8, items[p].bw);
        const int32_t W_p  = 2 * bw_p + 1;
        const int32_t eff_ql = std::min<int32_t>(ql, std::max<int32_t>(0, tl + d + bw_p));

        qlen_arr[p]     = static_cast<int16_t>(ql);
        eff_qlen_arr[p] = static_cast<int16_t>(eff_ql);
        W_arr[p]        = static_cast<int16_t>(W_p);
        base_j_arr[p]   = static_cast<int16_t>(1 - d - bw_p);

        if (W_p > max_W) max_W = W_p;
        if (W_p < min_W) min_W = W_p;
        if (eff_ql > max_eff_qlen) max_eff_qlen = eff_ql;
        if (eff_ql + W_p - 1 > max_u_len) max_u_len = eff_ql + W_p - 1;

        const uint32_t req_cols =
            (cov_mode == CoverageMode::TargetShort)
                ? static_cast<uint32_t>(static_cast<float>(std::min(ql, tl)) * min_cov - 1e-3f)
                : static_cast<uint32_t>(static_cast<float>(std::max(ql, tl)) * min_cov - 1e-3f);
        const uint32_t req_m = static_cast<uint32_t>(static_cast<float>(req_cols) * min_sim - 1e-3f);
        min_req_m_arr[p] = static_cast<int16_t>(std::min<uint32_t>(32000u, req_m));

        const int64_t i_j1 = static_cast<int64_t>(d) + bw_p + 1;
        if (i_j1 >= 1 && i_j1 <= eff_ql) {
            i_j1_b0_arr[p] = static_cast<int16_t>(i_j1);
        }
    }

    if (max_eff_qlen <= 0 || max_W <= 0) {
        for (size_t p = 0; p < batch_n; ++p) {
            AlignPairResult empty{};
            empty.escalated = mark_escalated;
            results[items[p].out_idx] = empty;
        }
        return;
    }

    const bool uniform_W = (min_W == max_W);
    const size_t cp = arena.checkpoint();
    const size_t u_len = static_cast<size_t>(std::max<int32_t>(max_u_len, max_eff_qlen + max_W - 1));

    // 10 band state arrays (`H, Hm, Hc, Hqs, Hts` + `F, Fm, Fc, Fqs, Fts`) of `(max_W + 1)` ZMM vectors
    uint8_t* raw_mem = arena.allocate<uint8_t>(
        (static_cast<size_t>(max_eff_qlen) + u_len) * 32u +
        static_cast<size_t>(max_W + 1) * 10u * 64u + 256u);
    uintptr_t aligned_ptr = (reinterpret_cast<uintptr_t>(raw_mem) + 63u) & ~uintptr_t{63u};

    uint8_t* q_soa = reinterpret_cast<uint8_t*>(aligned_ptr);
    aligned_ptr += ((static_cast<size_t>(max_eff_qlen) * 32u + 63u) & ~size_t{63u});
    uint8_t* t_soa = reinterpret_cast<uint8_t*>(aligned_ptr);
    aligned_ptr += ((u_len * 32u + 63u) & ~size_t{63u});

    const size_t band_bytes = static_cast<size_t>(max_W + 1) * 64u;
    __m512i* H_band   = reinterpret_cast<__m512i*>(aligned_ptr); aligned_ptr += band_bytes;
    __m512i* Hm_band  = reinterpret_cast<__m512i*>(aligned_ptr); aligned_ptr += band_bytes;
    __m512i* Hc_band  = reinterpret_cast<__m512i*>(aligned_ptr); aligned_ptr += band_bytes;
    __m512i* Hqs_band = reinterpret_cast<__m512i*>(aligned_ptr); aligned_ptr += band_bytes;
    __m512i* Hts_band = reinterpret_cast<__m512i*>(aligned_ptr); aligned_ptr += band_bytes;
    __m512i* F_band   = reinterpret_cast<__m512i*>(aligned_ptr); aligned_ptr += band_bytes;
    __m512i* Fm_band  = reinterpret_cast<__m512i*>(aligned_ptr); aligned_ptr += band_bytes;
    __m512i* Fc_band  = reinterpret_cast<__m512i*>(aligned_ptr); aligned_ptr += band_bytes;
    __m512i* Fqs_band = reinterpret_cast<__m512i*>(aligned_ptr); aligned_ptr += band_bytes;
    __m512i* Fts_band = reinterpret_cast<__m512i*>(aligned_ptr);

    {
        const uint8_t* plut = btabs.pack256;
        std::memset(q_soa, 0xFF, static_cast<size_t>(max_eff_qlen) * 32u);
        std::memset(t_soa, 0xFF, u_len * 32u);

        for (size_t p = 0; p < batch_n; ++p) {
            const int32_t eff_ql = eff_qlen_arr[p];
            const unsigned char* qptr = reinterpret_cast<const unsigned char*>(items[p].qv.data());
            for (int32_t r = 0; r < eff_ql; ++r) {
                q_soa[static_cast<size_t>(r) * 32u + p] = plut[qptr[r]];
            }
            const int32_t tl          = static_cast<int32_t>(items[p].tv.size());
            const unsigned char* tptr = reinterpret_cast<const unsigned char*>(items[p].tv.data());
            const int32_t base_j      = base_j_arr[p];
            const int32_t u_max_p     = eff_ql + W_arr[p] - 1;
            const int32_t u_zero      = -base_j;
            if (u_zero >= 0 && u_zero < u_max_p) {
                t_soa[static_cast<size_t>(u_zero) * 32u + p] = 0x80u;
            }
            const int32_t u_lo = std::max<int32_t>(0, 1 - base_j);
            const int32_t u_hi = std::min<int32_t>(u_max_p - 1, tl - base_j);
            for (int32_t u = u_lo; u <= u_hi; ++u) {
                t_soa[static_cast<size_t>(u) * 32u + p] = plut[tptr[base_j + u - 1]];
            }
        }
    }

    const __m512i v_zero    = _mm512_setzero_si512();
    const __m512i v_neginf  = _mm512_set1_epi16(kSimdNegInf);
    const __m512i v_neghalf = _mm512_set1_epi16(kSimdNegHalf);
    const __m512i c_gap_o   = _mm512_set1_epi16(11);
    const __m512i c_gap_e   = _mm512_set1_epi16(1);
    const __m512i c_1       = _mm512_set1_epi16(1);
    const __m512i c_20      = _mm512_set1_epi16(20);
    const __m512i c_0x1F    = _mm512_set1_epi16(0x001F);
    const __m512i c_0x80    = _mm512_set1_epi16(0x0080);

    alignas(64) int16_t h0_tmp[32];
    alignas(64) int16_t ts0_tmp[32];
    for (int32_t b = 0; b < max_W; ++b) {
        for (int p = 0; p < 32; ++p) {
            if (static_cast<size_t>(p) < batch_n && b < W_arr[p]) {
                const int32_t tl   = static_cast<int32_t>(items[p].tv.size());
                const int32_t bw_p = std::max<int32_t>(8, items[p].bw);
                const int32_t j0   = b - items[p].diag - bw_p;
                if (j0 >= 0 && j0 <= tl) {
                    h0_tmp[p]  = 0;
                    ts0_tmp[p] = static_cast<int16_t>(j0);
                } else {
                    h0_tmp[p]  = kSimdNegInf;
                    ts0_tmp[p] = 0;
                }
            } else {
                h0_tmp[p]  = kSimdNegInf;
                ts0_tmp[p] = 0;
            }
        }
        const __m512i v_ts0 = _mm512_load_si512(ts0_tmp);
        _mm512_store_si512(&H_band[b],   _mm512_load_si512(h0_tmp));
        _mm512_store_si512(&Hm_band[b],  v_zero);
        _mm512_store_si512(&Hc_band[b],  v_zero);
        _mm512_store_si512(&Hqs_band[b], v_zero);
        _mm512_store_si512(&Hts_band[b], v_ts0);
        _mm512_store_si512(&F_band[b],   v_neginf);
        _mm512_store_si512(&Fm_band[b],  v_zero);
        _mm512_store_si512(&Fc_band[b],  v_zero);
        _mm512_store_si512(&Fqs_band[b], v_zero);
        _mm512_store_si512(&Fts_band[b], v_ts0);
    }
    _mm512_store_si512(&H_band[max_W],   v_neginf);
    _mm512_store_si512(&Hm_band[max_W],  v_zero);
    _mm512_store_si512(&Hc_band[max_W],  v_zero);
    _mm512_store_si512(&Hqs_band[max_W], v_zero);
    _mm512_store_si512(&Hts_band[max_W], v_zero);
    _mm512_store_si512(&F_band[max_W],   v_neginf);
    _mm512_store_si512(&Fm_band[max_W],  v_zero);
    _mm512_store_si512(&Fc_band[max_W],  v_zero);
    _mm512_store_si512(&Fqs_band[max_W], v_zero);
    _mm512_store_si512(&Fts_band[max_W], v_zero);

    const __m512i v_qlen      = _mm512_load_si512(qlen_arr);
    const __m512i v_eff_qlen  = _mm512_load_si512(eff_qlen_arr);
    const __m512i v_W_p       = _mm512_load_si512(W_arr);
    const __m512i v_base_j    = _mm512_load_si512(base_j_arr);
    const __m512i v_min_req_m = _mm512_load_si512(min_req_m_arr);
    const __m512i v_i_j1_b0   = _mm512_load_si512(i_j1_b0_arr);

#if defined(__AVX512VBMI__)
    const __m512i tbl0 = _mm512_load_si512(btabs.sym384 + 0);
    const __m512i tbl1 = _mm512_load_si512(btabs.sym384 + 64);
    const __m512i tbl2 = _mm512_load_si512(btabs.sym384 + 128);
    const __m512i tbl3 = _mm512_load_si512(btabs.sym384 + 192);
    const __m512i tbl4 = _mm512_load_si512(btabs.sym384 + 256);
    const __m512i tbl5 = _mm512_load_si512(btabs.sym384 + 320);
    const __m512i c_12    = _mm512_set1_epi16(12);
    const __m512i c_23    = _mm512_set1_epi16(23);
    const __m512i c_0x100 = _mm512_set1_epi16(0x0100);
#endif

    __m512i v_best_score = v_zero;
    __m512i v_best_qe    = v_zero;
    __m512i v_best_te    = v_zero;
    __m512i v_best_m     = v_zero;
    __m512i v_best_c     = v_zero;
    __m512i v_best_qs    = v_zero;
    __m512i v_best_ts    = v_zero;

    uint32_t active_mask = (batch_n == 32) ? 0xFFFFFFFFu : ((1u << batch_n) - 1u);

    for (int32_t i = 1; i <= max_eff_qlen && active_mask != 0u; ++i) {
        const __m512i v_i   = _mm512_set1_epi16(static_cast<int16_t>(i));
        const __m512i v_im1 = _mm512_set1_epi16(static_cast<int16_t>(i - 1));
        const __m256i q8    = _mm256_load_si256(reinterpret_cast<const __m256i*>(q_soa + static_cast<size_t>(i - 1) * 32u));
        const __m512i v_qraw = _mm512_cvtepu8_epi16(q8);
        const __m512i v_qe   = _mm512_and_si512(v_qraw, c_0x1F);
        const __mmask32 m_q_active  = static_cast<__mmask32>(active_mask) & _mm512_cmplt_epu16_mask(v_qraw, c_0x80);
        const __mmask32 m_q_canon20 = m_q_active & _mm512_cmplt_epu16_mask(v_qe, c_20);
#if !defined(__AVX512VBMI__)
        const __m512i v_q_off16 = _mm512_slli_epi16(v_qe, 5);
#endif

        const __mmask32 m_j1_b0 = m_q_active & _mm512_cmpeq_epi16_mask(v_i, v_i_j1_b0);
        __m512i v_left_H   = _mm512_mask_mov_epi16(v_neginf, m_j1_b0, v_zero);
        __m512i v_left_Hm  = v_zero;
        __m512i v_left_Hc  = v_zero;
        __m512i v_left_Hqs = v_i;
        __m512i v_left_Hts = v_zero;

        __m512i v_E   = v_neginf;
        __m512i v_Em  = v_zero;
        __m512i v_Ec  = v_zero;
        __m512i v_Eqs = v_zero;
        __m512i v_Ets = v_zero;

        __m512i v_row_max_m = v_zero;
        uint32_t row_nonempty_mask = 0u;

        // Register-forward diagonal `(H, Hm, Hc, Hqs, Hts)` across `b`!
        __m512i v_prev_H_reg   = _mm512_load_si512(&H_band[0]);
        __m512i v_prev_Hm_reg  = _mm512_load_si512(&Hm_band[0]);
        __m512i v_prev_Hc_reg  = _mm512_load_si512(&Hc_band[0]);
        __m512i v_prev_Hqs_reg = _mm512_load_si512(&Hqs_band[0]);
        __m512i v_prev_Hts_reg = _mm512_load_si512(&Hts_band[0]);

        __m512i v_j = _mm512_add_epi16(v_base_j, v_im1);
        const uint8_t* t_row_base = t_soa + static_cast<size_t>(i - 1) * 32u;

        for (int32_t b = 0; b < max_W; ++b) {
            const __m256i t8 = _mm256_load_si256(reinterpret_cast<const __m256i*>(t_row_base + static_cast<size_t>(b) * 32u));
            const __m512i v_traw = _mm512_cvtepu8_epi16(t8);
            const __mmask32 m_b_ok =
                uniform_W ? m_q_active
                          : (m_q_active & _mm512_cmplt_epi16_mask(_mm512_set1_epi16(static_cast<int16_t>(b)), v_W_p));
            const __mmask32 m_t_valid = m_b_ok & _mm512_cmplt_epu16_mask(v_traw, c_0x80);
            const __mmask32 m_t_zero  = m_b_ok & _mm512_cmpeq_epi16_mask(v_traw, c_0x80);
            row_nonempty_mask |= static_cast<uint32_t>(m_t_valid);

            // 1. Horizontal gap E
            const __mmask32 m_lH_ok = m_t_valid & _mm512_cmpgt_epi16_mask(v_left_H, v_neghalf);
            const __m512i v_open_E  = _mm512_sub_epi16(v_left_H, c_gap_o);
            const __mmask32 m_lE_ok = _mm512_cmpgt_epi16_mask(v_E, v_neghalf);
            const __m512i v_ext_E   = _mm512_mask_sub_epi16(v_neginf, m_lE_ok, v_E, c_gap_e);
            const __mmask32 m_oe_ge = _mm512_cmpge_epi16_mask(v_open_E, v_ext_E);
            const __m512i v_cur_E   = _mm512_mask_mov_epi16(v_neginf, m_lH_ok, _mm512_max_epi16(v_open_E, v_ext_E));
            const __m512i v_cur_Em  = _mm512_maskz_mov_epi16(m_lH_ok, _mm512_mask_blend_epi16(m_oe_ge, v_Em, v_left_Hm));
            const __m512i v_cur_Ec  = _mm512_maskz_add_epi16(m_lH_ok, _mm512_mask_blend_epi16(m_oe_ge, v_Ec, v_left_Hc), c_1);
            const __m512i v_cur_Eqs = _mm512_maskz_mov_epi16(m_lH_ok, _mm512_mask_blend_epi16(m_oe_ge, v_Eqs, v_left_Hqs));
            const __m512i v_cur_Ets = _mm512_maskz_mov_epi16(m_lH_ok, _mm512_mask_blend_epi16(m_oe_ge, v_Ets, v_left_Hts));

            // 2. Vertical gap F (from `b + 1` on row `i - 1`)
            const __m512i v_up_H   = _mm512_load_si512(&H_band[b + 1]);
            const __m512i v_up_Hm  = _mm512_load_si512(&Hm_band[b + 1]);
            const __m512i v_up_Hc  = _mm512_load_si512(&Hc_band[b + 1]);
            const __m512i v_up_Hqs = _mm512_load_si512(&Hqs_band[b + 1]);
            const __m512i v_up_Hts = _mm512_load_si512(&Hts_band[b + 1]);

            const __m512i v_up_F   = _mm512_load_si512(&F_band[b + 1]);
            const __m512i v_up_Fm  = _mm512_load_si512(&Fm_band[b + 1]);
            const __m512i v_up_Fc  = _mm512_load_si512(&Fc_band[b + 1]);
            const __m512i v_up_Fqs = _mm512_load_si512(&Fqs_band[b + 1]);
            const __m512i v_up_Fts = _mm512_load_si512(&Fts_band[b + 1]);

            const __mmask32 m_uH_ok = m_t_valid & _mm512_cmpgt_epi16_mask(v_up_H, v_neghalf);
            const __m512i v_open_F  = _mm512_sub_epi16(v_up_H, c_gap_o);
            const __mmask32 m_uF_ok = _mm512_cmpgt_epi16_mask(v_up_F, v_neghalf);
            const __m512i v_ext_F   = _mm512_mask_sub_epi16(v_neginf, m_uF_ok, v_up_F, c_gap_e);
            const __mmask32 m_of_ge = _mm512_cmpge_epi16_mask(v_open_F, v_ext_F);
            const __m512i v_cur_F   = _mm512_mask_mov_epi16(v_neginf, m_uH_ok, _mm512_max_epi16(v_open_F, v_ext_F));
            const __m512i v_cur_Fm  = _mm512_maskz_mov_epi16(m_uH_ok, _mm512_mask_blend_epi16(m_of_ge, v_up_Fm, v_up_Hm));
            const __m512i v_cur_Fc  = _mm512_maskz_add_epi16(m_uH_ok, _mm512_mask_blend_epi16(m_of_ge, v_up_Fc, v_up_Hc), c_1);
            const __m512i v_cur_Fqs = _mm512_maskz_mov_epi16(m_uH_ok, _mm512_mask_blend_epi16(m_of_ge, v_up_Fqs, v_up_Hqs));
            const __m512i v_cur_Fts = _mm512_maskz_mov_epi16(m_uH_ok, _mm512_mask_blend_epi16(m_of_ge, v_up_Fts, v_up_Hts));

            // 3. Diagonal match/mismatch (from register-forwarded `b` on row `i - 1`)
            const __mmask32 m_pos_prev = _mm512_cmpgt_epi16_mask(v_prev_H_reg, v_zero);
            const __m512i v_prev_H = _mm512_maskz_mov_epi16(m_pos_prev, v_prev_H_reg);
            __m512i v_diag_Hm      = _mm512_maskz_mov_epi16(m_pos_prev, v_prev_Hm_reg);
            __m512i v_diag_Hc      = _mm512_add_epi16(_mm512_maskz_mov_epi16(m_pos_prev, v_prev_Hc_reg), c_1);
            const __m512i v_diag_Hqs = _mm512_mask_blend_epi16(m_pos_prev, v_im1, v_prev_Hqs_reg);
            const __m512i v_diag_Hts = _mm512_mask_blend_epi16(m_pos_prev, _mm512_sub_epi16(v_j, c_1), v_prev_Hts_reg);

            v_prev_H_reg   = v_up_H;
            v_prev_Hm_reg  = v_up_Hm;
            v_prev_Hc_reg  = v_up_Hc;
            v_prev_Hqs_reg = v_up_Hqs;
            v_prev_Hts_reg = v_up_Hts;

            const __mmask32 m_exact = m_q_canon20 & _mm512_cmpeq_epi16_mask(v_qraw, v_traw);
            v_diag_Hm = _mm512_mask_add_epi16(v_diag_Hm, m_exact, v_diag_Hm, c_1);

            const __m512i v_te = _mm512_and_si512(v_traw, c_0x1F);
#if defined(__AVX512VBMI__)
            const __m512i v_u = _mm512_min_epu16(v_qe, v_te);
            const __m512i v_v = _mm512_max_epu16(v_qe, v_te);
            const __mmask32 m_ge12 = _mm512_cmpge_epu16_mask(v_u, c_12);
            const __m512i v_r = _mm512_mask_sub_epi16(v_u, m_ge12, c_23, v_u);
            const __m512i v_c = _mm512_mask_sub_epi16(_mm512_add_epi16(v_v, c_1), m_ge12, c_23, v_v);
            const __m512i v_idx = _mm512_or_si512(_mm512_slli_epi16(v_r, 5), v_c);
            const __m512i p01 = _mm512_permutex2var_epi8(tbl0, v_idx, tbl1);
            const __m512i p23 = _mm512_permutex2var_epi8(tbl2, v_idx, tbl3);
            const __m512i p45 = _mm512_permutex2var_epi8(tbl4, v_idx, tbl5);
            __m512i v_sc = _mm512_mask_blend_epi16(_mm512_test_epi16_mask(v_idx, c_0x80), p01, p23);
            v_sc = _mm512_mask_blend_epi16(_mm512_test_epi16_mask(v_idx, c_0x100), v_sc, p45);
            const __m512i v_sub_sc = _mm512_srai_epi16(_mm512_slli_epi16(v_sc, 8), 8);
#else
            const __m512i v_idx = _mm512_or_si512(v_q_off16, v_te);
            const __m512i idx_lo = _mm512_cvtepu16_epi32(_mm512_castsi512_si256(v_idx));
            const __m512i idx_hi = _mm512_cvtepu16_epi32(_mm512_extracti64x4_epi64(v_idx, 1));
            const __m512i sc_lo32 = _mm512_i32gather_epi32(idx_lo, btabs.flat768, 4);
            const __m512i sc_hi32 = _mm512_i32gather_epi32(idx_hi, btabs.flat768, 4);
            const __m256i sc_lo16 = _mm512_cvtsepi32_epi16(sc_lo32);
            const __m256i sc_hi16 = _mm512_cvtsepi32_epi16(sc_hi32);
            const __m512i v_sub_sc = _mm512_inserti64x4(_mm512_castsi256_si512(sc_lo16), sc_hi16, 1);
#endif
            const __m512i v_diag_sc = _mm512_add_epi16(v_prev_H, v_sub_sc);

            // 4. Exact `(0, diag, E, F)` tie-breaking
            __m512i v_cur_H   = v_zero;
            __m512i v_cur_Hm  = v_zero;
            __m512i v_cur_Hc  = v_zero;
            __m512i v_cur_Hqs = v_i;
            __m512i v_cur_Hts = v_j;

            const __mmask32 m_d = _mm512_cmpgt_epi16_mask(v_diag_sc, v_cur_H);
            v_cur_H   = _mm512_mask_mov_epi16(v_cur_H,   m_d, v_diag_sc);
            v_cur_Hm  = _mm512_mask_mov_epi16(v_cur_Hm,  m_d, v_diag_Hm);
            v_cur_Hc  = _mm512_mask_mov_epi16(v_cur_Hc,  m_d, v_diag_Hc);
            v_cur_Hqs = _mm512_mask_mov_epi16(v_cur_Hqs, m_d, v_diag_Hqs);
            v_cur_Hts = _mm512_mask_mov_epi16(v_cur_Hts, m_d, v_diag_Hts);

            const __mmask32 m_e = _mm512_cmpgt_epi16_mask(v_cur_E, v_cur_H);
            v_cur_H   = _mm512_mask_mov_epi16(v_cur_H,   m_e, v_cur_E);
            v_cur_Hm  = _mm512_mask_mov_epi16(v_cur_Hm,  m_e, v_cur_Em);
            v_cur_Hc  = _mm512_mask_mov_epi16(v_cur_Hc,  m_e, v_cur_Ec);
            v_cur_Hqs = _mm512_mask_mov_epi16(v_cur_Hqs, m_e, v_cur_Eqs);
            v_cur_Hts = _mm512_mask_mov_epi16(v_cur_Hts, m_e, v_cur_Ets);

            const __mmask32 m_f = _mm512_cmpgt_epi16_mask(v_cur_F, v_cur_H);
            v_cur_H   = _mm512_mask_mov_epi16(v_cur_H,   m_f, v_cur_F);
            v_cur_Hm  = _mm512_mask_mov_epi16(v_cur_Hm,  m_f, v_cur_Fm);
            v_cur_Hc  = _mm512_mask_mov_epi16(v_cur_Hc,  m_f, v_cur_Fc);
            v_cur_Hqs = _mm512_mask_mov_epi16(v_cur_Hqs, m_f, v_cur_Fqs);
            v_cur_Hts = _mm512_mask_mov_epi16(v_cur_Hts, m_f, v_cur_Fts);

            const __mmask32 m_st_any = m_t_valid | m_t_zero;
            const __m512i v_st_H   = _mm512_mask_mov_epi16(v_neginf, m_st_any, _mm512_maskz_mov_epi16(m_t_valid, v_cur_H));
            const __m512i v_st_Hm  = _mm512_maskz_mov_epi16(m_t_valid, v_cur_Hm);
            const __m512i v_st_Hc  = _mm512_maskz_mov_epi16(m_t_valid, v_cur_Hc);
            const __m512i v_st_Hqs = _mm512_maskz_mov_epi16(m_st_any, _mm512_mask_mov_epi16(v_i, m_t_valid, v_cur_Hqs));
            const __m512i v_st_Hts = _mm512_maskz_mov_epi16(m_t_valid, v_cur_Hts);

            _mm512_store_si512(&H_band[b],   v_st_H);
            _mm512_store_si512(&Hm_band[b],  v_st_Hm);
            _mm512_store_si512(&Hc_band[b],  v_st_Hc);
            _mm512_store_si512(&Hqs_band[b], v_st_Hqs);
            _mm512_store_si512(&Hts_band[b], v_st_Hts);
            _mm512_store_si512(&F_band[b],   v_cur_F);
            _mm512_store_si512(&Fm_band[b],  v_cur_Fm);
            _mm512_store_si512(&Fc_band[b],  v_cur_Fc);
            _mm512_store_si512(&Fqs_band[b], v_cur_Fqs);
            _mm512_store_si512(&Fts_band[b], v_cur_Fts);

            v_left_H   = v_st_H;
            v_left_Hm  = v_st_Hm;
            v_left_Hc  = v_st_Hc;
            v_left_Hqs = v_st_Hqs;
            v_left_Hts = v_st_Hts;
            v_E        = v_cur_E;
            v_Em       = v_cur_Em;
            v_Ec       = v_cur_Ec;
            v_Eqs      = v_cur_Eqs;
            v_Ets      = v_cur_Ets;

            const __mmask32 m_pos_cur = m_t_valid & _mm512_cmpgt_epi16_mask(v_cur_H, v_zero);
            v_row_max_m = _mm512_mask_max_epi16(v_row_max_m, m_pos_cur, v_row_max_m, v_cur_Hm);

            const __mmask32 m_new_best = m_t_valid & _mm512_cmpgt_epi16_mask(v_cur_H, v_best_score);
            v_best_score = _mm512_mask_mov_epi16(v_best_score, m_new_best, v_cur_H);
            v_best_qe    = _mm512_mask_mov_epi16(v_best_qe,    m_new_best, v_i);
            v_best_te    = _mm512_mask_mov_epi16(v_best_te,    m_new_best, v_j);
            v_best_m     = _mm512_mask_mov_epi16(v_best_m,     m_new_best, v_cur_Hm);
            v_best_c     = _mm512_mask_mov_epi16(v_best_c,     m_new_best, v_cur_Hc);
            v_best_qs    = _mm512_mask_mov_epi16(v_best_qs,    m_new_best, v_cur_Hqs);
            v_best_ts    = _mm512_mask_mov_epi16(v_best_ts,    m_new_best, v_cur_Hts);

            v_j = _mm512_add_epi16(v_j, c_1);
        }

        // Exact row-end early-exit parity with `banded_smith_waterman` (`banded_align.hpp` L330-L333)!
        const __m512i v_rem = _mm512_max_epi16(v_zero, _mm512_sub_epi16(v_qlen, v_i));
        const __mmask32 m_under_best = _mm512_cmplt_epi16_mask(v_best_m, v_min_req_m);
        const __mmask32 m_under_rem  = _mm512_cmplt_epi16_mask(_mm512_add_epi16(v_row_max_m, v_rem), v_min_req_m);
        const uint32_t early_break = row_nonempty_mask & static_cast<uint32_t>(m_under_best & m_under_rem);
        active_mask &= ~early_break;

        const uint32_t done_len = static_cast<uint32_t>(_mm512_cmpge_epi16_mask(v_i, v_eff_qlen));
        active_mask &= ~done_len;
    }

    alignas(64) int16_t out_sc[32], out_qe[32], out_te[32], out_m[32], out_c[32], out_qs[32], out_ts[32];
    _mm512_store_si512(out_sc, v_best_score);
    _mm512_store_si512(out_qe, v_best_qe);
    _mm512_store_si512(out_te, v_best_te);
    _mm512_store_si512(out_m,  v_best_m);
    _mm512_store_si512(out_c,  v_best_c);
    _mm512_store_si512(out_qs, v_best_qs);
    _mm512_store_si512(out_ts, v_best_ts);

    arena.rewind(cp);

    for (size_t p = 0; p < batch_n; ++p) {
        finalize_exact_lane_result(
            items[p], out_sc[p], out_qe[p], out_te[p], out_m[p], out_c[p], out_qs[p], out_ts[p],
            min_sim, min_cov, cov_mode, allow_escalation, mark_escalated, results, esc_out);
    }
}

#elif defined(__AVX2__)
inline uint32_t avx2_cmp_mask_bits_16(const __m256i& m) noexcept {
    const uint32_t raw = static_cast<uint32_t>(_mm256_movemask_epi8(m));
    uint32_t x = (raw >> 1) & 0x55555555u;
    x = (x | (x >> 1)) & 0x33333333u;
    x = (x | (x >> 2)) & 0x0F0F0F0Fu;
    x = (x | (x >> 4)) & 0x00FF00FFu;
    return (x | (x >> 8)) & 0x0000FFFFu;
}

inline __m256i avx2_bits_to_mask_16(uint32_t bits) noexcept {
    const __m256i v_bcast = _mm256_set1_epi16(static_cast<int16_t>(bits));
    const __m256i v_bit   = _mm256_setr_epi16(
        1 << 0, 1 << 1, 1 << 2, 1 << 3, 1 << 4, 1 << 5, 1 << 6, 1 << 7,
        1 << 8, 1 << 9, 1 << 10, 1 << 11, 1 << 12, 1 << 13, 1 << 14, static_cast<int16_t>(1u << 15));
    return _mm256_cmpeq_epi16(_mm256_and_si256(v_bcast, v_bit), v_bit);
}

// 16-Pair Inter-Sequence AVX2 (`epi16`) Stage-A Banded Gotoh Screen (`100%` mathematically lossless!):
inline uint32_t screen_packet_avx2_16(const PacketItem* items,
                                      size_t batch_n,
                                      int32_t bw,
                                      float min_sim,
                                      float min_cov,
                                      CoverageMode cov_mode,
                                      FailSpanMode fail_mode,
                                      ScratchArena& arena) {
    const auto& btabs = simd_blosum_tables();
    const int32_t W = 2 * bw + 1;
    const bool check_esc = (min_sim < 0.80f && bw < 96);

    int32_t max_eff_qlen = 0;
    alignas(32) int16_t qlen_arr[16] = {};
    alignas(32) int16_t eff_qlen_arr[16] = {};
    alignas(32) int16_t gate_m_arr[16];
    alignas(32) int16_t min_req_m_arr[16];
    alignas(32) int16_t esc_sc_arr[16];
    alignas(32) int16_t i_j1_b0_arr[16];
    for (int p = 0; p < 16; ++p) {
        i_j1_b0_arr[p]   = -1;
        gate_m_arr[p]    = 32000;
        min_req_m_arr[p] = 32000;
        esc_sc_arr[p]    = 32000;
    }

    for (size_t p = 0; p < batch_n; ++p) {
        const int32_t ql = static_cast<int32_t>(items[p].qv.size());
        const int32_t tl = static_cast<int32_t>(items[p].tv.size());
        const int32_t d  = items[p].diag;
        const int32_t eff_ql = std::min<int32_t>(ql, std::max<int32_t>(0, tl + d + bw));
        qlen_arr[p]     = static_cast<int16_t>(ql);
        eff_qlen_arr[p] = static_cast<int16_t>(eff_ql);
        if (eff_ql > max_eff_qlen) max_eff_qlen = eff_ql;

        uint32_t req_cols = 0;
        uint32_t req_m    = 0;
        const uint32_t gm = compute_lossless_gate_matches(
            ql, tl, min_sim, min_cov, cov_mode, fail_mode, req_cols, req_m);
        gate_m_arr[p]    = static_cast<int16_t>(std::min<uint32_t>(32000u, gm));
        min_req_m_arr[p] = static_cast<int16_t>(std::min<uint32_t>(32000u, req_m));
        esc_sc_arr[p]    = static_cast<int16_t>(std::min<int32_t>(32000, std::max<int32_t>(90, static_cast<int32_t>(req_m) * 2)));

        const int64_t i_j1 = static_cast<int64_t>(d) + bw + 1;
        if (i_j1 >= 1 && i_j1 <= eff_ql) {
            i_j1_b0_arr[p] = static_cast<int16_t>(i_j1);
        }
    }

    if (max_eff_qlen <= 0) return 0u;

    const size_t cp = arena.checkpoint();
    const size_t u_len = static_cast<size_t>(max_eff_qlen + W - 1);

    uint8_t* raw_mem = arena.allocate<uint8_t>(
        (static_cast<size_t>(max_eff_qlen) + u_len) * 16u +
        static_cast<size_t>(W + 1) * 4u * 32u + 128u);
    uintptr_t aligned_ptr = (reinterpret_cast<uintptr_t>(raw_mem) + 31u) & ~uintptr_t{31u};

    uint8_t* q_soa = reinterpret_cast<uint8_t*>(aligned_ptr);
    aligned_ptr += ((static_cast<size_t>(max_eff_qlen) * 16u + 31u) & ~size_t{31u});
    uint8_t* t_soa = reinterpret_cast<uint8_t*>(aligned_ptr);
    aligned_ptr += ((u_len * 16u + 31u) & ~size_t{31u});

    __m256i* H_band  = reinterpret_cast<__m256i*>(aligned_ptr); aligned_ptr += static_cast<size_t>(W + 1) * 32u;
    __m256i* Hm_band = reinterpret_cast<__m256i*>(aligned_ptr); aligned_ptr += static_cast<size_t>(W + 1) * 32u;
    __m256i* F_band  = reinterpret_cast<__m256i*>(aligned_ptr); aligned_ptr += static_cast<size_t>(W + 1) * 32u;
    __m256i* Fm_band = reinterpret_cast<__m256i*>(aligned_ptr);

    std::memset(q_soa, 0xFF, static_cast<size_t>(max_eff_qlen) * 16u);
    std::memset(t_soa, 0xFF, u_len * 16u);

    for (size_t p = 0; p < batch_n; ++p) {
        const int32_t eff_ql = eff_qlen_arr[p];
        const char* qptr = items[p].qv.data();
        for (int32_t r = 0; r < eff_ql; ++r) {
            q_soa[static_cast<size_t>(r) * 16u + p] =
                btabs.pack256[static_cast<unsigned char>(qptr[r])];
        }
        const int32_t tl = static_cast<int32_t>(items[p].tv.size());
        const char* tptr = items[p].tv.data();
        const int32_t base_j  = 1 - items[p].diag - bw;
        const int32_t u_max_p = eff_ql + W - 1;
        const int32_t u_zero  = -base_j;
        if (u_zero >= 0 && u_zero < u_max_p) {
            t_soa[static_cast<size_t>(u_zero) * 16u + p] = 0x80u;
        }
        const int32_t u_lo = std::max<int32_t>(0, 1 - base_j);
        const int32_t u_hi = std::min<int32_t>(u_max_p - 1, tl - base_j);
        for (int32_t u = u_lo; u <= u_hi; ++u) {
            const int32_t j = base_j + u;
            t_soa[static_cast<size_t>(u) * 16u + p] =
                btabs.pack256[static_cast<unsigned char>(tptr[j - 1])];
        }
    }

    const __m256i v_zero    = _mm256_setzero_si256();
    const __m256i v_neginf  = _mm256_set1_epi16(kSimdNegInf);
    const __m256i v_neghalf = _mm256_set1_epi16(kSimdNegHalf);
    const __m256i c_gap_o   = _mm256_set1_epi16(11);
    const __m256i c_gap_e   = _mm256_set1_epi16(1);
    const __m256i c_20      = _mm256_set1_epi16(20);
    const __m256i c_0x1F    = _mm256_set1_epi16(0x001F);
    const __m256i c_0x80    = _mm256_set1_epi16(0x0080);

    alignas(32) int16_t h0_tmp[16];
    for (int32_t b = 0; b < W; ++b) {
        for (int p = 0; p < 16; ++p) {
            if (static_cast<size_t>(p) < batch_n) {
                const int32_t tl = static_cast<int32_t>(items[p].tv.size());
                const int32_t j0 = b - items[p].diag - bw;
                h0_tmp[p] = (j0 >= 0 && j0 <= tl) ? 0 : kSimdNegInf;
            } else {
                h0_tmp[p] = kSimdNegInf;
            }
        }
        _mm256_store_si256(&H_band[b], _mm256_load_si256(reinterpret_cast<const __m256i*>(h0_tmp)));
        _mm256_store_si256(&Hm_band[b], v_zero);
        _mm256_store_si256(&F_band[b], v_neginf);
        _mm256_store_si256(&Fm_band[b], v_zero);
    }
    _mm256_store_si256(&H_band[W], v_neginf);
    _mm256_store_si256(&Hm_band[W], v_zero);
    _mm256_store_si256(&F_band[W], v_neginf);
    _mm256_store_si256(&Fm_band[W], v_zero);

    const __m256i v_qlen      = _mm256_load_si256(reinterpret_cast<const __m256i*>(qlen_arr));
    const __m256i v_eff_qlen  = _mm256_load_si256(reinterpret_cast<const __m256i*>(eff_qlen_arr));
    const __m256i v_gate_m    = _mm256_load_si256(reinterpret_cast<const __m256i*>(gate_m_arr));
    const __m256i v_min_req_m = _mm256_load_si256(reinterpret_cast<const __m256i*>(min_req_m_arr));
    const __m256i v_esc_sc    = _mm256_load_si256(reinterpret_cast<const __m256i*>(esc_sc_arr));
    const __m256i v_i_j1_b0   = _mm256_load_si256(reinterpret_cast<const __m256i*>(i_j1_b0_arr));

    __m256i v_max_score = v_zero;
    __m256i v_max_m     = v_zero;
    uint32_t active_mask = (1u << batch_n) - 1u;
    uint32_t surv_mask   = 0u;

    for (int32_t i = 1; i <= max_eff_qlen && active_mask != 0u; ++i) {
        const __m256i v_i = _mm256_set1_epi16(static_cast<int16_t>(i));
        const __m128i q8  = _mm_load_si128(reinterpret_cast<const __m128i*>(q_soa + static_cast<size_t>(i - 1) * 16u));
        const __m256i v_qraw = _mm256_cvtepu8_epi16(q8);
        const __m256i v_qe   = _mm256_and_si256(v_qraw, c_0x1F);
        const __m256i v_q_active  = _mm256_and_si256(avx2_bits_to_mask_16(active_mask), _mm256_cmpgt_epi16(c_0x80, v_qraw));
        const __m256i v_q_canon20 = _mm256_and_si256(v_q_active, _mm256_cmpgt_epi16(c_20, v_qe));
        const __m256i v_q_off16   = _mm256_slli_epi16(v_qe, 5);

        const __m256i m_j1_b0 = _mm256_and_si256(v_q_active, _mm256_cmpeq_epi16(v_i, v_i_j1_b0));
        __m256i v_left_H  = _mm256_blendv_epi8(v_neginf, v_zero, m_j1_b0);
        __m256i v_left_Hm = v_zero;
        __m256i v_E       = v_neginf;
        __m256i v_Em      = v_zero;
        __m256i v_row_max_m = v_zero;
        uint32_t row_nonempty_mask = 0u;

        __m256i v_prev_H_reg  = _mm256_load_si256(&H_band[0]);
        __m256i v_prev_Hm_reg = _mm256_load_si256(&Hm_band[0]);

        const uint8_t* t_row_base = t_soa + static_cast<size_t>(i - 1) * 16u;
        for (int32_t b = 0; b < W; ++b) {
            const __m128i t8 = _mm_load_si128(reinterpret_cast<const __m128i*>(t_row_base + static_cast<size_t>(b) * 16u));
            const __m256i v_traw = _mm256_cvtepu8_epi16(t8);
            const __m256i m_t_valid = _mm256_and_si256(v_q_active, _mm256_cmpgt_epi16(c_0x80, v_traw));
            const __m256i m_t_zero  = _mm256_and_si256(v_q_active, _mm256_cmpeq_epi16(v_traw, c_0x80));
            row_nonempty_mask |= avx2_cmp_mask_bits_16(m_t_valid);

            const __m256i m_lH_ok  = _mm256_and_si256(m_t_valid, _mm256_cmpgt_epi16(v_left_H, v_neghalf));
            const __m256i v_open_E = _mm256_sub_epi16(v_left_H, c_gap_o);
            const __m256i m_lE_ok  = _mm256_cmpgt_epi16(v_E, v_neghalf);
            const __m256i v_ext_E  = _mm256_blendv_epi8(v_neginf, _mm256_sub_epi16(v_E, c_gap_e), m_lE_ok);
            const __m256i m_oe_gt  = _mm256_cmpgt_epi16(v_ext_E, v_open_E);
            const __m256i v_cur_E  = _mm256_blendv_epi8(v_neginf, _mm256_max_epi16(v_open_E, v_ext_E), m_lH_ok);
            const __m256i v_cur_Em = _mm256_and_si256(m_lH_ok, _mm256_blendv_epi8(v_left_Hm, v_Em, m_oe_gt));

            const __m256i v_up_H   = _mm256_load_si256(&H_band[b + 1]);
            const __m256i v_up_Hm  = _mm256_load_si256(&Hm_band[b + 1]);
            const __m256i v_up_F   = _mm256_load_si256(&F_band[b + 1]);
            const __m256i v_up_Fm  = _mm256_load_si256(&Fm_band[b + 1]);
            const __m256i m_uH_ok  = _mm256_and_si256(m_t_valid, _mm256_cmpgt_epi16(v_up_H, v_neghalf));
            const __m256i v_open_F = _mm256_sub_epi16(v_up_H, c_gap_o);
            const __m256i m_uF_ok  = _mm256_cmpgt_epi16(v_up_F, v_neghalf);
            const __m256i v_ext_F  = _mm256_blendv_epi8(v_neginf, _mm256_sub_epi16(v_up_F, c_gap_e), m_uF_ok);
            const __m256i m_of_gt  = _mm256_cmpgt_epi16(v_ext_F, v_open_F);
            const __m256i v_cur_F  = _mm256_blendv_epi8(v_neginf, _mm256_max_epi16(v_open_F, v_ext_F), m_uH_ok);
            const __m256i v_cur_Fm = _mm256_and_si256(m_uH_ok, _mm256_blendv_epi8(v_up_Hm, v_up_Fm, m_of_gt));

            const __m256i m_pos_prev = _mm256_cmpgt_epi16(v_prev_H_reg, v_zero);
            const __m256i v_prev_H   = _mm256_and_si256(m_pos_prev, v_prev_H_reg);
            __m256i v_diag_Hm        = _mm256_and_si256(m_pos_prev, v_prev_Hm_reg);
            v_prev_H_reg  = v_up_H;
            v_prev_Hm_reg = v_up_Hm;

            const __m256i m_exact = _mm256_and_si256(v_q_canon20, _mm256_cmpeq_epi16(v_qraw, v_traw));
            v_diag_Hm = _mm256_sub_epi16(v_diag_Hm, m_exact);

            const __m256i v_te    = _mm256_and_si256(v_traw, c_0x1F);
            const __m256i v_idx   = _mm256_or_si256(v_q_off16, v_te);
            const __m256i sc_lo32 = _mm256_i32gather_epi32(btabs.flat768, _mm256_cvtepu16_epi32(_mm256_castsi256_si128(v_idx)), 4);
            const __m256i sc_hi32 = _mm256_i32gather_epi32(btabs.flat768, _mm256_cvtepu16_epi32(_mm256_extracti128_si256(v_idx, 1)), 4);
            const __m256i v_sub_sc  = _mm256_permute4x64_epi64(_mm256_packs_epi32(sc_lo32, sc_hi32), 0xD8);
            const __m256i v_diag_sc = _mm256_add_epi16(v_prev_H, v_sub_sc);

            __m256i v_cur_H  = v_zero;
            __m256i v_cur_Hm = v_zero;
            const __m256i m_d = _mm256_cmpgt_epi16(v_diag_sc, v_cur_H);
            v_cur_H  = _mm256_blendv_epi8(v_cur_H,  v_diag_sc, m_d);
            v_cur_Hm = _mm256_blendv_epi8(v_cur_Hm, v_diag_Hm, m_d);

            const __m256i m_e = _mm256_cmpgt_epi16(v_cur_E, v_cur_H);
            v_cur_H  = _mm256_blendv_epi8(v_cur_H,  v_cur_E,  m_e);
            v_cur_Hm = _mm256_blendv_epi8(v_cur_Hm, v_cur_Em, m_e);

            const __m256i m_f = _mm256_cmpgt_epi16(v_cur_F, v_cur_H);
            v_cur_H  = _mm256_blendv_epi8(v_cur_H,  v_cur_F,  m_f);
            v_cur_Hm = _mm256_blendv_epi8(v_cur_Hm, v_cur_Fm, m_f);

            const __m256i v_st_H = _mm256_blendv_epi8(
                v_neginf, _mm256_and_si256(m_t_valid, v_cur_H), _mm256_or_si256(m_t_valid, m_t_zero));
            const __m256i v_st_Hm = _mm256_and_si256(m_t_valid, v_cur_Hm);

            _mm256_store_si256(&H_band[b], v_st_H);
            _mm256_store_si256(&Hm_band[b], v_st_Hm);
            _mm256_store_si256(&F_band[b], v_cur_F);
            _mm256_store_si256(&Fm_band[b], v_cur_Fm);

            v_left_H  = v_st_H;
            v_left_Hm = v_st_Hm;
            v_E       = v_cur_E;
            v_Em      = v_cur_Em;

            v_max_score = _mm256_blendv_epi8(v_max_score, _mm256_max_epi16(v_max_score, v_cur_H), m_t_valid);
            const __m256i m_pos_cur = _mm256_and_si256(m_t_valid, _mm256_cmpgt_epi16(v_cur_H, v_zero));
            v_row_max_m = _mm256_blendv_epi8(v_row_max_m, _mm256_max_epi16(v_row_max_m, v_cur_Hm), m_pos_cur);
        }

        v_max_m = _mm256_max_epi16(v_max_m, v_row_max_m);

        uint32_t qual_now = (~avx2_cmp_mask_bits_16(_mm256_cmpgt_epi16(v_gate_m, v_max_m))) & 0xFFFFu;
        if (check_esc) {
            qual_now |= (~avx2_cmp_mask_bits_16(_mm256_cmpgt_epi16(v_esc_sc, v_max_score))) & 0xFFFFu;
        }
        qual_now &= active_mask;
        surv_mask |= qual_now;
        active_mask &= ~qual_now;

        const uint32_t done_len = (~avx2_cmp_mask_bits_16(_mm256_cmpgt_epi16(v_eff_qlen, v_i))) & 0xFFFFu;
        active_mask &= ~done_len;

        const __m256i v_rem = _mm256_max_epi16(v_zero, _mm256_sub_epi16(v_qlen, v_i));
        const uint32_t hopeless =
            row_nonempty_mask & avx2_cmp_mask_bits_16(_mm256_cmpgt_epi16(v_min_req_m, _mm256_add_epi16(v_row_max_m, v_rem)));
        active_mask &= ~hopeless;
    }

    arena.rewind(cp);
    return surv_mask;
}

// 16-Pair Inter-Sequence AVX2 (`epi16`) Stage-B Exact Metadata Banded Gotoh Kernel!
inline void exec_exact_packet_avx2_16(const PacketItem* items,
                                      size_t batch_n,
                                      float min_sim,
                                      float min_cov,
                                      CoverageMode cov_mode,
                                      bool allow_escalation,
                                      bool mark_escalated,
                                      AlignPairResult* results,
                                      std::vector<PacketItem>* esc_out,
                                      ScratchArena& arena) {
    if (batch_n == 0) return;
    const auto& btabs = simd_blosum_tables();

    int32_t max_W        = 0;
    int32_t min_W        = 100000;
    int32_t max_eff_qlen = 0;
    int32_t max_u_len    = 0;

    alignas(32) int16_t qlen_arr[16] = {};
    alignas(32) int16_t eff_qlen_arr[16] = {};
    alignas(32) int16_t W_arr[16] = {};
    alignas(32) int16_t base_j_arr[16] = {};
    alignas(32) int16_t min_req_m_arr[16];
    alignas(32) int16_t i_j1_b0_arr[16];
    for (int p = 0; p < 16; ++p) {
        min_req_m_arr[p] = 32000;
        i_j1_b0_arr[p]   = -1;
    }

    for (size_t p = 0; p < batch_n; ++p) {
        const int32_t ql   = static_cast<int32_t>(items[p].qv.size());
        const int32_t tl   = static_cast<int32_t>(items[p].tv.size());
        const int32_t d    = items[p].diag;
        const int32_t bw_p = std::max<int32_t>(8, items[p].bw);
        const int32_t W_p  = 2 * bw_p + 1;
        const int32_t eff_ql = std::min<int32_t>(ql, std::max<int32_t>(0, tl + d + bw_p));

        qlen_arr[p]     = static_cast<int16_t>(ql);
        eff_qlen_arr[p] = static_cast<int16_t>(eff_ql);
        W_arr[p]        = static_cast<int16_t>(W_p);
        base_j_arr[p]   = static_cast<int16_t>(1 - d - bw_p);

        if (W_p > max_W) max_W = W_p;
        if (W_p < min_W) min_W = W_p;
        if (eff_ql > max_eff_qlen) max_eff_qlen = eff_ql;
        if (eff_ql + W_p - 1 > max_u_len) max_u_len = eff_ql + W_p - 1;

        const uint32_t req_cols =
            (cov_mode == CoverageMode::TargetShort)
                ? static_cast<uint32_t>(static_cast<float>(std::min(ql, tl)) * min_cov - 1e-3f)
                : static_cast<uint32_t>(static_cast<float>(std::max(ql, tl)) * min_cov - 1e-3f);
        const uint32_t req_m = static_cast<uint32_t>(static_cast<float>(req_cols) * min_sim - 1e-3f);
        min_req_m_arr[p] = static_cast<int16_t>(std::min<uint32_t>(32000u, req_m));

        const int64_t i_j1 = static_cast<int64_t>(d) + bw_p + 1;
        if (i_j1 >= 1 && i_j1 <= eff_ql) {
            i_j1_b0_arr[p] = static_cast<int16_t>(i_j1);
        }
    }

    if (max_eff_qlen <= 0 || max_W <= 0) {
        for (size_t p = 0; p < batch_n; ++p) {
            AlignPairResult empty{};
            empty.escalated = mark_escalated;
            results[items[p].out_idx] = empty;
        }
        return;
    }

    const bool uniform_W = (min_W == max_W);
    const size_t cp = arena.checkpoint();
    const size_t u_len = static_cast<size_t>(std::max<int32_t>(max_u_len, max_eff_qlen + max_W - 1));

    uint8_t* raw_mem = arena.allocate<uint8_t>(
        (static_cast<size_t>(max_eff_qlen) + u_len) * 16u +
        static_cast<size_t>(max_W + 1) * 10u * 32u + 128u);
    uintptr_t aligned_ptr = (reinterpret_cast<uintptr_t>(raw_mem) + 31u) & ~uintptr_t{31u};

    uint8_t* q_soa = reinterpret_cast<uint8_t*>(aligned_ptr);
    aligned_ptr += ((static_cast<size_t>(max_eff_qlen) * 16u + 31u) & ~size_t{31u});
    uint8_t* t_soa = reinterpret_cast<uint8_t*>(aligned_ptr);
    aligned_ptr += ((u_len * 16u + 31u) & ~size_t{31u});

    const size_t band_bytes = static_cast<size_t>(max_W + 1) * 32u;
    __m256i* H_band   = reinterpret_cast<__m256i*>(aligned_ptr); aligned_ptr += band_bytes;
    __m256i* Hm_band  = reinterpret_cast<__m256i*>(aligned_ptr); aligned_ptr += band_bytes;
    __m256i* Hc_band  = reinterpret_cast<__m256i*>(aligned_ptr); aligned_ptr += band_bytes;
    __m256i* Hqs_band = reinterpret_cast<__m256i*>(aligned_ptr); aligned_ptr += band_bytes;
    __m256i* Hts_band = reinterpret_cast<__m256i*>(aligned_ptr); aligned_ptr += band_bytes;
    __m256i* F_band   = reinterpret_cast<__m256i*>(aligned_ptr); aligned_ptr += band_bytes;
    __m256i* Fm_band  = reinterpret_cast<__m256i*>(aligned_ptr); aligned_ptr += band_bytes;
    __m256i* Fc_band  = reinterpret_cast<__m256i*>(aligned_ptr); aligned_ptr += band_bytes;
    __m256i* Fqs_band = reinterpret_cast<__m256i*>(aligned_ptr); aligned_ptr += band_bytes;
    __m256i* Fts_band = reinterpret_cast<__m256i*>(aligned_ptr);

    std::memset(q_soa, 0xFF, static_cast<size_t>(max_eff_qlen) * 16u);
    std::memset(t_soa, 0xFF, u_len * 16u);

    for (size_t p = 0; p < batch_n; ++p) {
        const int32_t eff_ql = eff_qlen_arr[p];
        const char* qptr = items[p].qv.data();
        for (int32_t r = 0; r < eff_ql; ++r) {
            q_soa[static_cast<size_t>(r) * 16u + p] =
                btabs.pack256[static_cast<unsigned char>(qptr[r])];
        }
        const int32_t tl      = static_cast<int32_t>(items[p].tv.size());
        const char* tptr      = items[p].tv.data();
        const int32_t base_j  = base_j_arr[p];
        const int32_t u_max_p = eff_ql + W_arr[p] - 1;
        const int32_t u_zero  = -base_j;
        if (u_zero >= 0 && u_zero < u_max_p) {
            t_soa[static_cast<size_t>(u_zero) * 16u + p] = 0x80u;
        }
        const int32_t u_lo = std::max<int32_t>(0, 1 - base_j);
        const int32_t u_hi = std::min<int32_t>(u_max_p - 1, tl - base_j);
        for (int32_t u = u_lo; u <= u_hi; ++u) {
            const int32_t j = base_j + u;
            t_soa[static_cast<size_t>(u) * 16u + p] =
                btabs.pack256[static_cast<unsigned char>(tptr[j - 1])];
        }
    }

    const __m256i v_zero    = _mm256_setzero_si256();
    const __m256i v_neginf  = _mm256_set1_epi16(kSimdNegInf);
    const __m256i v_neghalf = _mm256_set1_epi16(kSimdNegHalf);
    const __m256i c_gap_o   = _mm256_set1_epi16(11);
    const __m256i c_gap_e   = _mm256_set1_epi16(1);
    const __m256i c_1       = _mm256_set1_epi16(1);
    const __m256i c_20      = _mm256_set1_epi16(20);
    const __m256i c_0x1F    = _mm256_set1_epi16(0x001F);
    const __m256i c_0x80    = _mm256_set1_epi16(0x0080);

    alignas(32) int16_t h0_tmp[16];
    alignas(32) int16_t ts0_tmp[16];
    for (int32_t b = 0; b < max_W; ++b) {
        for (int p = 0; p < 16; ++p) {
            if (static_cast<size_t>(p) < batch_n && b < W_arr[p]) {
                const int32_t tl   = static_cast<int32_t>(items[p].tv.size());
                const int32_t bw_p = std::max<int32_t>(8, items[p].bw);
                const int32_t j0   = b - items[p].diag - bw_p;
                if (j0 >= 0 && j0 <= tl) {
                    h0_tmp[p]  = 0;
                    ts0_tmp[p] = static_cast<int16_t>(j0);
                } else {
                    h0_tmp[p]  = kSimdNegInf;
                    ts0_tmp[p] = 0;
                }
            } else {
                h0_tmp[p]  = kSimdNegInf;
                ts0_tmp[p] = 0;
            }
        }
        const __m256i v_ts0 = _mm256_load_si256(reinterpret_cast<const __m256i*>(ts0_tmp));
        _mm256_store_si256(&H_band[b],   _mm256_load_si256(reinterpret_cast<const __m256i*>(h0_tmp)));
        _mm256_store_si256(&Hm_band[b],  v_zero);
        _mm256_store_si256(&Hc_band[b],  v_zero);
        _mm256_store_si256(&Hqs_band[b], v_zero);
        _mm256_store_si256(&Hts_band[b], v_ts0);
        _mm256_store_si256(&F_band[b],   v_neginf);
        _mm256_store_si256(&Fm_band[b],  v_zero);
        _mm256_store_si256(&Fc_band[b],  v_zero);
        _mm256_store_si256(&Fqs_band[b], v_zero);
        _mm256_store_si256(&Fts_band[b], v_ts0);
    }
    _mm256_store_si256(&H_band[max_W],   v_neginf);
    _mm256_store_si256(&Hm_band[max_W],  v_zero);
    _mm256_store_si256(&Hc_band[max_W],  v_zero);
    _mm256_store_si256(&Hqs_band[max_W], v_zero);
    _mm256_store_si256(&Hts_band[max_W], v_zero);
    _mm256_store_si256(&F_band[max_W],   v_neginf);
    _mm256_store_si256(&Fm_band[max_W],  v_zero);
    _mm256_store_si256(&Fc_band[max_W],  v_zero);
    _mm256_store_si256(&Fqs_band[max_W], v_zero);
    _mm256_store_si256(&Fts_band[max_W], v_zero);

    const __m256i v_qlen      = _mm256_load_si256(reinterpret_cast<const __m256i*>(qlen_arr));
    const __m256i v_eff_qlen  = _mm256_load_si256(reinterpret_cast<const __m256i*>(eff_qlen_arr));
    const __m256i v_W_p       = _mm256_load_si256(reinterpret_cast<const __m256i*>(W_arr));
    const __m256i v_base_j    = _mm256_load_si256(reinterpret_cast<const __m256i*>(base_j_arr));
    const __m256i v_min_req_m = _mm256_load_si256(reinterpret_cast<const __m256i*>(min_req_m_arr));
    const __m256i v_i_j1_b0   = _mm256_load_si256(reinterpret_cast<const __m256i*>(i_j1_b0_arr));

    __m256i v_best_score = v_zero;
    __m256i v_best_qe    = v_zero;
    __m256i v_best_te    = v_zero;
    __m256i v_best_m     = v_zero;
    __m256i v_best_c     = v_zero;
    __m256i v_best_qs    = v_zero;
    __m256i v_best_ts    = v_zero;

    uint32_t active_mask = (1u << batch_n) - 1u;

    for (int32_t i = 1; i <= max_eff_qlen && active_mask != 0u; ++i) {
        const __m256i v_i   = _mm256_set1_epi16(static_cast<int16_t>(i));
        const __m256i v_im1 = _mm256_set1_epi16(static_cast<int16_t>(i - 1));
        const __m128i q8    = _mm_load_si128(reinterpret_cast<const __m128i*>(q_soa + static_cast<size_t>(i - 1) * 16u));
        const __m256i v_qraw = _mm256_cvtepu8_epi16(q8);
        const __m256i v_qe   = _mm256_and_si256(v_qraw, c_0x1F);
        const __m256i v_q_active  = _mm256_and_si256(avx2_bits_to_mask_16(active_mask), _mm256_cmpgt_epi16(c_0x80, v_qraw));
        const __m256i v_q_canon20 = _mm256_and_si256(v_q_active, _mm256_cmpgt_epi16(c_20, v_qe));
        const __m256i v_q_off16   = _mm256_slli_epi16(v_qe, 5);

        const __m256i m_j1_b0 = _mm256_and_si256(v_q_active, _mm256_cmpeq_epi16(v_i, v_i_j1_b0));
        __m256i v_left_H   = _mm256_blendv_epi8(v_neginf, v_zero, m_j1_b0);
        __m256i v_left_Hm  = v_zero;
        __m256i v_left_Hc  = v_zero;
        __m256i v_left_Hqs = v_i;
        __m256i v_left_Hts = v_zero;

        __m256i v_E   = v_neginf;
        __m256i v_Em  = v_zero;
        __m256i v_Ec  = v_zero;
        __m256i v_Eqs = v_zero;
        __m256i v_Ets = v_zero;

        __m256i v_row_max_m = v_zero;
        uint32_t row_nonempty_mask = 0u;

        __m256i v_prev_H_reg   = _mm256_load_si256(&H_band[0]);
        __m256i v_prev_Hm_reg  = _mm256_load_si256(&Hm_band[0]);
        __m256i v_prev_Hc_reg  = _mm256_load_si256(&Hc_band[0]);
        __m256i v_prev_Hqs_reg = _mm256_load_si256(&Hqs_band[0]);
        __m256i v_prev_Hts_reg = _mm256_load_si256(&Hts_band[0]);

        __m256i v_j = _mm256_add_epi16(v_base_j, v_im1);
        const uint8_t* t_row_base = t_soa + static_cast<size_t>(i - 1) * 16u;

        for (int32_t b = 0; b < max_W; ++b) {
            const __m128i t8 = _mm_load_si128(reinterpret_cast<const __m128i*>(t_row_base + static_cast<size_t>(b) * 16u));
            const __m256i v_traw = _mm256_cvtepu8_epi16(t8);
            const __m256i m_b_ok =
                uniform_W ? v_q_active
                          : _mm256_and_si256(v_q_active, _mm256_cmpgt_epi16(v_W_p, _mm256_set1_epi16(static_cast<int16_t>(b))));
            const __m256i m_t_valid = _mm256_and_si256(m_b_ok, _mm256_cmpgt_epi16(c_0x80, v_traw));
            const __m256i m_t_zero  = _mm256_and_si256(m_b_ok, _mm256_cmpeq_epi16(v_traw, c_0x80));
            row_nonempty_mask |= avx2_cmp_mask_bits_16(m_t_valid);

            const __m256i m_lH_ok   = _mm256_and_si256(m_t_valid, _mm256_cmpgt_epi16(v_left_H, v_neghalf));
            const __m256i v_open_E  = _mm256_sub_epi16(v_left_H, c_gap_o);
            const __m256i m_lE_ok   = _mm256_cmpgt_epi16(v_E, v_neghalf);
            const __m256i v_ext_E   = _mm256_blendv_epi8(v_neginf, _mm256_sub_epi16(v_E, c_gap_e), m_lE_ok);
            const __m256i m_oe_gt   = _mm256_cmpgt_epi16(v_ext_E, v_open_E);
            const __m256i v_cur_E   = _mm256_blendv_epi8(v_neginf, _mm256_max_epi16(v_open_E, v_ext_E), m_lH_ok);
            const __m256i v_cur_Em  = _mm256_and_si256(m_lH_ok, _mm256_blendv_epi8(v_left_Hm, v_Em, m_oe_gt));
            const __m256i v_cur_Ec  = _mm256_and_si256(m_lH_ok, _mm256_add_epi16(_mm256_blendv_epi8(v_left_Hc, v_Ec, m_oe_gt), c_1));
            const __m256i v_cur_Eqs = _mm256_and_si256(m_lH_ok, _mm256_blendv_epi8(v_left_Hqs, v_Eqs, m_oe_gt));
            const __m256i v_cur_Ets = _mm256_and_si256(m_lH_ok, _mm256_blendv_epi8(v_left_Hts, v_Ets, m_oe_gt));

            const __m256i v_up_H   = _mm256_load_si256(&H_band[b + 1]);
            const __m256i v_up_Hm  = _mm256_load_si256(&Hm_band[b + 1]);
            const __m256i v_up_Hc  = _mm256_load_si256(&Hc_band[b + 1]);
            const __m256i v_up_Hqs = _mm256_load_si256(&Hqs_band[b + 1]);
            const __m256i v_up_Hts = _mm256_load_si256(&Hts_band[b + 1]);

            const __m256i v_up_F   = _mm256_load_si256(&F_band[b + 1]);
            const __m256i v_up_Fm  = _mm256_load_si256(&Fm_band[b + 1]);
            const __m256i v_up_Fc  = _mm256_load_si256(&Fc_band[b + 1]);
            const __m256i v_up_Fqs = _mm256_load_si256(&Fqs_band[b + 1]);
            const __m256i v_up_Fts = _mm256_load_si256(&Fts_band[b + 1]);

            const __m256i m_uH_ok   = _mm256_and_si256(m_t_valid, _mm256_cmpgt_epi16(v_up_H, v_neghalf));
            const __m256i v_open_F  = _mm256_sub_epi16(v_up_H, c_gap_o);
            const __m256i m_uF_ok   = _mm256_cmpgt_epi16(v_up_F, v_neghalf);
            const __m256i v_ext_F   = _mm256_blendv_epi8(v_neginf, _mm256_sub_epi16(v_up_F, c_gap_e), m_uF_ok);
            const __m256i m_of_gt   = _mm256_cmpgt_epi16(v_ext_F, v_open_F);
            const __m256i v_cur_F   = _mm256_blendv_epi8(v_neginf, _mm256_max_epi16(v_open_F, v_ext_F), m_uH_ok);
            const __m256i v_cur_Fm  = _mm256_and_si256(m_uH_ok, _mm256_blendv_epi8(v_up_Hm, v_up_Fm, m_of_gt));
            const __m256i v_cur_Fc  = _mm256_and_si256(m_uH_ok, _mm256_add_epi16(_mm256_blendv_epi8(v_up_Hc, v_up_Fc, m_of_gt), c_1));
            const __m256i v_cur_Fqs = _mm256_and_si256(m_uH_ok, _mm256_blendv_epi8(v_up_Hqs, v_up_Fqs, m_of_gt));
            const __m256i v_cur_Fts = _mm256_and_si256(m_uH_ok, _mm256_blendv_epi8(v_up_Hts, v_up_Fts, m_of_gt));

            const __m256i m_pos_prev = _mm256_cmpgt_epi16(v_prev_H_reg, v_zero);
            const __m256i v_prev_H   = _mm256_and_si256(m_pos_prev, v_prev_H_reg);
            __m256i v_diag_Hm        = _mm256_and_si256(m_pos_prev, v_prev_Hm_reg);
            const __m256i v_diag_Hc  = _mm256_add_epi16(_mm256_and_si256(m_pos_prev, v_prev_Hc_reg), c_1);
            const __m256i v_diag_Hqs = _mm256_blendv_epi8(v_im1, v_prev_Hqs_reg, m_pos_prev);
            const __m256i v_diag_Hts = _mm256_blendv_epi8(_mm256_sub_epi16(v_j, c_1), v_prev_Hts_reg, m_pos_prev);

            v_prev_H_reg   = v_up_H;
            v_prev_Hm_reg  = v_up_Hm;
            v_prev_Hc_reg  = v_up_Hc;
            v_prev_Hqs_reg = v_up_Hqs;
            v_prev_Hts_reg = v_up_Hts;

            const __m256i m_exact = _mm256_and_si256(v_q_canon20, _mm256_cmpeq_epi16(v_qraw, v_traw));
            v_diag_Hm = _mm256_sub_epi16(v_diag_Hm, m_exact);

            const __m256i v_te    = _mm256_and_si256(v_traw, c_0x1F);
            const __m256i v_idx   = _mm256_or_si256(v_q_off16, v_te);
            const __m256i sc_lo32 = _mm256_i32gather_epi32(btabs.flat768, _mm256_cvtepu16_epi32(_mm256_castsi256_si128(v_idx)), 4);
            const __m256i sc_hi32 = _mm256_i32gather_epi32(btabs.flat768, _mm256_cvtepu16_epi32(_mm256_extracti128_si256(v_idx, 1)), 4);
            const __m256i v_sub_sc  = _mm256_permute4x64_epi64(_mm256_packs_epi32(sc_lo32, sc_hi32), 0xD8);
            const __m256i v_diag_sc = _mm256_add_epi16(v_prev_H, v_sub_sc);

            __m256i v_cur_H   = v_zero;
            __m256i v_cur_Hm  = v_zero;
            __m256i v_cur_Hc  = v_zero;
            __m256i v_cur_Hqs = v_i;
            __m256i v_cur_Hts = v_j;

            const __m256i m_d = _mm256_cmpgt_epi16(v_diag_sc, v_cur_H);
            v_cur_H   = _mm256_blendv_epi8(v_cur_H,   v_diag_sc,  m_d);
            v_cur_Hm  = _mm256_blendv_epi8(v_cur_Hm,  v_diag_Hm,  m_d);
            v_cur_Hc  = _mm256_blendv_epi8(v_cur_Hc,  v_diag_Hc,  m_d);
            v_cur_Hqs = _mm256_blendv_epi8(v_cur_Hqs, v_diag_Hqs, m_d);
            v_cur_Hts = _mm256_blendv_epi8(v_cur_Hts, v_diag_Hts, m_d);

            const __m256i m_e = _mm256_cmpgt_epi16(v_cur_E, v_cur_H);
            v_cur_H   = _mm256_blendv_epi8(v_cur_H,   v_cur_E,   m_e);
            v_cur_Hm  = _mm256_blendv_epi8(v_cur_Hm,  v_cur_Em,  m_e);
            v_cur_Hc  = _mm256_blendv_epi8(v_cur_Hc,  v_cur_Ec,  m_e);
            v_cur_Hqs = _mm256_blendv_epi8(v_cur_Hqs, v_cur_Eqs, m_e);
            v_cur_Hts = _mm256_blendv_epi8(v_cur_Hts, v_cur_Ets, m_e);

            const __m256i m_f = _mm256_cmpgt_epi16(v_cur_F, v_cur_H);
            v_cur_H   = _mm256_blendv_epi8(v_cur_H,   v_cur_F,   m_f);
            v_cur_Hm  = _mm256_blendv_epi8(v_cur_Hm,  v_cur_Fm,  m_f);
            v_cur_Hc  = _mm256_blendv_epi8(v_cur_Hc,  v_cur_Fc,  m_f);
            v_cur_Hqs = _mm256_blendv_epi8(v_cur_Hqs, v_cur_Fqs, m_f);
            v_cur_Hts = _mm256_blendv_epi8(v_cur_Hts, v_cur_Fts, m_f);

            const __m256i m_st_any = _mm256_or_si256(m_t_valid, m_t_zero);
            const __m256i v_st_H   = _mm256_blendv_epi8(v_neginf, _mm256_and_si256(m_t_valid, v_cur_H), m_st_any);
            const __m256i v_st_Hm  = _mm256_and_si256(m_t_valid, v_cur_Hm);
            const __m256i v_st_Hc  = _mm256_and_si256(m_t_valid, v_cur_Hc);
            const __m256i v_st_Hqs = _mm256_and_si256(m_st_any, _mm256_blendv_epi8(v_i, v_cur_Hqs, m_t_valid));
            const __m256i v_st_Hts = _mm256_and_si256(m_t_valid, v_cur_Hts);

            _mm256_store_si256(&H_band[b],   v_st_H);
            _mm256_store_si256(&Hm_band[b],  v_st_Hm);
            _mm256_store_si256(&Hc_band[b],  v_st_Hc);
            _mm256_store_si256(&Hqs_band[b], v_st_Hqs);
            _mm256_store_si256(&Hts_band[b], v_st_Hts);
            _mm256_store_si256(&F_band[b],   v_cur_F);
            _mm256_store_si256(&Fm_band[b],  v_cur_Fm);
            _mm256_store_si256(&Fc_band[b],  v_cur_Fc);
            _mm256_store_si256(&Fqs_band[b], v_cur_Fqs);
            _mm256_store_si256(&Fts_band[b], v_cur_Fts);

            v_left_H   = v_st_H;
            v_left_Hm  = v_st_Hm;
            v_left_Hc  = v_st_Hc;
            v_left_Hqs = v_st_Hqs;
            v_left_Hts = v_st_Hts;
            v_E        = v_cur_E;
            v_Em       = v_cur_Em;
            v_Ec       = v_cur_Ec;
            v_Eqs      = v_cur_Eqs;
            v_Ets      = v_cur_Ets;

            const __m256i m_pos_cur = _mm256_and_si256(m_t_valid, _mm256_cmpgt_epi16(v_cur_H, v_zero));
            v_row_max_m = _mm256_blendv_epi8(v_row_max_m, _mm256_max_epi16(v_row_max_m, v_cur_Hm), m_pos_cur);

            const __m256i m_new_best = _mm256_and_si256(m_t_valid, _mm256_cmpgt_epi16(v_cur_H, v_best_score));
            v_best_score = _mm256_blendv_epi8(v_best_score, v_cur_H,   m_new_best);
            v_best_qe    = _mm256_blendv_epi8(v_best_qe,    v_i,       m_new_best);
            v_best_te    = _mm256_blendv_epi8(v_best_te,    v_j,       m_new_best);
            v_best_m     = _mm256_blendv_epi8(v_best_m,     v_cur_Hm,  m_new_best);
            v_best_c     = _mm256_blendv_epi8(v_best_c,     v_cur_Hc,  m_new_best);
            v_best_qs    = _mm256_blendv_epi8(v_best_qs,    v_cur_Hqs, m_new_best);
            v_best_ts    = _mm256_blendv_epi8(v_best_ts,    v_cur_Hts, m_new_best);

            v_j = _mm256_add_epi16(v_j, c_1);
        }

        const __m256i v_rem = _mm256_max_epi16(v_zero, _mm256_sub_epi16(v_qlen, v_i));
        const uint32_t m_under_best = avx2_cmp_mask_bits_16(_mm256_cmpgt_epi16(v_min_req_m, v_best_m));
        const uint32_t m_under_rem  = avx2_cmp_mask_bits_16(_mm256_cmpgt_epi16(v_min_req_m, _mm256_add_epi16(v_row_max_m, v_rem)));
        const uint32_t early_break  = row_nonempty_mask & m_under_best & m_under_rem;
        active_mask &= ~early_break;

        const uint32_t done_len = (~avx2_cmp_mask_bits_16(_mm256_cmpgt_epi16(v_eff_qlen, v_i))) & 0xFFFFu;
        active_mask &= ~done_len;
    }

    alignas(32) int16_t out_sc[16], out_qe[16], out_te[16], out_m[16], out_c[16], out_qs[16], out_ts[16];
    _mm256_store_si256(reinterpret_cast<__m256i*>(out_sc), v_best_score);
    _mm256_store_si256(reinterpret_cast<__m256i*>(out_qe), v_best_qe);
    _mm256_store_si256(reinterpret_cast<__m256i*>(out_te), v_best_te);
    _mm256_store_si256(reinterpret_cast<__m256i*>(out_m),  v_best_m);
    _mm256_store_si256(reinterpret_cast<__m256i*>(out_c),  v_best_c);
    _mm256_store_si256(reinterpret_cast<__m256i*>(out_qs), v_best_qs);
    _mm256_store_si256(reinterpret_cast<__m256i*>(out_ts), v_best_ts);

    arena.rewind(cp);

    for (size_t p = 0; p < batch_n; ++p) {
        finalize_exact_lane_result(
            items[p], out_sc[p], out_qe[p], out_te[p], out_m[p], out_c[p], out_qs[p], out_ts[p],
            min_sim, min_cov, cov_mode, allow_escalation, mark_escalated, results, esc_out);
    }
}
#endif

#if defined(__AVX512BW__)
inline constexpr size_t kSimdPacketWidth = 32;
#elif defined(__AVX2__)
inline constexpr size_t kSimdPacketWidth = 16;
#else
inline constexpr size_t kSimdPacketWidth = 1;
#endif

struct PacketSpan {
    uint32_t start;
    uint16_t len;
    uint16_t bw;
};

// Evaluates a chunk of up to `kPktsPerChunk` (`8` -> `256` pairs on AVX-512) uniform-`bw` packets:
// 1. Stage A screens each packet of `32` (`16`) pairs in narrow `epi16` registers.
// 2. Surviving pairs across ALL packets in the chunk are compacted into dense `32`-pair (`16`-pair) packets
//    for `exec_exact_packet_avx512_32` (`exec_exact_packet_avx2_16`) — ZERO scalar `banded_smith_waterman` bottleneck!
// 3. Any `< 0.80` wide-band escalations (`bw_wide in [96..192]`) are also compacted and executed in SIMD!
inline void eval_chunk_2stage_simd(const PacketItem* chunk_items,
                                   const PacketSpan* local_spans,
                                   size_t num_spans,
                                   float min_sim,
                                   float min_cov,
                                   CoverageMode cov_mode,
                                   FailSpanMode fail_mode,
                                   AlignPairResult* results,
                                   std::vector<PacketItem>& stage_b_buf,
                                   std::vector<PacketItem>& esc_buf,
                                   ScratchArena& arena) {
    if (num_spans == 0) return;

#if defined(__AVX512BW__) || defined(__AVX2__)
    stage_b_buf.clear();
    esc_buf.clear();

    for (size_t s = 0; s < num_spans; ++s) {
        const PacketItem* pkt = chunk_items + local_spans[s].start;
        const size_t len      = local_spans[s].len;
        const int32_t bw      = local_spans[s].bw;
        if (len >= 4 && bw <= 192) {
            arena.reset();
#if defined(__AVX512BW__)
            const uint32_t surv = screen_packet_avx512_32(
                pkt, len, bw, min_sim, min_cov, cov_mode, fail_mode, arena);
#else
            const uint32_t surv = screen_packet_avx2_16(
                pkt, len, bw, min_sim, min_cov, cov_mode, fail_mode, arena);
#endif
            for (size_t p = 0; p < len; ++p) {
                if ((surv & (1u << p)) != 0u) {
                    stage_b_buf.push_back(pkt[p]);
                } else {
                    results[pkt[p].out_idx] = AlignPairResult{};
                }
            }
        } else {
            for (size_t p = 0; p < len; ++p) {
                stage_b_buf.push_back(pkt[p]);
            }
        }
    }

    // Stage B: execute compacted survivors in dense `kSimdPacketWidth` SIMD packets!
    size_t b_pos = 0;
    while (b_pos < stage_b_buf.size()) {
        const size_t rem = stage_b_buf.size() - b_pos;
        if (rem <= 1) {
            arena.reset();
            const auto& it = stage_b_buf[b_pos];
            results[it.out_idx] = banded_smith_waterman(
                it.qv, it.tv, it.diag, static_cast<uint16_t>(it.bw), min_sim, min_cov, cov_mode, arena);
            ++b_pos;
            continue;
        }
        const size_t n = std::min<size_t>(kSimdPacketWidth, rem);
        arena.reset();
#if defined(__AVX512BW__)
        exec_exact_packet_avx512_32(
            stage_b_buf.data() + b_pos, n, min_sim, min_cov, cov_mode, true, false, results, &esc_buf, arena);
#else
        exec_exact_packet_avx2_16(
            stage_b_buf.data() + b_pos, n, min_sim, min_cov, cov_mode, true, false, results, &esc_buf, arena);
#endif
        b_pos += n;
    }

    // Stage B2: execute `< 0.80` wide-band escalations (`bw_wide in [96..192]`)!
    size_t e_pos = 0;
    while (e_pos < esc_buf.size()) {
        const size_t rem = esc_buf.size() - e_pos;
        if (rem <= 2) {
            arena.reset();
            const auto& it = esc_buf[e_pos];
            auto esc_res = banded_smith_waterman(
                it.qv, it.tv, it.diag, static_cast<uint16_t>(it.bw), min_sim, min_cov, cov_mode, arena);
            esc_res.escalated = true;
            results[it.out_idx] = esc_res;
            ++e_pos;
            continue;
        }
        const size_t n = std::min<size_t>(kSimdPacketWidth, rem);
        arena.reset();
#if defined(__AVX512BW__)
        exec_exact_packet_avx512_32(
            esc_buf.data() + e_pos, n, min_sim, min_cov, cov_mode, false, true, results, nullptr, arena);
#else
        exec_exact_packet_avx2_16(
            esc_buf.data() + e_pos, n, min_sim, min_cov, cov_mode, false, true, results, nullptr, arena);
#endif
        e_pos += n;
    }
#else
    (void)fail_mode;
    (void)stage_b_buf;
    (void)esc_buf;
    for (size_t s = 0; s < num_spans; ++s) {
        const PacketItem* pkt = chunk_items + local_spans[s].start;
        for (uint16_t p = 0; p < local_spans[s].len; ++p) {
            arena.reset();
            results[pkt[p].out_idx] = banded_smith_waterman(
                pkt[p].qv, pkt[p].tv, pkt[p].diag, static_cast<uint16_t>(pkt[p].bw),
                min_sim, min_cov, cov_mode, arena);
        }
    }
#endif
}

// Fast O(N) stable counting sort by `(bw in [8..192], (kSimdMaxLen - ql) >> 5 in [0..87])` (`16,280` bins = `65 KB`).
struct OrderBinItem {
    uint16_t bin;
    uint16_t bw;
    uint32_t idx;
};

constexpr uint32_t kNumLenBuckets = 88;  // ceil(2801 / 32)
constexpr uint32_t kNumSortBins   = (192 - 8 + 1) * kNumLenBuckets;  // 185 * 88 = 16,280 bins

inline uint16_t compute_sort_bin(uint16_t bw, uint32_t ql) noexcept {
    const uint32_t bw_idx  = static_cast<uint32_t>(std::min<uint16_t>(192, std::max<uint16_t>(8, bw)) - 8);
    const uint32_t len_gap = (ql <= static_cast<uint32_t>(kSimdMaxLen))
                                 ? (static_cast<uint32_t>(kSimdMaxLen) - ql)
                                 : 0u;
    const uint32_t len_bin = std::min<uint32_t>(kNumLenBuckets - 1u, len_gap >> 5);
    return static_cast<uint16_t>(bw_idx * kNumLenBuckets + len_bin);
}

inline void counting_sort_order_items(const OrderBinItem* in,
                                      size_t n,
                                      std::vector<OrderBinItem>& out,
                                      int eff_threads) {
    out.resize(n);
    if (n <= 1) {
        if (n == 1) out[0] = in[0];
        return;
    }

    if (n < 16384 || eff_threads <= 1 || omp_in_parallel()) {
        uint16_t min_b = in[0].bin;
        uint16_t max_b = in[0].bin;
        for (size_t i = 1; i < n; ++i) {
            const uint16_t b = in[i].bin;
            if (b < min_b) min_b = b;
            if (b > max_b) max_b = b;
        }
        const uint32_t span = static_cast<uint32_t>(max_b - min_b) + 1u;
        uint32_t counts[kNumSortBins];
        std::memset(counts, 0, span * sizeof(uint32_t));
        for (size_t i = 0; i < n; ++i) ++counts[in[i].bin - min_b];
        uint32_t sum = 0;
        for (uint32_t b = 0; b < span; ++b) {
            const uint32_t c = counts[b];
            counts[b] = sum;
            sum += c;
        }
        for (size_t i = 0; i < n; ++i) {
            out[counts[in[i].bin - min_b]++] = in[i];
        }
        return;
    }

    const int T = std::min<int>(eff_threads, static_cast<int>((n + 4095) / 4096));
    std::vector<uint32_t> tls_counts(static_cast<size_t>(T) * kNumSortBins, 0u);

    #pragma omp parallel num_threads(T)
    {
        const int tid = omp_get_thread_num();
        const size_t s0 = (n * static_cast<size_t>(tid)) / static_cast<size_t>(T);
        const size_t s1 = (n * static_cast<size_t>(tid + 1)) / static_cast<size_t>(T);
        uint32_t* my_c = tls_counts.data() + static_cast<size_t>(tid) * kNumSortBins;
        for (size_t i = s0; i < s1; ++i) {
            ++my_c[in[i].bin];
        }
    }

    uint32_t global_off = 0;
    for (uint32_t b = 0; b < kNumSortBins; ++b) {
        for (int t = 0; t < T; ++t) {
            const size_t idx = static_cast<size_t>(t) * kNumSortBins + b;
            const uint32_t c = tls_counts[idx];
            tls_counts[idx]  = global_off;
            global_off += c;
        }
    }

    #pragma omp parallel num_threads(T)
    {
        const int tid = omp_get_thread_num();
        const size_t s0 = (n * static_cast<size_t>(tid)) / static_cast<size_t>(T);
        const size_t s1 = (n * static_cast<size_t>(tid + 1)) / static_cast<size_t>(T);
        uint32_t* my_off = tls_counts.data() + static_cast<size_t>(tid) * kNumSortBins;
        for (size_t i = s0; i < s1; ++i) {
            out[my_off[in[i].bin]++] = in[i];
        }
    }
}

inline void build_packet_spans(const std::vector<OrderBinItem>& sorted,
                               std::vector<PacketSpan>& packets) {
    packets.clear();
    packets.reserve((sorted.size() + kSimdPacketWidth - 1) / kSimdPacketWidth + 4);
    size_t pos = 0;
    while (pos < sorted.size()) {
        const uint16_t bw = sorted[pos].bw;
        size_t end = pos + 1;
        while (end < sorted.size() &&
               (end - pos) < kSimdPacketWidth &&
               sorted[end].bw == bw) {
            ++end;
        }
        packets.push_back(PacketSpan{static_cast<uint32_t>(pos), static_cast<uint16_t>(end - pos), bw});
        pos = end;
    }
}

}  // namespace detail

// Batch banded alignment over already in-memory `std::string_view` pairs (ZERO AAStore reads!).
// `get_views(task_idx)` must return `std::pair<std::string_view, std::string_view>{query_view, target_view}`.
template <typename ViewGetter>
inline void align_banded_batch_views_simd(const AlignPairTask* tasks,
                                          AlignPairResult* results,
                                          size_t count,
                                          ViewGetter&& get_views,
                                          float min_sim,
                                          float min_cov,
                                          CoverageMode cov_mode,
                                          FailSpanMode fail_mode,
                                          int nthreads,
                                          ScratchArena* external_arena = nullptr) {
    if (count == 0) return;
    const int eff_threads = std::max(1, nthreads);

    std::vector<detail::OrderBinItem> raw_simd;
    std::vector<uint32_t> fallback_idx;

    if (count >= 4096 && eff_threads > 1 && !omp_in_parallel()) {
        const int T = std::min<int>(eff_threads, static_cast<int>((count + 2047) / 2048));
        std::vector<std::vector<detail::OrderBinItem>> thr_simd(static_cast<size_t>(T));
        std::vector<std::vector<uint32_t>> thr_fb(static_cast<size_t>(T));

        #pragma omp parallel num_threads(T)
        {
            const int tid = omp_get_thread_num();
            const size_t s0 = (count * static_cast<size_t>(tid)) / static_cast<size_t>(T);
            const size_t s1 = (count * static_cast<size_t>(tid + 1)) / static_cast<size_t>(T);
            auto& my_s = thr_simd[static_cast<size_t>(tid)];
            auto& my_f = thr_fb[static_cast<size_t>(tid)];
            my_s.reserve(s1 - s0);
            for (size_t k = s0; k < s1; ++k) {
                const auto [qv, tv] = get_views(k);
                const uint32_t ql = static_cast<uint32_t>(qv.size());
                const uint32_t tl = static_cast<uint32_t>(tv.size());
                if (!pass_length_gate(ql, tl, min_cov, cov_mode)) {
                    results[k] = AlignPairResult{};
                    continue;
                }
                if (tasks[k].band_width == 0 || tasks[k].band_width > 192 ||
                    ql > static_cast<uint32_t>(detail::kSimdMaxLen) ||
                    tl > static_cast<uint32_t>(detail::kSimdMaxLen)) {
                    my_f.push_back(static_cast<uint32_t>(k));
                    continue;
                }
                const uint16_t bw = std::max<uint16_t>(8, tasks[k].band_width);
                const int32_t tr_min = std::max<int32_t>(1, 1 - static_cast<int32_t>(tasks[k].diag_hint) - bw);
                const int32_t tr_max = std::min<int32_t>(static_cast<int32_t>(tl),
                                                         static_cast<int32_t>(ql) - static_cast<int32_t>(tasks[k].diag_hint) + bw);
                if (tr_min > tr_max) {
                    results[k] = AlignPairResult{};
                    continue;
                }
                my_s.push_back(detail::OrderBinItem{
                    detail::compute_sort_bin(bw, ql), bw, static_cast<uint32_t>(k)});
            }
        }
        std::vector<size_t> s_off(static_cast<size_t>(T + 1), 0), f_off(static_cast<size_t>(T + 1), 0);
        for (int t = 0; t < T; ++t) {
            s_off[static_cast<size_t>(t + 1)] = s_off[static_cast<size_t>(t)] + thr_simd[static_cast<size_t>(t)].size();
            f_off[static_cast<size_t>(t + 1)] = f_off[static_cast<size_t>(t)] + thr_fb[static_cast<size_t>(t)].size();
        }
        raw_simd.resize(s_off[static_cast<size_t>(T)]);
        fallback_idx.resize(f_off[static_cast<size_t>(T)]);
        #pragma omp parallel for schedule(static, 1) num_threads(T)
        for (int t = 0; t < T; ++t) {
            const auto& ms = thr_simd[static_cast<size_t>(t)];
            if (!ms.empty()) {
                std::memcpy(raw_simd.data() + s_off[static_cast<size_t>(t)],
                            ms.data(), ms.size() * sizeof(detail::OrderBinItem));
            }
            const auto& mf = thr_fb[static_cast<size_t>(t)];
            if (!mf.empty()) {
                std::memcpy(fallback_idx.data() + f_off[static_cast<size_t>(t)],
                            mf.data(), mf.size() * sizeof(uint32_t));
            }
        }
    } else {
        raw_simd.reserve(count);
        for (size_t k = 0; k < count; ++k) {
            const auto [qv, tv] = get_views(k);
            const uint32_t ql = static_cast<uint32_t>(qv.size());
            const uint32_t tl = static_cast<uint32_t>(tv.size());
            if (!pass_length_gate(ql, tl, min_cov, cov_mode)) {
                results[k] = AlignPairResult{};
                continue;
            }
            if (tasks[k].band_width == 0 || tasks[k].band_width > 192 ||
                ql > static_cast<uint32_t>(detail::kSimdMaxLen) ||
                tl > static_cast<uint32_t>(detail::kSimdMaxLen)) {
                fallback_idx.push_back(static_cast<uint32_t>(k));
                continue;
            }
            const uint16_t bw = std::max<uint16_t>(8, tasks[k].band_width);
            const int32_t tr_min = std::max<int32_t>(1, 1 - static_cast<int32_t>(tasks[k].diag_hint) - bw);
            const int32_t tr_max = std::min<int32_t>(static_cast<int32_t>(tl),
                                                     static_cast<int32_t>(ql) - static_cast<int32_t>(tasks[k].diag_hint) + bw);
            if (tr_min > tr_max) {
                results[k] = AlignPairResult{};
                continue;
            }
            raw_simd.push_back(detail::OrderBinItem{
                detail::compute_sort_bin(bw, ql), bw, static_cast<uint32_t>(k)});
        }
    }

    std::vector<detail::OrderBinItem> simd_order;
    detail::counting_sort_order_items(raw_simd.data(), raw_simd.size(), simd_order, eff_threads);

    std::vector<detail::PacketSpan> packets;
    detail::build_packet_spans(simd_order, packets);

    constexpr size_t kPktsPerChunk = 8;
    const size_t num_chunks = (packets.size() + kPktsPerChunk - 1) / kPktsPerChunk;

    const bool run_omp = (eff_threads > 1) && (!omp_in_parallel()) &&
                         (packets.size() >= 2 || fallback_idx.size() >= 16);
    if (run_omp) {
        #pragma omp parallel num_threads(eff_threads)
        {
            thread_local ScratchArena arena(512ULL * 1024);
            detail::PacketItem chunk_items[kPktsPerChunk * detail::kSimdPacketWidth];
            detail::PacketSpan local_spans[kPktsPerChunk];
            std::vector<detail::PacketItem> stage_b_buf;
            std::vector<detail::PacketItem> esc_buf;
            stage_b_buf.reserve(kPktsPerChunk * detail::kSimdPacketWidth);
            esc_buf.reserve(kPktsPerChunk * detail::kSimdPacketWidth);

            #pragma omp for schedule(dynamic, 1) nowait
            for (size_t ci = 0; ci < num_chunks; ++ci) {
                const size_t p0 = ci * kPktsPerChunk;
                const size_t p1 = std::min<size_t>(packets.size(), p0 + kPktsPerChunk);
                uint32_t item_off = 0;
                for (size_t pi = p0; pi < p1; ++pi) {
                    const auto sp = packets[pi];
                    local_spans[pi - p0] = detail::PacketSpan{item_off, sp.len, sp.bw};
                    for (uint16_t j = 0; j < sp.len; ++j) {
                        const uint32_t ti = simd_order[sp.start + j].idx;
                        const auto [qv, tv] = get_views(ti);
                        chunk_items[item_off++] = detail::PacketItem{qv, tv, tasks[ti].diag_hint, sp.bw, ti};
                    }
                }
                detail::eval_chunk_2stage_simd(
                    chunk_items, local_spans, p1 - p0, min_sim, min_cov, cov_mode, fail_mode,
                    results, stage_b_buf, esc_buf, arena);
            }

            #pragma omp for schedule(dynamic, 4)
            for (size_t fi = 0; fi < fallback_idx.size(); ++fi) {
                const uint32_t ti = fallback_idx[fi];
                const auto [qv, tv] = get_views(ti);
                arena.reset();
                if (tasks[ti].band_width == 0) {
                    results[ti] = exact_smith_waterman(qv, tv, min_sim, min_cov, cov_mode, arena);
                } else {
                    results[ti] = banded_smith_waterman(
                        qv, tv, tasks[ti].diag_hint, tasks[ti].band_width, min_sim, min_cov, cov_mode, arena);
                }
            }
        }
    } else {
        ScratchArena local_arena(external_arena ? 0 : (128ULL * 1024));
        ScratchArena& arena = external_arena ? *external_arena : local_arena;
        detail::PacketItem chunk_items[kPktsPerChunk * detail::kSimdPacketWidth];
        detail::PacketSpan local_spans[kPktsPerChunk];
        std::vector<detail::PacketItem> stage_b_buf;
        std::vector<detail::PacketItem> esc_buf;
        stage_b_buf.reserve(kPktsPerChunk * detail::kSimdPacketWidth);
        esc_buf.reserve(kPktsPerChunk * detail::kSimdPacketWidth);

        for (size_t ci = 0; ci < num_chunks; ++ci) {
            const size_t p0 = ci * kPktsPerChunk;
            const size_t p1 = std::min<size_t>(packets.size(), p0 + kPktsPerChunk);
            uint32_t item_off = 0;
            for (size_t pi = p0; pi < p1; ++pi) {
                const auto sp = packets[pi];
                local_spans[pi - p0] = detail::PacketSpan{item_off, sp.len, sp.bw};
                for (uint16_t j = 0; j < sp.len; ++j) {
                    const uint32_t ti = simd_order[sp.start + j].idx;
                    const auto [qv, tv] = get_views(ti);
                    chunk_items[item_off++] = detail::PacketItem{qv, tv, tasks[ti].diag_hint, sp.bw, ti};
                }
            }
            detail::eval_chunk_2stage_simd(
                chunk_items, local_spans, p1 - p0, min_sim, min_cov, cov_mode, fail_mode,
                results, stage_b_buf, esc_buf, arena);
        }
        for (uint32_t ti : fallback_idx) {
            const auto [qv, tv] = get_views(ti);
            arena.reset();
            if (tasks[ti].band_width == 0) {
                results[ti] = exact_smith_waterman(qv, tv, min_sim, min_cov, cov_mode, arena);
            } else {
                results[ti] = banded_smith_waterman(
                    qv, tv, tasks[ti].diag_hint, tasks[ti].band_width, min_sim, min_cov, cov_mode, arena);
            }
        }
    }
}

// Batch banded alignment backed by `SeqProvider` (`AAStore`):
// Uses scale-free Wave-Sorted Unique Sequence Fetch (`kWavePkts = 8192` -> max `262,144` pairs/wave,
// strictly bounded `<= 160 MiB` memory whether N = 1M, 100M, or 10B!), deduplicating hot hub IDs and
// reading 5-bit AAStore blocks sequentially (`input_sorted = true`) across all CPU cores!
inline void align_banded_batch_provider_simd(const SeqProvider& provider,
                                             const AlignPairTask* tasks,
                                             AlignPairResult* results,
                                             size_t count,
                                             float min_sim,
                                             float min_cov,
                                             CoverageMode cov_mode,
                                             FailSpanMode fail_mode,
                                             int nthreads) {
    if (count == 0) return;
    const int eff_threads = std::max(1, nthreads);

    std::vector<detail::OrderBinItem> raw_simd;
    std::vector<uint32_t> fallback_idx;

    if (count >= 2048 && eff_threads > 1 && !omp_in_parallel()) {
        const int T = std::min<int>(eff_threads, static_cast<int>((count + 2047) / 2048));
        std::vector<std::vector<detail::OrderBinItem>> thr_simd(static_cast<size_t>(T));
        std::vector<std::vector<uint32_t>> thr_fb(static_cast<size_t>(T));

        #pragma omp parallel num_threads(T)
        {
            const int tid = omp_get_thread_num();
            const size_t s0 = (count * static_cast<size_t>(tid)) / static_cast<size_t>(T);
            const size_t s1 = (count * static_cast<size_t>(tid + 1)) / static_cast<size_t>(T);
            auto& my_s = thr_simd[static_cast<size_t>(tid)];
            auto& my_f = thr_fb[static_cast<size_t>(tid)];
            my_s.reserve(s1 - s0);
            for (size_t k = s0; k < s1; ++k) {
                const auto& t = tasks[k];
                const uint32_t ql = provider.length(t.query_id);
                const uint32_t tl = provider.length(t.target_id);
                if (!pass_length_gate(ql, tl, min_cov, cov_mode)) {
                    results[k] = AlignPairResult{};
                    continue;
                }
                if (t.band_width == 0 || t.band_width > 192 ||
                    ql > static_cast<uint32_t>(detail::kSimdMaxLen) ||
                    tl > static_cast<uint32_t>(detail::kSimdMaxLen)) {
                    my_f.push_back(static_cast<uint32_t>(k));
                    continue;
                }
                const uint16_t bw = std::max<uint16_t>(8, t.band_width);
                const int32_t tr_min = std::max<int32_t>(1, 1 - static_cast<int32_t>(t.diag_hint) - bw);
                const int32_t tr_max = std::min<int32_t>(static_cast<int32_t>(tl),
                                                         static_cast<int32_t>(ql) - static_cast<int32_t>(t.diag_hint) + bw);
                if (tr_min > tr_max) {
                    results[k] = AlignPairResult{};
                    continue;
                }
                my_s.push_back(detail::OrderBinItem{
                    detail::compute_sort_bin(bw, ql), bw, static_cast<uint32_t>(k)});
            }
        }
        std::vector<size_t> s_off(static_cast<size_t>(T + 1), 0), f_off(static_cast<size_t>(T + 1), 0);
        for (int t = 0; t < T; ++t) {
            s_off[static_cast<size_t>(t + 1)] = s_off[static_cast<size_t>(t)] + thr_simd[static_cast<size_t>(t)].size();
            f_off[static_cast<size_t>(t + 1)] = f_off[static_cast<size_t>(t)] + thr_fb[static_cast<size_t>(t)].size();
        }
        raw_simd.resize(s_off[static_cast<size_t>(T)]);
        fallback_idx.resize(f_off[static_cast<size_t>(T)]);
        #pragma omp parallel for schedule(static, 1) num_threads(T)
        for (int t = 0; t < T; ++t) {
            const auto& ms = thr_simd[static_cast<size_t>(t)];
            if (!ms.empty()) {
                std::memcpy(raw_simd.data() + s_off[static_cast<size_t>(t)],
                            ms.data(), ms.size() * sizeof(detail::OrderBinItem));
            }
            const auto& mf = thr_fb[static_cast<size_t>(t)];
            if (!mf.empty()) {
                std::memcpy(fallback_idx.data() + f_off[static_cast<size_t>(t)],
                            mf.data(), mf.size() * sizeof(uint32_t));
            }
        }
    } else {
        raw_simd.reserve(count);
        for (size_t k = 0; k < count; ++k) {
            const auto& t = tasks[k];
            const uint32_t ql = provider.length(t.query_id);
            const uint32_t tl = provider.length(t.target_id);
            if (!pass_length_gate(ql, tl, min_cov, cov_mode)) {
                results[k] = AlignPairResult{};
                continue;
            }
            if (t.band_width == 0 || t.band_width > 192 ||
                ql > static_cast<uint32_t>(detail::kSimdMaxLen) ||
                tl > static_cast<uint32_t>(detail::kSimdMaxLen)) {
                fallback_idx.push_back(static_cast<uint32_t>(k));
                continue;
            }
            const uint16_t bw = std::max<uint16_t>(8, t.band_width);
            const int32_t tr_min = std::max<int32_t>(1, 1 - static_cast<int32_t>(t.diag_hint) - bw);
            const int32_t tr_max = std::min<int32_t>(static_cast<int32_t>(tl),
                                                     static_cast<int32_t>(ql) - static_cast<int32_t>(t.diag_hint) + bw);
            if (tr_min > tr_max) {
                results[k] = AlignPairResult{};
                continue;
            }
            raw_simd.push_back(detail::OrderBinItem{
                detail::compute_sort_bin(bw, ql), bw, static_cast<uint32_t>(k)});
        }
    }

    std::vector<detail::OrderBinItem> active_simd;
    detail::counting_sort_order_items(raw_simd.data(), raw_simd.size(), active_simd, eff_threads);
    std::vector<detail::OrderBinItem>().swap(raw_simd);

    std::vector<detail::PacketSpan> packets;
    detail::build_packet_spans(active_simd, packets);

    constexpr size_t kPktsPerChunk = 8;      // 256 pairs per thread work unit
    constexpr size_t kWavePkts     = 8192;   // 262,144 pairs per deduplicated sorted-fetch wave (~120 MiB cap!)

    if (!packets.empty()) {
        if (provider.storage_mode() == aastore::StorageMode::FullMemory) {
            // In-memory 5-bit AAStore fast path (`<= 32 GiB` / ~150M proteins in default budget):
            // Single OpenMP region with zero extra barriers, zero cross-socket CAS, reusable `thread_local`
            // arenas (zero `mmap`/`munmap` faults across LSH rounds!), and L1-resident (`6 KiB`) per-chunk
            // hash deduplication + `input_sorted = true` block fetch!
            const size_t num_chunks = (packets.size() + kPktsPerChunk - 1) / kPktsPerChunk;
            #pragma omp parallel num_threads(eff_threads) if(!omp_in_parallel() && eff_threads > 1 && num_chunks >= 2)
            {
                thread_local ScratchArena seq_arena(1024ULL * 1024);
                thread_local ScratchArena dp_arena(512ULL * 1024);
                thread_local std::vector<aastore::SequenceId> id_sc;

                constexpr size_t kChunkMaxPairs = kPktsPerChunk * detail::kSimdPacketWidth;  // <= 256 pairs
                constexpr size_t kHtCap         = 1024;                                      // <= 512 unique IDs -> <= 50% load
                constexpr size_t kHtMask        = kHtCap - 1u;

                uint32_t ht_key[kHtCap];
                uint16_t ht_slot[kHtCap];
                LocalSeqId uniq_ids[kChunkMaxPairs * 2];
                std::string_view uniq_views[kChunkMaxPairs * 2];
                detail::PacketItem chunk_items[kChunkMaxPairs];
                detail::PacketSpan local_spans[kPktsPerChunk];
                std::vector<detail::PacketItem> stage_b_buf;
                std::vector<detail::PacketItem> esc_buf;
                stage_b_buf.reserve(kChunkMaxPairs);
                esc_buf.reserve(kChunkMaxPairs);

                #pragma omp for schedule(dynamic, 1)
                for (size_t ci = 0; ci < num_chunks; ++ci) {
                    const size_t p0 = ci * kPktsPerChunk;
                    const size_t p1 = std::min<size_t>(packets.size(), p0 + kPktsPerChunk);

                    std::memset(ht_key, 0xFF, sizeof(ht_key));
                    size_t U = 0;
                    auto ins_id = [&](LocalSeqId id) noexcept {
                        size_t h = static_cast<size_t>((static_cast<uint64_t>(id) * 11400714819323198485ULL) >> 32) & kHtMask;
                        while (ht_key[h] != UINT32_MAX) {
                            if (ht_key[h] == id) return;
                            h = (h + 1u) & kHtMask;
                        }
                        ht_key[h] = id;
                        uniq_ids[U++] = id;
                    };

                    for (size_t pi = p0; pi < p1; ++pi) {
                        const auto sp = packets[pi];
                        for (uint16_t j = 0; j < sp.len; ++j) {
                            const AlignPairTask& t = tasks[active_simd[sp.start + j].idx];
                            ins_id(t.query_id);
                            ins_id(t.target_id);
                        }
                    }

                    std::sort(uniq_ids, uniq_ids + U);

                    size_t total_chars = 0;
                    for (size_t u = 0; u < U; ++u) {
                        const LocalSeqId id = uniq_ids[u];
                        total_chars += provider.length(id);
                        size_t h = static_cast<size_t>((static_cast<uint64_t>(id) * 11400714819323198485ULL) >> 32) & kHtMask;
                        while (ht_key[h] != id) h = (h + 1u) & kHtMask;
                        ht_slot[h] = static_cast<uint16_t>(u);
                    }

                    seq_arena.reset();
                    seq_arena.ensure_capacity(total_chars + U * sizeof(char*) + 4096);
                    provider.fetch_into_arena(uniq_ids, U, seq_arena, uniq_views, id_sc, /*input_sorted=*/true);

                    auto get_uv = [&](LocalSeqId id) noexcept -> std::string_view {
                        size_t h = static_cast<size_t>((static_cast<uint64_t>(id) * 11400714819323198485ULL) >> 32) & kHtMask;
                        while (ht_key[h] != id) h = (h + 1u) & kHtMask;
                        return uniq_views[ht_slot[h]];
                    };

                    uint32_t item_off = 0;
                    for (size_t pi = p0; pi < p1; ++pi) {
                        const auto sp = packets[pi];
                        local_spans[pi - p0] = detail::PacketSpan{item_off, sp.len, sp.bw};
                        for (uint16_t j = 0; j < sp.len; ++j) {
                            const uint32_t ti = active_simd[sp.start + j].idx;
                            const AlignPairTask& t = tasks[ti];
                            chunk_items[item_off++] = detail::PacketItem{
                                get_uv(t.query_id), get_uv(t.target_id), t.diag_hint, sp.bw, ti};
                        }
                    }

                    detail::eval_chunk_2stage_simd(
                        chunk_items, local_spans, p1 - p0, min_sim, min_cov, cov_mode, fail_mode,
                        results, stage_b_buf, esc_buf, dp_arena);
                }
            }
        } else {
            // Out-of-core NVMe AAStore streaming path (`> 32 GiB`, `100M+ / 1B / 10B` proteins):
            // Coalesces `262,144` pairs per wave (`<= 160 MiB` cap) into one deduplicated ascending block read!
            thread_local ScratchArena wave_seq_arena(8ULL * 1024 * 1024);
            std::vector<aastore::SequenceId> wave_id_sc;
            std::vector<LocalSeqId> uniq_ids;
            std::vector<LocalSeqId> radix_tmp;
            std::vector<std::string_view> uniq_views;
            std::vector<uint32_t> ht_key;
            std::vector<uint32_t> ht_slot;

            for (size_t wp0 = 0; wp0 < packets.size(); wp0 += kWavePkts) {
                const size_t wp1 = std::min<size_t>(packets.size(), wp0 + kWavePkts);
                const size_t item_beg = packets[wp0].start;
                const size_t item_end = packets[wp1 - 1].start + packets[wp1 - 1].len;
                const size_t wave_items = item_end - item_beg;

                size_t ht_cap = 1024;
                while (ht_cap < wave_items * 4u) ht_cap <<= 1;
                const size_t ht_mask = ht_cap - 1u;
                ht_key.assign(ht_cap, UINT32_MAX);
                ht_slot.resize(ht_cap);

                auto hash_id = [&](LocalSeqId id) noexcept -> size_t {
                    return static_cast<size_t>((static_cast<uint64_t>(id) * 11400714819323198485ULL) >> 32) & ht_mask;
                };

                if (wave_items >= 1024 && eff_threads > 1 && !omp_in_parallel()) {
                    const int T = std::min<int>(eff_threads, static_cast<int>((wave_items + 511) / 512));
                    std::vector<std::vector<LocalSeqId>> thr_uniq(static_cast<size_t>(T));
                    #pragma omp parallel num_threads(T)
                    {
                        const int tid = omp_get_thread_num();
                        const size_t i0 = item_beg + ((wave_items * static_cast<size_t>(tid)) / static_cast<size_t>(T));
                        const size_t i1 = item_beg + ((wave_items * static_cast<size_t>(tid + 1)) / static_cast<size_t>(T));
                        auto& my_u = thr_uniq[static_cast<size_t>(tid)];
                        my_u.reserve((i1 - i0) * 2);

                        auto try_ins = [&](LocalSeqId id) noexcept {
                            size_t h = hash_id(id);
                            while (true) {
                                const uint32_t cur = __atomic_load_n(&ht_key[h], __ATOMIC_RELAXED);
                                if (cur == id) return;
                                if (cur == UINT32_MAX) {
                                    uint32_t exp = UINT32_MAX;
                                    if (__atomic_compare_exchange_n(
                                            &ht_key[h], &exp, id, false, __ATOMIC_RELAXED, __ATOMIC_RELAXED)) {
                                        my_u.push_back(id);
                                        return;
                                    }
                                    if (exp == id) return;
                                }
                                h = (h + 1) & ht_mask;
                            }
                        };

                        for (size_t idx = i0; idx < i1; ++idx) {
                            const AlignPairTask& t = tasks[active_simd[idx].idx];
                            try_ins(t.query_id);
                            try_ins(t.target_id);
                        }
                    }
                    std::vector<size_t> u_off(static_cast<size_t>(T + 1), 0);
                    for (int t = 0; t < T; ++t) {
                        u_off[static_cast<size_t>(t + 1)] = u_off[static_cast<size_t>(t)] + thr_uniq[static_cast<size_t>(t)].size();
                    }
                    uniq_ids.resize(u_off[static_cast<size_t>(T)]);
                    #pragma omp parallel for schedule(static, 1) num_threads(T)
                    for (int t = 0; t < T; ++t) {
                        const auto& mu = thr_uniq[static_cast<size_t>(t)];
                        if (!mu.empty()) {
                            std::memcpy(uniq_ids.data() + u_off[static_cast<size_t>(t)],
                                        mu.data(), mu.size() * sizeof(LocalSeqId));
                        }
                    }
                } else {
                    uniq_ids.clear();
                    uniq_ids.reserve(wave_items * 2);
                    auto try_ins_st = [&](LocalSeqId id) noexcept {
                        size_t h = hash_id(id);
                        while (ht_key[h] != UINT32_MAX) {
                            if (ht_key[h] == id) return;
                            h = (h + 1) & ht_mask;
                        }
                        ht_key[h] = id;
                        uniq_ids.push_back(id);
                    };
                    for (size_t idx = item_beg; idx < item_end; ++idx) {
                        const AlignPairTask& t = tasks[active_simd[idx].idx];
                        try_ins_st(t.query_id);
                        try_ins_st(t.target_id);
                    }
                }

                const size_t U = uniq_ids.size();
                if (U > 1) {
                    if (U < 2048) {
                        std::sort(uniq_ids.begin(), uniq_ids.end());
                    } else {
                        radix_tmp.resize(U);
                        uint32_t c0[65536] = {};
                        uint32_t c1[65536] = {};
                        for (size_t i = 0; i < U; ++i) {
                            const uint32_t v = uniq_ids[i];
                            ++c0[v & 0xFFFFu];
                            ++c1[v >> 16];
                        }
                        uint32_t s0 = 0, s1 = 0;
                        for (uint32_t b = 0; b < 65536u; ++b) {
                            const uint32_t n0 = c0[b]; c0[b] = s0; s0 += n0;
                            const uint32_t n1 = c1[b]; c1[b] = s1; s1 += n1;
                        }
                        for (size_t i = 0; i < U; ++i) {
                            const uint32_t v = uniq_ids[i];
                            radix_tmp[c0[v & 0xFFFFu]++] = v;
                        }
                        for (size_t i = 0; i < U; ++i) {
                            const uint32_t v = radix_tmp[i];
                            uniq_ids[c1[v >> 16]++] = v;
                        }
                    }
                }

                size_t total_chars = 0;
                #pragma omp parallel for schedule(static) num_threads(eff_threads) reduction(+:total_chars) if(U >= 2048 && !omp_in_parallel() && eff_threads > 1)
                for (size_t u = 0; u < U; ++u) {
                    const LocalSeqId id = uniq_ids[u];
                    total_chars += provider.length(id);
                    size_t h = hash_id(id);
                    while (ht_key[h] != id) h = (h + 1) & ht_mask;
                    ht_slot[h] = static_cast<uint32_t>(u);
                }

                uniq_views.resize(U);
                wave_seq_arena.reset();
                wave_seq_arena.ensure_capacity(total_chars + U * sizeof(char*) + 65536);
                provider.fetch_into_arena(
                    uniq_ids.data(), U, wave_seq_arena, uniq_views.data(), wave_id_sc,
                    /*input_sorted=*/true, (!omp_in_parallel() && eff_threads > 1) ? static_cast<size_t>(eff_threads) : size_t{1});

                auto lookup_view = [&](LocalSeqId id) noexcept -> std::string_view {
                    size_t h = hash_id(id);
                    while (ht_key[h] != id) h = (h + 1) & ht_mask;
                    return uniq_views[ht_slot[h]];
                };

                const size_t wave_pkts   = wp1 - wp0;
                const size_t wave_chunks = (wave_pkts + kPktsPerChunk - 1) / kPktsPerChunk;
                const bool par_wave      = (!omp_in_parallel() && eff_threads > 1 && wave_chunks >= 2);

                #pragma omp parallel num_threads(eff_threads) if(par_wave)
                {
                    thread_local ScratchArena dp_arena(512ULL * 1024);
                    detail::PacketItem chunk_items[kPktsPerChunk * detail::kSimdPacketWidth];
                    detail::PacketSpan local_spans[kPktsPerChunk];
                    std::vector<detail::PacketItem> stage_b_buf;
                    std::vector<detail::PacketItem> esc_buf;
                    stage_b_buf.reserve(kPktsPerChunk * detail::kSimdPacketWidth);
                    esc_buf.reserve(kPktsPerChunk * detail::kSimdPacketWidth);

                    #pragma omp for schedule(dynamic, 1)
                    for (size_t ci = 0; ci < wave_chunks; ++ci) {
                        const size_t p0 = wp0 + ci * kPktsPerChunk;
                        const size_t p1 = std::min<size_t>(wp1, p0 + kPktsPerChunk);

                        uint32_t item_off = 0;
                        for (size_t pi = p0; pi < p1; ++pi) {
                            const auto sp = packets[pi];
                            local_spans[pi - p0] = detail::PacketSpan{item_off, sp.len, sp.bw};
                            for (uint16_t j = 0; j < sp.len; ++j) {
                                const uint32_t ti = active_simd[sp.start + j].idx;
                                const AlignPairTask& t = tasks[ti];
                                chunk_items[item_off++] = detail::PacketItem{
                                    lookup_view(t.query_id), lookup_view(t.target_id), t.diag_hint, sp.bw, ti};
                            }
                        }

                        detail::eval_chunk_2stage_simd(
                            chunk_items, local_spans, p1 - p0, min_sim, min_cov, cov_mode, fail_mode,
                            results, stage_b_buf, esc_buf, dp_arena);
                    }
                }
            }
        }
    }

    if (!fallback_idx.empty()) {
        #pragma omp parallel num_threads(eff_threads) if(!omp_in_parallel() && eff_threads > 1 && fallback_idx.size() >= 4)
        {
            ScratchArena seq_arena(2ULL * 1024 * 1024);
            ScratchArena dp_arena(4ULL * 1024 * 1024);
            std::vector<aastore::SequenceId> id_sc;

            #pragma omp for schedule(dynamic, 1)
            for (size_t fi = 0; fi < fallback_idx.size(); ++fi) {
                const uint32_t ti = fallback_idx[fi];
                const auto& t = tasks[ti];
                LocalSeqId two_ids[2] = {t.query_id, t.target_id};
                std::string_view two_v[2];
                seq_arena.reset();
                seq_arena.ensure_capacity(provider.length(t.query_id) + provider.length(t.target_id) + 262144);
                provider.fetch_into_arena(two_ids, 2, seq_arena, two_v, id_sc, false);
                dp_arena.reset();
                if (t.band_width == 0) {
                    results[ti] = exact_smith_waterman(two_v[0], two_v[1], min_sim, min_cov, cov_mode, dp_arena);
                } else {
                    results[ti] = banded_smith_waterman(
                        two_v[0], two_v[1], t.diag_hint, t.band_width, min_sim, min_cov, cov_mode, dp_arena);
                }
            }
        }
    }
}

}  // namespace yclust::align
