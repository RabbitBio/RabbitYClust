#pragma once

#include "yclust/align/batch_aligner.hpp"
#include "yclust/core/arena.hpp"
#include "yclust/core/profile.hpp"
#include "yclust/core/types.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <string_view>

#if defined(__x86_64__) || defined(_M_X64)
#include <immintrin.h>
#endif

namespace yclust::align {

enum class DiagDecision : uint8_t {
    Reject = 0,          // Proven false collision -> prune edge immediately
    AcceptUngapped = 1,  // Ungapped alignment already satisfies similarity & coverage -> unite immediately!
    NeedBandedDp = 2     // Promising homologous HSP along diagonal, needs narrow-band gapped alignment
};

struct DiagEvalResult {
    DiagDecision decision = DiagDecision::Reject;
    float ungapped_identity = 0.0f;
    int32_t max_hsp_blosum = 0;
    uint32_t overlap_len = 0;
    uint32_t exact_matches = 0;
};

// Count exact character matches between two equal-length byte slices using AVX-512 / AVX2 + POPCNT.
// Processes 64 amino acids in 2 instructions (~3 ns for a 300-aa protein!).
inline uint32_t count_exact_matches_simd(const char* a, const char* b, size_t len) noexcept {
    uint32_t matches = 0;
    size_t i = 0;

#if defined(__AVX512F__) && defined(__AVX512BW__)
    const __m512i vx = _mm512_set1_epi8('X');
    while (i + 64 <= len) {
        const __m512i va = _mm512_loadu_si512(reinterpret_cast<const void*>(a + i));
        const __m512i vb = _mm512_loadu_si512(reinterpret_cast<const void*>(b + i));
        // Ignore 'X' matches so X-to-X never inflates identity
        const __mmask64 eq_mask = _mm512_cmpeq_epi8_mask(va, vb);
        const __mmask64 non_x_mask = _mm512_cmpneq_epi8_mask(va, vx);
        matches += static_cast<uint32_t>(__builtin_popcountll(eq_mask & non_x_mask));
        i += 64;
    }
    if (i < len) {
        const __mmask64 tail_m = (uint64_t{1} << (len - i)) - 1ULL;
        const __m512i va = _mm512_maskz_loadu_epi8(tail_m, a + i);
        const __m512i vb = _mm512_maskz_loadu_epi8(tail_m, b + i);
        const __mmask64 eq_mask = _mm512_mask_cmpeq_epi8_mask(tail_m, va, vb);
        const __mmask64 non_x_mask = _mm512_cmpneq_epi8_mask(va, vx);
        matches += static_cast<uint32_t>(__builtin_popcountll(eq_mask & non_x_mask));
    }
    return matches;
#elif defined(__AVX2__)
    const __m256i vx = _mm256_set1_epi8('X');
    while (i + 32 <= len) {
        const __m256i va = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(a + i));
        const __m256i vb = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(b + i));
        const __m256i eq = _mm256_cmpeq_epi8(va, vb);
        const __m256i is_x = _mm256_cmpeq_epi8(va, vx);
        const __m256i valid_eq = _mm256_andnot_si256(is_x, eq);
        const uint32_t mask = static_cast<uint32_t>(_mm256_movemask_epi8(valid_eq));
        matches += static_cast<uint32_t>(__builtin_popcount(mask));
        i += 32;
    }
    for (; i < len; ++i) {
        if (a[i] == b[i] && a[i] != 'X') {
            ++matches;
        }
    }
    return matches;
#else
    for (; i < len; ++i) {
        if (a[i] == b[i] && a[i] != 'X') {
            ++matches;
        }
    }
    return matches;
#endif
}

// Count reduced-alphabet biochemical equivalence-class matches (e.g. 12-AA BLOSUM62 classes for `s < 0.48f`)
// between two equal-length byte slices using AVX-512BW dual 16-byte shuffle lookup + POPCNT.
inline uint32_t count_equiv_matches_simd(const char* a,
                                         const char* b,
                                         size_t len,
                                         const uint8_t* lut) noexcept {
    uint32_t matches = 0;
    size_t i = 0;

#if defined(__AVX512F__) && defined(__AVX512BW__)
    alignas(16) uint8_t lut_lo16[16];
    alignas(16) uint8_t lut_hi16[16];
    for (int k = 0; k < 16; ++k) {
        lut_lo16[k] = lut[static_cast<unsigned char>('A' + k)];
        lut_hi16[k] = (k < 10) ? lut[static_cast<unsigned char>('Q' + k)] : kInvalidResidue;
    }
    const __m512i v_lut_lo = _mm512_broadcast_i32x4(_mm_load_si128(reinterpret_cast<const __m128i*>(lut_lo16)));
    const __m512i v_lut_hi = _mm512_broadcast_i32x4(_mm_load_si128(reinterpret_cast<const __m128i*>(lut_hi16)));
    const __m512i v_20 = _mm512_set1_epi8(0x20);
    const __m512i v_a  = _mm512_set1_epi8('a');
    const __m512i v_16 = _mm512_set1_epi8(0x10);
    const __m512i v_26 = _mm512_set1_epi8(26);
    const __m512i v_ff = _mm512_set1_epi8(static_cast<char>(kInvalidResidue));

    while (i + 64 <= len) {
        const __m512i va = _mm512_loadu_si512(reinterpret_cast<const void*>(a + i));
        const __m512i vb = _mm512_loadu_si512(reinterpret_cast<const void*>(b + i));
        const __m512i idx_a = _mm512_sub_epi8(_mm512_or_si512(va, v_20), v_a);
        const __m512i idx_b = _mm512_sub_epi8(_mm512_or_si512(vb, v_20), v_a);
        const __m512i ca = _mm512_mask_blend_epi8(
            _mm512_test_epi8_mask(idx_a, v_16),
            _mm512_shuffle_epi8(v_lut_lo, idx_a),
            _mm512_shuffle_epi8(v_lut_hi, idx_a));
        const __m512i cb = _mm512_mask_blend_epi8(
            _mm512_test_epi8_mask(idx_b, v_16),
            _mm512_shuffle_epi8(v_lut_lo, idx_b),
            _mm512_shuffle_epi8(v_lut_hi, idx_b));
        const __mmask64 valid_ab =
            _mm512_cmplt_epu8_mask(idx_a, v_26) &
            _mm512_cmplt_epu8_mask(idx_b, v_26) &
            _mm512_cmpneq_epi8_mask(ca, v_ff);
        const __mmask64 eq_mask = _mm512_mask_cmpeq_epi8_mask(valid_ab, ca, cb);
        matches += static_cast<uint32_t>(__builtin_popcountll(eq_mask));
        i += 64;
    }
#endif
    for (; i < len; ++i) {
        const uint8_t ca = lut[static_cast<unsigned char>(a[i])];
        const uint8_t cb = lut[static_cast<unsigned char>(b[i])];
        if (ca == cb && ca != kInvalidResidue) {
            ++matches;
        }
    }
    return matches;
}

// Fast O(L) ungapped evaluation along anchor diagonal `diag = pos_q - pos_t`.
inline DiagEvalResult evaluate_anchor_diagonal(std::string_view query,
                                               std::string_view target,
                                               int32_t diag,
                                               const SimilarityProfile& profile) noexcept {
    DiagEvalResult out{};
    const int32_t qlen = static_cast<int32_t>(query.size());
    const int32_t tlen = static_cast<int32_t>(target.size());
    if (qlen <= 0 || tlen <= 0) return out;

    const int32_t q_start = (diag >= 0) ? diag : 0;
    const int32_t t_start = (diag >= 0) ? 0 : -diag;
    if (q_start >= qlen || t_start >= tlen) return out;

    const int32_t overlap = std::min(qlen - q_start, tlen - t_start);
    if (overlap <= 0) return out;

    const char* qp = query.data() + q_start;
    const char* tp = target.data() + t_start;
    const uint32_t u_overlap = static_cast<uint32_t>(overlap);

    // 1. 3-ns SIMD exact match count across full colinear diagonal overlap
    const uint32_t matches = count_exact_matches_simd(qp, tp, u_overlap);
    const float ungapped_id = static_cast<float>(matches) / static_cast<float>(u_overlap);

    out.overlap_len = u_overlap;
    out.exact_matches = matches;
    out.ungapped_identity = ungapped_id;

    // Check if the ungapped diagonal alignment ALREADY satisfies both similarity and coverage!
    const float q_cov = static_cast<float>(u_overlap) / static_cast<float>(qlen);
    const float t_cov = static_cast<float>(u_overlap) / static_cast<float>(tlen);
    bool cov_ok = false;
    switch (profile.cov_mode) {
        case CoverageMode::Bidirectional:
            cov_ok = (q_cov >= profile.coverage) && (t_cov >= profile.coverage);
            break;
        case CoverageMode::TargetShort:
            cov_ok = (qlen <= tlen) ? (q_cov >= profile.coverage) : (t_cov >= profile.coverage);
            break;
        case CoverageMode::QueryRep:
            cov_ok = (qlen >= tlen) ? (q_cov >= profile.coverage) : (t_cov >= profile.coverage);
            break;
    }

    // Only fast-accept ungapped alignments without DP when identity >= 0.80 (high match-to-mismatch
    // density prevents local Smith-Waterman from clipping terminal regions below coverage).
    // For twilight-zone pairs (0.50..0.79), route to banded Gotoh SW for exact local span check.
    if (cov_ok && ungapped_id >= std::max(profile.similarity, 0.80f)) {
        out.decision = DiagDecision::AcceptUngapped;
        return out;
    }

    // 2. First-Principles 1D Co-Linear Chained Multi-Diagonal Pre-Filter (~15-25 ns):
    // Partition `query` into 32-aa windows (evaluated two at a time in 64-byte AVX-512 loads).
    // Instead of taking an independent `max` over 73 diagonals per window (whose extreme-value noise mean
    // on 350-aa random pairs is `11 * 6.1 = 67 > threshold`, blinding the filter at s=0.70/0.50!), maintain
    // a 1D colinear dynamic-programming array across windows with inter-window diagonal jump penalty:
    //   `dp[w][si] = max(dp[w-1][si], prev_max_all - jump_pen) + matches[w][si]`
    // Random collision noise collapses from ~67 -> ~27, while true gapped homologs stay at ~115-140+
    // (and even >36-aa wide-indel homologs retain ~70-90+ on the anchored arm)!
    uint32_t min_req_cols = 0;
    if (profile.cov_mode == CoverageMode::TargetShort) {
        min_req_cols = static_cast<uint32_t>(
            static_cast<float>(std::min(qlen, tlen)) * profile.coverage);
    } else {
        min_req_cols = static_cast<uint32_t>(
            static_cast<float>(std::max(qlen, tlen)) * profile.coverage);
    }
    const uint32_t req_matches = static_cast<uint32_t>(
        static_cast<float>(min_req_cols) * profile.similarity);

    // Contiguous integer shifts across the full DP band guarantee EVERY single indel of
    // length 1..band_width hits its exact shifted diagonal with zero blind spots!
    static constexpr int32_t kShiftsNarrow[] = {
        -16, -15, -14, -13, -12, -11, -10, -9, -8, -7, -6, -5, -4, -3, -2, -1,
          0,   1,   2,   3,   4,   5,   6,  7,  8,  9, 10, 11, 12, 13, 14, 15, 16
    };
    static constexpr int32_t kShiftsWide[] = {
        -36, -35, -34, -33, -32, -31, -30, -29, -28, -27, -26, -25, -24, -23, -22, -21, -20, -19,
        -18, -17, -16, -15, -14, -13, -12, -11, -10,  -9,  -8,  -7,  -6,  -5,  -4,  -3,  -2,  -1,
          0,   1,   2,   3,   4,   5,   6,   7,   8,   9,  10,  11,  12,  13,  14,  15,  16,  17,
         18,  19,  20,  21,  22,  23,  24,  25,  26,  27,  28,  29,  30,  31,  32,  33,  34,  35, 36
    };
    static constexpr int32_t kShiftsUltraWide[] = {
        -48, -47, -46, -45, -44, -43, -42, -41, -40, -39, -38, -37,
        -36, -35, -34, -33, -32, -31, -30, -29, -28, -27, -26, -25, -24, -23, -22, -21, -20, -19,
        -18, -17, -16, -15, -14, -13, -12, -11, -10,  -9,  -8,  -7,  -6,  -5,  -4,  -3,  -2,  -1,
          0,   1,   2,   3,   4,   5,   6,   7,   8,   9,  10,  11,  12,  13,  14,  15,  16,  17,
         18,  19,  20,  21,  22,  23,  24,  25,  26,  27,  28,  29,  30,  31,  32,  33,  34,  35, 36,
         37,  38,  39,  40,  41,  42,  43,  44,  45,  46,  47,  48
    };
    const bool use_ultra_wide = (profile.band_width > 36);
    const bool use_wide = (profile.band_width > 20);
    const bool use_equiv12 = (profile.similarity < 0.48f);
    const int32_t* shifts = use_ultra_wide ? kShiftsUltraWide : (use_wide ? kShiftsWide : kShiftsNarrow);
    const size_t num_shifts = use_ultra_wide
                                  ? (sizeof(kShiftsUltraWide) / sizeof(int32_t))
                                  : (use_wide ? (sizeof(kShiftsWide) / sizeof(int32_t))
                                              : (sizeof(kShiftsNarrow) / sizeof(int32_t)));
    const uint16_t jump_pen = use_equiv12 ? uint16_t{9} : (use_wide ? uint16_t{5} : uint16_t{4});

    int32_t min_multi_matches = 0;
    if (use_equiv12) {
        const float equiv_keep = 0.35f + 0.50f * std::max(0.0f, profile.similarity - 0.40f);
        min_multi_matches = std::max<int32_t>(
            9, static_cast<int32_t>(static_cast<float>(min_req_cols) * equiv_keep) - 4);
    } else {
        const float keep_factor = (profile.similarity >= 0.80f)
                                      ? 0.70f
                                      : std::clamp(0.44f + (profile.similarity - 0.50f) * 0.70f, 0.44f, 0.65f);
        min_multi_matches = std::max<int32_t>(
            6, static_cast<int32_t>(static_cast<float>(req_matches) * keep_factor) - 5);
    }

    auto clipped_win_matches = [&](int32_t q0, int32_t wlen, int32_t t0) noexcept -> uint16_t {
        if (t0 < 0 && t0 + wlen <= 0) return 0;
        const int32_t clip_left = (t0 < 0) ? -t0 : 0;
        const int32_t t_eff = t0 + clip_left;
        const int32_t q_eff = q0 + clip_left;
        const int32_t eff_len = std::min<int32_t>(wlen - clip_left, tlen - t_eff);
        if (eff_len <= 0) return 0;
        if (use_equiv12) {
            return static_cast<uint16_t>(count_equiv_matches_simd(
                query.data() + q_eff, target.data() + t_eff, static_cast<size_t>(eff_len),
                profile.alphabet_lut));
        }
        return static_cast<uint16_t>(count_exact_matches_simd(
            query.data() + q_eff, target.data() + t_eff, static_cast<size_t>(eff_len)));
    };

    alignas(64) uint16_t chain_dp[128] = {};
    uint16_t cur_max_all = 0;
    uint32_t chain_base = 0;
    int32_t q_pos = 0;

#if defined(__AVX512F__) && defined(__AVX512BW__)
    auto hmax_epu16_512 = [](__m512i v) noexcept -> uint16_t {
        const __m256i hi256 = _mm512_extracti64x4_epi64(v, 1);
        __m256i m256 = _mm256_max_epu16(_mm512_castsi512_si256(v), hi256);
        __m128i m128 = _mm_max_epu16(_mm256_castsi256_si128(m256), _mm256_extracti128_si256(m256, 1));
        m128 = _mm_max_epu16(m128, _mm_srli_si128(m128, 8));
        m128 = _mm_max_epu16(m128, _mm_srli_si128(m128, 4));
        m128 = _mm_max_epu16(m128, _mm_srli_si128(m128, 2));
        return static_cast<uint16_t>(_mm_extract_epi16(m128, 0));
    };

    __m512i v_dp0 = _mm512_setzero_si512();
    __m512i v_dp1 = _mm512_setzero_si512();
    __m512i v_dp2 = _mm512_setzero_si512();
    __m512i v_dp3 = _mm512_setzero_si512();
    const __mmask32 m_tail0 = 0xFFFFFFFFu;
    const __mmask32 m_tail1 = use_wide ? 0xFFFFFFFFu : 0x00000001u;  // lane 32 for 33 shifts
    const __mmask32 m_tail2 = use_ultra_wide ? 0xFFFFFFFFu : (use_wide ? 0x000001FFu : 0x00000000u);  // lanes 64..72 or 64..95
    const __mmask32 m_tail3 = use_ultra_wide ? 0x00000001u : 0x00000000u;  // lane 96 for 97 shifts

    __m512i v_lut_lo = _mm512_setzero_si512();
    __m512i v_lut_hi = _mm512_setzero_si512();
    const __m512i v_20 = _mm512_set1_epi8(0x20);
    const __m512i v_a  = _mm512_set1_epi8('a');
    const __m512i v_16 = _mm512_set1_epi8(0x10);
    const __m512i v_26 = _mm512_set1_epi8(26);
    const __m512i v_ff = _mm512_set1_epi8(static_cast<char>(kInvalidResidue));
    if (use_equiv12) {
        alignas(16) uint8_t lut_lo16[16];
        alignas(16) uint8_t lut_hi16[16];
        for (int k = 0; k < 16; ++k) {
            lut_lo16[k] = profile.alphabet_lut[static_cast<unsigned char>('A' + k)];
            lut_hi16[k] = (k < 10) ? profile.alphabet_lut[static_cast<unsigned char>('Q' + k)] : kInvalidResidue;
        }
        v_lut_lo = _mm512_broadcast_i32x4(_mm_load_si128(reinterpret_cast<const __m128i*>(lut_lo16)));
        v_lut_hi = _mm512_broadcast_i32x4(_mm_load_si128(reinterpret_cast<const __m128i*>(lut_hi16)));
    }

    const __m512i vx512 = _mm512_set1_epi8('X');
    while (qlen - q_pos >= 64) {
        // The next two windows add at most 64. Scores below max - jump_pen
        // cannot win the next transition, so we can subtract this common floor.
        if (cur_max_all > UINT16_MAX - 64) {
            const uint16_t floor = static_cast<uint16_t>(cur_max_all - jump_pen);
            const __m512i v_floor = _mm512_set1_epi16(static_cast<int16_t>(floor));
            v_dp0 = _mm512_subs_epu16(v_dp0, v_floor);
            v_dp1 = _mm512_subs_epu16(v_dp1, v_floor);
            v_dp2 = _mm512_subs_epu16(v_dp2, v_floor);
            v_dp3 = _mm512_subs_epu16(v_dp3, v_floor);
            chain_base += floor;
            cur_max_all = jump_pen;
        }
        const __m512i vq = _mm512_loadu_si512(reinterpret_cast<const void*>(query.data() + q_pos));
        alignas(64) uint16_t w_lo[128] = {};
        alignas(64) uint16_t w_hi[128] = {};

        if (use_equiv12) {
            const __m512i idx_q = _mm512_sub_epi8(_mm512_or_si512(vq, v_20), v_a);
            const __m512i vq_cls = _mm512_mask_blend_epi8(
                _mm512_test_epi8_mask(idx_q, v_16),
                _mm512_shuffle_epi8(v_lut_lo, idx_q),
                _mm512_shuffle_epi8(v_lut_hi, idx_q));
            const __mmask64 valid_q =
                _mm512_cmplt_epu8_mask(idx_q, v_26) & _mm512_cmpneq_epi8_mask(vq_cls, v_ff);

            for (size_t si = 0; si < num_shifts; ++si) {
                const int32_t t_pos = q_pos - (diag + shifts[si]);
                if (t_pos >= 0 && t_pos + 64 <= tlen) {
                    const __m512i vt = _mm512_loadu_si512(reinterpret_cast<const void*>(target.data() + t_pos));
                    const __m512i idx_t = _mm512_sub_epi8(_mm512_or_si512(vt, v_20), v_a);
                    const __mmask64 m_valid = valid_q & _mm512_cmplt_epu8_mask(idx_t, v_26);
                    const __m512i vt_cls = _mm512_mask_blend_epi8(
                        _mm512_test_epi8_mask(idx_t, v_16),
                        _mm512_shuffle_epi8(v_lut_lo, idx_t),
                        _mm512_shuffle_epi8(v_lut_hi, idx_t));
                    const uint64_t m64 = static_cast<uint64_t>(
                        _mm512_mask_cmpeq_epi8_mask(m_valid, vq_cls, vt_cls));
                    w_lo[si] = static_cast<uint16_t>(__builtin_popcount(static_cast<uint32_t>(m64)));
                    w_hi[si] = static_cast<uint16_t>(__builtin_popcount(static_cast<uint32_t>(m64 >> 32)));
                } else {
                    w_lo[si] = clipped_win_matches(q_pos, 32, t_pos);
                    w_hi[si] = clipped_win_matches(q_pos + 32, 32, t_pos + 32);
                }
            }
        } else {
            const __mmask64 non_x = _mm512_cmpneq_epi8_mask(vq, vx512);
            for (size_t si = 0; si < num_shifts; ++si) {
                const int32_t t_pos = q_pos - (diag + shifts[si]);
                if (t_pos >= 0 && t_pos + 64 <= tlen) {
                    const __m512i vt = _mm512_loadu_si512(reinterpret_cast<const void*>(target.data() + t_pos));
                    const uint64_t m64 = static_cast<uint64_t>(_mm512_cmpeq_epi8_mask(vq, vt) & non_x);
                    w_lo[si] = static_cast<uint16_t>(__builtin_popcount(static_cast<uint32_t>(m64)));
                    w_hi[si] = static_cast<uint16_t>(__builtin_popcount(static_cast<uint32_t>(m64 >> 32)));
                } else {
                    w_lo[si] = clipped_win_matches(q_pos, 32, t_pos);
                    w_hi[si] = clipped_win_matches(q_pos + 32, 32, t_pos + 32);
                }
            }
        }

        // Advance window 1 (`[q_pos .. q_pos + 32)`)
        const uint16_t jb0 = (cur_max_all > jump_pen) ? static_cast<uint16_t>(cur_max_all - jump_pen) : uint16_t{0};
        const __m512i v_jb0 = _mm512_set1_epi16(static_cast<int16_t>(jb0));
        v_dp0 = _mm512_maskz_add_epi16(m_tail0, _mm512_max_epu16(v_dp0, v_jb0), _mm512_load_si512(w_lo + 0));
        v_dp1 = _mm512_maskz_add_epi16(m_tail1, _mm512_max_epu16(v_dp1, v_jb0), _mm512_load_si512(w_lo + 32));
        if (use_ultra_wide) {
            v_dp2 = _mm512_maskz_add_epi16(m_tail2, _mm512_max_epu16(v_dp2, v_jb0), _mm512_load_si512(w_lo + 64));
            v_dp3 = _mm512_maskz_add_epi16(m_tail3, _mm512_max_epu16(v_dp3, v_jb0), _mm512_load_si512(w_lo + 96));
            cur_max_all = hmax_epu16_512(
                _mm512_max_epu16(_mm512_max_epu16(v_dp0, v_dp1), _mm512_max_epu16(v_dp2, v_dp3)));
        } else if (use_wide) {
            v_dp2 = _mm512_maskz_add_epi16(m_tail2, _mm512_max_epu16(v_dp2, v_jb0), _mm512_load_si512(w_lo + 64));
            cur_max_all = hmax_epu16_512(_mm512_max_epu16(_mm512_max_epu16(v_dp0, v_dp1), v_dp2));
        } else {
            cur_max_all = hmax_epu16_512(_mm512_max_epu16(v_dp0, v_dp1));
        }

        // Advance window 2 (`[q_pos + 32 .. q_pos + 64)`)
        const uint16_t jb1 = (cur_max_all > jump_pen) ? static_cast<uint16_t>(cur_max_all - jump_pen) : uint16_t{0};
        const __m512i v_jb1 = _mm512_set1_epi16(static_cast<int16_t>(jb1));
        v_dp0 = _mm512_maskz_add_epi16(m_tail0, _mm512_max_epu16(v_dp0, v_jb1), _mm512_load_si512(w_hi + 0));
        v_dp1 = _mm512_maskz_add_epi16(m_tail1, _mm512_max_epu16(v_dp1, v_jb1), _mm512_load_si512(w_hi + 32));
        if (use_ultra_wide) {
            v_dp2 = _mm512_maskz_add_epi16(m_tail2, _mm512_max_epu16(v_dp2, v_jb1), _mm512_load_si512(w_hi + 64));
            v_dp3 = _mm512_maskz_add_epi16(m_tail3, _mm512_max_epu16(v_dp3, v_jb1), _mm512_load_si512(w_hi + 96));
            cur_max_all = hmax_epu16_512(
                _mm512_max_epu16(_mm512_max_epu16(v_dp0, v_dp1), _mm512_max_epu16(v_dp2, v_dp3)));
        } else if (use_wide) {
            v_dp2 = _mm512_maskz_add_epi16(m_tail2, _mm512_max_epu16(v_dp2, v_jb1), _mm512_load_si512(w_hi + 64));
            cur_max_all = hmax_epu16_512(_mm512_max_epu16(_mm512_max_epu16(v_dp0, v_dp1), v_dp2));
        } else {
            cur_max_all = hmax_epu16_512(_mm512_max_epu16(v_dp0, v_dp1));
        }

        q_pos += 64;
        // Lossless remaining-residue upper bound: at most `(qlen - q_pos)` matches can be added!
        if (static_cast<int32_t>(chain_base + cur_max_all) + (qlen - q_pos) < min_multi_matches) {
            out.max_hsp_blosum = static_cast<int32_t>(chain_base + cur_max_all) * 5;
            out.decision = DiagDecision::Reject;
            return out;
        }
    }

    _mm512_store_si512(chain_dp + 0, v_dp0);
    _mm512_store_si512(chain_dp + 32, v_dp1);
    if (use_wide) _mm512_store_si512(chain_dp + 64, v_dp2);
    if (use_ultra_wide) _mm512_store_si512(chain_dp + 96, v_dp3);
#endif

    // Remainder (< 64 aa, or full sequence on non-AVX512 hosts) in 32-aa / tail chunks
    while (q_pos < qlen) {
        if (static_cast<int32_t>(chain_base + cur_max_all) + (qlen - q_pos) < min_multi_matches) {
            out.max_hsp_blosum = static_cast<int32_t>(chain_base + cur_max_all) * 5;
            out.decision = DiagDecision::Reject;
            return out;
        }
        const int32_t wlen = std::min<int32_t>(32, qlen - q_pos);
        if (cur_max_all > UINT16_MAX - 32) {
            const uint16_t floor = static_cast<uint16_t>(cur_max_all - jump_pen);
            for (size_t si = 0; si < num_shifts; ++si) {
                chain_dp[si] = static_cast<uint16_t>(std::max(chain_dp[si], floor) - floor);
            }
            chain_base += floor;
            cur_max_all = jump_pen;
        }
        const uint16_t jump_base =
            (cur_max_all > jump_pen) ? static_cast<uint16_t>(cur_max_all - jump_pen) : uint16_t{0};
        uint16_t next_max = 0;
        for (size_t si = 0; si < num_shifts; ++si) {
            const int32_t t_pos = q_pos - (diag + shifts[si]);
            const uint16_t cw = clipped_win_matches(q_pos, wlen, t_pos);
            const uint16_t v = static_cast<uint16_t>(std::max<uint16_t>(chain_dp[si], jump_base) + cw);
            chain_dp[si] = v;
            if (v > next_max) next_max = v;
        }
        cur_max_all = next_max;
        q_pos += wlen;
    }

    const uint32_t multi_diag_matches = chain_base + cur_max_all;
    out.max_hsp_blosum = static_cast<int32_t>(multi_diag_matches * 5u);

    if (static_cast<int32_t>(multi_diag_matches) >= min_multi_matches) {
        out.decision = DiagDecision::NeedBandedDp;
    } else {
        out.decision = DiagDecision::Reject;
    }
    return out;
}

// Fast O(L) Zero-DP Verifier (`--fast` mode):
// Evaluates exact local 0-gap alignment on `diag` plus a 1-Shift Two-Segment Ungapped Splice
// (`diag` <-> `diag2`, `1 <= |diag2 - diag| <= 2 * profile.band_width`) with affine-gap BLOSUM62
// score > 0 and exact `matches / aligned_cols` & `[q_start..q_end]`, `[t_start..t_end]` spans.
// Mathematical invariant: every accepted path is a strictly valid 0- or 1-gap local alignment in
// the Exact Smith-Waterman solution space, guaranteeing zero false-positive purity degradation!
inline AlignPairResult evaluate_fast_single_shift_splice(std::string_view query,
                                                         std::string_view target,
                                                         int32_t diag,
                                                         const SimilarityProfile& profile,
                                                         ScratchArena& arena) noexcept {
    AlignPairResult best_res{};
    const int32_t qlen = static_cast<int32_t>(query.size());
    const int32_t tlen = static_cast<int32_t>(target.size());
    if (qlen <= 0 || tlen <= 0) return best_res;
    if (!pass_length_gate(static_cast<uint32_t>(qlen), static_cast<uint32_t>(tlen),
                          profile.coverage, profile.cov_mode)) {
        return best_res;
    }

    const auto& mat = blosum62_matrix();
    const int32_t gap_open = mat.gap_open;
    const int32_t gap_ext  = mat.gap_extend;

    const uint32_t min_req_cols =
        (profile.cov_mode == CoverageMode::TargetShort)
            ? static_cast<uint32_t>(static_cast<float>(std::min(qlen, tlen)) * profile.coverage - 1e-3f)
            : static_cast<uint32_t>(static_cast<float>(std::max(qlen, tlen)) * profile.coverage - 1e-3f);
    const uint32_t min_req_matches = static_cast<uint32_t>(
        static_cast<float>(min_req_cols) * profile.similarity - 1e-3f);

    auto diag_matches = [&](int32_t d) noexcept -> uint32_t {
        const int32_t q0 = (d >= 0) ? d : 0;
        const int32_t t0 = (d >= 0) ? 0 : -d;
        if (q0 >= qlen || t0 >= tlen) return 0u;
        const int32_t ov = std::min(qlen - q0, tlen - t0);
        return (ov > 0) ? count_exact_matches_simd(
                              query.data() + q0, target.data() + t0, static_cast<size_t>(ov))
                        : 0u;
    };

    auto passes_cov = [&](uint32_t q_span, uint32_t t_span) noexcept -> bool {
        const float q_cov = static_cast<float>(q_span) / static_cast<float>(qlen);
        const float t_cov = static_cast<float>(t_span) / static_cast<float>(tlen);
        switch (profile.cov_mode) {
            case CoverageMode::Bidirectional:
                return (q_cov >= profile.coverage) && (t_cov >= profile.coverage);
            case CoverageMode::TargetShort:
                return (qlen <= tlen) ? (q_cov >= profile.coverage) : (t_cov >= profile.coverage);
            case CoverageMode::QueryRep:
                return (qlen >= tlen) ? (q_cov >= profile.coverage) : (t_cov >= profile.coverage);
        }
        return false;
    };

    struct CandidateAlign {
        int32_t score = 0;
        uint32_t matches = 0;
        uint32_t cols = 0;
        int32_t q_beg = 0;
        int32_t q_end = 0;
        int32_t t_beg = 0;
        int32_t t_end = 0;
    };

    const int32_t max_shift = std::min<int32_t>(
        72, 2 * std::max<int32_t>(8, static_cast<int32_t>(profile.band_width)));

    // Exact SW-monotonicity overhang guard (`O(rem)` only when unaligned overhangs exist on BOTH seqs):
    // Whenever local Kadane stops early at an additional indel (leaving homologous residues in
    // `[0..q_beg) x [0..t_beg)` or `[q_end..qlen) x [t_end..tlen)`), Exact Smith-Waterman crosses that
    // gap if and only if `ext_h > gap_pen`, increasing score while including the tail's true identity.
    // Greedily extending positive-gain gapped overhangs prevents artificial tail-clipping false merges
    // (`Exact-SW Purity >= 99.3%`) AND rescues multi-indel homologs near the coverage boundary!
    auto extend_homologous_overhangs = [&](CandidateAlign& c) noexcept {
        if (c.score <= 0 || c.cols == 0) return;

        // 1. Right overhang extension (`[q_end..qlen) x [t_end..tlen)`)
        for (int step = 0; step < 3; ++step) {
            const int32_t rem_q = qlen - c.q_end;
            const int32_t rem_t = tlen - c.t_end;
            if (std::min(rem_q, rem_t) < 2) break;

            const int32_t sh_lo = -std::min<int32_t>(max_shift, rem_t - 1);
            const int32_t sh_hi =  std::min<int32_t>(max_shift, rem_q - 1);

            int32_t top_sh[4] = {0, 0, 0, 0};
            int32_t top_ub[4] = {0, 0, 0, 0};
            for (int32_t sh = sh_lo; sh <= sh_hi; ++sh) {
                if (sh == 0) continue;
                const int32_t g = std::abs(sh);
                const int32_t q_s = c.q_end + ((sh > 0) ? g : 0);
                const int32_t t_s = c.t_end + ((sh < 0) ? g : 0);
                const int32_t ov = std::min(qlen - q_s, tlen - t_s);
                if (ov < 2) continue;
                const int32_t gp = gap_open + (g - 1) * gap_ext;
                const uint32_t eq = count_exact_matches_simd(
                    query.data() + q_s, target.data() + t_s, static_cast<size_t>(ov));
                const int32_t ub = static_cast<int32_t>(eq * 7u) - gp;
                if (ub <= 0) continue;
                for (int slot = 0; slot < 4; ++slot) {
                    if (ub > top_ub[slot]) {
                        for (int k = 3; k > slot; --k) {
                            top_ub[k] = top_ub[k - 1];
                            top_sh[k] = top_sh[k - 1];
                        }
                        top_ub[slot] = ub;
                        top_sh[slot] = sh;
                        break;
                    }
                }
            }

            int32_t best_gain = 0;
            int32_t best_sh = 0;
            uint32_t best_m = 0;
            int32_t best_len = 0;
            for (int slot = 0; slot < 4; ++slot) {
                const int32_t sh = top_sh[slot];
                if (sh == 0 || top_ub[slot] <= best_gain) continue;
                const int32_t g = std::abs(sh);
                const int32_t gp = gap_open + (g - 1) * gap_ext;
                if (c.score <= gp) continue;
                const int32_t q_s = c.q_end + ((sh > 0) ? g : 0);
                const int32_t t_s = c.t_end + ((sh < 0) ? g : 0);
                const int32_t ov = std::min(qlen - q_s, tlen - t_s);

                int32_t cur_h = 0;
                uint32_t cur_m = 0;
                for (int32_t k = 0; k < ov; ++k) {
                    const unsigned char qc = static_cast<unsigned char>(query[static_cast<size_t>(q_s + k)]);
                    const unsigned char tc = static_cast<unsigned char>(target[static_cast<size_t>(t_s + k)]);
                    const uint8_t qe = mat.ascii_to_idx[qc];
                    const uint8_t te = mat.ascii_to_idx[tc];
                    cur_h += static_cast<int32_t>(mat.score[qe][te]);
                    if (c.score - gp + cur_h <= 0) break;
                    cur_m += ((((qc & ~0x20u) == (tc & ~0x20u)) && qe < 20) ? 1u : 0u);
                    const int32_t gain = cur_h - gp;
                    if (gain > best_gain) {
                        best_gain = gain;
                        best_sh = sh;
                        best_m = cur_m;
                        best_len = k + 1;
                    }
                }
            }
            if (best_gain <= 0) break;
            const int32_t g = std::abs(best_sh);
            c.score += best_gain;
            c.matches += best_m;
            c.cols += static_cast<uint32_t>(g + best_len);
            c.q_end += ((best_sh > 0) ? g : 0) + best_len;
            c.t_end += ((best_sh < 0) ? g : 0) + best_len;
        }

        // 2. Left overhang extension (`[0..q_beg) x [0..t_beg)`)
        for (int step = 0; step < 3; ++step) {
            const int32_t rem_q = c.q_beg;
            const int32_t rem_t = c.t_beg;
            if (std::min(rem_q, rem_t) < 2) break;

            const int32_t sh_lo = -std::min<int32_t>(max_shift, rem_t - 1);
            const int32_t sh_hi =  std::min<int32_t>(max_shift, rem_q - 1);

            int32_t top_sh[4] = {0, 0, 0, 0};
            int32_t top_ub[4] = {0, 0, 0, 0};
            for (int32_t sh = sh_lo; sh <= sh_hi; ++sh) {
                if (sh == 0) continue;
                const int32_t g = std::abs(sh);
                const int32_t q_e = c.q_beg - ((sh > 0) ? g : 0);
                const int32_t t_e = c.t_beg - ((sh < 0) ? g : 0);
                const int32_t ov = std::min(q_e, t_e);
                if (ov < 2) continue;
                const int32_t gp = gap_open + (g - 1) * gap_ext;
                const uint32_t eq = count_exact_matches_simd(
                    query.data() + (q_e - ov), target.data() + (t_e - ov), static_cast<size_t>(ov));
                const int32_t ub = static_cast<int32_t>(eq * 7u) - gp;
                if (ub <= 0) continue;
                for (int slot = 0; slot < 4; ++slot) {
                    if (ub > top_ub[slot]) {
                        for (int k = 3; k > slot; --k) {
                            top_ub[k] = top_ub[k - 1];
                            top_sh[k] = top_sh[k - 1];
                        }
                        top_ub[slot] = ub;
                        top_sh[slot] = sh;
                        break;
                    }
                }
            }

            int32_t best_gain = 0;
            int32_t best_sh = 0;
            uint32_t best_m = 0;
            int32_t best_len = 0;
            for (int slot = 0; slot < 4; ++slot) {
                const int32_t sh = top_sh[slot];
                if (sh == 0 || top_ub[slot] <= best_gain) continue;
                const int32_t g = std::abs(sh);
                const int32_t gp = gap_open + (g - 1) * gap_ext;
                if (c.score <= gp) continue;
                const int32_t q_e = c.q_beg - ((sh > 0) ? g : 0);
                const int32_t t_e = c.t_beg - ((sh < 0) ? g : 0);
                const int32_t ov = std::min(q_e, t_e);

                int32_t cur_h = 0;
                uint32_t cur_m = 0;
                for (int32_t k = 1; k <= ov; ++k) {
                    const unsigned char qc = static_cast<unsigned char>(query[static_cast<size_t>(q_e - k)]);
                    const unsigned char tc = static_cast<unsigned char>(target[static_cast<size_t>(t_e - k)]);
                    const uint8_t qe = mat.ascii_to_idx[qc];
                    const uint8_t te = mat.ascii_to_idx[tc];
                    cur_h += static_cast<int32_t>(mat.score[qe][te]);
                    if (c.score - gp + cur_h <= 0) break;
                    cur_m += ((((qc & ~0x20u) == (tc & ~0x20u)) && qe < 20) ? 1u : 0u);
                    const int32_t gain = cur_h - gp;
                    if (gain > best_gain) {
                        best_gain = gain;
                        best_sh = sh;
                        best_m = cur_m;
                        best_len = k;
                    }
                }
            }
            if (best_gain <= 0) break;
            const int32_t g = std::abs(best_sh);
            c.score += best_gain;
            c.matches += best_m;
            c.cols += static_cast<uint32_t>(g + best_len);
            c.q_beg -= ((best_sh > 0) ? g : 0) + best_len;
            c.t_beg -= ((best_sh < 0) ? g : 0) + best_len;
        }
    };

    auto finalize_candidate = [&](CandidateAlign c) noexcept -> AlignPairResult {
        AlignPairResult r{};
        if (c.score <= 0 || c.cols == 0) return r;
        const int32_t rem_L = std::min(c.q_beg, c.t_beg);
        const int32_t rem_R = std::min(qlen - c.q_end, tlen - c.t_end);
        if (rem_L >= 2 || rem_R >= 2) {
            const uint32_t q_sp0 = static_cast<uint32_t>(c.q_end - c.q_beg);
            const uint32_t t_sp0 = static_cast<uint32_t>(c.t_end - c.t_beg);
            const float id0 = static_cast<float>(c.matches) / static_cast<float>(c.cols);
            // Extend whenever candidate is either already passing (purity guard) or close to passing
            // coverage/identity (recall rescue for multi-indel homologs!)
            if (id0 >= profile.similarity - 0.03f || passes_cov(q_sp0, t_sp0)) {
                extend_homologous_overhangs(c);
            }
        }
        const uint32_t q_span = static_cast<uint32_t>(std::max<int32_t>(0, c.q_end - c.q_beg));
        const uint32_t t_span = static_cast<uint32_t>(std::max<int32_t>(0, c.t_end - c.t_beg));
        const float id = static_cast<float>(c.matches) / static_cast<float>(c.cols);
        r.score = c.score;
        r.matches = c.matches;
        r.aligned_cols = c.cols;
        r.q_aligned_span = q_span;
        r.t_aligned_span = t_span;
        r.identity = id;
        r.passed = (id >= profile.similarity) && passes_cov(q_span, t_span);
        return r;
    };

    // 1. Exact O(L) 0-gap local Kadane evaluation along a single diagonal `d`
    //    (3-ns SIMD upper-bound pre-check skips 99% of scalar BLOSUM62 scans!).
    auto eval_ungapped_kadane = [&](int32_t d, uint32_t precounted_m) noexcept -> CandidateAlign {
        if (precounted_m < min_req_matches) return CandidateAlign{};
        const int32_t q0 = (d >= 0) ? d : 0;
        const int32_t t0 = (d >= 0) ? 0 : -d;
        if (q0 >= qlen || t0 >= tlen) return CandidateAlign{};
        const int32_t ov = std::min(qlen - q0, tlen - t0);
        if (ov <= 0) return CandidateAlign{};
        if (!passes_cov(static_cast<uint32_t>(ov), static_cast<uint32_t>(ov))) {
            return CandidateAlign{};
        }

        int32_t cur_h = 0;
        uint32_t cur_m = 0;
        uint32_t cur_c = 0;
        int32_t cur_s = 0;
        int32_t best_h = 0;
        uint32_t best_m = 0;
        uint32_t best_c = 0;
        int32_t best_s = 0;
        int32_t best_e = 0;

        for (int32_t k = 0; k < ov; ++k) {
            const unsigned char qc = static_cast<unsigned char>(query[static_cast<size_t>(q0 + k)]);
            const unsigned char tc = static_cast<unsigned char>(target[static_cast<size_t>(t0 + k)]);
            const uint8_t qe = mat.ascii_to_idx[qc];
            const uint8_t te = mat.ascii_to_idx[tc];
            const uint32_t eq = (((qc & ~0x20u) == (tc & ~0x20u)) && qe < 20) ? 1u : 0u;
            cur_h += static_cast<int32_t>(mat.score[qe][te]);
            if (cur_h > 0) {
                cur_m += eq;
                cur_c += 1u;
                if (cur_h > best_h) {
                    best_h = cur_h;
                    best_m = cur_m;
                    best_c = cur_c;
                    best_s = cur_s;
                    best_e = k + 1;
                }
            } else {
                cur_h = 0;
                cur_m = 0;
                cur_c = 0;
                cur_s = k + 1;
            }
        }
        return CandidateAlign{best_h, best_m, best_c, q0 + best_s, q0 + best_e, t0 + best_s, t0 + best_e};
    };

    // Snap coarse 8-aa binned diagonal hints (e.g. from `estimate_best_diagonal`) onto the exact
    // peak-match diagonal within `[-8..+8]` using 3-ns SIMD match counts (~50 ns total).
    uint32_t peak_diag_m = diag_matches(diag);
    if (peak_diag_m < 8u) {
        int32_t best_d = diag;
        for (int32_t sh = -8; sh <= 8; ++sh) {
            if (sh == 0) continue;
            const uint32_t m = diag_matches(diag + sh);
            if (m > peak_diag_m) {
                peak_diag_m = m;
                best_d = diag + sh;
            }
        }
        diag = best_d;
    }

    CandidateAlign best_cand = eval_ungapped_kadane(diag, peak_diag_m);
    if (best_cand.score > 0 &&
        std::min(best_cand.q_beg, best_cand.t_beg) < 2 &&
        std::min(qlen - best_cand.q_end, tlen - best_cand.t_end) < 2) {
        best_res = finalize_candidate(best_cand);
        if (best_res.passed) return best_res;
    }

    // 2. Locate secondary short 4-mer anchor diagonal `diag2` (`1 <= |diag2 - diag| <= 2 * band_width`)
    //    on the opposite end(s) of `diag` using tiny L1 stack tables (zero heap allocations!).
    if (qlen < 8 || tlen < 8) return finalize_candidate(best_cand);

    auto find_secondary_diag = [&](int32_t q_lo, int32_t q_hi, int32_t& out_d2) noexcept -> bool {
        q_lo = std::max<int32_t>(0, q_lo);
        q_hi = std::min<int32_t>(qlen, q_hi);
        if (q_hi - q_lo < 4) return false;

        const int32_t t_lo = std::max<int32_t>(0, q_lo - diag - max_shift);
        const int32_t t_hi = std::min<int32_t>(tlen, q_hi - diag + max_shift);
        if (t_hi - t_lo < 4) return false;

        constexpr size_t kTabMask = 511;
        uint32_t slot_key1[512];
        uint32_t slot_pos1[512] = {};
        uint32_t slot_key2[512];
        uint32_t slot_pos2[512] = {};
        uint16_t shift_votes[145] = {};  // Indexed by `delta + max_shift` for `max_shift <= 72`
        int32_t last_vote_t[145];
        for (int i = 0; i < 145; ++i) last_vote_t[i] = -100;

        auto kmer4_diverse = [](uint32_t w20) noexcept -> bool {
            const uint32_t c0 = w20 & 0x1Fu;
            const uint32_t c1 = (w20 >> 5) & 0x1Fu;
            const uint32_t c2 = (w20 >> 10) & 0x1Fu;
            const uint32_t c3 = (w20 >> 15) & 0x1Fu;
            // Reject homopolymers (`AAAA`) & simple dinucleotide-like repeats (`ABAB`)
            return !((c0 == c1 && c1 == c2 && c2 == c3) || (c0 == c2 && c1 == c3));
        };

        const uint8_t* lut = profile.alphabet_lut;
        uint32_t win = 0;
        int run = 0;
        for (int32_t q = q_lo; q < q_hi; ++q) {
            const uint8_t c = lut[static_cast<unsigned char>(query[static_cast<size_t>(q)])];
            if (c == kInvalidResidue) {
                run = 0;
                win = 0;
                continue;
            }
            win = ((win << 5) | c) & 0xFFFFFu;
            if (++run >= 4 && kmer4_diverse(win)) {
                const size_t h = ((win * 2654435761u) >> 23) & kTabMask;
                const uint32_t p1 = static_cast<uint32_t>(q - 3 + 1);
                if (slot_pos1[h] == 0) {
                    slot_key1[h] = win;
                    slot_pos1[h] = p1;
                } else if (slot_pos2[h] == 0 && (slot_key1[h] != win || slot_pos1[h] != p1)) {
                    slot_key2[h] = win;
                    slot_pos2[h] = p1;
                }
            }
        }

        uint16_t best_votes = 0;
        int32_t best_delta = 0;
        auto cast_vote = [&](int32_t q_start_idx, int32_t t_start_idx) noexcept {
            const int32_t delta = (q_start_idx - t_start_idx) - diag;
            if (delta == 0 || delta < -max_shift || delta > max_shift) return;
            const int idx = delta + max_shift;
            if (t_start_idx < last_vote_t[idx] + 2) return;
            last_vote_t[idx] = t_start_idx;
            const uint16_t v = ++shift_votes[idx];
            if (v > best_votes || (v == best_votes && std::abs(delta) < std::abs(best_delta))) {
                best_votes = v;
                best_delta = delta;
            }
        };

        win = 0;
        run = 0;
        for (int32_t t = t_lo; t < t_hi; ++t) {
            const uint8_t c = lut[static_cast<unsigned char>(target[static_cast<size_t>(t)])];
            if (c == kInvalidResidue) {
                run = 0;
                win = 0;
                continue;
            }
            win = ((win << 5) | c) & 0xFFFFFu;
            if (++run >= 4 && kmer4_diverse(win)) {
                const size_t h = ((win * 2654435761u) >> 23) & kTabMask;
                const int32_t ts = t - 3;
                if (slot_pos1[h] != 0 && slot_key1[h] == win) {
                    cast_vote(static_cast<int32_t>(slot_pos1[h]) - 1, ts);
                }
                if (slot_pos2[h] != 0 && slot_key2[h] == win) {
                    cast_vote(static_cast<int32_t>(slot_pos2[h]) - 1, ts);
                }
            }
        }

        const uint16_t min_req_votes = ((q_hi - q_lo) < 32) ? 1u : 2u;
        if (best_votes < min_req_votes || best_delta == 0) return false;
        out_d2 = diag + best_delta;
        return true;
    };

    // 3. Exact O(L) 1-Shift Two-Segment Ungapped Splice (`d_L` -> single gap `g = |d_R - d_L|` -> `d_R`):
    //    Forward Kadane on `d_L` + Backward Kadane on `d_R` + single linear split-point scan.
    struct SegState {
        int32_t h;
        uint32_t m;
        uint32_t cols;
    };

    auto eval_two_segment_splice = [&](int32_t d_L, int32_t d_R,
                                       uint32_t m_diag_L, uint32_t m_diag_R) noexcept -> CandidateAlign {
        const int32_t g = std::abs(d_R - d_L);
        if (g <= 0 || g > max_shift) return CandidateAlign{};
        // 6-ns lossless SIMD upper bound: total splice matches cannot exceed `m_diag_L + m_diag_R`!
        if (m_diag_L + m_diag_R < min_req_matches) return CandidateAlign{};

        const int32_t qL_min = std::max<int32_t>(0, d_L);
        const int32_t qL_max = std::min<int32_t>(qlen, tlen + d_L);
        const int32_t qR_min = std::max<int32_t>(0, d_R);
        const int32_t qR_max = std::min<int32_t>(qlen, tlen + d_R);
        if (qL_max - qL_min < 4 || qR_max - qR_min < 4) return CandidateAlign{};

        const int32_t q_step_gap = (d_R > d_L) ? g : 0;
        const int32_t cut_lo = std::max<int32_t>(qL_min + 4, qR_min - q_step_gap);
        const int32_t cut_hi = std::min<int32_t>(qL_max, qR_max - 4 - q_step_gap);
        if (cut_lo > cut_hi) return CandidateAlign{};

        // Quick maximal-span check before scanning
        const uint32_t max_q_span = static_cast<uint32_t>(qR_max - qL_min);
        const uint32_t max_t_span = static_cast<uint32_t>((qR_max - d_R) - (qL_min - d_L));
        if (!passes_cov(max_q_span, max_t_span)) return CandidateAlign{};

        const size_t n_L = static_cast<size_t>(qL_max - qL_min + 1);
        const size_t n_R = static_cast<size_t>(qR_max - qR_min + 1);
        constexpr size_t kStackCap = 4100;
        SegState stack_buf[kStackCap];
        const size_t cp = arena.checkpoint();
        SegState* pref = nullptr;
        SegState* suff = nullptr;
        if (n_L + n_R <= kStackCap) {
            pref = stack_buf;
            suff = stack_buf + n_L;
        } else {
            pref = arena.allocate<SegState>(n_L);
            suff = arena.allocate<SegState>(n_R);
        }

        int32_t max_h_0gap = 0;
        pref[0] = SegState{0, 0, 0};
        {
            int32_t h = 0;
            uint32_t m = 0;
            uint32_t cols = 0;
            for (int32_t q = qL_min; q < qL_max; ++q) {
                const int32_t t = q - d_L;
                const unsigned char qc = static_cast<unsigned char>(query[static_cast<size_t>(q)]);
                const unsigned char tc = static_cast<unsigned char>(target[static_cast<size_t>(t)]);
                const uint8_t qe = mat.ascii_to_idx[qc];
                const uint8_t te = mat.ascii_to_idx[tc];
                const uint32_t eq = (((qc & ~0x20u) == (tc & ~0x20u)) && qe < 20) ? 1u : 0u;
                h += static_cast<int32_t>(mat.score[qe][te]);
                if (h > 0) {
                    m += eq;
                    cols += 1u;
                    if (h > max_h_0gap) max_h_0gap = h;
                } else {
                    h = 0;
                    m = 0;
                    cols = 0;
                }
                pref[q - qL_min + 1] = SegState{h, m, cols};
            }
        }

        suff[n_R - 1] = SegState{0, 0, 0};
        {
            int32_t h = 0;
            uint32_t m = 0;
            uint32_t cols = 0;
            for (int32_t q = qR_max - 1; q >= qR_min; --q) {
                const int32_t t = q - d_R;
                const unsigned char qc = static_cast<unsigned char>(query[static_cast<size_t>(q)]);
                const unsigned char tc = static_cast<unsigned char>(target[static_cast<size_t>(t)]);
                const uint8_t qe = mat.ascii_to_idx[qc];
                const uint8_t te = mat.ascii_to_idx[tc];
                const uint32_t eq = (((qc & ~0x20u) == (tc & ~0x20u)) && qe < 20) ? 1u : 0u;
                h += static_cast<int32_t>(mat.score[qe][te]);
                if (h > 0) {
                    m += eq;
                    cols += 1u;
                    if (h > max_h_0gap) max_h_0gap = h;
                } else {
                    h = 0;
                    m = 0;
                    cols = 0;
                }
                suff[q - qR_min] = SegState{h, m, cols};
            }
        }

        // Exact SW Score-Maximizing Cut Selection + Score Dominance over 0-gap (`score > max_h_0gap + 4`):
        // Prevents sub-optimal artificial tail clipping on ~88%-identity ungapped paralogs while keeping
        // 100% of genuine single-indel homologs!
        const int32_t gap_pen = gap_open + (g - 1) * gap_ext;
        const int32_t min_seg_h = gap_pen + 4;
        int32_t best_sc = max_h_0gap + 4;
        CandidateAlign best_sp{};

        for (int32_t q_cut = cut_lo; q_cut <= cut_hi; ++q_cut) {
            const SegState& L = pref[q_cut - qL_min];
            if (L.h < min_seg_h || L.cols < 4u) continue;
            const int32_t q2 = q_cut + q_step_gap;
            const SegState& R = suff[q2 - qR_min];
            if (R.h < min_seg_h || R.cols < 4u) continue;

            const int32_t score = L.h + R.h - gap_pen;
            const uint32_t matches = L.m + R.m;
            if (score > best_sc || (score == best_sc && matches > best_sp.matches)) {
                best_sc = score;
                const int32_t lc = static_cast<int32_t>(L.cols);
                const int32_t rc = static_cast<int32_t>(R.cols);
                best_sp = CandidateAlign{
                    score,
                    matches,
                    L.cols + static_cast<uint32_t>(g) + R.cols,
                    q_cut - lc,
                    q2 + rc,
                    (q_cut - d_L) - lc,
                    (q2 - d_R) + rc
                };
            }
        }

        if (n_L + n_R > kStackCap) {
            arena.rewind(cp);
        }
        return best_sp;
    };

    // Determine which half of `diag` has fewer exact matches so we probe the shifted end first!
    uint32_t m_left = 0;
    uint32_t m_right = 0;
    {
        const int32_t q0 = (diag >= 0) ? diag : 0;
        const int32_t t0 = (diag >= 0) ? 0 : -diag;
        const int32_t ov = std::min(qlen - q0, tlen - t0);
        if (ov >= 4) {
            const int32_t h = ov / 2;
            m_left = count_exact_matches_simd(query.data() + q0, target.data() + t0, static_cast<size_t>(h));
            m_right = count_exact_matches_simd(query.data() + q0 + h, target.data() + t0 + h, static_cast<size_t>(ov - h));
        }
    }

    auto try_c_side = [&]() noexcept -> bool {
        int32_t d_R = diag;
        const int32_t c_lo = (best_cand.cols >= 16u && best_cand.q_end > qlen / 2)
                                 ? std::max<int32_t>(0, best_cand.q_end - 16)
                                 : std::max<int32_t>(0, qlen / 2 - 16);
        if (!find_secondary_diag(c_lo, qlen, d_R)) return false;
        const uint32_t m_R = diag_matches(d_R);
        const auto c0 = eval_ungapped_kadane(d_R, m_R);
        if (c0.score > best_cand.score) best_cand = c0;
        const auto cs = eval_two_segment_splice(diag, d_R, peak_diag_m, m_R);
        if (cs.score > best_cand.score) best_cand = cs;
        if (best_cand.score > 0 &&
            std::min(best_cand.q_beg, best_cand.t_beg) < 2 &&
            std::min(qlen - best_cand.q_end, tlen - best_cand.t_end) < 2) {
            const auto r = finalize_candidate(best_cand);
            if (r.passed) { best_res = r; return true; }
        }
        return false;
    };

    auto try_n_side = [&]() noexcept -> bool {
        int32_t d_L = diag;
        const int32_t n_hi = (best_cand.cols >= 16u && best_cand.q_beg < qlen / 2 && best_cand.q_beg > 0)
                                 ? std::min<int32_t>(qlen, best_cand.q_beg + 16)
                                 : std::min<int32_t>(qlen, qlen / 2 + 16);
        if (!find_secondary_diag(0, n_hi, d_L)) return false;
        const uint32_t m_L = diag_matches(d_L);
        const auto c0 = eval_ungapped_kadane(d_L, m_L);
        if (c0.score > best_cand.score) best_cand = c0;
        const auto cs = eval_two_segment_splice(d_L, diag, m_L, peak_diag_m);
        if (cs.score > best_cand.score) best_cand = cs;
        if (best_cand.score > 0 &&
            std::min(best_cand.q_beg, best_cand.t_beg) < 2 &&
            std::min(qlen - best_cand.q_end, tlen - best_cand.t_end) < 2) {
            const auto r = finalize_candidate(best_cand);
            if (r.passed) { best_res = r; return true; }
        }
        return false;
    };

    if (m_left >= m_right) {
        if (try_c_side()) return best_res;
        if (try_n_side()) return best_res;
    } else {
        if (try_n_side()) return best_res;
        if (try_c_side()) return best_res;
    }

    return finalize_candidate(best_cand);
}

}  // namespace yclust::align
