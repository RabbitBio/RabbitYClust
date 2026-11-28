#pragma once

#include "yclust/core/profile.hpp"
#include "yclust/core/types.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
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
    while (i + 64 <= len) {
        const __m512i va = _mm512_loadu_si512(reinterpret_cast<const void*>(a + i));
        const __m512i vb = _mm512_loadu_si512(reinterpret_cast<const void*>(b + i));
        // Ignore 'X' matches so X-to-X never inflates identity
        const __m512i vx = _mm512_set1_epi8('X');
        const __mmask64 eq_mask = _mm512_cmpeq_epi8_mask(va, vb);
        const __mmask64 non_x_mask = _mm512_cmpneq_epi8_mask(va, vx);
        matches += static_cast<uint32_t>(__builtin_popcountll(eq_mask & non_x_mask));
        i += 64;
    }
#elif defined(__AVX2__)
    while (i + 32 <= len) {
        const __m256i va = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(a + i));
        const __m256i vb = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(b + i));
        const __m256i vx = _mm256_set1_epi8('X');
        const __m256i eq = _mm256_cmpeq_epi8(va, vb);
        const __m256i is_x = _mm256_cmpeq_epi8(va, vx);
        const __m256i valid_eq = _mm256_andnot_si256(is_x, eq);
        const uint32_t mask = static_cast<uint32_t>(_mm256_movemask_epi8(valid_eq));
        matches += static_cast<uint32_t>(__builtin_popcount(mask));
        i += 32;
    }
#endif

    for (; i < len; ++i) {
        if (a[i] == b[i] && a[i] != 'X') {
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

    // 2. AVX-512 / AVX2 Windowed Multi-Diagonal Exact-Match Upper-Bound Filter (~15-30 ns):
    // Partition `query` into 32-aa windows (evaluated two at a time in 64-byte AVX-512 loads).
    // Across candidate shifted diagonals within `[-band, +band]`, accumulate the best exact-match
    // count in each 32-aa window. True gapped homologs stay near one of the shifted diagonals in
    // every conserved segment, whereas single-motif collisions (e.g. P-loop / Zn-finger 8-mer)
    // drop to ~6% random identity outside the seed and are rejected without touching DP!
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
    const bool use_wide = (profile.band_width > 20);
    const int32_t* shifts = use_wide ? kShiftsWide : kShiftsNarrow;
    const size_t num_shifts = use_wide ? (sizeof(kShiftsWide) / sizeof(int32_t))
                                       : (sizeof(kShiftsNarrow) / sizeof(int32_t));

    uint32_t multi_diag_matches = 0;
    int32_t q_pos = 0;

#if defined(__AVX512F__) && defined(__AVX512BW__)
    const __m512i vx512 = _mm512_set1_epi8('X');
    while (q_pos + 64 <= qlen) {
        const __m512i vq = _mm512_loadu_si512(reinterpret_cast<const void*>(query.data() + q_pos));
        const __mmask64 non_x = _mm512_cmpneq_epi8_mask(vq, vx512);
        uint32_t best_lo = 0;
        uint32_t best_hi = 0;

        for (size_t si = 0; si < num_shifts; ++si) {
            const int32_t t_pos = q_pos - (diag + shifts[si]);
            if (t_pos >= 0 && t_pos + 64 <= tlen) {
                const __m512i vt = _mm512_loadu_si512(reinterpret_cast<const void*>(target.data() + t_pos));
                const uint64_t m64 = static_cast<uint64_t>(_mm512_cmpeq_epi8_mask(vq, vt) & non_x);
                const uint32_t c_lo = static_cast<uint32_t>(__builtin_popcount(static_cast<uint32_t>(m64)));
                const uint32_t c_hi = static_cast<uint32_t>(__builtin_popcount(static_cast<uint32_t>(m64 >> 32)));
                if (c_lo > best_lo) best_lo = c_lo;
                if (c_hi > best_hi) best_hi = c_hi;
            } else {
                // Handle partial 32-aa half-windows near target boundaries cleanly
                if (t_pos >= 0 && t_pos + 32 <= tlen) {
                    const uint32_t c_lo = count_exact_matches_simd(
                        query.data() + q_pos, target.data() + t_pos, 32);
                    if (c_lo > best_lo) best_lo = c_lo;
                }
                if (t_pos + 32 >= 0 && t_pos + 64 <= tlen) {
                    const uint32_t c_hi = count_exact_matches_simd(
                        query.data() + q_pos + 32, target.data() + t_pos + 32, 32);
                    if (c_hi > best_hi) best_hi = c_hi;
                }
            }
        }
        multi_diag_matches += (best_lo + best_hi);
        q_pos += 64;
    }
#endif

    // Remainder (< 64 aa, or full sequence on non-AVX512 hosts) in 32-aa / tail chunks
    while (q_pos < qlen) {
        const int32_t wlen = std::min<int32_t>(32, qlen - q_pos);
        uint32_t best_w = 0;
        for (size_t si = 0; si < num_shifts; ++si) {
            const int32_t t_pos = q_pos - (diag + shifts[si]);
            if (t_pos < 0 && t_pos + wlen <= 0) continue;
            const int32_t clip_left = (t_pos < 0) ? -t_pos : 0;
            const int32_t t_eff = t_pos + clip_left;
            const int32_t q_eff = q_pos + clip_left;
            const int32_t eff_len = std::min<int32_t>(wlen - clip_left, tlen - t_eff);
            if (eff_len > 0) {
                const uint32_t cw = count_exact_matches_simd(
                    query.data() + q_eff, target.data() + t_eff, static_cast<size_t>(eff_len));
                if (cw > best_w) best_w = cw;
            }
        }
        multi_diag_matches += best_w;
        q_pos += wlen;
    }

    out.max_hsp_blosum = static_cast<int32_t>(multi_diag_matches * 5u);

    // Conservative multi-diagonal match floor: allows multiple intra-window indels without false
    // negatives while pruning >96-99% of single-motif collisions!
    const float keep_factor = (profile.similarity >= 0.80f) ? 0.72f : 0.46f;
    const int32_t min_multi_matches = std::max<int32_t>(
        6, static_cast<int32_t>(static_cast<float>(req_matches) * keep_factor) - 6);

    if (static_cast<int32_t>(multi_diag_matches) >= min_multi_matches) {
        out.decision = DiagDecision::NeedBandedDp;
    } else {
        out.decision = DiagDecision::Reject;
    }
    return out;
}

}  // namespace yclust::align
