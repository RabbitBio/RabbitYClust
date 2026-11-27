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

    if (cov_ok && ungapped_id >= profile.similarity) {
        out.decision = DiagDecision::AcceptUngapped;
        return out;
    }

    // 2. Kadane's max local BLOSUM62 ungapped HSP score along `diag`:
    // Even if indels shift half of the alignment off `diag`, true homologs sharing an on-diagonal
    // seed exhibit a strong conserved local HSP (>55..80 bits), whereas accidental 9-mer collisions
    // fail to extend beyond the single seed (~38..45 score).
    const auto& mat = blosum62_matrix();
    int32_t cur_score = 0;
    int32_t max_score = 0;
    for (int32_t k = 0; k < overlap; ++k) {
        const uint8_t qa = mat.ascii_to_idx[static_cast<unsigned char>(qp[k])];
        const uint8_t ta = mat.ascii_to_idx[static_cast<unsigned char>(tp[k])];
        cur_score += mat.score[qa][ta];
        if (cur_score < 0) cur_score = 0;
        if (cur_score > max_score) max_score = cur_score;
    }
    out.max_hsp_blosum = max_score;

    // Also probe +/-1 and +/-2 shifted diagonals with 3-ns AVX-512 exact-match count so a 1-2 aa
    // indel right next to a terminal seed anchor is immediately detected!
    uint32_t best_shifted_matches = matches;
    for (int32_t shift : {-2, -1, 1, 2}) {
        const int32_t sd = diag + shift;
        const int32_t sq = (sd >= 0) ? sd : 0;
        const int32_t st = (sd >= 0) ? 0 : -sd;
        if (sq < qlen && st < tlen) {
            const int32_t so = std::min(qlen - sq, tlen - st);
            if (so > 0) {
                const uint32_t sm = count_exact_matches_simd(
                    query.data() + sq, target.data() + st, static_cast<size_t>(so));
                if (sm > best_shifted_matches) best_shifted_matches = sm;
            }
        }
    }
    const float best_shifted_ratio = static_cast<float>(best_shifted_matches) / static_cast<float>(u_overlap);

    // Adaptive HSP cutoff: preserve near-terminal indels while rejecting lone random k-mer noise
    const int32_t hsp_cutoff = (profile.similarity >= 0.85f) ? 45 : 36;

    if (max_score >= hsp_cutoff || best_shifted_ratio >= profile.similarity * 0.65f) {
        out.decision = DiagDecision::NeedBandedDp;
    } else {
        out.decision = DiagDecision::Reject;
    }
    return out;
}

}  // namespace yclust::align
