#pragma once

#include "yclust/align/batch_aligner.hpp"
#include "yclust/align/dp_metrics.hpp"
#include "yclust/core/arena.hpp"
#include "yclust/core/profile.hpp"
#include "yclust/core/types.hpp"

#include <algorithm>
#include <cstdint>
#include <string_view>

namespace yclust::align {

// Exact unbanded Affine-Gap Smith-Waterman (Gotoh recurrence) with simultaneous exact-match &
// alignment-span tracking, backed entirely by ScratchArena (zero heap allocation).
// Serves as the 100% rigorous gold-standard reference for `yclust_audit` and unit verification.
inline AlignPairResult exact_smith_waterman(std::string_view query,
                                            std::string_view target,
                                            float min_similarity,
                                            float min_coverage,
                                            CoverageMode cov_mode,
                                            ScratchArena& arena) {
    AlignPairResult res{};
    if (query.empty() || target.empty()) return res;

    const uint32_t qlen = static_cast<uint32_t>(query.size());
    const uint32_t tlen = static_cast<uint32_t>(target.size());
    if (!pass_length_gate(qlen, tlen, min_coverage, cov_mode)) {
        return res;
    }

    const detail::DpKernel dp_kernel;
    const auto& mat = blosum62_matrix();
    const int32_t gap_open = mat.gap_open;      // Cost of length-1 gap (e.g. 11)
    const int32_t gap_ext  = mat.gap_extend;    // Cost of extending gap by 1 (e.g. 1)
    constexpr int32_t kNegInf = -100000000;

    struct CellMeta {
        uint16_t matches;
        uint16_t cols;
        uint16_t q_start;
        uint16_t t_start;
    };

    const size_t checkpoint = arena.checkpoint();
    const size_t row_len = static_cast<size_t>(tlen) + 1;
    if (checkpoint == 0) {
        arena.ensure_capacity(
            static_cast<size_t>(qlen) + static_cast<size_t>(tlen) +
            row_len * (2 * sizeof(int32_t) + 2 * sizeof(CellMeta)) + 1024);
    }

    uint8_t* q_enc = arena.allocate<uint8_t>(qlen);
    uint8_t* t_enc = arena.allocate<uint8_t>(tlen);
    for (uint32_t i = 0; i < qlen; ++i) {
        q_enc[i] = mat.ascii_to_idx[static_cast<unsigned char>(query[i])];
    }
    for (uint32_t j = 0; j < tlen; ++j) {
        t_enc[j] = mat.ascii_to_idx[static_cast<unsigned char>(target[j])];
    }

    int32_t* H = arena.allocate<int32_t>(row_len);
    int32_t* F = arena.allocate<int32_t>(row_len);
    CellMeta* H_meta = arena.allocate<CellMeta>(row_len);
    CellMeta* F_meta = arena.allocate<CellMeta>(row_len);

    for (size_t j = 0; j < row_len; ++j) {
        H[j] = 0;
        F[j] = kNegInf;
        H_meta[j] = CellMeta{0, 0, 0, static_cast<uint16_t>(j)};
        F_meta[j] = CellMeta{0, 0, 0, static_cast<uint16_t>(j)};
    }

    int32_t best_score = 0;
    uint32_t best_q_end = 0;
    uint32_t best_t_end = 0;
    CellMeta best_meta{0, 0, 0, 0};

    for (uint32_t i = 1; i <= qlen; ++i) {
        const int8_t* score_row = mat.score[q_enc[i - 1]];
        const unsigned char qc_upper = static_cast<unsigned char>(query[i - 1]) & ~0x20u;

        int32_t prev_H_diag = H[0];
        CellMeta prev_meta_diag = H_meta[0];

        H[0] = 0;
        H_meta[0] = CellMeta{0, 0, static_cast<uint16_t>(i), 0};

        int32_t E = kNegInf;
        CellMeta E_meta{0, 0, static_cast<uint16_t>(i - 1), 0};

        for (uint32_t j = 1; j <= tlen; ++j) {
            // Update E (horizontal gap in query / insertion in target)
            const int32_t open_E = H[j - 1] - gap_open;
            const int32_t ext_E  = E - gap_ext;
            if (open_E >= ext_E) {
                E = open_E;
                E_meta = H_meta[j - 1];
            } else {
                E = ext_E;
            }
            E_meta.cols += 1;

            // Update F[j] (vertical gap in target / deletion in query)
            const int32_t open_F = H[j] - gap_open;
            const int32_t ext_F  = F[j] - gap_ext;
            if (open_F >= ext_F) {
                F[j] = open_F;
                F_meta[j] = H_meta[j];
            } else {
                F[j] = ext_F;
            }
            F_meta[j].cols += 1;

            // Diagonal match/mismatch
            const unsigned char tc_upper = static_cast<unsigned char>(target[j - 1]) & ~0x20u;
            const bool is_exact_match = (qc_upper == tc_upper) && (q_enc[i - 1] < 20);
            const int32_t diag_score = prev_H_diag + static_cast<int32_t>(score_row[t_enc[j - 1]]);
            CellMeta diag_meta = prev_meta_diag;
            if (prev_H_diag == 0) {
                diag_meta = CellMeta{0, 0, static_cast<uint16_t>(i - 1), static_cast<uint16_t>(j - 1)};
            }
            diag_meta.cols += 1;
            if (is_exact_match) {
                diag_meta.matches += 1;
            }

            prev_H_diag = H[j];
            prev_meta_diag = H_meta[j];

            // Select max(0, diag_score, E, F[j])
            int32_t cur_H = 0;
            CellMeta cur_meta{0, 0, static_cast<uint16_t>(i), static_cast<uint16_t>(j)};

            if (diag_score > cur_H) {
                cur_H = diag_score;
                cur_meta = diag_meta;
            }
            if (E > cur_H) {
                cur_H = E;
                cur_meta = E_meta;
            }
            if (F[j] > cur_H) {
                cur_H = F[j];
                cur_meta = F_meta[j];
            }

            H[j] = cur_H;
            H_meta[j] = cur_meta;

            if (cur_H > best_score) {
                best_score = cur_H;
                best_q_end = i;
                best_t_end = j;
                best_meta = cur_meta;
            }
        }
    }

    if (best_score > 0 && best_meta.cols > 0) {
        const uint16_t q_span = static_cast<uint16_t>(best_q_end - best_meta.q_start);
        const uint16_t t_span = static_cast<uint16_t>(best_t_end - best_meta.t_start);
        // Sequence identity over aligned columns (standard BLAST / MMseqs2 / CD-HIT local definition)
        const float identity = static_cast<float>(best_meta.matches) / static_cast<float>(best_meta.cols);

        const float q_cov = static_cast<float>(q_span) / static_cast<float>(qlen);
        const float t_cov = static_cast<float>(t_span) / static_cast<float>(tlen);

        bool cov_ok = false;
        switch (cov_mode) {
            case CoverageMode::Bidirectional:
                cov_ok = (q_cov >= min_coverage) && (t_cov >= min_coverage);
                break;
            case CoverageMode::TargetShort:
                cov_ok = (qlen <= tlen) ? (q_cov >= min_coverage) : (t_cov >= min_coverage);
                break;
            case CoverageMode::QueryRep:
                cov_ok = (qlen >= tlen) ? (q_cov >= min_coverage) : (t_cov >= min_coverage);
                break;
        }

        res.score = best_score;
        res.matches = best_meta.matches;
        res.aligned_cols = best_meta.cols;
        res.q_aligned_span = q_span;
        res.t_aligned_span = t_span;
        res.identity = identity;
        res.passed = (identity >= min_similarity) && cov_ok;
    }

    arena.rewind(checkpoint);
    dp_kernel.unbanded(qlen, tlen);
    return res;
}

}  // namespace yclust::align
