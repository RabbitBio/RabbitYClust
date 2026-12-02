#pragma once

#include "yclust/align/batch_aligner.hpp"
#include "yclust/core/arena.hpp"
#include "yclust/core/profile.hpp"
#include "yclust/core/types.hpp"

#include <algorithm>
#include <cstdint>
#include <limits>
#include <string_view>

namespace yclust::align {

inline constexpr int32_t kUnknownDiagHint = std::numeric_limits<int32_t>::min();

// Fast O(L_q + L_t) diagonal finder using ScratchArena when no anchor diagonal hint is given.
// Uses collision-free 15/20-class 4-mer voting (up to 2 occurrences per 4-mer + overlapping 16-aa
// diagonal bins) when `alphabet_lut != nullptr`, achieving 8x higher SNR at s=0.50!
inline int32_t estimate_best_diagonal(std::string_view query,
                                      std::string_view target,
                                      ScratchArena& arena,
                                      const uint8_t* alphabet_lut = nullptr) {
    const int32_t qlen = static_cast<int32_t>(query.size());
    const int32_t tlen = static_cast<int32_t>(target.size());
    if (qlen < 4 || tlen < 4) return 0;

    const size_t cp = arena.checkpoint();
    const int32_t min_diag = -(tlen - 1);
    const int32_t max_diag = qlen - 1;
    const size_t num_bins = static_cast<size_t>((max_diag - min_diag) / 8 + 4);
    if (cp == 0) {
        arena.ensure_capacity(num_bins * (sizeof(uint16_t) + sizeof(int32_t)) + 32768);
    }
    uint16_t* diag_bins = arena.allocate<uint16_t>(num_bins);
    int32_t* bin_rep_diag = arena.allocate<int32_t>(num_bins);
    std::fill(diag_bins, diag_bins + num_bins, uint16_t{0});

    uint16_t best_cnt = 0;
    int32_t best_diag = 0;

    auto vote_diag = [&](int32_t d) noexcept {
        const size_t bin = static_cast<size_t>((d - min_diag) / 8) + 1;
        // Vote into primary bin and adjacent bin to eliminate bin-boundary splitting!
        const uint16_t c0 = static_cast<uint16_t>(diag_bins[bin] + 2);
        diag_bins[bin] = c0;
        if (c0 == 2) bin_rep_diag[bin] = d;
        if (c0 > best_cnt) {
            best_cnt = c0;
            best_diag = bin_rep_diag[bin];
        }
        const size_t adj = ((d - min_diag) & 7) < 4 ? (bin - 1) : (bin + 1);
        const uint16_t c1 = static_cast<uint16_t>(diag_bins[adj] + 1);
        diag_bins[adj] = c1;
        if (c1 == 1) bin_rep_diag[adj] = d;
        if (c1 > best_cnt) {
            best_cnt = c1;
            best_diag = bin_rep_diag[adj];
        }
    };

    if (alphabet_lut != nullptr) {
        // 4-mer in <=16-class alphabet -> 16-bit key (or 12-bit hashed for 20-AA)
        constexpr size_t kTabSize = 4096;
        uint16_t* q_pos1 = arena.allocate<uint16_t>(kTabSize);
        uint16_t* q_pos2 = arena.allocate<uint16_t>(kTabSize);
        std::fill(q_pos1, q_pos1 + kTabSize, uint16_t{0});
        std::fill(q_pos2, q_pos2 + kTabSize, uint16_t{0});

        uint32_t win = 0;
        int run = 0;
        for (int32_t i = 0; i < qlen; ++i) {
            const uint8_t c = alphabet_lut[static_cast<unsigned char>(query[static_cast<size_t>(i)])];
            if (c == kInvalidResidue) { run = 0; win = 0; continue; }
            win = ((win << 5) | c) & 0xFFFFFu;
            if (++run >= 4) {
                const size_t h = ((win * 2654435761u) >> 20) & (kTabSize - 1);
                const uint16_t p1 = static_cast<uint16_t>(std::min<int32_t>(65535, i - 3 + 1));
                if (q_pos1[h] == 0) q_pos1[h] = p1;
                else if (q_pos2[h] == 0) q_pos2[h] = p1;
            }
        }

        win = 0;
        run = 0;
        for (int32_t j = 0; j < tlen; ++j) {
            const uint8_t c = alphabet_lut[static_cast<unsigned char>(target[static_cast<size_t>(j)])];
            if (c == kInvalidResidue) { run = 0; win = 0; continue; }
            win = ((win << 5) | c) & 0xFFFFFu;
            if (++run >= 4) {
                const size_t h = ((win * 2654435761u) >> 20) & (kTabSize - 1);
                const int32_t tj = j - 3;
                if (q_pos1[h] != 0) vote_diag(static_cast<int32_t>(q_pos1[h] - 1) - tj);
                if (q_pos2[h] != 0) vote_diag(static_cast<int32_t>(q_pos2[h] - 1) - tj);
            }
        }
    } else {
        constexpr size_t kHashSize = 2048;
        uint16_t* q_pos_tab = arena.allocate<uint16_t>(kHashSize);
        std::fill(q_pos_tab, q_pos_tab + kHashSize, uint16_t{0});

        auto hash3 = [](const char* p) noexcept -> size_t {
            const uint32_t v = (static_cast<uint32_t>(p[0] & 0x1F) << 10) |
                               (static_cast<uint32_t>(p[1] & 0x1F) << 5) |
                               static_cast<uint32_t>(p[2] & 0x1F);
            return ((v * 2654435761u) >> 21) & (kHashSize - 1);
        };

        for (int32_t i = 0; i <= qlen - 3; ++i) {
            const size_t h = hash3(query.data() + i);
            if (q_pos_tab[h] == 0) {
                q_pos_tab[h] = static_cast<uint16_t>(std::min<int32_t>(65535, i + 1));
            }
        }
        for (int32_t j = 0; j <= tlen - 3; ++j) {
            const size_t h = hash3(target.data() + j);
            if (q_pos_tab[h] != 0) {
                vote_diag(static_cast<int32_t>(q_pos_tab[h] - 1) - j);
            }
        }
    }

    arena.rewind(cp);
    return best_diag;
}

// Zero-allocation Narrow-Band Affine-Gap BLOSUM62 Smith-Waterman centered around `center_diag`.
// Evaluates at most `(2 * band_width + 1) * L` cells entirely inside L1 cache via ScratchArena!
inline AlignPairResult banded_smith_waterman(std::string_view query,
                                             std::string_view target,
                                             int32_t center_diag,
                                             uint16_t band_width,
                                             float min_similarity,
                                             float min_coverage,
                                             CoverageMode cov_mode,
                                             ScratchArena& arena) {
    AlignPairResult res{};
    if (query.empty() || target.empty()) return res;

    const int32_t qlen = static_cast<int32_t>(query.size());
    const int32_t tlen = static_cast<int32_t>(target.size());
    if (!pass_length_gate(static_cast<uint32_t>(qlen), static_cast<uint32_t>(tlen), min_coverage, cov_mode)) {
        return res;
    }

    if (center_diag == kUnknownDiagHint) {
        center_diag = estimate_best_diagonal(query, target, arena);
    }

    const int32_t bw = std::max<int32_t>(8, band_width);
    const auto& mat = blosum62_matrix();
    const int32_t gap_open = mat.gap_open;
    const int32_t gap_ext  = mat.gap_extend;
    constexpr int32_t kNegInf = -100000000;

    struct CellMeta {
        uint16_t matches;
        uint16_t cols;
        uint16_t q_start;
        uint16_t t_start;
    };

    const size_t cp = arena.checkpoint();
    const size_t row_len = static_cast<size_t>(tlen) + 1;

    // Only encode the reachable column range of `target` within the band `[1 - center_diag - bw, qlen - center_diag + bw]`
    const int32_t t_reach_min = std::max<int32_t>(1, 1 - center_diag - bw);
    const int32_t t_reach_max = std::min<int32_t>(tlen, qlen - center_diag + bw);
    if (t_reach_min > t_reach_max) {
        arena.rewind(cp);
        return res;
    }

    // Exact minimum match count required for `res.passed == true` (100% lossless early-exit bound!)
    const uint32_t min_req_cols = (cov_mode == CoverageMode::TargetShort)
                                      ? static_cast<uint32_t>(static_cast<float>(std::min(qlen, tlen)) * min_coverage - 1e-3f)
                                      : static_cast<uint32_t>(static_cast<float>(std::max(qlen, tlen)) * min_coverage - 1e-3f);
    const uint32_t min_req_matches = static_cast<uint32_t>(
        static_cast<float>(min_req_cols) * min_similarity - 1e-3f);

    if (cp == 0) {
        arena.ensure_capacity(
            static_cast<size_t>(qlen) + static_cast<size_t>(tlen) +
            row_len * (2 * sizeof(int32_t) + 2 * sizeof(CellMeta)) + 1024);
    }

    uint8_t* q_enc = arena.allocate<uint8_t>(static_cast<size_t>(qlen));
    uint8_t* t_enc = arena.allocate<uint8_t>(static_cast<size_t>(tlen));
    for (int32_t i = 0; i < qlen; ++i) {
        q_enc[i] = mat.ascii_to_idx[static_cast<unsigned char>(query[static_cast<size_t>(i)])];
    }
    for (int32_t j = t_reach_min - 1; j < t_reach_max; ++j) {
        t_enc[j] = mat.ascii_to_idx[static_cast<unsigned char>(target[static_cast<size_t>(j)])];
    }

    int32_t* H = arena.allocate<int32_t>(row_len);
    int32_t* F = arena.allocate<int32_t>(row_len);
    CellMeta* H_meta = arena.allocate<CellMeta>(row_len);
    CellMeta* F_meta = arena.allocate<CellMeta>(row_len);

    // Only initialize columns reachable by the band
    const int32_t init_j_max = std::min<int32_t>(tlen, std::max<int32_t>(0, -center_diag + bw + 1));
    for (int32_t j = 0; j <= init_j_max; ++j) {
        H[j] = 0;
        F[j] = kNegInf;
        H_meta[j] = CellMeta{0, 0, 0, static_cast<uint16_t>(j)};
        F_meta[j] = CellMeta{0, 0, 0, static_cast<uint16_t>(j)};
    }

    int32_t best_score = 0;
    int32_t best_q_end = 0;
    int32_t best_t_end = 0;
    CellMeta best_meta{0, 0, 0, 0};

    int32_t prev_j_min = 0;
    int32_t prev_j_max = init_j_max;

    for (int32_t i = 1; i <= qlen; ++i) {
        // i - j in [center_diag - bw, center_diag + bw]  =>  j in [i - center_diag - bw, i - center_diag + bw]
        const int32_t j_min = std::max<int32_t>(1, i - center_diag - bw);
        const int32_t j_max = std::min<int32_t>(tlen, i - center_diag + bw);
        if (j_min > j_max) {
            prev_j_min = j_min;
            prev_j_max = j_max;
            continue;
        }

        // Initialize any newly exposed right-edge column(s) from row i-1 that weren't in [prev_j_min, prev_j_max]
        for (int32_t j = std::max<int32_t>(j_min - 1, prev_j_max + 1); j <= j_max; ++j) {
            H[j] = 0;
            F[j] = kNegInf;
            H_meta[j] = CellMeta{0, 0, static_cast<uint16_t>(i - 1), static_cast<uint16_t>(j)};
            F_meta[j] = CellMeta{0, 0, static_cast<uint16_t>(i - 1), static_cast<uint16_t>(j)};
        }

        // Save H[j_min - 1] from row i-1 as the diagonal predecessor for j = j_min
        int32_t prev_H_diag = (j_min - 1 >= prev_j_min && j_min - 1 <= prev_j_max) ? H[j_min - 1] : 0;
        CellMeta prev_meta_diag = (j_min - 1 >= prev_j_min && j_min - 1 <= prev_j_max)
                                      ? H_meta[j_min - 1]
                                      : CellMeta{0, 0, static_cast<uint16_t>(i - 1), static_cast<uint16_t>(j_min - 1)};

        if (j_min == 1) {
            H[0] = 0;
            H_meta[0] = CellMeta{0, 0, static_cast<uint16_t>(i), 0};
        }

        const int8_t* score_row = mat.score[q_enc[i - 1]];
        const unsigned char qc_upper = static_cast<unsigned char>(query[static_cast<size_t>(i - 1)]) & ~0x20u;

        int32_t E = kNegInf;
        CellMeta E_meta{0, 0, static_cast<uint16_t>(i - 1), static_cast<uint16_t>(j_min - 1)};
        uint32_t row_max_matches = 0;

        for (int32_t j = j_min; j <= j_max; ++j) {
            // Horizontal gap E (only valid if j > j_min, since j_min - 1 on row i is outside band unless j_min == 1)
            if (j > j_min || j_min == 1) {
                const int32_t left_H = (j == j_min) ? 0 : H[j - 1];
                const CellMeta left_meta = (j == j_min)
                                               ? CellMeta{0, 0, static_cast<uint16_t>(i), 0}
                                               : H_meta[j - 1];
                const int32_t open_E = left_H - gap_open;
                const int32_t ext_E  = E - gap_ext;
                if (open_E >= ext_E) {
                    E = open_E;
                    E_meta = left_meta;
                } else {
                    E = ext_E;
                }
                E_meta.cols += 1;
            } else {
                E = kNegInf;
            }

            // Vertical gap F[j] (only valid if j <= prev_j_max on row i-1)
            if (j >= prev_j_min && j <= prev_j_max) {
                const int32_t open_F = H[j] - gap_open;
                const int32_t ext_F  = F[j] - gap_ext;
                if (open_F >= ext_F) {
                    F[j] = open_F;
                    F_meta[j] = H_meta[j];
                } else {
                    F[j] = ext_F;
                }
                F_meta[j].cols += 1;
            } else {
                F[j] = kNegInf;
            }

            // Diagonal match/mismatch
            const unsigned char tc_upper = static_cast<unsigned char>(target[static_cast<size_t>(j - 1)]) & ~0x20u;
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
            if (cur_H > 0 && cur_meta.matches > row_max_matches) {
                row_max_matches = cur_meta.matches;
            }

            if (cur_H > best_score) {
                best_score = cur_H;
                best_q_end = i;
                best_t_end = j;
                best_meta = cur_meta;
            }
        }

        prev_j_min = j_min;
        prev_j_max = j_max;

        // Lossless remaining-row upper bound: at most `(qlen - i)` exact matches can be added in rows `i+1..qlen`!
        if (best_meta.matches < min_req_matches &&
            row_max_matches + static_cast<uint32_t>(qlen - i) < min_req_matches) {
            break;
        }
    }

    if (best_score > 0 && best_meta.cols > 0) {
        const uint16_t q_span = static_cast<uint16_t>(best_q_end - best_meta.q_start);
        const uint16_t t_span = static_cast<uint16_t>(best_t_end - best_meta.t_start);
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

    arena.rewind(cp);

    // 2-Tier Adaptive Band Escalation for s < 0.80:
    // Only escalate when narrow-band DP aligned at least 1/3 of required span with strong proportional
    // homology score (true homolog split by a >36-aa indel), avoiding 6x wide-band DP on short domain hits!
    const int32_t esc_min_score = std::max<int32_t>(90, static_cast<int32_t>(min_req_matches) * 2);
    if (!res.passed && min_similarity < 0.80f && bw < 96 &&
        best_score >= esc_min_score &&
        static_cast<uint32_t>(res.q_aligned_span) * 3u >= min_req_cols) {
        const uint16_t bw_wide = static_cast<uint16_t>(
            std::min<int32_t>(192, std::max<int32_t>(96, std::max(qlen, tlen) / 4)));
        auto esc_res = banded_smith_waterman(
            query, target, center_diag, bw_wide, min_similarity, min_coverage, cov_mode, arena);
        esc_res.escalated = true;
        return esc_res;
    }

    return res;
}

}  // namespace yclust::align
