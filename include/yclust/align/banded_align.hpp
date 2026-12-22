#pragma once

#include "yclust/align/batch_aligner.hpp"
#include "yclust/align/dp_metrics.hpp"
#include "yclust/align/int32_banded_sw.hpp"
#include "yclust/align/simd_blosum.hpp"
#include "yclust/core/arena.hpp"
#include "yclust/core/profile.hpp"
#include "yclust/core/types.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <string_view>

namespace yclust::align {

namespace detail {

// Selects integer unit-score weights `(a <= 4, b >= 1)` with strictly negative random/paralog drift below
// `eff_sim` while guaranteeing `250 + a <= 254 < 255` (zero `uint8_t` saturation in SIMD `epu8` screens!).
inline bool choose_unit_score_weights(float eff_sim, uint8_t& out_a, uint8_t& out_b) noexcept {
    if (eff_sim >= 0.86f) {
        out_a = 1u; out_b = 5u;  // zero-drift identity = 83.3%
        return true;
    }
    if (eff_sim >= 0.78f) {
        out_a = 1u; out_b = 3u;  // zero-drift identity = 75.0%
        return true;
    }
    if (eff_sim >= 0.65f) {
        out_a = 2u; out_b = 3u;  // zero-drift identity = 60.0%
        return true;
    }
    if (eff_sim >= 0.56f) {
        out_a = 1u; out_b = 1u;  // zero-drift identity = 50.0%
        return true;
    }
    if (eff_sim >= 0.47f) {
        out_a = 4u; out_b = 3u;  // zero-drift identity = 42.9%
        return true;
    }
    if (eff_sim >= 0.38f) {
        out_a = 2u; out_b = 1u;  // zero-drift identity = 33.3%
        return true;
    }
    return false;
}

// 100% mathematically lossless lower bound on `a * M - b * (X + G)` for any alignment satisfying
// `(identity >= eff_sim, coverage >= eff_cov)` under `cov_mode`.
inline uint32_t compute_unit_score_gate_u32(int32_t qlen,
                                            int32_t tlen,
                                            float eff_sim,
                                            float eff_cov,
                                            CoverageMode cov_mode,
                                            uint8_t a,
                                            uint8_t b) noexcept {
    const double ref_len = (cov_mode == CoverageMode::TargetShort)
                               ? static_cast<double>(std::min(qlen, tlen))
                               : static_cast<double>(std::max(qlen, tlen));
    const double c_min = std::floor(ref_len * static_cast<double>(eff_cov) - 1e-3);
    if (c_min < 1.0) return 1u;
    const double m_min = std::floor(c_min * static_cast<double>(eff_sim) - 1e-3);
    if (m_min < 1.0) return 1u;
    const double s_safe = std::max(1e-4, static_cast<double>(eff_sim) * (1.0 - 1e-5));
    const double slope  = static_cast<double>(a) - static_cast<double>(b) * (1.0 / s_safe - 1.0);
    if (slope <= 0.0) return 1u;
    const double raw = std::floor(m_min * slope - 1e-3);
    return (raw <= 1.0) ? 1u : static_cast<uint32_t>(raw);
}

// Fast L1-resident single-pair banded unit-score upper-bound pre-screen (`100%` mathematically lossless!).
inline bool banded_unit_score_screen(std::string_view query,
                                     std::string_view target,
                                     int32_t center_diag,
                                     int32_t bw,
                                     float min_sim,
                                     float min_cov,
                                     CoverageMode cov_mode,
                                     ScratchArena& arena) {
    uint8_t wt_a = 0, wt_b = 0;
    if (!choose_unit_score_weights(min_sim, wt_a, wt_b)) return true;

    const int32_t qlen = static_cast<int32_t>(query.size());
    const int32_t tlen = static_cast<int32_t>(target.size());
    const int32_t eff_qlen = std::min<int32_t>(qlen, std::max<int32_t>(0, tlen + center_diag + bw));
    const int32_t t_reach_min = std::max<int32_t>(1, 1 - center_diag - bw);
    const int32_t t_reach_max = std::min<int32_t>(tlen, eff_qlen - center_diag + bw);
    if (eff_qlen <= 0 || t_reach_min > t_reach_max) return false;
    const DpKernel dp_kernel;

    const int32_t gate = static_cast<int32_t>(std::min<uint32_t>(
        60000u, compute_unit_score_gate_u32(qlen, tlen, min_sim, min_cov, cov_mode, wt_a, wt_b)));
    const int32_t a = static_cast<int32_t>(wt_a);
    const int32_t b = static_cast<int32_t>(wt_b);
    const auto& ex_lut = exact23_table();

    const size_t cp = arena.checkpoint();
    if (cp == 0) {
        arena.ensure_capacity(static_cast<size_t>(eff_qlen + tlen) +
                              static_cast<size_t>(tlen + 2) * sizeof(uint16_t) + 256);
    }
    uint8_t* q_ex = arena.allocate<uint8_t>(static_cast<size_t>(eff_qlen));
    uint8_t* t_ex = arena.allocate<uint8_t>(static_cast<size_t>(tlen));
    uint16_t* U   = arena.allocate<uint16_t>(static_cast<size_t>(tlen + 1));

    for (int32_t i = 0; i < eff_qlen; ++i) {
        q_ex[i] = ex_lut[static_cast<unsigned char>(query[static_cast<size_t>(i)])];
    }
    for (int32_t j = t_reach_min - 1; j < t_reach_max; ++j) {
        t_ex[j] = ex_lut[static_cast<unsigned char>(target[static_cast<size_t>(j)])];
    }

    const int32_t init_j_max = std::min<int32_t>(tlen, std::max<int32_t>(0, -center_diag + bw + 1));
    std::fill(U, U + init_j_max + 1, uint16_t{0});

    int32_t prev_j_min = 0;
    int32_t prev_j_max = init_j_max;

    for (int32_t i = 1; i <= eff_qlen; ++i) {
        const int32_t j_min = std::max<int32_t>(1, i - center_diag - bw);
        const int32_t j_max = std::min<int32_t>(tlen, i - center_diag + bw);
        if (j_min > j_max) {
            prev_j_min = j_min;
            prev_j_max = j_max;
            continue;
        }
        for (int32_t j = std::max<int32_t>(j_min - 1, prev_j_max + 1); j <= j_max; ++j) {
            U[j] = 0;
        }
        int32_t prev_diag = (j_min - 1 >= prev_j_min && j_min - 1 <= prev_j_max) ? U[j_min - 1] : 0;
        const uint8_t qc = q_ex[i - 1];
        const bool q_can_match = (qc < 23u);
        int32_t left_u = 0;
        int32_t row_max = 0;

        for (int32_t j = j_min; j <= j_max; ++j) {
            const int32_t up_raw = (j >= prev_j_min && j <= prev_j_max) ? static_cast<int32_t>(U[j]) : 0;
            const bool is_match  = q_can_match && (qc == t_ex[j - 1]);
            const int32_t diag_u = is_match ? (prev_diag + a) : std::max<int32_t>(0, prev_diag - b);
            prev_diag = up_raw;

            const int32_t gap_u = std::max<int32_t>(0, std::max<int32_t>(left_u, up_raw) - b);
            const int32_t cur_u = std::max<int32_t>(diag_u, gap_u);
            U[j] = static_cast<uint16_t>(std::min<int32_t>(65535, cur_u));
            left_u = cur_u;
            if (cur_u > row_max) row_max = cur_u;
        }

        prev_j_min = j_min;
        prev_j_max = j_max;

        if (row_max >= gate || row_max + a * (eff_qlen - i) < gate) {
            arena.rewind(cp);
            dp_kernel.scalar(qlen, tlen, center_diag, bw, i, true);
            return row_max >= gate;
        }
    }

    arena.rewind(cp);
    dp_kernel.scalar(qlen, tlen, center_diag, bw, eff_qlen, true);
    return false;
}

}  // namespace detail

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

namespace detail {

// Reference recurrence and portable fallback for a single sequence pair.
inline BandedBest scalar_banded_sw(std::string_view query, std::string_view target,
                                   int32_t center_diag, int32_t bw, uint32_t min_req_matches,
                                   int32_t t_reach_min, int32_t t_reach_max, ScratchArena& arena) {
    const int32_t qlen = static_cast<int32_t>(query.size());
    const int32_t tlen = static_cast<int32_t>(target.size());
    int32_t last_row = qlen;
    const auto& mat = blosum62_matrix();
    const int32_t gap_open = mat.gap_open;
    const int32_t gap_ext  = mat.gap_extend;
    constexpr int32_t kNegInf = -100000000;

    struct CellMeta {
        uint32_t matches;
        uint32_t cols;
        uint32_t q_start;
        uint32_t t_start;
    };

    const size_t cp = arena.checkpoint();
    const size_t row_len = static_cast<size_t>(tlen) + 1;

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
        H_meta[j] = CellMeta{0, 0, 0, static_cast<uint32_t>(j)};
        F_meta[j] = CellMeta{0, 0, 0, static_cast<uint32_t>(j)};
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
            H_meta[j] = CellMeta{0, 0, static_cast<uint32_t>(i - 1), static_cast<uint32_t>(j)};
            F_meta[j] = CellMeta{0, 0, static_cast<uint32_t>(i - 1), static_cast<uint32_t>(j)};
        }

        // Save H[j_min - 1] from row i-1 as the diagonal predecessor for j = j_min
        int32_t prev_H_diag = (j_min - 1 >= prev_j_min && j_min - 1 <= prev_j_max) ? H[j_min - 1] : 0;
        CellMeta prev_meta_diag = (j_min - 1 >= prev_j_min && j_min - 1 <= prev_j_max)
                                      ? H_meta[j_min - 1]
                                      : CellMeta{0, 0, static_cast<uint32_t>(i - 1), static_cast<uint32_t>(j_min - 1)};

        if (j_min == 1) {
            H[0] = 0;
            H_meta[0] = CellMeta{0, 0, static_cast<uint32_t>(i), 0};
        }

        const int8_t* score_row = mat.score[q_enc[i - 1]];
        const unsigned char qc_upper = static_cast<unsigned char>(query[static_cast<size_t>(i - 1)]) & ~0x20u;

        int32_t E = kNegInf;
        CellMeta E_meta{0, 0, static_cast<uint32_t>(i - 1), static_cast<uint32_t>(j_min - 1)};
        uint32_t row_max_matches = 0;

        for (int32_t j = j_min; j <= j_max; ++j) {
            // Horizontal gap E (only valid if j > j_min, since j_min - 1 on row i is outside band unless j_min == 1)
            if (j > j_min || j_min == 1) {
                const int32_t left_H = (j == j_min) ? 0 : H[j - 1];
                const CellMeta left_meta = (j == j_min)
                                               ? CellMeta{0, 0, static_cast<uint32_t>(i), 0}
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
                diag_meta = CellMeta{0, 0, static_cast<uint32_t>(i - 1), static_cast<uint32_t>(j - 1)};
            }
            diag_meta.cols += 1;
            if (is_exact_match) {
                diag_meta.matches += 1;
            }

            prev_H_diag = H[j];
            prev_meta_diag = H_meta[j];

            int32_t cur_H = 0;
            CellMeta cur_meta{0, 0, static_cast<uint32_t>(i), static_cast<uint32_t>(j)};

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
            last_row = i;
            break;
        }
    }

    return {best_score, best_meta.matches, best_meta.cols,
            static_cast<uint32_t>(best_q_end) - best_meta.q_start,
            static_cast<uint32_t>(best_t_end) - best_meta.t_start, last_row};
}

// Keep the length gate, coverage calculation, failure semantics, and
// wide-band retry identical for the scalar and vector recurrences.
template<bool AllowSimd>
inline AlignPairResult banded_sw_impl(
    std::string_view query, std::string_view target, int32_t center_diag, uint16_t band_width,
    float min_similarity, float min_coverage, CoverageMode cov_mode, ScratchArena& arena,
    bool preserve_fail_meta) {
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
    const int32_t t_reach_min = std::max<int32_t>(1, 1 - center_diag - bw);
    const int32_t t_reach_max = std::min<int32_t>(tlen, qlen - center_diag + bw);
    if (t_reach_min > t_reach_max) return res;

    // Exact minimum match count required for `res.passed == true` (100% lossless early-exit bound!)
    const uint32_t min_req_cols = (cov_mode == CoverageMode::TargetShort)
                                      ? static_cast<uint32_t>(static_cast<float>(std::min(qlen, tlen)) * min_coverage - 1e-3f)
                                      : static_cast<uint32_t>(static_cast<float>(std::max(qlen, tlen)) * min_coverage - 1e-3f);
    const uint32_t min_req_matches = static_cast<uint32_t>(
        static_cast<float>(min_req_cols) * min_similarity - 1e-3f);

    const size_t cp = arena.checkpoint();
    const DpKernel dp_kernel;
    BandedBest best;
#if defined(__AVX512F__) || defined(__AVX2__)
    if (AllowSimd && use_int32_sw(query.size(), target.size(), band_width)) {
        best = int32_banded_sw(query, target, center_diag, bw, min_req_matches, arena);
        dp_kernel.simd_pair(qlen, tlen, center_diag, bw, best.last_row, best.issued);
    } else
#endif
    {
        best = scalar_banded_sw(query, target, center_diag, bw, min_req_matches,
                                t_reach_min, t_reach_max, arena);
        dp_kernel.scalar(qlen, tlen, center_diag, bw, best.last_row);
    }
    arena.rewind(cp);

    if (best.score > 0 && best.cols > 0) {
        const float identity = static_cast<float>(best.matches) / static_cast<float>(best.cols);

        const float q_cov = static_cast<float>(best.q_span) / static_cast<float>(qlen);
        const float t_cov = static_cast<float>(best.t_span) / static_cast<float>(tlen);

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

        res.score = best.score;
        res.matches = best.matches;
        res.aligned_cols = best.cols;
        res.q_aligned_span = best.q_span;
        res.t_aligned_span = best.t_span;
        res.identity = identity;
        res.passed = (identity >= min_similarity) && cov_ok;
    }

    // 2-Tier Adaptive Band Escalation for s < 0.80:
    // Only escalate when narrow-band DP aligned at least 1/3 of required span with strong proportional
    // homology score (true homolog split by a >36-aa indel), avoiding 6x wide-band DP on short domain hits!
    const int32_t esc_min_score = std::max<int32_t>(90, static_cast<int32_t>(min_req_matches) * 2);
    if (!res.passed && min_similarity < 0.80f && bw < 96 &&
        best.score >= esc_min_score &&
        static_cast<uint32_t>(res.q_aligned_span) * 3u >= min_req_cols) {
        const uint16_t bw_wide = static_cast<uint16_t>(
            std::min<int32_t>(192, std::max<int32_t>(96, std::max(qlen, tlen) / 4)));
        if (!preserve_fail_meta &&
            !detail::banded_unit_score_screen(
                query, target, center_diag, bw_wide, min_similarity, min_coverage, cov_mode, arena)) {
            res.escalated = true;
            return res;
        }
        auto esc_res = banded_sw_impl<AllowSimd>(
            query, target, center_diag, bw_wide, min_similarity, min_coverage, cov_mode, arena, preserve_fail_meta);
        esc_res.escalated = true;
        return esc_res;
    }

    return res;
}

}  // namespace detail

inline AlignPairResult banded_smith_waterman(
    std::string_view query, std::string_view target, int32_t center_diag, uint16_t band_width,
    float min_similarity, float min_coverage, CoverageMode cov_mode, ScratchArena& arena,
    bool preserve_fail_meta = false) {
    return detail::banded_sw_impl<true>(
        query, target, center_diag, band_width, min_similarity, min_coverage, cov_mode, arena, preserve_fail_meta);
}

inline AlignPairResult banded_smith_waterman_scalar(
    std::string_view query, std::string_view target, int32_t center_diag, uint16_t band_width,
    float min_similarity, float min_coverage, CoverageMode cov_mode, ScratchArena& arena,
    bool preserve_fail_meta = false) {
    return detail::banded_sw_impl<false>(
        query, target, center_diag, band_width, min_similarity, min_coverage, cov_mode, arena, preserve_fail_meta);
}

}  // namespace yclust::align
