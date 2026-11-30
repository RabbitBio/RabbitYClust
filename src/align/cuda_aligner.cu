#include "yclust/align/cuda_aligner.hpp"

#ifdef YCLUST_HAS_CUDA

#include "yclust/align/banded_align.hpp"
#include "yclust/align/exact_sw.hpp"
#include "yclust/core/arena.hpp"
#include "yclust/core/profile.hpp"

#include <cuda_runtime.h>
#include <omp.h>

#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <mutex>
#include <stdexcept>
#include <string_view>
#include <thread>

namespace yclust {

namespace {

inline void check_cuda(cudaError_t err, const char* expr) {
    if (err != cudaSuccess) {
        char buf[256];
        std::snprintf(buf, sizeof(buf), "CUDA error in %s: %s", expr, cudaGetErrorString(err));
        throw std::runtime_error(buf);
    }
}

#define YCLUST_CUDA_CHECK(call) check_cuda((call), #call)

constexpr int32_t kGpuNegInf = -100000000;
constexpr uint32_t kMaxGpuNarrowHalfWidth = 64;           // Narrow register-cached pass supports half-band up to 64
constexpr uint32_t kMaxGpuBandHalfWidth = 192;            // Shared-memory warp wavefront supports half-band up to 192 (width 385)
constexpr uint32_t kMaxGpuBandedLen = 32767;              // Banded kernel fits uint16_t GpuCellMeta & int16_t diag
constexpr uint32_t kMaxGpuUnbandedLen = 4096;             // Sequences > 4096 aa in unbanded mode fallback to CPU
constexpr uint32_t kWideWarpsPerBlock = 3;                // 3 warps (96 threads, 41.7 KiB shared mem) -> 2 blocks/SM on Ampere
constexpr uint32_t kWideGridBlocks = 128;                 // 384 concurrent warp-wavefront workers per GPU (zero VRAM pool!)
constexpr uint32_t kPersistentExactThreads = 16384;       // 16384 concurrent unbanded SW workers per GPU
constexpr size_t kMaxResidentVramBytes = 12ULL * 1024 * 1024 * 1024;  // Switch to streaming above 12 GiB

__constant__ int8_t c_blosum62[24 * 24];

// Pack BLOSUM62 matrix index (bits 0..4, 0..23) + non-canonical disambiguator tag (bits 5..6 for J/U/O)
// into a single byte so `(q_raw == t_raw) && ((q_raw & 0x1Fu) < 20)` is 100% bit-for-bit isomorphic
// to `(qc_upper == tc_upper) && (q_enc < 20)`, cutting host & VRAM sequence footprint in half!
inline uint8_t pack_aa_byte(unsigned char ch, const SubstitutionMatrix& mat) noexcept {
    const uint8_t idx = mat.ascii_to_idx[ch];
    const unsigned char up = static_cast<unsigned char>(ch & ~0x20u);
    uint8_t tag = 0;
    if (up == 'J') tag = 0x20u;
    else if (up == 'U') tag = 0x40u;
    else if (up == 'O') tag = 0x60u;
    return static_cast<uint8_t>(idx | tag);
}

struct __align__(8) GpuCellMeta {
    uint16_t matches;
    uint16_t cols;
    uint16_t q_start;
    uint16_t t_start;
};

__device__ __forceinline__ bool dev_pass_length_gate(uint32_t len_a,
                                                     uint32_t len_b,
                                                     float min_cov,
                                                     uint8_t cov_mode) {
    if (len_a == 0 || len_b == 0) return false;
    const uint32_t shorter = (len_a < len_b) ? len_a : len_b;
    const uint32_t longer  = (len_a < len_b) ? len_b : len_a;
    if (cov_mode == 1) {  // TargetShort
        return true;
    }
    return static_cast<float>(shorter) >= min_cov * static_cast<float>(longer);
}

__device__ __forceinline__ void dev_finalize_result(int32_t best_score,
                                                    int32_t best_q_end,
                                                    int32_t best_t_end,
                                                    GpuCellMeta best_meta,
                                                    uint32_t qlen,
                                                    uint32_t tlen,
                                                    float min_sim,
                                                    float min_cov,
                                                    uint8_t cov_mode,
                                                    AlignPairResult& out) {
    out = AlignPairResult{};
    if (best_score > 0 && best_meta.cols > 0) {
        const uint16_t q_span = static_cast<uint16_t>(best_q_end - best_meta.q_start);
        const uint16_t t_span = static_cast<uint16_t>(best_t_end - best_meta.t_start);
        const float identity = static_cast<float>(best_meta.matches) / static_cast<float>(best_meta.cols);
        const float q_cov = static_cast<float>(q_span) / static_cast<float>(qlen);
        const float t_cov = static_cast<float>(t_span) / static_cast<float>(tlen);

        bool cov_ok = false;
        if (cov_mode == 0) {
            cov_ok = (q_cov >= min_cov) && (t_cov >= min_cov);
        } else if (cov_mode == 1) {
            cov_ok = (qlen <= tlen) ? (q_cov >= min_cov) : (t_cov >= min_cov);
        } else {
            cov_ok = (qlen >= tlen) ? (q_cov >= min_cov) : (t_cov >= min_cov);
        }

        out.score = best_score;
        out.matches = best_meta.matches;
        out.aligned_cols = best_meta.cols;
        out.q_aligned_span = q_span;
        out.t_aligned_span = t_span;
        out.identity = identity;
        out.passed = (identity >= min_sim) && cov_ok;
    }
}

// Kernel 1: Band-offset Gotoh Smith-Waterman (`band_width in [1..kMaxHalfBand]`, templated band frame!)
template <int kMaxHalfBand>
__global__ void kernel_banded_sw(const uint8_t* __restrict__ d_enc,
                                 const uint64_t* __restrict__ d_offsets,
                                 const uint32_t* __restrict__ d_lengths,
                                 const AlignPairTask* __restrict__ d_tasks,
                                 AlignPairResult* __restrict__ d_results,
                                 size_t num_tasks,
                                 float min_sim,
                                 float min_cov,
                                 uint8_t cov_mode,
                                 uint32_t* __restrict__ d_esc_idx,
                                 uint32_t* __restrict__ d_esc_count) {
    const size_t idx = static_cast<size_t>(blockIdx.x) * blockDim.x + threadIdx.x;
    if (idx >= num_tasks) return;

    const AlignPairTask task = d_tasks[idx];
    if (task.band_width == 0 || task.band_width > kMaxHalfBand) return;

    const uint32_t qid = task.query_id;
    const uint32_t tid = task.target_id;
    const int32_t qlen = static_cast<int32_t>(d_lengths[qid]);
    const int32_t tlen = static_cast<int32_t>(d_lengths[tid]);
    if (qlen > static_cast<int32_t>(kMaxGpuBandedLen) ||
        tlen > static_cast<int32_t>(kMaxGpuBandedLen)) {
        return;
    }

    if (!dev_pass_length_gate(static_cast<uint32_t>(qlen), static_cast<uint32_t>(tlen), min_cov, cov_mode)) {
        d_results[idx] = AlignPairResult{};
        return;
    }

    const int32_t bw = (task.band_width < 8) ? 8 : static_cast<int32_t>(task.band_width);
    const int32_t center_diag = static_cast<int32_t>(task.diag_hint);
    const int32_t W = 2 * bw + 1;

    const uint8_t* q_enc = d_enc + d_offsets[qid];
    const uint8_t* t_enc = d_enc + d_offsets[tid];

    const uint32_t min_req_cols = (cov_mode == 1)
                                      ? static_cast<uint32_t>(static_cast<float>(min(qlen, tlen)) * min_cov - 1e-3f)
                                      : static_cast<uint32_t>(static_cast<float>(max(qlen, tlen)) * min_cov - 1e-3f);
    const uint32_t min_req_matches = static_cast<uint32_t>(static_cast<float>(min_req_cols) * min_sim - 1e-3f);

    int32_t H_band[2 * kMaxHalfBand + 1];
    int32_t F_band[2 * kMaxHalfBand + 1];
    GpuCellMeta H_meta[2 * kMaxHalfBand + 1];
    GpuCellMeta F_meta[2 * kMaxHalfBand + 1];

    for (int32_t b = 0; b < W; ++b) {
        const int32_t j = b - center_diag - bw;
        if (j >= 0 && j <= tlen) {
            H_band[b] = 0;
            H_meta[b] = GpuCellMeta{0, 0, 0, static_cast<uint16_t>(j)};
        } else {
            H_band[b] = kGpuNegInf;
            H_meta[b] = GpuCellMeta{0, 0, 0, 0};
        }
        F_band[b] = kGpuNegInf;
        F_meta[b] = GpuCellMeta{0, 0, 0, 0};
    }

    constexpr int32_t gap_open = 11;
    constexpr int32_t gap_ext = 1;

    int32_t best_score = 0;
    int32_t best_q_end = 0;
    int32_t best_t_end = 0;
    GpuCellMeta best_meta{0, 0, 0, 0};

    for (int32_t i = 1; i <= qlen; ++i) {
        const uint8_t q_raw = q_enc[i - 1];
        const uint8_t qe = q_raw & 0x1Fu;
        const int8_t* srow = &c_blosum62[static_cast<int>(qe) * 24];

        int32_t E = kGpuNegInf;
        GpuCellMeta E_meta{0, 0, 0, 0};
        int32_t prev_cur_H = kGpuNegInf;
        GpuCellMeta prev_cur_meta{0, 0, 0, 0};
        uint32_t row_max_matches = 0;

        for (int32_t b = 0; b < W; ++b) {
            const int32_t j = i - center_diag - bw + b;
            if (j == 0) {
                H_band[b] = 0;
                H_meta[b] = GpuCellMeta{0, 0, static_cast<uint16_t>(i), 0};
                F_band[b] = kGpuNegInf;
                E = kGpuNegInf;
                prev_cur_H = 0;
                prev_cur_meta = H_meta[b];
                continue;
            }
            if (j < 0 || j > tlen) {
                H_band[b] = kGpuNegInf;
                F_band[b] = kGpuNegInf;
                E = kGpuNegInf;
                prev_cur_H = kGpuNegInf;
                continue;
            }

            if (j == 1 && b == 0) {
                E = -gap_open;
                E_meta = GpuCellMeta{0, 1, static_cast<uint16_t>(i), 0};
            } else if (b > 0 && prev_cur_H > kGpuNegInf / 2) {
                const int32_t open_E = prev_cur_H - gap_open;
                const int32_t ext_E  = E - gap_ext;
                if (open_E >= ext_E) {
                    E = open_E;
                    E_meta = prev_cur_meta;
                } else {
                    E = ext_E;
                }
                E_meta.cols += 1;
            } else {
                E = kGpuNegInf;
            }

            int32_t cur_F = kGpuNegInf;
            GpuCellMeta cur_F_meta{0, 0, 0, 0};
            if (b + 1 < W && H_band[b + 1] > kGpuNegInf / 2) {
                const int32_t open_F = H_band[b + 1] - gap_open;
                const int32_t ext_F  = F_band[b + 1] - gap_ext;
                if (open_F >= ext_F) {
                    cur_F = open_F;
                    cur_F_meta = H_meta[b + 1];
                } else {
                    cur_F = ext_F;
                }
                cur_F_meta = (open_F >= ext_F) ? H_meta[b + 1] : F_meta[b + 1];
                cur_F_meta.cols += 1;
            }

            int32_t prev_diag_H = H_band[b];
            GpuCellMeta diag_meta = H_meta[b];
            if (prev_diag_H <= kGpuNegInf / 2) {
                prev_diag_H = 0;
                diag_meta = GpuCellMeta{0, 0, static_cast<uint16_t>(i - 1), static_cast<uint16_t>(j - 1)};
            } else if (prev_diag_H == 0) {
                diag_meta = GpuCellMeta{0, 0, static_cast<uint16_t>(i - 1), static_cast<uint16_t>(j - 1)};
            }

            const uint8_t t_raw = t_enc[j - 1];
            const uint8_t te = t_raw & 0x1Fu;
            const bool exact_eq = (q_raw == t_raw) && (qe < 20);
            const int32_t diag_score = prev_diag_H + static_cast<int32_t>(srow[te]);
            diag_meta.cols += 1;
            if (exact_eq) diag_meta.matches += 1;

            int32_t cur_H = 0;
            GpuCellMeta cur_meta{0, 0, static_cast<uint16_t>(i), static_cast<uint16_t>(j)};
            if (diag_score > cur_H) {
                cur_H = diag_score;
                cur_meta = diag_meta;
            }
            if (E > cur_H) {
                cur_H = E;
                cur_meta = E_meta;
            }
            if (cur_F > cur_H) {
                cur_H = cur_F;
                cur_meta = cur_F_meta;
            }

            H_band[b] = cur_H;
            H_meta[b] = cur_meta;
            F_band[b] = cur_F;
            F_meta[b] = cur_F_meta;

            prev_cur_H = cur_H;
            prev_cur_meta = cur_meta;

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

        if (best_meta.matches < min_req_matches &&
            row_max_matches + static_cast<uint32_t>(qlen - i) < min_req_matches) {
            break;
        }
    }

    AlignPairResult out{};
    dev_finalize_result(best_score, best_q_end, best_t_end, best_meta,
                        static_cast<uint32_t>(qlen), static_cast<uint32_t>(tlen),
                        min_sim, min_cov, cov_mode, out);
    if (!out.passed && d_esc_count != nullptr && bw < 96) {
        const int32_t esc_min_score = max(90, static_cast<int32_t>(min_req_matches) * 2);
        if (best_score >= esc_min_score &&
            static_cast<uint32_t>(out.q_aligned_span) * 3u >= min_req_cols) {
            const uint32_t e_pos = atomicAdd(d_esc_count, 1u);
            d_esc_idx[e_pos] = static_cast<uint32_t>(idx);
            return;
        }
    }
    d_results[idx] = out;
}

// Kernel 1B: Shared-Memory Warp-Wavefront Wide-Band Gotoh Smith-Waterman (`bw in [65..192]`, `W <= 385`)
// One 32-thread warp cooperatively evaluates one wide-band alignment along skewed wavefronts `k = 2 * i + b`
// entirely inside on-chip Shared Memory (`41.7 KiB` per 3-warp block, ZERO global DRAM scratch!):
// - On wavefront `k`, every updated band slot `b = k - 2*i` shares parity `k & 1`, reading ONLY its own same-parity
//   slot `b` (`k - 2` diagonal `(i-1, j-1)`) and opposite-parity neighbors `b - 1` (`(i, j-1)`) & `b + 1` (`(i-1, j)`),
//   enabling a single in-place `[386]` shared-memory array per warp with zero ring-buffer copies or race conditions!
// - Eliminates single-thread giant-protein straggler tails (`32x` faster per pair + `19-cycle` shared-mem latency)
//   while remaining 100% bit-for-bit identical to CPU `banded_smith_waterman` via `(score DESC, i ASC, j ASC)` reduction!
struct WarpWideShared {
    static constexpr int kMaxW = static_cast<int>(2u * kMaxGpuBandHalfWidth + 2u);  // 386 (8B aligned)
    GpuCellMeta Hm[kMaxW];
    GpuCellMeta Em[kMaxW];
    GpuCellMeta Fm[kMaxW];
    int32_t H[kMaxW];
    int32_t E[kMaxW];
    int32_t F[kMaxW];
};

__global__ void kernel_banded_sw_wide(const uint8_t* __restrict__ d_enc,
                                      const uint64_t* __restrict__ d_offsets,
                                      const uint32_t* __restrict__ d_lengths,
                                      const AlignPairTask* __restrict__ d_tasks,
                                      const uint32_t* __restrict__ d_esc_idx,
                                      const uint32_t* __restrict__ d_esc_count,
                                      uint32_t* __restrict__ d_work_counter,
                                      AlignPairResult* __restrict__ d_results,
                                      float min_sim,
                                      float min_cov,
                                      uint8_t cov_mode) {
    __shared__ WarpWideShared smem_pool[kWideWarpsPerBlock];

    const uint32_t total_esc = *d_esc_count;
    if (total_esc == 0) return;

    const uint32_t warp_in_block = threadIdx.x >> 5;
    if (warp_in_block >= kWideWarpsPerBlock) return;
    const uint32_t lane = threadIdx.x & 31u;
    WarpWideShared& ws = smem_pool[warp_in_block];

    constexpr int32_t gap_open = 11;
    constexpr int32_t gap_ext = 1;

    while (true) {
        uint32_t e_idx = 0;
        if (lane == 0) {
            e_idx = atomicAdd(d_work_counter, 1u);
        }
        e_idx = __shfl_sync(0xFFFFFFFFu, e_idx, 0);
        if (e_idx >= total_esc) break;

        const uint32_t task_pos = d_esc_idx[e_idx];
        const AlignPairTask task = d_tasks[task_pos];
        const uint32_t qid = task.query_id;
        const uint32_t tid = task.target_id;
        const int32_t qlen = static_cast<int32_t>(d_lengths[qid]);
        const int32_t tlen = static_cast<int32_t>(d_lengths[tid]);
        if (qlen > static_cast<int32_t>(kMaxGpuBandedLen) ||
            tlen > static_cast<int32_t>(kMaxGpuBandedLen)) {
            continue;
        }

        const bool was_escalated = (task.band_width <= kMaxGpuNarrowHalfWidth);
        if (!dev_pass_length_gate(static_cast<uint32_t>(qlen), static_cast<uint32_t>(tlen), min_cov, cov_mode)) {
            if (lane == 0) {
                AlignPairResult out{};
                out.escalated = was_escalated;
                d_results[task_pos] = out;
            }
            continue;
        }

        const int32_t bw = was_escalated
                               ? min(192, max(96, max(qlen, tlen) / 4))
                               : min(static_cast<int32_t>(kMaxGpuBandHalfWidth),
                                     max(8, static_cast<int32_t>(task.band_width)));
        const int32_t center_diag = static_cast<int32_t>(task.diag_hint);
        const int32_t t_reach_min = max(1, 1 - center_diag - bw);
        const int32_t t_reach_max = min(tlen, qlen - center_diag + bw);
        if (t_reach_min > t_reach_max) {
            if (lane == 0) {
                AlignPairResult out{};
                out.escalated = was_escalated;
                d_results[task_pos] = out;
            }
            continue;
        }

        const int32_t W = 2 * bw + 1;
        const uint8_t* q_enc = d_enc + d_offsets[qid];
        const uint8_t* t_enc = d_enc + d_offsets[tid];

        const uint32_t min_req_cols = (cov_mode == 1)
                                          ? static_cast<uint32_t>(static_cast<float>(min(qlen, tlen)) * min_cov - 1e-3f)
                                          : static_cast<uint32_t>(static_cast<float>(max(qlen, tlen)) * min_cov - 1e-3f);
        const uint32_t min_req_matches = static_cast<uint32_t>(static_cast<float>(min_req_cols) * min_sim - 1e-3f);

        for (int32_t b = static_cast<int32_t>(lane); b < W; b += 32) {
            const int32_t j = b - center_diag - bw;
            if (j >= 0 && j <= tlen) {
                ws.H[b] = 0;
                ws.Hm[b] = GpuCellMeta{0, 0, 0, static_cast<uint16_t>(j)};
            } else {
                ws.H[b] = kGpuNegInf;
                ws.Hm[b] = GpuCellMeta{0, 0, 0, 0};
            }
            ws.E[b] = kGpuNegInf;
            ws.F[b] = kGpuNegInf;
            ws.Em[b] = GpuCellMeta{0, 0, 0, 0};
            ws.Fm[b] = GpuCellMeta{0, 0, 0, 0};
        }
        __syncwarp();

        int32_t best_score = 0;
        int32_t best_q_end = 0;
        int32_t best_t_end = 0;
        GpuCellMeta best_meta{0, 0, 0, 0};
        uint32_t lane_max_matches = 0;

        const int32_t k_end = 2 * qlen + W - 1;
        for (int32_t k = 2; k <= k_end; ++k) {
            const int32_t d_min = k - (W - 1);
            const int32_t i_min = (d_min > 2) ? ((d_min + 1) >> 1) : 1;
            const int32_t i_max = min(qlen, k >> 1);
            const int32_t n_cells = i_max - i_min + 1;

            for (int32_t c_idx = static_cast<int32_t>(lane); c_idx < n_cells; c_idx += 32) {
                const int32_t i = i_min + c_idx;
                const int32_t b = k - 2 * i;
                const int32_t j = i - center_diag - bw + b;

                if (j == 0) {
                    const GpuCellMeta zmeta{0, 0, static_cast<uint16_t>(i), 0};
                    ws.H[b] = 0;
                    ws.E[b] = kGpuNegInf;
                    ws.F[b] = kGpuNegInf;
                    ws.Hm[b] = zmeta;
                    continue;
                }
                if (j < 0 || j > tlen) {
                    ws.H[b] = kGpuNegInf;
                    ws.E[b] = kGpuNegInf;
                    ws.F[b] = kGpuNegInf;
                    continue;
                }

                int32_t cur_E = kGpuNegInf;
                GpuCellMeta cur_Em{0, 0, 0, 0};
                if (j == 1 && b == 0) {
                    cur_E = -gap_open;
                    cur_Em = GpuCellMeta{0, 1, static_cast<uint16_t>(i), 0};
                } else if (b > 0 && ws.H[b - 1] > kGpuNegInf / 2) {
                    const int32_t open_E = ws.H[b - 1] - gap_open;
                    const int32_t ext_E  = ws.E[b - 1] - gap_ext;
                    if (open_E >= ext_E) {
                        cur_E = open_E;
                        cur_Em = ws.Hm[b - 1];
                    } else {
                        cur_E = ext_E;
                        cur_Em = ws.Em[b - 1];
                    }
                    cur_Em.cols += 1;
                }

                int32_t cur_F = kGpuNegInf;
                GpuCellMeta cur_Fm{0, 0, 0, 0};
                if (b + 1 < W && ws.H[b + 1] > kGpuNegInf / 2) {
                    const int32_t open_F = ws.H[b + 1] - gap_open;
                    const int32_t ext_F  = ws.F[b + 1] - gap_ext;
                    if (open_F >= ext_F) {
                        cur_F = open_F;
                        cur_Fm = ws.Hm[b + 1];
                    } else {
                        cur_F = ext_F;
                        cur_Fm = ws.Fm[b + 1];
                    }
                    cur_Fm.cols += 1;
                }

                int32_t prev_diag_H = ws.H[b];
                GpuCellMeta diag_meta = ws.Hm[b];
                if (prev_diag_H <= kGpuNegInf / 2) {
                    prev_diag_H = 0;
                    diag_meta = GpuCellMeta{0, 0, static_cast<uint16_t>(i - 1), static_cast<uint16_t>(j - 1)};
                } else if (prev_diag_H == 0) {
                    diag_meta = GpuCellMeta{0, 0, static_cast<uint16_t>(i - 1), static_cast<uint16_t>(j - 1)};
                }

                const uint8_t q_raw = q_enc[i - 1];
                const uint8_t qe = q_raw & 0x1Fu;
                const uint8_t t_raw = t_enc[j - 1];
                const uint8_t te = t_raw & 0x1Fu;
                const bool exact_eq = (q_raw == t_raw) && (qe < 20);
                const int32_t diag_score =
                    prev_diag_H + static_cast<int32_t>(c_blosum62[static_cast<int>(qe) * 24 + static_cast<int>(te)]);
                diag_meta.cols += 1;
                if (exact_eq) diag_meta.matches += 1;

                int32_t cur_H = 0;
                GpuCellMeta cur_meta{0, 0, static_cast<uint16_t>(i), static_cast<uint16_t>(j)};
                if (diag_score > cur_H) {
                    cur_H = diag_score;
                    cur_meta = diag_meta;
                }
                if (cur_E > cur_H) {
                    cur_H = cur_E;
                    cur_meta = cur_Em;
                }
                if (cur_F > cur_H) {
                    cur_H = cur_F;
                    cur_meta = cur_Fm;
                }

                ws.H[b] = cur_H;
                ws.E[b] = cur_E;
                ws.F[b] = cur_F;
                ws.Hm[b] = cur_meta;
                ws.Em[b] = cur_Em;
                ws.Fm[b] = cur_Fm;

                if (cur_H > 0 && cur_meta.matches > lane_max_matches) {
                    lane_max_matches = cur_meta.matches;
                }
                if (cur_H > best_score ||
                    (cur_H == best_score && cur_H > 0 &&
                     (i < best_q_end || (i == best_q_end && j < best_t_end)))) {
                    best_score = cur_H;
                    best_q_end = i;
                    best_t_end = j;
                    best_meta = cur_meta;
                }
            }
            __syncwarp();

            // Periodic lossless wavefront upper-bound prune (every 64 wavefronts):
            if (((k & 63) == 0) && k > W &&
                !__any_sync(0xFFFFFFFFu, lane_max_matches >= min_req_matches)) {
                bool can_reach = false;
                for (int32_t b = static_cast<int32_t>(lane); b < W; b += 32) {
                    const int32_t i_b = (k - b) >> 1;
                    if (i_b < qlen) {
                        uint32_t mb = (ws.H[b] > 0) ? ws.Hm[b].matches : 0u;
                        if (ws.E[b] > 0 && ws.Em[b].matches > mb) mb = ws.Em[b].matches;
                        if (ws.F[b] > 0 && ws.Fm[b].matches > mb) mb = ws.Fm[b].matches;
                        if (mb + static_cast<uint32_t>(qlen - i_b) >= min_req_matches) {
                            can_reach = true;
                            break;
                        }
                    }
                }
                if (!__any_sync(0xFFFFFFFFu, can_reach)) {
                    break;
                }
            }
        }

        uint64_t best_meta_raw = 0;
        memcpy(&best_meta_raw, &best_meta, sizeof(uint64_t));
        for (int offset = 16; offset > 0; offset >>= 1) {
            const int32_t o_score = __shfl_down_sync(0xFFFFFFFFu, best_score, offset);
            const int32_t o_q_end = __shfl_down_sync(0xFFFFFFFFu, best_q_end, offset);
            const int32_t o_t_end = __shfl_down_sync(0xFFFFFFFFu, best_t_end, offset);
            const uint64_t o_meta = __shfl_down_sync(0xFFFFFFFFu, best_meta_raw, offset);
            if (o_score > best_score ||
                (o_score == best_score && o_score > 0 &&
                 (o_q_end < best_q_end || (o_q_end == best_q_end && o_t_end < best_t_end)))) {
                best_score = o_score;
                best_q_end = o_q_end;
                best_t_end = o_t_end;
                best_meta_raw = o_meta;
            }
        }

        if (lane == 0) {
            memcpy(&best_meta, &best_meta_raw, sizeof(uint64_t));
            AlignPairResult out{};
            dev_finalize_result(best_score, best_q_end, best_t_end, best_meta,
                                static_cast<uint32_t>(qlen), static_cast<uint32_t>(tlen),
                                min_sim, min_cov, cov_mode, out);
            out.escalated = was_escalated;
            d_results[task_pos] = out;
        }
        __syncwarp();
    }
}

// Kernel 2: Persistent Grid-Stride Exact Unbanded Gotoh Smith-Waterman (`band_width == 0`, tlen <= 4096)
// Kernel 2: Coalesced SoA + 8-Column Register-Tiled Exact Unbanded Gotoh Smith-Waterman (`band_width == 0`, qlen,tlen <= 4096)
// Strip-mines target `j` in 8-column register tiles (`H_reg[8], F_reg[8], Hm_reg[8], Fm_reg[8]`) and exchanges ONLY
// strip-boundary `(H, E, Hm, Em)` once every 8 columns in coalesced SoA layout (`i * kPersistentExactThreads + worker_id`),
// eliminating 32x uncoalesced VRAM thrashing while remaining 100% bit-for-bit identical to CPU `exact_smith_waterman`!
__global__ void kernel_exact_unbanded_sw(const uint8_t* __restrict__ d_enc,
                                         const uint64_t* __restrict__ d_offsets,
                                         const uint32_t* __restrict__ d_lengths,
                                         const AlignPairTask* __restrict__ d_tasks,
                                         const uint32_t* __restrict__ d_unbanded_indices,
                                         size_t num_unbanded,
                                         uint32_t* __restrict__ d_work_counter,
                                         int32_t* __restrict__ d_H_pool,
                                         int32_t* __restrict__ d_F_pool,
                                         GpuCellMeta* __restrict__ d_Hm_pool,
                                         GpuCellMeta* __restrict__ d_Fm_pool,
                                         AlignPairResult* __restrict__ d_results,
                                         float min_sim,
                                         float min_cov,
                                         uint8_t cov_mode) {
    const uint32_t worker_id = blockIdx.x * blockDim.x + threadIdx.x;
    if (worker_id >= kPersistentExactThreads) return;

    const uint32_t lane = threadIdx.x & 31u;
    constexpr int32_t gap_open = 11;
    constexpr int32_t gap_ext = 1;
    constexpr uint32_t kStrip = 8;

    while (true) {
        uint32_t warp_base = 0;
        if (lane == 0) {
            warp_base = atomicAdd(d_work_counter, 32u);
        }
        warp_base = __shfl_sync(0xFFFFFFFFu, warp_base, 0);
        const size_t u_idx = static_cast<size_t>(warp_base) + lane;
        if (u_idx >= num_unbanded) break;

        const uint32_t task_pos = d_unbanded_indices[u_idx];
        const AlignPairTask task = d_tasks[task_pos];
        const uint32_t qid = task.query_id;
        const uint32_t tid = task.target_id;
        const uint32_t qlen = d_lengths[qid];
        const uint32_t tlen = d_lengths[tid];

        if (!dev_pass_length_gate(qlen, tlen, min_cov, cov_mode)) {
            d_results[task_pos] = AlignPairResult{};
            continue;
        }

        const uint8_t* q_enc = d_enc + d_offsets[qid];
        const uint8_t* t_enc = d_enc + d_offsets[tid];

        int32_t best_score = 0;
        int32_t best_q_end = 0;
        int32_t best_t_end = 0;
        GpuCellMeta best_meta{0, 0, 0, 0};

        for (uint32_t jb = 0; jb < tlen; jb += kStrip) {
            const bool first_strip = (jb == 0);
            const bool has_next_strip = (jb + kStrip < tlen);

            uint8_t t_sub[kStrip];
            int32_t H_reg[kStrip];
            int32_t F_reg[kStrip];
            GpuCellMeta Hm_reg[kStrip];
            GpuCellMeta Fm_reg[kStrip];

            #pragma unroll
            for (uint32_t k = 0; k < kStrip; ++k) {
                const uint32_t j_col = jb + k + 1u;
                t_sub[k] = (jb + k < tlen) ? t_enc[jb + k] : 22u;
                H_reg[k] = 0;
                F_reg[k] = kGpuNegInf;
                Hm_reg[k] = GpuCellMeta{0, 0, 0, static_cast<uint16_t>(j_col)};
                Fm_reg[k] = GpuCellMeta{0, 0, 0, static_cast<uint16_t>(j_col)};
            }

            int32_t prev_left_H = 0;
            GpuCellMeta prev_left_Hm{0, 0, 0, static_cast<uint16_t>(jb)};

            for (uint32_t i = 1; i <= qlen; ++i) {
                const uint8_t q_raw = q_enc[i - 1];
                const uint8_t qe = q_raw & 0x1Fu;
                const int8_t* srow = &c_blosum62[static_cast<int>(qe) * 24];
                const size_t soa_idx =
                    static_cast<size_t>(i) * static_cast<size_t>(kPersistentExactThreads) + worker_id;

                int32_t cur_left_H = 0;
                GpuCellMeta cur_left_Hm{0, 0, static_cast<uint16_t>(i), 0};
                int32_t E = -gap_open;
                GpuCellMeta E_meta{0, 1, static_cast<uint16_t>(i), 0};

                if (!first_strip) {
                    cur_left_H = d_H_pool[soa_idx];
                    cur_left_Hm = d_Hm_pool[soa_idx];
                    E = d_F_pool[soa_idx];
                    E_meta = d_Fm_pool[soa_idx];
                }

                int32_t prev_H_diag = prev_left_H;
                GpuCellMeta prev_meta_diag = prev_left_Hm;
                prev_left_H = cur_left_H;
                prev_left_Hm = cur_left_Hm;

                int32_t prev_col_H = cur_left_H;
                GpuCellMeta prev_col_Hm = cur_left_Hm;

                #pragma unroll
                for (uint32_t k = 0; k < kStrip; ++k) {
                    const uint32_t j_col = jb + k + 1u;
                    if (j_col <= tlen) {
                        if (k > 0) {
                            const int32_t open_E = prev_col_H - gap_open;
                            const int32_t ext_E  = E - gap_ext;
                            if (open_E >= ext_E) {
                                E = open_E;
                                E_meta = prev_col_Hm;
                            } else {
                                E = ext_E;
                            }
                            E_meta.cols += 1;
                        }

                        const int32_t open_F = H_reg[k] - gap_open;
                        const int32_t ext_F  = F_reg[k] - gap_ext;
                        if (open_F >= ext_F) {
                            F_reg[k] = open_F;
                            Fm_reg[k] = Hm_reg[k];
                        } else {
                            F_reg[k] = ext_F;
                        }
                        Fm_reg[k].cols += 1;

                        const uint8_t t_raw = t_sub[k];
                        const uint8_t te = t_raw & 0x1Fu;
                        const bool exact_eq = (q_raw == t_raw) && (qe < 20);
                        const int32_t diag_score = prev_H_diag + static_cast<int32_t>(srow[te]);
                        GpuCellMeta diag_meta = prev_meta_diag;
                        if (prev_H_diag == 0) {
                            diag_meta = GpuCellMeta{
                                0, 0, static_cast<uint16_t>(i - 1u), static_cast<uint16_t>(j_col - 1u)};
                        }
                        diag_meta.cols += 1;
                        if (exact_eq) diag_meta.matches += 1;

                        prev_H_diag = H_reg[k];
                        prev_meta_diag = Hm_reg[k];

                        int32_t cur_H = 0;
                        GpuCellMeta cur_meta{0, 0, static_cast<uint16_t>(i), static_cast<uint16_t>(j_col)};
                        if (diag_score > cur_H) {
                            cur_H = diag_score;
                            cur_meta = diag_meta;
                        }
                        if (E > cur_H) {
                            cur_H = E;
                            cur_meta = E_meta;
                        }
                        if (F_reg[k] > cur_H) {
                            cur_H = F_reg[k];
                            cur_meta = Fm_reg[k];
                        }

                        H_reg[k] = cur_H;
                        Hm_reg[k] = cur_meta;
                        prev_col_H = cur_H;
                        prev_col_Hm = cur_meta;

                        const int32_t si = static_cast<int32_t>(i);
                        const int32_t sj = static_cast<int32_t>(j_col);
                        if (cur_H > best_score ||
                            (cur_H == best_score && cur_H > 0 &&
                             (si < best_q_end || (si == best_q_end && sj < best_t_end)))) {
                            best_score = cur_H;
                            best_q_end = si;
                            best_t_end = sj;
                            best_meta = cur_meta;
                        }
                    }
                }

                if (has_next_strip) {
                    const int32_t open_E = H_reg[kStrip - 1] - gap_open;
                    const int32_t ext_E  = E - gap_ext;
                    int32_t next_E = ext_E;
                    GpuCellMeta next_Em = E_meta;
                    if (open_E >= ext_E) {
                        next_E = open_E;
                        next_Em = Hm_reg[kStrip - 1];
                    }
                    next_Em.cols += 1;

                    d_H_pool[soa_idx] = H_reg[kStrip - 1];
                    d_Hm_pool[soa_idx] = Hm_reg[kStrip - 1];
                    d_F_pool[soa_idx] = next_E;
                    d_Fm_pool[soa_idx] = next_Em;
                }
            }
        }

        dev_finalize_result(best_score, best_q_end, best_t_end, best_meta,
                            qlen, tlen, min_sim, min_cov, cov_mode, d_results[task_pos]);
    }
}

}  // namespace

struct CudaBatchAligner::GpuContext {
    int device_id = 0;
    uint8_t* d_enc = nullptr;
    uint64_t* d_offsets = nullptr;
    uint32_t* d_lengths = nullptr;
    size_t enc_cap = 0;
    size_t seq_cap = 0;

    // Lazily allocated persistent scratch pool for unbanded exact SW & wide-band escalation counter
    uint32_t* d_esc_count = nullptr;
    int32_t* d_H_pool = nullptr;
    int32_t* d_F_pool = nullptr;
    GpuCellMeta* d_Hm_pool = nullptr;
    GpuCellMeta* d_Fm_pool = nullptr;
    uint32_t* d_work_counter = nullptr;

    AlignPairTask* d_tasks = nullptr;
    AlignPairResult* d_results = nullptr;
    uint32_t* d_unbanded_idx = nullptr;
    uint32_t* d_esc_idx = nullptr;
    size_t task_cap = 0;

    // Host staging buffers reused across waves in Streaming Mode & warp-coherent length bucketing
    std::vector<LocalSeqId> wave_ids;
    std::vector<uint64_t> h_offsets;
    std::vector<uint32_t> h_lengths;
    std::vector<uint8_t> h_enc;
    std::vector<AlignPairTask> remapped_tasks;
    std::vector<uint32_t> sorted_order;
    std::vector<AlignPairTask> sorted_tasks;
    std::vector<AlignPairResult> sorted_results;
    std::vector<uint32_t> id_hash_keys;
    std::vector<uint32_t> id_hash_vals;
    size_t id_hash_mask = 0;

    ~GpuContext() {
        cudaSetDevice(device_id);
        if (d_enc) cudaFree(d_enc);
        if (d_offsets) cudaFree(d_offsets);
        if (d_lengths) cudaFree(d_lengths);
        if (d_esc_count) cudaFree(d_esc_count);
        if (d_H_pool) cudaFree(d_H_pool);
        if (d_F_pool) cudaFree(d_F_pool);
        if (d_Hm_pool) cudaFree(d_Hm_pool);
        if (d_Fm_pool) cudaFree(d_Fm_pool);
        if (d_work_counter) cudaFree(d_work_counter);
        if (d_tasks) cudaFree(d_tasks);
        if (d_results) cudaFree(d_results);
        if (d_unbanded_idx) cudaFree(d_unbanded_idx);
        if (d_esc_idx) cudaFree(d_esc_idx);
    }
};

int CudaBatchAligner::available_gpu_count() noexcept {
    int cnt = 0;
    if (cudaGetDeviceCount(&cnt) != cudaSuccess) return 0;
    return cnt;
}

CudaBatchAligner::~CudaBatchAligner() = default;

CudaBatchAligner::CudaBatchAligner(const SeqProvider& provider,
                                   float min_similarity,
                                   float min_coverage,
                                   CoverageMode cov_mode,
                                   int max_gpus,
                                   bool force_streaming)
    : provider_(&provider),
      min_similarity_(min_similarity),
      min_coverage_(min_coverage),
      cov_mode_(cov_mode) {
    const size_t n = static_cast<size_t>(provider.num_sequences());
    const size_t total_aa = static_cast<size_t>(provider.total_residues());
    const size_t est_vram = total_aa + n * (sizeof(uint64_t) + sizeof(uint32_t));

    if (force_streaming || est_vram > kMaxResidentVramBytes) {
        // Zero-OOM Streaming Mode for 100M..1B+ sequences:
        // Zero full-DB host unpack and <1 GiB VRAM per GPU!
        streaming_mode_ = true;
        init_devices(nullptr, nullptr, nullptr, 0, 0, max_gpus, /*streaming=*/true);
        return;
    }

    streaming_mode_ = false;
    std::vector<uint64_t> host_offsets(n);
    host_lengths_.resize(n);
    std::vector<uint8_t> host_enc(total_aa);

    uint64_t cur_off = 0;
    for (size_t i = 0; i < n; ++i) {
        host_offsets[i] = cur_off;
        host_lengths_[i] = provider.length(static_cast<LocalSeqId>(i));
        cur_off += host_lengths_[i];
    }

    const auto& mat = blosum62_matrix();
    constexpr size_t kBatch = 8192;
    const size_t num_batches = (n + kBatch - 1) / kBatch;

    #pragma omp parallel
    {
        ScratchArena arena(8ULL * 1024 * 1024);
        std::vector<LocalSeqId> ids(kBatch);
        std::vector<aastore::SequenceId> scratch;
        std::vector<std::string_view> views(kBatch);

        #pragma omp for schedule(dynamic, 1)
        for (size_t b = 0; b < num_batches; ++b) {
            const size_t start = b * kBatch;
            const size_t cnt = std::min<size_t>(kBatch, n - start);
            arena.reset();
            size_t bytes = 0;
            for (size_t k = 0; k < cnt; ++k) {
                ids[k] = static_cast<LocalSeqId>(start + k);
                bytes += host_lengths_[start + k];
            }
            arena.ensure_capacity(bytes + cnt * sizeof(char*) + 65536);
            provider.fetch_into_arena(ids.data(), cnt, arena, views.data(), scratch, /*input_sorted=*/true);

            for (size_t k = 0; k < cnt; ++k) {
                const size_t sid = start + k;
                const uint64_t off = host_offsets[sid];
                const std::string_view sv = views[k];
                for (size_t p = 0; p < sv.size(); ++p) {
                    host_enc[off + p] = pack_aa_byte(static_cast<unsigned char>(sv[p]), mat);
                }
            }
        }
    }

    init_devices(host_enc.data(), host_offsets.data(), host_lengths_.data(),
                 n, total_aa, max_gpus, /*streaming=*/false);
}

CudaBatchAligner::CudaBatchAligner(const std::vector<std::string>& host_seqs,
                                   float min_similarity,
                                   float min_coverage,
                                   CoverageMode cov_mode,
                                   int max_gpus)
    : provider_(nullptr),
      streaming_mode_(false),
      min_similarity_(min_similarity),
      min_coverage_(min_coverage),
      cov_mode_(cov_mode) {
    const size_t n = host_seqs.size();
    std::vector<uint64_t> host_offsets(n);
    host_lengths_.resize(n);
    size_t total_aa = 0;
    bool any_long = false;
    for (size_t i = 0; i < n; ++i) {
        host_offsets[i] = total_aa;
        host_lengths_[i] = static_cast<uint32_t>(host_seqs[i].size());
        total_aa += host_seqs[i].size();
        if (host_seqs[i].size() > kMaxGpuUnbandedLen) any_long = true;
    }
    if (any_long || total_aa <= (256ULL * 1024 * 1024)) {
        fallback_host_seqs_ = host_seqs;
    }

    std::vector<uint8_t> host_enc(total_aa);
    const auto& mat = blosum62_matrix();

    #pragma omp parallel for schedule(static)
    for (size_t i = 0; i < n; ++i) {
        const uint64_t off = host_offsets[i];
        const std::string& s = host_seqs[i];
        for (size_t p = 0; p < s.size(); ++p) {
            host_enc[off + p] = pack_aa_byte(static_cast<unsigned char>(s[p]), mat);
        }
    }

    init_devices(host_enc.data(), host_offsets.data(), host_lengths_.data(),
                 n, total_aa, max_gpus, /*streaming=*/false);
}

void CudaBatchAligner::init_devices(const uint8_t* flat_enc,
                                    const uint64_t* offsets,
                                    const uint32_t* lengths,
                                    size_t num_seqs,
                                    size_t total_bytes,
                                    int max_gpus,
                                    bool streaming) {
    int dev_cnt = available_gpu_count();
    if (dev_cnt <= 0) {
        throw std::runtime_error("CudaBatchAligner requested, but 0 CUDA GPUs were detected");
    }
    num_gpus_ = (max_gpus > 0) ? std::min(dev_cnt, max_gpus) : dev_cnt;

    const auto& mat = blosum62_matrix();
    int8_t flat_blosum[24 * 24];
    std::memcpy(flat_blosum, mat.score, sizeof(flat_blosum));

    cudaDeviceProp prop0{};
    YCLUST_CUDA_CHECK(cudaGetDeviceProperties(&prop0, 0));
    backend_name_ = std::to_string(num_gpus_) + "x " + prop0.name +
                    (streaming ? " (CUDA-Streaming)" : " (CUDA)");

    gpus_.resize(static_cast<size_t>(num_gpus_));
    #pragma omp parallel for num_threads(num_gpus_)
    for (int g = 0; g < num_gpus_; ++g) {
        YCLUST_CUDA_CHECK(cudaSetDevice(g));
        auto ctx = std::make_unique<GpuContext>();
        ctx->device_id = g;
        YCLUST_CUDA_CHECK(cudaMemcpyToSymbol(c_blosum62, flat_blosum, sizeof(flat_blosum)));

        if (!streaming) {
            const size_t alloc_aa = std::max<size_t>(1, total_bytes);
            const size_t alloc_n  = std::max<size_t>(1, num_seqs);
            ctx->enc_cap = alloc_aa;
            ctx->seq_cap = alloc_n;

            YCLUST_CUDA_CHECK(cudaMalloc(&ctx->d_enc, alloc_aa));
            YCLUST_CUDA_CHECK(cudaMalloc(&ctx->d_offsets, alloc_n * sizeof(uint64_t)));
            YCLUST_CUDA_CHECK(cudaMalloc(&ctx->d_lengths, alloc_n * sizeof(uint32_t)));

            if (total_bytes > 0) {
                YCLUST_CUDA_CHECK(cudaMemcpy(ctx->d_enc, flat_enc, total_bytes, cudaMemcpyHostToDevice));
            }
            if (num_seqs > 0) {
                YCLUST_CUDA_CHECK(cudaMemcpy(ctx->d_offsets, offsets, num_seqs * sizeof(uint64_t), cudaMemcpyHostToDevice));
                YCLUST_CUDA_CHECK(cudaMemcpy(ctx->d_lengths, lengths, num_seqs * sizeof(uint32_t), cudaMemcpyHostToDevice));
            }
        }
        gpus_[static_cast<size_t>(g)] = std::move(ctx);
    }
}

namespace {

struct GpuCpuFallback {
    size_t task_idx;
    uint16_t bw_override;
};

}  // namespace

void CudaBatchAligner::align_batch_streaming(const AlignPairTask* tasks,
                                             AlignPairResult* results,
                                             size_t count) {
    if (count == 0 || provider_ == nullptr) return;

    constexpr size_t kTasksPerGpuWave = 524288;
    const int active_gpus = (count < 4096) ? 1 : num_gpus_;
    const size_t wave_stride = kTasksPerGpuWave * static_cast<size_t>(active_gpus);
    const auto& mat = blosum62_matrix();
    const uint8_t cmode = static_cast<uint8_t>(cov_mode_);

    std::vector<GpuCpuFallback> cpu_fallback_indices;
    std::mutex fallback_mtx;
    const int hw_threads = static_cast<int>(std::max<unsigned>(1u, std::thread::hardware_concurrency()));
    const int unpack_threads = (host_helper_threads_ > 0)
                                   ? std::max(1, host_helper_threads_)
                                   : std::max(active_gpus, hw_threads);

    std::vector<std::vector<uint32_t>> gpu_unbanded_local(static_cast<size_t>(active_gpus));
    std::vector<std::vector<uint32_t>> gpu_wide_local(static_cast<size_t>(active_gpus));
    std::vector<uint8_t> gpu_has_banded(static_cast<size_t>(active_gpus), 0);
    std::vector<uint16_t> gpu_max_bw(static_cast<size_t>(active_gpus), 0);
    std::vector<size_t> dec_batch_off(static_cast<size_t>(active_gpus + 1), 0);
    std::vector<size_t> remap_chunk_off(static_cast<size_t>(active_gpus + 1), 0);

    constexpr size_t kDecBatch = 4096;
    constexpr size_t kRemapChunk = 8192;

    // Single persistent OpenMP parallel region across ALL streaming waves:
    // eliminates 100% of per-wave pthread creation/join syscalls and 4 MiB ScratchArena mmap/munmap TLB shootdowns!
    #pragma omp parallel num_threads(unpack_threads) if(!omp_in_parallel())
    {
        ScratchArena arena(4ULL * 1024 * 1024);
        std::vector<aastore::SequenceId> scratch;
        std::vector<std::string_view> views(kDecBatch);
        std::vector<GpuCpuFallback> thread_fallbacks;
        std::vector<std::vector<uint32_t>> thread_unbanded(static_cast<size_t>(active_gpus));
        std::vector<std::vector<uint32_t>> thread_wide(static_cast<size_t>(active_gpus));
        std::vector<uint8_t> thread_banded(static_cast<size_t>(active_gpus), 0);
        std::vector<uint16_t> thread_bw(static_cast<size_t>(active_gpus), 0);

        for (size_t wave_base = 0; wave_base < count; wave_base += wave_stride) {
            const size_t wave_n = std::min<size_t>(wave_stride, count - wave_base);

            // Step 1: Per-GPU unique sequence compaction, O(1) ID hash table, and warp-coherent length bucketing
            #pragma omp for schedule(static, 1)
            for (int g = 0; g < active_gpus; ++g) {
                const size_t s_begin = wave_base + (wave_n * static_cast<size_t>(g)) / static_cast<size_t>(active_gpus);
                const size_t s_end   = wave_base + (wave_n * static_cast<size_t>(g + 1)) / static_cast<size_t>(active_gpus);
                const size_t s_n     = s_end - s_begin;
                auto& ctx = *gpus_[static_cast<size_t>(g)];

                ctx.wave_ids.clear();
                ctx.remapped_tasks.resize(s_n);
                gpu_unbanded_local[static_cast<size_t>(g)].clear();
                gpu_wide_local[static_cast<size_t>(g)].clear();
                gpu_has_banded[static_cast<size_t>(g)] = 0;
                gpu_max_bw[static_cast<size_t>(g)] = 0;

                if (s_n > 0) {
                    ctx.wave_ids.reserve(s_n * 2);
                    uint32_t len_hist[257] = {};
                    for (size_t k = 0; k < s_n; ++k) {
                        const AlignPairTask& t = tasks[s_begin + k];
                        const uint32_t qlen = provider_->length(t.query_id);
                        const uint32_t tlen = provider_->length(t.target_id);
                        const uint32_t bin = 255u - std::min<uint32_t>(255u, qlen >> 4u);
                        ++len_hist[bin + 1];
                        const uint32_t max_len = (t.band_width == 0) ? kMaxGpuUnbandedLen : kMaxGpuBandedLen;
                        const bool gpu_ok = (qlen <= max_len && tlen <= max_len) &&
                                            ((t.band_width == 0) || (t.band_width <= kMaxGpuBandHalfWidth));
                        if (gpu_ok) {
                            ctx.wave_ids.push_back(t.query_id);
                            ctx.wave_ids.push_back(t.target_id);
                        }
                    }
                    for (size_t b = 1; b <= 256; ++b) len_hist[b] += len_hist[b - 1];
                    ctx.sorted_order.resize(s_n);
                    for (size_t k = 0; k < s_n; ++k) {
                        const uint32_t ql = provider_->length(tasks[s_begin + k].query_id);
                        const uint32_t bin = 255u - std::min<uint32_t>(255u, ql >> 4u);
                        ctx.sorted_order[len_hist[bin]++] = static_cast<uint32_t>(k);
                    }

                    std::sort(ctx.wave_ids.begin(), ctx.wave_ids.end());
                    ctx.wave_ids.erase(std::unique(ctx.wave_ids.begin(), ctx.wave_ids.end()), ctx.wave_ids.end());

                    const size_t u_cnt = ctx.wave_ids.size();
                    ctx.h_offsets.resize(u_cnt);
                    ctx.h_lengths.resize(u_cnt);
                    uint64_t cur_off = 0;
                    for (size_t u = 0; u < u_cnt; ++u) {
                        const uint32_t len = provider_->length(ctx.wave_ids[u]);
                        ctx.h_offsets[u] = cur_off;
                        ctx.h_lengths[u] = len;
                        cur_off += len;
                    }
                    ctx.h_enc.resize(static_cast<size_t>(cur_off));

                    size_t hcap = 4096;
                    while (hcap < u_cnt * 2 + 16) hcap <<= 1;
                    ctx.id_hash_mask = hcap - 1;
                    ctx.id_hash_keys.assign(hcap, UINT32_MAX);
                    ctx.id_hash_vals.resize(hcap);
                    for (size_t u = 0; u < u_cnt; ++u) {
                        const uint32_t gid = ctx.wave_ids[u];
                        size_t sl = ((static_cast<uint64_t>(gid) * 11400714819323198485ULL) >> 32) & ctx.id_hash_mask;
                        while (ctx.id_hash_keys[sl] != UINT32_MAX) sl = (sl + 1) & ctx.id_hash_mask;
                        ctx.id_hash_keys[sl] = gid;
                        ctx.id_hash_vals[sl] = static_cast<uint32_t>(u);
                    }
                }
            }

            #pragma omp single
            {
                dec_batch_off[0] = 0;
                remap_chunk_off[0] = 0;
                for (int g = 0; g < active_gpus; ++g) {
                    const size_t u_cnt = gpus_[static_cast<size_t>(g)]->wave_ids.size();
                    dec_batch_off[static_cast<size_t>(g + 1)] =
                        dec_batch_off[static_cast<size_t>(g)] + ((u_cnt + kDecBatch - 1) / kDecBatch);

                    const size_t s_begin = wave_base + (wave_n * static_cast<size_t>(g)) / static_cast<size_t>(active_gpus);
                    const size_t s_end   = wave_base + (wave_n * static_cast<size_t>(g + 1)) / static_cast<size_t>(active_gpus);
                    const size_t s_n     = s_end - s_begin;
                    remap_chunk_off[static_cast<size_t>(g + 1)] =
                        remap_chunk_off[static_cast<size_t>(g)] + ((s_n + kRemapChunk - 1) / kRemapChunk);
                }
            }

            // Step 2: Flat 64-core sorted 5-bit decode & 1-byte packing across all active GPU shards (`nowait` into Step 2.5!)
            const size_t total_dec_b = dec_batch_off[static_cast<size_t>(active_gpus)];
            #pragma omp for schedule(dynamic, 1) nowait
            for (size_t fb = 0; fb < total_dec_b; ++fb) {
                int g = 0;
                while (g + 1 < active_gpus && fb >= dec_batch_off[static_cast<size_t>(g + 1)]) ++g;
                auto& ctx = *gpus_[static_cast<size_t>(g)];
                const size_t u_cnt = ctx.wave_ids.size();
                const size_t b = fb - dec_batch_off[static_cast<size_t>(g)];
                const size_t start = b * kDecBatch;
                const size_t cnt = std::min<size_t>(kDecBatch, u_cnt - start);
                arena.reset();
                size_t bytes = 0;
                for (size_t k = 0; k < cnt; ++k) bytes += ctx.h_lengths[start + k];
                arena.ensure_capacity(bytes + cnt * sizeof(char*) + 65536);
                provider_->fetch_into_arena(
                    ctx.wave_ids.data() + start, cnt, arena, views.data(), scratch, /*input_sorted=*/true);

                for (size_t k = 0; k < cnt; ++k) {
                    const uint64_t off = ctx.h_offsets[start + k];
                    const std::string_view sv = views[k];
                    for (size_t p = 0; p < sv.size(); ++p) {
                        ctx.h_enc[off + p] = pack_aa_byte(static_cast<unsigned char>(sv[p]), mat);
                    }
                }
            }

            // Step 2.5: Flat 64-core O(1) hash task ID remapping across all active GPU shards
            for (int g = 0; g < active_gpus; ++g) {
                thread_unbanded[static_cast<size_t>(g)].clear();
                thread_wide[static_cast<size_t>(g)].clear();
                thread_banded[static_cast<size_t>(g)] = 0;
                thread_bw[static_cast<size_t>(g)] = 0;
            }
            const size_t total_rm_c = remap_chunk_off[static_cast<size_t>(active_gpus)];
            #pragma omp for schedule(dynamic, 1)
            for (size_t frc = 0; frc < total_rm_c; ++frc) {
                int g = 0;
                while (g + 1 < active_gpus && frc >= remap_chunk_off[static_cast<size_t>(g + 1)]) ++g;
                const size_t sg = static_cast<size_t>(g);
                const size_t s_begin = wave_base + (wave_n * sg) / static_cast<size_t>(active_gpus);
                const size_t s_end   = wave_base + (wave_n * (sg + 1)) / static_cast<size_t>(active_gpus);
                const size_t s_n     = s_end - s_begin;
                const size_t rc      = frc - remap_chunk_off[sg];
                const size_t p_lo    = rc * kRemapChunk;
                const size_t p_hi    = std::min<size_t>(s_n, p_lo + kRemapChunk);

                auto& ctx = *gpus_[sg];
                const size_t hmask = ctx.id_hash_mask;
                const uint32_t* __restrict__ hkeys = ctx.id_hash_keys.data();
                const uint32_t* __restrict__ hvals = ctx.id_hash_vals.data();
                auto lookup_local = [&](uint32_t gid) noexcept -> uint32_t {
                    size_t sl = ((static_cast<uint64_t>(gid) * 11400714819323198485ULL) >> 32) & hmask;
                    while (hkeys[sl] != gid) sl = (sl + 1) & hmask;
                    return hvals[sl];
                };

                bool loc_banded = false;
                uint16_t loc_bw = 0;
                auto& loc_ub = thread_unbanded[sg];
                auto& loc_wide = thread_wide[sg];
                for (size_t pos = p_lo; pos < p_hi; ++pos) {
                    const size_t k = ctx.sorted_order[pos];
                    AlignPairTask t = tasks[s_begin + k];
                    const uint32_t qlen = provider_->length(t.query_id);
                    const uint32_t tlen = provider_->length(t.target_id);
                    const uint32_t max_len = (t.band_width == 0) ? kMaxGpuUnbandedLen : kMaxGpuBandedLen;
                    const bool gpu_ok = (qlen <= max_len && tlen <= max_len) &&
                                        ((t.band_width == 0) || (t.band_width <= kMaxGpuBandHalfWidth));
                    if (!gpu_ok) {
                        t.band_width = kMaxGpuBandHalfWidth + 1;
                        ctx.remapped_tasks[pos] = t;
                        thread_fallbacks.push_back(GpuCpuFallback{s_begin + k, 0});
                        continue;
                    }
                    t.query_id = lookup_local(t.query_id);
                    t.target_id = lookup_local(t.target_id);
                    ctx.remapped_tasks[pos] = t;
                    if (t.band_width == 0) {
                        loc_ub.push_back(static_cast<uint32_t>(pos));
                    } else if (t.band_width <= kMaxGpuNarrowHalfWidth) {
                        loc_banded = true;
                        if (t.band_width > loc_bw) loc_bw = t.band_width;
                    } else {
                        loc_wide.push_back(static_cast<uint32_t>(pos));
                    }
                }
                if (loc_banded) {
                    thread_banded[sg] = 1;
                    if (loc_bw > thread_bw[sg]) thread_bw[sg] = loc_bw;
                }
            }

            bool any_th_meta = false;
            for (int g = 0; g < active_gpus; ++g) {
                const size_t sg = static_cast<size_t>(g);
                if (thread_banded[sg] || !thread_unbanded[sg].empty() || !thread_wide[sg].empty()) {
                    any_th_meta = true;
                    break;
                }
            }
            if (any_th_meta) {
                #pragma omp critical
                {
                    for (int g = 0; g < active_gpus; ++g) {
                        const size_t sg = static_cast<size_t>(g);
                        if (thread_banded[sg]) {
                            gpu_has_banded[sg] = 1;
                            if (thread_bw[sg] > gpu_max_bw[sg]) gpu_max_bw[sg] = thread_bw[sg];
                        }
                        if (!thread_unbanded[sg].empty()) {
                            auto& dst = gpu_unbanded_local[sg];
                            dst.insert(dst.end(), thread_unbanded[sg].begin(), thread_unbanded[sg].end());
                        }
                        if (!thread_wide[sg].empty()) {
                            auto& dst = gpu_wide_local[sg];
                            dst.insert(dst.end(), thread_wide[sg].begin(), thread_wide[sg].end());
                        }
                    }
                }
            }
            #pragma omp barrier

            // Step 3: Upload compact wave buffers to all GPUs concurrently and execute SW kernels
            #pragma omp for schedule(static, 1)
            for (int g = 0; g < active_gpus; ++g) {
                const size_t s_begin = wave_base + (wave_n * static_cast<size_t>(g)) / static_cast<size_t>(active_gpus);
                const size_t s_end   = wave_base + (wave_n * static_cast<size_t>(g + 1)) / static_cast<size_t>(active_gpus);
                const size_t s_n     = s_end - s_begin;
                if (s_n == 0) continue;

                auto& ctx = *gpus_[static_cast<size_t>(g)];
                YCLUST_CUDA_CHECK(cudaSetDevice(ctx.device_id));
                const auto& unbanded_local = gpu_unbanded_local[static_cast<size_t>(g)];
                const auto& wide_local = gpu_wide_local[static_cast<size_t>(g)];
                const bool has_banded = (gpu_has_banded[static_cast<size_t>(g)] != 0);
                const uint16_t max_bw = gpu_max_bw[static_cast<size_t>(g)];

                const size_t u_cnt = ctx.wave_ids.size();
                const size_t enc_bytes = ctx.h_enc.size();
                if (u_cnt > 0) {
                    if (ctx.enc_cap < std::max<size_t>(1, enc_bytes)) {
                        if (ctx.d_enc) cudaFree(ctx.d_enc);
                        ctx.enc_cap = std::max<size_t>(enc_bytes + (enc_bytes >> 2), 64ULL * 1024 * 1024);
                        YCLUST_CUDA_CHECK(cudaMalloc(&ctx.d_enc, ctx.enc_cap));
                    }
                    if (ctx.seq_cap < u_cnt) {
                        if (ctx.d_offsets) cudaFree(ctx.d_offsets);
                        if (ctx.d_lengths) cudaFree(ctx.d_lengths);
                        ctx.seq_cap = std::max<size_t>(u_cnt + (u_cnt >> 2), 65536);
                        YCLUST_CUDA_CHECK(cudaMalloc(&ctx.d_offsets, ctx.seq_cap * sizeof(uint64_t)));
                        YCLUST_CUDA_CHECK(cudaMalloc(&ctx.d_lengths, ctx.seq_cap * sizeof(uint32_t)));
                    }
                    if (ctx.task_cap < s_n) {
                        if (ctx.d_tasks) cudaFree(ctx.d_tasks);
                        if (ctx.d_results) cudaFree(ctx.d_results);
                        if (ctx.d_unbanded_idx) cudaFree(ctx.d_unbanded_idx);
                        if (ctx.d_esc_idx) cudaFree(ctx.d_esc_idx);
                        ctx.task_cap = std::max<size_t>(s_n, 65536);
                        YCLUST_CUDA_CHECK(cudaMalloc(&ctx.d_tasks, ctx.task_cap * sizeof(AlignPairTask)));
                        YCLUST_CUDA_CHECK(cudaMalloc(&ctx.d_results, ctx.task_cap * sizeof(AlignPairResult)));
                        YCLUST_CUDA_CHECK(cudaMalloc(&ctx.d_unbanded_idx, ctx.task_cap * sizeof(uint32_t)));
                        YCLUST_CUDA_CHECK(cudaMalloc(&ctx.d_esc_idx, ctx.task_cap * sizeof(uint32_t)));
                    }

                    if (enc_bytes > 0) {
                        YCLUST_CUDA_CHECK(cudaMemcpy(ctx.d_enc, ctx.h_enc.data(), enc_bytes, cudaMemcpyHostToDevice));
                    }
                    YCLUST_CUDA_CHECK(cudaMemcpy(ctx.d_offsets, ctx.h_offsets.data(), u_cnt * sizeof(uint64_t), cudaMemcpyHostToDevice));
                    YCLUST_CUDA_CHECK(cudaMemcpy(ctx.d_lengths, ctx.h_lengths.data(), u_cnt * sizeof(uint32_t), cudaMemcpyHostToDevice));
                    YCLUST_CUDA_CHECK(cudaMemcpy(ctx.d_tasks, ctx.remapped_tasks.data(), s_n * sizeof(AlignPairTask), cudaMemcpyHostToDevice));

                    const bool enable_wide_esc = (has_banded && min_similarity_ < 0.80f);
                    const bool need_wide_pass = enable_wide_esc || !wide_local.empty();
                    if (need_wide_pass) {
                        if (!ctx.d_esc_count) {
                            YCLUST_CUDA_CHECK(cudaMalloc(&ctx.d_esc_count, sizeof(uint32_t)));
                        }
                        if (!ctx.d_work_counter) {
                            YCLUST_CUDA_CHECK(cudaMalloc(&ctx.d_work_counter, sizeof(uint32_t)));
                        }
                        const uint32_t init_esc = static_cast<uint32_t>(wide_local.size());
                        YCLUST_CUDA_CHECK(cudaMemcpy(
                            ctx.d_esc_count, &init_esc, sizeof(uint32_t), cudaMemcpyHostToDevice));
                        if (init_esc > 0) {
                            YCLUST_CUDA_CHECK(cudaMemcpy(
                                ctx.d_esc_idx, wide_local.data(), init_esc * sizeof(uint32_t), cudaMemcpyHostToDevice));
                        }
                    }

                    if (has_banded) {
                        const uint32_t threads = 128;
                        const uint32_t blocks = static_cast<uint32_t>((s_n + threads - 1) / threads);
                        uint32_t* esc_idx_ptr = enable_wide_esc ? ctx.d_esc_idx : nullptr;
                        uint32_t* esc_cnt_ptr = enable_wide_esc ? ctx.d_esc_count : nullptr;
                        if (max_bw <= 20) {
                            kernel_banded_sw<20><<<blocks, threads>>>(
                                ctx.d_enc, ctx.d_offsets, ctx.d_lengths,
                                ctx.d_tasks, ctx.d_results, s_n,
                                min_similarity_, min_coverage_, cmode, esc_idx_ptr, esc_cnt_ptr);
                        } else if (max_bw <= 36) {
                            kernel_banded_sw<36><<<blocks, threads>>>(
                                ctx.d_enc, ctx.d_offsets, ctx.d_lengths,
                                ctx.d_tasks, ctx.d_results, s_n,
                                min_similarity_, min_coverage_, cmode, esc_idx_ptr, esc_cnt_ptr);
                        } else {
                            kernel_banded_sw<64><<<blocks, threads>>>(
                                ctx.d_enc, ctx.d_offsets, ctx.d_lengths,
                                ctx.d_tasks, ctx.d_results, s_n,
                                min_similarity_, min_coverage_, cmode, esc_idx_ptr, esc_cnt_ptr);
                        }
                        YCLUST_CUDA_CHECK(cudaGetLastError());
                    }

                    if (need_wide_pass) {
                        YCLUST_CUDA_CHECK(cudaMemset(ctx.d_work_counter, 0, sizeof(uint32_t)));
                        kernel_banded_sw_wide<<<kWideGridBlocks, kWideWarpsPerBlock * 32u>>>(
                            ctx.d_enc, ctx.d_offsets, ctx.d_lengths,
                            ctx.d_tasks, ctx.d_esc_idx, ctx.d_esc_count,
                            ctx.d_work_counter,
                            ctx.d_results, min_similarity_, min_coverage_, cmode);
                        YCLUST_CUDA_CHECK(cudaGetLastError());
                    }

                    if (!unbanded_local.empty()) {
                        if (!ctx.d_H_pool) {
                            const size_t pool_elems = static_cast<size_t>(kPersistentExactThreads) * (kMaxGpuUnbandedLen + 1);
                            YCLUST_CUDA_CHECK(cudaMalloc(&ctx.d_H_pool, pool_elems * sizeof(int32_t)));
                            YCLUST_CUDA_CHECK(cudaMalloc(&ctx.d_F_pool, pool_elems * sizeof(int32_t)));
                            YCLUST_CUDA_CHECK(cudaMalloc(&ctx.d_Hm_pool, pool_elems * sizeof(GpuCellMeta)));
                            YCLUST_CUDA_CHECK(cudaMalloc(&ctx.d_Fm_pool, pool_elems * sizeof(GpuCellMeta)));
                        }
                        if (!ctx.d_work_counter) {
                            YCLUST_CUDA_CHECK(cudaMalloc(&ctx.d_work_counter, sizeof(uint32_t)));
                        }
                        YCLUST_CUDA_CHECK(cudaMemset(ctx.d_work_counter, 0, sizeof(uint32_t)));
                        YCLUST_CUDA_CHECK(cudaMemcpy(
                            ctx.d_unbanded_idx, unbanded_local.data(),
                            unbanded_local.size() * sizeof(uint32_t), cudaMemcpyHostToDevice));
                        const uint32_t threads = 128;
                        const uint32_t blocks = kPersistentExactThreads / threads;
                        kernel_exact_unbanded_sw<<<blocks, threads>>>(
                            ctx.d_enc, ctx.d_offsets, ctx.d_lengths,
                            ctx.d_tasks, ctx.d_unbanded_idx, unbanded_local.size(),
                            ctx.d_work_counter,
                            ctx.d_H_pool, ctx.d_F_pool, ctx.d_Hm_pool, ctx.d_Fm_pool,
                            ctx.d_results, min_similarity_, min_coverage_, cmode);
                        YCLUST_CUDA_CHECK(cudaGetLastError());
                    }

                    YCLUST_CUDA_CHECK(cudaDeviceSynchronize());
                    ctx.sorted_results.resize(s_n);
                    YCLUST_CUDA_CHECK(cudaMemcpy(
                        ctx.sorted_results.data(), ctx.d_results, s_n * sizeof(AlignPairResult), cudaMemcpyDeviceToHost));
                }
            }

            // Step 3.5: 64-core parallel result scatter back to caller order
            for (int g = 0; g < active_gpus; ++g) {
                auto& ctx = *gpus_[static_cast<size_t>(g)];
                if (ctx.wave_ids.empty()) continue;
                const size_t s_begin = wave_base + (wave_n * static_cast<size_t>(g)) / static_cast<size_t>(active_gpus);
                const size_t s_end   = wave_base + (wave_n * static_cast<size_t>(g + 1)) / static_cast<size_t>(active_gpus);
                const size_t s_n     = s_end - s_begin;
                #pragma omp for schedule(static) nowait
                for (size_t pos = 0; pos < s_n; ++pos) {
                    const AlignPairTask& rmt = ctx.remapped_tasks[pos];
                    if (rmt.band_width > kMaxGpuBandHalfWidth) continue;
                    results[s_begin + ctx.sorted_order[pos]] = ctx.sorted_results[pos];
                }
            }
            #pragma omp barrier
        }

        if (!thread_fallbacks.empty()) {
            std::lock_guard<std::mutex> lk(fallback_mtx);
            cpu_fallback_indices.insert(cpu_fallback_indices.end(), thread_fallbacks.begin(), thread_fallbacks.end());
        }
        #pragma omp barrier

        if (!cpu_fallback_indices.empty()) {
            constexpr size_t kFbBatch = 32;
            const size_t fb_total = cpu_fallback_indices.size();
            const size_t fb_batches = (fb_total + kFbBatch - 1) / kFbBatch;
            std::vector<LocalSeqId> batch_ids;
            batch_ids.reserve(kFbBatch * 2);
            std::vector<std::string_view> batch_views(kFbBatch * 2);

            #pragma omp for schedule(dynamic, 1)
            for (size_t bi = 0; bi < fb_batches; ++bi) {
                const size_t b0 = bi * kFbBatch;
                const size_t b1 = std::min<size_t>(fb_total, b0 + kFbBatch);
                const size_t bn = b1 - b0;

                batch_ids.clear();
                size_t total_chars = 0;
                for (size_t j = 0; j < bn; ++j) {
                    const AlignPairTask& t = tasks[cpu_fallback_indices[b0 + j].task_idx];
                    batch_ids.push_back(t.query_id);
                    batch_ids.push_back(t.target_id);
                    total_chars += provider_->length(t.query_id) + provider_->length(t.target_id);
                }
                arena.reset();
                arena.ensure_capacity(total_chars + batch_ids.size() * sizeof(char*) + (2ULL * 1024 * 1024));
                provider_->fetch_into_arena(batch_ids.data(), batch_ids.size(), arena, batch_views.data(), scratch, false);

                const size_t sw_cp = arena.checkpoint();
                for (size_t j = 0; j < bn; ++j) {
                    arena.rewind(sw_cp);
                    const GpuCpuFallback& fb = cpu_fallback_indices[b0 + j];
                    const AlignPairTask& t = tasks[fb.task_idx];
                    const std::string_view qv = batch_views[2 * j];
                    const std::string_view tv = batch_views[2 * j + 1];
                    if (t.band_width == 0 && fb.bw_override == 0) {
                        results[fb.task_idx] = align::exact_smith_waterman(
                            qv, tv, min_similarity_, min_coverage_, cov_mode_, arena);
                    } else {
                        const uint16_t bw = (fb.bw_override > 0) ? fb.bw_override : t.band_width;
                        results[fb.task_idx] = align::banded_smith_waterman(
                            qv, tv, t.diag_hint, bw,
                            min_similarity_, min_coverage_, cov_mode_, arena);
                    }
                }
            }
        }
    }
}

void CudaBatchAligner::align_batch(const AlignPairTask* tasks,
                                   AlignPairResult* results,
                                   size_t count) {
    if (count == 0) return;
    if (streaming_mode_) {
        align_batch_streaming(tasks, results, count);
        return;
    }

    const int active_gpus = (count < 4096) ? 1 : num_gpus_;
    std::vector<GpuCpuFallback> cpu_fallback_indices;
    std::mutex fallback_mtx;

    {
        std::vector<std::thread> gpu_workers;
        gpu_workers.reserve(static_cast<size_t>(active_gpus));
        for (int g = 0; g < active_gpus; ++g) {
            gpu_workers.emplace_back([&, g]() {
                const size_t chunk_begin = (count * static_cast<size_t>(g)) / static_cast<size_t>(active_gpus);
                const size_t chunk_end   = (count * static_cast<size_t>(g + 1)) / static_cast<size_t>(active_gpus);
                const size_t chunk_n     = chunk_end - chunk_begin;

                if (chunk_n > 0) {
                    auto& ctx = *gpus_[static_cast<size_t>(g)];
                    YCLUST_CUDA_CHECK(cudaSetDevice(ctx.device_id));

                    if (ctx.task_cap < chunk_n) {
                        if (ctx.d_tasks) cudaFree(ctx.d_tasks);
                        if (ctx.d_results) cudaFree(ctx.d_results);
                        if (ctx.d_unbanded_idx) cudaFree(ctx.d_unbanded_idx);
                        if (ctx.d_esc_idx) cudaFree(ctx.d_esc_idx);
                        ctx.task_cap = std::max<size_t>(chunk_n, 65536);
                        YCLUST_CUDA_CHECK(cudaMalloc(&ctx.d_tasks, ctx.task_cap * sizeof(AlignPairTask)));
                        YCLUST_CUDA_CHECK(cudaMalloc(&ctx.d_results, ctx.task_cap * sizeof(AlignPairResult)));
                        YCLUST_CUDA_CHECK(cudaMalloc(&ctx.d_unbanded_idx, ctx.task_cap * sizeof(uint32_t)));
                        YCLUST_CUDA_CHECK(cudaMalloc(&ctx.d_esc_idx, ctx.task_cap * sizeof(uint32_t)));
                    }

                    std::vector<uint32_t> unbanded_local;
                    std::vector<uint32_t> wide_local;
                    std::vector<GpuCpuFallback> local_cpu_fallbacks;
                    bool has_banded = false;
                    uint16_t max_bw = 0;

                    uint32_t len_hist[257] = {};
                    for (size_t k = 0; k < chunk_n; ++k) {
                        const uint32_t ql = host_lengths_[tasks[chunk_begin + k].query_id];
                        const uint32_t bin = 255u - std::min<uint32_t>(255u, ql >> 4u);
                        ++len_hist[bin + 1];
                    }
                    for (size_t b = 1; b <= 256; ++b) len_hist[b] += len_hist[b - 1];

                    ctx.sorted_order.resize(chunk_n);
                    ctx.sorted_tasks.resize(chunk_n);
                    for (size_t k = 0; k < chunk_n; ++k) {
                        const AlignPairTask& t = tasks[chunk_begin + k];
                        const uint32_t bin = 255u - std::min<uint32_t>(255u, host_lengths_[t.query_id] >> 4u);
                        const uint32_t pos = len_hist[bin]++;
                        ctx.sorted_order[pos] = static_cast<uint32_t>(k);
                        ctx.sorted_tasks[pos] = t;
                    }

                    for (size_t pos = 0; pos < chunk_n; ++pos) {
                        const AlignPairTask& t = ctx.sorted_tasks[pos];
                        const uint32_t qlen = host_lengths_[t.query_id];
                        const uint32_t tlen = host_lengths_[t.target_id];
                        if (t.band_width == 0) {
                            if (qlen <= kMaxGpuUnbandedLen && tlen <= kMaxGpuUnbandedLen) {
                                unbanded_local.push_back(static_cast<uint32_t>(pos));
                            } else {
                                local_cpu_fallbacks.push_back(GpuCpuFallback{chunk_begin + ctx.sorted_order[pos], 0});
                            }
                        } else if (qlen <= kMaxGpuBandedLen && tlen <= kMaxGpuBandedLen &&
                                   t.band_width <= kMaxGpuNarrowHalfWidth) {
                            has_banded = true;
                            if (t.band_width > max_bw) max_bw = t.band_width;
                        } else if (qlen <= kMaxGpuBandedLen && tlen <= kMaxGpuBandedLen &&
                                   t.band_width <= kMaxGpuBandHalfWidth) {
                            wide_local.push_back(static_cast<uint32_t>(pos));
                        } else {
                            ctx.sorted_tasks[pos].band_width = kMaxGpuBandHalfWidth + 1;
                            local_cpu_fallbacks.push_back(GpuCpuFallback{chunk_begin + ctx.sorted_order[pos], 0});
                        }
                    }

                    YCLUST_CUDA_CHECK(cudaMemcpy(
                        ctx.d_tasks, ctx.sorted_tasks.data(), chunk_n * sizeof(AlignPairTask), cudaMemcpyHostToDevice));

                    const uint8_t cmode = static_cast<uint8_t>(cov_mode_);
                    const bool enable_wide_esc = (has_banded && min_similarity_ < 0.80f);
                    const bool need_wide_pass = enable_wide_esc || !wide_local.empty();
                    if (need_wide_pass) {
                        if (!ctx.d_esc_count) {
                            YCLUST_CUDA_CHECK(cudaMalloc(&ctx.d_esc_count, sizeof(uint32_t)));
                        }
                        if (!ctx.d_work_counter) {
                            YCLUST_CUDA_CHECK(cudaMalloc(&ctx.d_work_counter, sizeof(uint32_t)));
                        }
                        const uint32_t init_esc = static_cast<uint32_t>(wide_local.size());
                        YCLUST_CUDA_CHECK(cudaMemcpy(
                            ctx.d_esc_count, &init_esc, sizeof(uint32_t), cudaMemcpyHostToDevice));
                        if (init_esc > 0) {
                            YCLUST_CUDA_CHECK(cudaMemcpy(
                                ctx.d_esc_idx, wide_local.data(), init_esc * sizeof(uint32_t), cudaMemcpyHostToDevice));
                        }
                    }

                    if (has_banded) {
                        const uint32_t threads = 128;
                        const uint32_t blocks = static_cast<uint32_t>((chunk_n + threads - 1) / threads);
                        uint32_t* esc_idx_ptr = enable_wide_esc ? ctx.d_esc_idx : nullptr;
                        uint32_t* esc_cnt_ptr = enable_wide_esc ? ctx.d_esc_count : nullptr;
                        if (max_bw <= 20) {
                            kernel_banded_sw<20><<<blocks, threads>>>(
                                ctx.d_enc, ctx.d_offsets, ctx.d_lengths,
                                ctx.d_tasks, ctx.d_results, chunk_n,
                                min_similarity_, min_coverage_, cmode, esc_idx_ptr, esc_cnt_ptr);
                        } else if (max_bw <= 36) {
                            kernel_banded_sw<36><<<blocks, threads>>>(
                                ctx.d_enc, ctx.d_offsets, ctx.d_lengths,
                                ctx.d_tasks, ctx.d_results, chunk_n,
                                min_similarity_, min_coverage_, cmode, esc_idx_ptr, esc_cnt_ptr);
                        } else {
                            kernel_banded_sw<64><<<blocks, threads>>>(
                                ctx.d_enc, ctx.d_offsets, ctx.d_lengths,
                                ctx.d_tasks, ctx.d_results, chunk_n,
                                min_similarity_, min_coverage_, cmode, esc_idx_ptr, esc_cnt_ptr);
                        }
                        YCLUST_CUDA_CHECK(cudaGetLastError());
                    }

                    if (need_wide_pass) {
                        YCLUST_CUDA_CHECK(cudaMemset(ctx.d_work_counter, 0, sizeof(uint32_t)));
                        kernel_banded_sw_wide<<<kWideGridBlocks, kWideWarpsPerBlock * 32u>>>(
                            ctx.d_enc, ctx.d_offsets, ctx.d_lengths,
                            ctx.d_tasks, ctx.d_esc_idx, ctx.d_esc_count,
                            ctx.d_work_counter,
                            ctx.d_results, min_similarity_, min_coverage_, cmode);
                        YCLUST_CUDA_CHECK(cudaGetLastError());
                    }

                    if (!unbanded_local.empty()) {
                        if (!ctx.d_H_pool) {
                            const size_t pool_elems = static_cast<size_t>(kPersistentExactThreads) * (kMaxGpuUnbandedLen + 1);
                            YCLUST_CUDA_CHECK(cudaMalloc(&ctx.d_H_pool, pool_elems * sizeof(int32_t)));
                            YCLUST_CUDA_CHECK(cudaMalloc(&ctx.d_F_pool, pool_elems * sizeof(int32_t)));
                            YCLUST_CUDA_CHECK(cudaMalloc(&ctx.d_Hm_pool, pool_elems * sizeof(GpuCellMeta)));
                            YCLUST_CUDA_CHECK(cudaMalloc(&ctx.d_Fm_pool, pool_elems * sizeof(GpuCellMeta)));
                        }
                        if (!ctx.d_work_counter) {
                            YCLUST_CUDA_CHECK(cudaMalloc(&ctx.d_work_counter, sizeof(uint32_t)));
                        }
                        YCLUST_CUDA_CHECK(cudaMemset(ctx.d_work_counter, 0, sizeof(uint32_t)));
                        YCLUST_CUDA_CHECK(cudaMemcpy(
                            ctx.d_unbanded_idx, unbanded_local.data(),
                            unbanded_local.size() * sizeof(uint32_t), cudaMemcpyHostToDevice));

                        const uint32_t threads = 128;
                        const uint32_t blocks = kPersistentExactThreads / threads;
                        kernel_exact_unbanded_sw<<<blocks, threads>>>(
                            ctx.d_enc, ctx.d_offsets, ctx.d_lengths,
                            ctx.d_tasks, ctx.d_unbanded_idx, unbanded_local.size(),
                            ctx.d_work_counter,
                            ctx.d_H_pool, ctx.d_F_pool, ctx.d_Hm_pool, ctx.d_Fm_pool,
                            ctx.d_results, min_similarity_, min_coverage_, cmode);
                        YCLUST_CUDA_CHECK(cudaGetLastError());
                    }

                    YCLUST_CUDA_CHECK(cudaDeviceSynchronize());
                    ctx.sorted_results.resize(chunk_n);
                    YCLUST_CUDA_CHECK(cudaMemcpy(
                        ctx.sorted_results.data(), ctx.d_results, chunk_n * sizeof(AlignPairResult), cudaMemcpyDeviceToHost));
                    for (size_t pos = 0; pos < chunk_n; ++pos) {
                        if (ctx.sorted_tasks[pos].band_width > kMaxGpuBandHalfWidth) continue;
                        results[chunk_begin + ctx.sorted_order[pos]] = ctx.sorted_results[pos];
                    }

                    if (!local_cpu_fallbacks.empty()) {
                        std::lock_guard<std::mutex> lk(fallback_mtx);
                        cpu_fallback_indices.insert(
                            cpu_fallback_indices.end(), local_cpu_fallbacks.begin(), local_cpu_fallbacks.end());
                    }
                }
            });
        }
        for (auto& th : gpu_workers) th.join();
    }

    if (!cpu_fallback_indices.empty()) {
        constexpr size_t kFbBatch = 32;
        const size_t fb_total = cpu_fallback_indices.size();
        const size_t fb_batches = (fb_total + kFbBatch - 1) / kFbBatch;
        const int hw_t = static_cast<int>(std::max<unsigned>(1u, std::thread::hardware_concurrency()));
        const int max_fb = (host_helper_threads_ > 0) ? host_helper_threads_ : std::min(64, hw_t);
        const int fb_threads = std::max(1, std::min<int>(max_fb, static_cast<int>(fb_batches)));
        std::atomic<size_t> next_batch{0};
        std::vector<std::thread> fb_workers;
        fb_workers.reserve(static_cast<size_t>(fb_threads));
        for (int w = 0; w < fb_threads; ++w) {
            fb_workers.emplace_back([&]() {
                ScratchArena arena(8ULL * 1024 * 1024);
                std::vector<aastore::SequenceId> id_sc;
                std::vector<LocalSeqId> batch_ids;
                batch_ids.reserve(kFbBatch * 2);
                std::vector<std::string_view> batch_views(kFbBatch * 2);

                while (true) {
                    const size_t bi = next_batch.fetch_add(1, std::memory_order_relaxed);
                    if (bi >= fb_batches) break;
                    const size_t b0 = bi * kFbBatch;
                    const size_t b1 = std::min<size_t>(fb_total, b0 + kFbBatch);
                    const size_t bn = b1 - b0;

                    arena.reset();
                    if (provider_ != nullptr) {
                        batch_ids.clear();
                        size_t total_chars = 0;
                        for (size_t j = 0; j < bn; ++j) {
                            const AlignPairTask& t = tasks[cpu_fallback_indices[b0 + j].task_idx];
                            batch_ids.push_back(t.query_id);
                            batch_ids.push_back(t.target_id);
                            total_chars += provider_->length(t.query_id) + provider_->length(t.target_id);
                        }
                        arena.ensure_capacity(
                            total_chars + batch_ids.size() * sizeof(char*) + (2ULL * 1024 * 1024));
                        provider_->fetch_into_arena(
                            batch_ids.data(), batch_ids.size(), arena, batch_views.data(), id_sc, false);
                    } else {
                        for (size_t j = 0; j < bn; ++j) {
                            const AlignPairTask& t = tasks[cpu_fallback_indices[b0 + j].task_idx];
                            batch_views[2 * j]     = fallback_host_seqs_[t.query_id];
                            batch_views[2 * j + 1] = fallback_host_seqs_[t.target_id];
                        }
                    }

                    const size_t sw_cp = arena.checkpoint();
                    for (size_t j = 0; j < bn; ++j) {
                        arena.rewind(sw_cp);
                        const GpuCpuFallback& fb = cpu_fallback_indices[b0 + j];
                        const AlignPairTask& t = tasks[fb.task_idx];
                        const std::string_view qv = batch_views[2 * j];
                        const std::string_view tv = batch_views[2 * j + 1];
                        if (t.band_width == 0 && fb.bw_override == 0) {
                            results[fb.task_idx] = align::exact_smith_waterman(
                                qv, tv, min_similarity_, min_coverage_, cov_mode_, arena);
                        } else {
                            const uint16_t bw = (fb.bw_override > 0) ? fb.bw_override : t.band_width;
                            results[fb.task_idx] = align::banded_smith_waterman(
                                qv, tv, t.diag_hint, bw,
                                min_similarity_, min_coverage_, cov_mode_, arena);
                        }
                    }
                }
            });
        }
        for (auto& th : fb_workers) th.join();
    }
}

}  // namespace yclust

#endif  // YCLUST_HAS_CUDA
