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
constexpr int16_t kScreenNegInf = -32000;
constexpr int16_t kScreenNegHalf = -16000;
constexpr int32_t kMaxScreenLen = 2800;                   // Exact int16_t score range (2800 * 11 = 30800 < 32767)
constexpr uint32_t kMaxGpuNarrowHalfWidth = 64;           // Sub-warp register screen supports half-band up to 64
constexpr uint32_t kMaxGpuBandHalfWidth = 192;            // Shared-memory warp wavefront supports half-band up to 192 (width 385)
constexpr uint32_t kMaxGpuBandedLen = 32767;              // Banded kernel fits uint16_t GpuCellMeta & int16_t diag
constexpr uint32_t kMaxGpuUnbandedLen = 4096;             // Sequences > 4096 aa in unbanded mode fallback to CPU
constexpr uint32_t kWideWarpsPerBlock = 4;                // 4 warps (128 threads, 36.2 KiB smem -> <=48 KiB on ALL GPUs V100..Blackwell!)
constexpr uint32_t kScreenThreadsPerBlock = 128;          // 4 warps (8 or 16 sub-warps) per block, 0 bytes stack frame!
constexpr uint32_t kPersistentExactThreads = 16384;       // Concurrent unbanded SW workers per GPU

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

template <typename T>
struct PinnedBuffer {
    T* data = nullptr;
    size_t cap = 0;

    PinnedBuffer() = default;
    ~PinnedBuffer() {
        if (data) cudaFreeHost(data);
    }
    PinnedBuffer(const PinnedBuffer&) = delete;
    PinnedBuffer& operator=(const PinnedBuffer&) = delete;
    PinnedBuffer(PinnedBuffer&& o) noexcept : data(o.data), cap(o.cap) {
        o.data = nullptr;
        o.cap = 0;
    }

    void ensure(size_t n) {
        if (n <= cap) return;
        if (data) {
            cudaFreeHost(data);
            data = nullptr;
        }
        cap = std::max<size_t>(n + (n >> 2), 4096);
        YCLUST_CUDA_CHECK(cudaMallocHost(reinterpret_cast<void**>(&data), cap * sizeof(T)));
    }
};

struct __align__(8) GpuCellMeta {
    uint16_t matches;
    uint16_t cols;
    uint16_t q_start;
    uint16_t t_start;
};

__device__ __forceinline__ uint32_t pack_s16_u16(int16_t s, uint16_t m) {
    return (static_cast<uint32_t>(static_cast<uint16_t>(s)) << 16) | static_cast<uint32_t>(m);
}

__device__ __forceinline__ int16_t unpack_s16(uint32_t v) {
    return static_cast<int16_t>(v >> 16);
}

__device__ __forceinline__ uint16_t unpack_u16(uint32_t v) {
    return static_cast<uint16_t>(v & 0xFFFFu);
}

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

// Single-cell register update for Stage A 8-byte narrow-state Gotoh screen (`0 bytes stack frame`!):
// Tracks exact `(int16_t H, uint16_t matches)` with identical tie-breaking to `banded_smith_waterman`.
__device__ __forceinline__ void dev_step_screen_cell(int32_t i,
                                                     int32_t b,
                                                     int32_t W,
                                                     int32_t center_diag,
                                                     int32_t bw,
                                                     int32_t tlen,
                                                     uint8_t q_raw,
                                                     uint8_t qe,
                                                     const int8_t* __restrict__ srow,
                                                     const uint8_t* __restrict__ t_enc,
                                                     uint32_t& inout_H_hm,
                                                     uint32_t left_H_hm,
                                                     uint32_t left_E_em,
                                                     uint32_t up_H_hm,
                                                     uint32_t up_F_fm,
                                                     uint32_t& out_E_em,
                                                     uint32_t& out_F_fm,
                                                     int32_t& lane_max_score,
                                                     uint32_t& lane_max_matches) {
    if (b >= W) {
        inout_H_hm = pack_s16_u16(kScreenNegInf, 0);
        out_E_em   = pack_s16_u16(kScreenNegInf, 0);
        out_F_fm   = pack_s16_u16(kScreenNegInf, 0);
        return;
    }
    const int32_t j = i - center_diag - bw + b;
    if (j == 0) {
        inout_H_hm = pack_s16_u16(0, 0);
        out_E_em   = pack_s16_u16(kScreenNegInf, 0);
        out_F_fm   = pack_s16_u16(kScreenNegInf, 0);
        return;
    }
    if (j < 0 || j > tlen) {
        inout_H_hm = pack_s16_u16(kScreenNegInf, 0);
        out_E_em   = pack_s16_u16(kScreenNegInf, 0);
        out_F_fm   = pack_s16_u16(kScreenNegInf, 0);
        return;
    }

    constexpr int32_t gap_open = 11;
    constexpr int32_t gap_ext = 1;

    int32_t cur_E = kScreenNegInf;
    uint16_t cur_Em = 0;
    const int16_t lH = unpack_s16(left_H_hm);
    if (j == 1 && b == 0) {
        cur_E = -gap_open;
        cur_Em = 0;
    } else if (b > 0 && lH > kScreenNegHalf) {
        const int32_t open_E = static_cast<int32_t>(lH) - gap_open;
        const int16_t lE = unpack_s16(left_E_em);
        const int32_t ext_E = (lE > kScreenNegHalf)
                                  ? (static_cast<int32_t>(lE) - gap_ext)
                                  : static_cast<int32_t>(kScreenNegInf);
        if (open_E >= ext_E) {
            cur_E = open_E;
            cur_Em = unpack_u16(left_H_hm);
        } else {
            cur_E = max(static_cast<int32_t>(kScreenNegInf), ext_E);
            cur_Em = unpack_u16(left_E_em);
        }
    }

    int32_t cur_F = kScreenNegInf;
    uint16_t cur_Fm = 0;
    const int16_t uH = unpack_s16(up_H_hm);
    if (b + 1 < W && uH > kScreenNegHalf) {
        const int32_t open_F = static_cast<int32_t>(uH) - gap_open;
        const int16_t uF = unpack_s16(up_F_fm);
        const int32_t ext_F = (uF > kScreenNegHalf)
                                  ? (static_cast<int32_t>(uF) - gap_ext)
                                  : static_cast<int32_t>(kScreenNegInf);
        if (open_F >= ext_F) {
            cur_F = open_F;
            cur_Fm = unpack_u16(up_H_hm);
        } else {
            cur_F = max(static_cast<int32_t>(kScreenNegInf), ext_F);
            cur_Fm = unpack_u16(up_F_fm);
        }
    }

    int32_t prev_diag_H = static_cast<int32_t>(unpack_s16(inout_H_hm));
    uint16_t diag_Hm = unpack_u16(inout_H_hm);
    if (prev_diag_H <= 0) {
        prev_diag_H = 0;
        diag_Hm = 0;
    }

    const uint8_t t_raw = __ldg(&t_enc[j - 1]);
    const uint8_t te = t_raw & 0x1Fu;
    const bool exact_eq = (q_raw == t_raw) && (qe < 20);
#if __CUDA_ARCH__ >= 900
    const int32_t diag_score = __viaddmax_s32(prev_diag_H, static_cast<int32_t>(srow[te]), kScreenNegInf);
#else
    const int32_t diag_score = prev_diag_H + static_cast<int32_t>(srow[te]);
#endif
    if (exact_eq) diag_Hm += 1;

    int32_t cur_H = 0;
    uint16_t cur_Hm = 0;
    if (diag_score > cur_H) {
        cur_H = diag_score;
        cur_Hm = diag_Hm;
    }
    if (cur_E > cur_H) {
        cur_H = cur_E;
        cur_Hm = cur_Em;
    }
    if (cur_F > cur_H) {
        cur_H = cur_F;
        cur_Hm = cur_Fm;
    }

    inout_H_hm = pack_s16_u16(static_cast<int16_t>(cur_H), cur_Hm);
    out_E_em   = pack_s16_u16(static_cast<int16_t>(cur_E), cur_Em);
    out_F_fm   = pack_s16_u16(static_cast<int16_t>(cur_F), cur_Fm);

    if (cur_H > lane_max_score) lane_max_score = cur_H;
    if (cur_H > 0 && cur_Hm > lane_max_matches) lane_max_matches = cur_Hm;
}

// Kernel 1A: Zero-Stack-Frame (`0 bytes stack frame`!) Bipartite Sub-Warp Register-Shuffle Screen
// - `kSubWarp` lanes (`8` or `16`) cooperatively evaluate one narrow-band alignment (`W <= 2 * kSubWarp * kPairs`)
//   using compile-time unrolled pure register variables (`e_H[kPairs], o_H[kPairs], ...`) with ZERO Local Memory!
// - Eliminates 92%-99% of non-homologous pairs in registers, pushing ONLY mathematical survivors (`< 8%`)
//   to Stage B (`kernel_banded_sw_exact_meta`) for exact `GpuCellMeta` span & `< 0.80` wide-band escalation!
template <int kSubWarp, int kPairs, int kMaxHalfBand>
__global__ void kernel_banded_sw_screen_subwarp(const uint8_t* __restrict__ d_enc,
                                                const uint64_t* __restrict__ d_offsets,
                                                const uint32_t* __restrict__ d_lengths,
                                                const AlignPairTask* __restrict__ d_tasks,
                                                AlignPairResult* __restrict__ d_results,
                                                size_t num_tasks,
                                                uint32_t* __restrict__ d_screen_counter,
                                                uint32_t* __restrict__ d_surv_idx,
                                                uint32_t* __restrict__ d_surv_count,
                                                float min_sim,
                                                float min_cov,
                                                uint8_t cov_mode,
                                                uint8_t fail_span_mode) {
    const uint32_t lane = threadIdx.x & 31u;
    const uint32_t sub_id = lane / static_cast<uint32_t>(kSubWarp);
    const int32_t sub_lane = static_cast<int32_t>(lane % static_cast<uint32_t>(kSubWarp));
    const uint32_t sub_mask = ((1u << kSubWarp) - 1u) << (sub_id * static_cast<uint32_t>(kSubWarp));

    while (true) {
        uint32_t task_idx = 0;
        if (sub_lane == 0) {
            task_idx = atomicAdd(d_screen_counter, 1u);
        }
        task_idx = __shfl_sync(sub_mask, task_idx, 0, kSubWarp);
        if (static_cast<size_t>(task_idx) >= num_tasks) break;

        const AlignPairTask task = d_tasks[task_idx];
        if (task.band_width == 0 || task.band_width > kMaxHalfBand) continue;

        const uint32_t qid = task.query_id;
        const uint32_t tid = task.target_id;
        const int32_t qlen = static_cast<int32_t>(d_lengths[qid]);
        const int32_t tlen = static_cast<int32_t>(d_lengths[tid]);
        if (qlen > static_cast<int32_t>(kMaxGpuBandedLen) ||
            tlen > static_cast<int32_t>(kMaxGpuBandedLen)) {
            continue;
        }

        if (!dev_pass_length_gate(static_cast<uint32_t>(qlen), static_cast<uint32_t>(tlen), min_cov, cov_mode)) {
            if (sub_lane == 0) {
                d_results[task_idx] = AlignPairResult{};
            }
            continue;
        }

        // Route rare >2800-aa sequences directly to int32 Stage B so int16 scores never saturate!
        if (qlen > kMaxScreenLen || tlen > kMaxScreenLen) {
            if (sub_lane == 0) {
                const uint32_t e_pos = atomicAdd(d_surv_count, 1u);
                d_surv_idx[e_pos] = task_idx;
            }
            continue;
        }

        const int32_t bw = (task.band_width < 8) ? 8 : static_cast<int32_t>(task.band_width);
        const int32_t center_diag = static_cast<int32_t>(task.diag_hint);
        const int32_t t_reach_min = max(1, 1 - center_diag - bw);
        const int32_t t_reach_max = min(tlen, qlen - center_diag + bw);
        if (t_reach_min > t_reach_max) {
            if (sub_lane == 0) {
                d_results[task_idx] = AlignPairResult{};
            }
            continue;
        }

        const int32_t W = 2 * bw + 1;
        const uint8_t* q_enc = d_enc + d_offsets[qid];
        const uint8_t* t_enc = d_enc + d_offsets[tid];

        const uint32_t min_len = static_cast<uint32_t>(min(qlen, tlen));
        const uint32_t max_len = static_cast<uint32_t>(max(qlen, tlen));
        const uint32_t min_req_cols = (cov_mode == 1)
                                          ? static_cast<uint32_t>(static_cast<float>(min_len) * min_cov - 1e-3f)
                                          : static_cast<uint32_t>(static_cast<float>(max_len) * min_cov - 1e-3f);
        const uint32_t min_req_matches = static_cast<uint32_t>(static_cast<float>(min_req_cols) * min_sim - 1e-3f);

        // Exact lossless Stage-B gate preserving `passed`, `root_neg_cache` (mode 1), or `SlideConsolidate` retry (mode 2):
        uint32_t gate_matches = min_req_matches;
        if (fail_span_mode == 1u) {
            const float rn_cov = fmaxf(0.0f, min_cov - 0.22f);
            const float rn_sim = fmaxf(0.0f, min_sim - 0.22f);
            const uint32_t rn_gate = static_cast<uint32_t>(rn_cov * rn_sim * static_cast<float>(max_len) - 1e-3f);
            gate_matches = min(gate_matches, rn_gate);
        } else if (fail_span_mode == 2u && min_sim < 0.80f) {
            const float req_q = static_cast<float>(qlen) * min_cov - 1e-3f;
            const uint32_t slide_gate =
                static_cast<uint32_t>((fmaxf(0.0f, req_q) / 3.0f) * (min_sim * 0.94f) - 1e-3f);
            gate_matches = min(gate_matches, slide_gate);
        }
        if (gate_matches == 0) gate_matches = 1;

        const bool check_esc = (min_sim < 0.80f && bw < 96);
        const int32_t esc_min_score = max(90, static_cast<int32_t>(min_req_matches) * 2);

        uint32_t e_H[kPairs];
        uint32_t e_E[kPairs];
        uint32_t e_F[kPairs];
        uint32_t o_H[kPairs];
        uint32_t o_E[kPairs];
        uint32_t o_F[kPairs];

        #pragma unroll
        for (int p = 0; p < kPairs; ++p) {
            const int32_t b_e = 2 * (sub_lane * kPairs + p);
            const int32_t j_e = b_e - center_diag - bw;
            e_H[p] = (b_e < W && j_e >= 0 && j_e <= tlen) ? pack_s16_u16(0, 0) : pack_s16_u16(kScreenNegInf, 0);
            e_E[p] = pack_s16_u16(kScreenNegInf, 0);
            e_F[p] = pack_s16_u16(kScreenNegInf, 0);

            const int32_t b_o = b_e + 1;
            const int32_t j_o = b_o - center_diag - bw;
            o_H[p] = (b_o < W && j_o >= 0 && j_o <= tlen) ? pack_s16_u16(0, 0) : pack_s16_u16(kScreenNegInf, 0);
            o_E[p] = pack_s16_u16(kScreenNegInf, 0);
            o_F[p] = pack_s16_u16(kScreenNegInf, 0);
        }

        int32_t lane_max_score = 0;
        uint32_t lane_max_matches = 0;
        const int32_t m_max = (W - 1) >> 1;
        const int32_t s_max = qlen + m_max;

        for (int32_t s = 1; s <= s_max; ++s) {
            // Sub-step A (even wavefront `k = 2*s`): receive `o[kPairs - 1]` from `sub_lane - 1`
            const uint32_t prev_oH = __shfl_up_sync(sub_mask, o_H[kPairs - 1], 1, kSubWarp);
            const uint32_t prev_oE = __shfl_up_sync(sub_mask, o_E[kPairs - 1], 1, kSubWarp);

            uint8_t q_raw_reg[kPairs];
            #pragma unroll
            for (int p = 0; p < kPairs; ++p) {
                const int32_t i = s - (sub_lane * kPairs + p);
                if (i >= 1 && i <= qlen) {
                    const uint8_t qr = __ldg(&q_enc[i - 1]);
                    q_raw_reg[p] = qr;
                    const uint8_t qe = qr & 0x1Fu;
                    const int8_t* srow = &c_blosum62[static_cast<int>(qe) * 24];
                    const int32_t b_e = 2 * (sub_lane * kPairs + p);
                    const uint32_t l_H = (p == 0) ? prev_oH : o_H[p - 1];
                    const uint32_t l_E = (p == 0) ? prev_oE : o_E[p - 1];
                    dev_step_screen_cell(
                        i, b_e, W, center_diag, bw, tlen, qr, qe, srow, t_enc,
                        e_H[p], l_H, l_E, o_H[p], o_F[p], e_E[p], e_F[p],
                        lane_max_score, lane_max_matches);
                } else {
                    q_raw_reg[p] = 0;
                }
            }

            // Sub-step B (odd wavefront `k = 2*s + 1`): receive `e[0]` from `sub_lane + 1`
            const uint32_t next_eH = __shfl_down_sync(sub_mask, e_H[0], 1, kSubWarp);
            const uint32_t next_eF = __shfl_down_sync(sub_mask, e_F[0], 1, kSubWarp);

            #pragma unroll
            for (int p = 0; p < kPairs; ++p) {
                const int32_t i = s - (sub_lane * kPairs + p);
                if (i >= 1 && i <= qlen) {
                    const uint8_t qr = q_raw_reg[p];
                    const uint8_t qe = qr & 0x1Fu;
                    const int8_t* srow = &c_blosum62[static_cast<int>(qe) * 24];
                    const int32_t b_o = 2 * (sub_lane * kPairs + p) + 1;
                    const uint32_t u_H = (p + 1 < kPairs) ? e_H[p + 1] : next_eH;
                    const uint32_t u_F = (p + 1 < kPairs) ? e_F[p + 1] : next_eF;
                    dev_step_screen_cell(
                        i, b_o, W, center_diag, bw, tlen, qr, qe, srow, t_enc,
                        o_H[p], e_H[p], e_E[p], u_H, u_F, o_E[p], o_F[p],
                        lane_max_score, lane_max_matches);
                }
            }

            // Periodic lossless upper-bound early exit across the sub-warp (every 32 steps):
            if (((s & 31) == 0) && s > m_max) {
                const bool already_qual =
                    (lane_max_matches >= gate_matches) || (check_esc && lane_max_score >= esc_min_score);
                if (!__any_sync(sub_mask, already_qual)) {
                    bool can_qual = false;
                    #pragma unroll
                    for (int p = 0; p < kPairs; ++p) {
                        const int32_t m_idx = sub_lane * kPairs + p;
                        const int32_t i_cur = s - m_idx;
                        if (2 * m_idx < W && i_cur < qlen) {
                            const uint32_t rem = static_cast<uint32_t>(qlen - max(0, i_cur));
                            uint32_t best_m = 0;
                            int32_t best_h = 0;
                            const int16_t eh = unpack_s16(e_H[p]);
                            const int16_t ee = unpack_s16(e_E[p]);
                            const int16_t ef = unpack_s16(e_F[p]);
                            const int16_t oh = unpack_s16(o_H[p]);
                            const int16_t oe = unpack_s16(o_E[p]);
                            const int16_t of = unpack_s16(o_F[p]);
                            if (eh > 0) { best_m = max(best_m, static_cast<uint32_t>(unpack_u16(e_H[p]))); best_h = max(best_h, static_cast<int32_t>(eh)); }
                            if (ee > 0) { best_m = max(best_m, static_cast<uint32_t>(unpack_u16(e_E[p]))); best_h = max(best_h, static_cast<int32_t>(ee)); }
                            if (ef > 0) { best_m = max(best_m, static_cast<uint32_t>(unpack_u16(e_F[p]))); best_h = max(best_h, static_cast<int32_t>(ef)); }
                            if (oh > 0) { best_m = max(best_m, static_cast<uint32_t>(unpack_u16(o_H[p]))); best_h = max(best_h, static_cast<int32_t>(oh)); }
                            if (oe > 0) { best_m = max(best_m, static_cast<uint32_t>(unpack_u16(o_E[p]))); best_h = max(best_h, static_cast<int32_t>(oe)); }
                            if (of > 0) { best_m = max(best_m, static_cast<uint32_t>(unpack_u16(o_F[p]))); best_h = max(best_h, static_cast<int32_t>(of)); }
                            if (best_m + rem >= gate_matches) can_qual = true;
                            const int32_t rem_before_break = min(static_cast<int32_t>(rem), m_idx);
                            if (check_esc && best_h + rem_before_break * 11 >= esc_min_score) can_qual = true;
                        }
                    }
                    if (!__any_sync(sub_mask, can_qual)) {
                        break;
                    }
                }
            }
        }

        #pragma unroll
        for (int offset = kSubWarp >> 1; offset > 0; offset >>= 1) {
            lane_max_score = max(lane_max_score, __shfl_down_sync(sub_mask, lane_max_score, offset, kSubWarp));
            lane_max_matches = max(lane_max_matches, __shfl_down_sync(sub_mask, lane_max_matches, offset, kSubWarp));
        }

        if (sub_lane == 0) {
            if (lane_max_matches >= gate_matches || (check_esc && lane_max_score >= esc_min_score)) {
                const uint32_t e_pos = atomicAdd(d_surv_count, 1u);
                d_surv_idx[e_pos] = task_idx;
            } else {
                d_results[task_idx] = AlignPairResult{};
            }
        }
    }
}

// Shared-Memory Row-Parallel Warp Gotoh helper (`0 bytes stack frame`):
// - `WarpNarrowShared = WarpSharedBand<130>` (`bw <= 64`, `12.2 KiB/block` -> 8 blocks / 32 warps per SM!)
// - `WarpWideShared   = WarpSharedBand<386>` (`bw <= 192`, `36.2 KiB/block` -> only for `<0.5%` escalations!)
template <int kMaxW_>
struct WarpSharedBand {
    static constexpr int kMaxW = kMaxW_;
    GpuCellMeta Hm[kMaxW];
    GpuCellMeta Fm[kMaxW];
    int32_t H[kMaxW];
    int32_t F[kMaxW];
};

using WarpNarrowShared = WarpSharedBand<130>;  // 2 * 64 + 2 = 130 (8B aligned)
using WarpWideShared   = WarpSharedBand<static_cast<int>(2u * kMaxGpuBandHalfWidth + 2u)>;  // 386

__device__ __forceinline__ uint64_t pack_meta(const GpuCellMeta& m) {
    uint64_t raw = 0;
    memcpy(&raw, &m, sizeof(uint64_t));
    return raw;
}

__device__ __forceinline__ GpuCellMeta unpack_meta(uint64_t raw) {
    GpuCellMeta m;
    memcpy(&m, &raw, sizeof(uint64_t));
    return m;
}

template <int kMaxW>
__device__ void dev_eval_row_warp_band(WarpSharedBand<kMaxW>& ws,
                                       uint32_t lane,
                                       const uint8_t* __restrict__ q_enc,
                                       const uint8_t* __restrict__ t_enc,
                                       int32_t qlen,
                                       int32_t tlen,
                                       int32_t center_diag,
                                       int32_t bw,
                                       uint32_t min_req_matches,
                                       float min_sim,
                                       float min_cov,
                                       uint8_t cov_mode,
                                       AlignPairResult& out_res) {
    const int32_t t_reach_min = max(1, 1 - center_diag - bw);
    const int32_t t_reach_max = min(tlen, qlen - center_diag + bw);
    if (t_reach_min > t_reach_max) {
        if (lane == 0) out_res = AlignPairResult{};
        __syncwarp();
        return;
    }

    constexpr int32_t gap_open = 11;
    constexpr int32_t gap_ext = 1;
    const int32_t W = 2 * bw + 1;

    for (int32_t b = static_cast<int32_t>(lane); b <= W; b += 32) {
        const int32_t j = b - center_diag - bw;
        if (b < W && j >= 0 && j <= tlen) {
            ws.H[b] = 0;
            ws.Hm[b] = GpuCellMeta{0, 0, 0, static_cast<uint16_t>(j)};
        } else {
            ws.H[b] = kGpuNegInf;
            ws.Hm[b] = GpuCellMeta{0, 0, 0, 0};
        }
        ws.F[b] = kGpuNegInf;
        ws.Fm[b] = GpuCellMeta{0, 0, 0, 0};
    }
    __syncwarp();

    int32_t best_score = 0;
    int32_t best_q_end = 0;
    int32_t best_t_end = 0;
    GpuCellMeta best_meta{0, 0, 0, 0};

    for (int32_t i = 1; i <= qlen; ++i) {
        const int32_t j_band_lo = i - center_diag - bw;
        const int32_t j_band_hi = i - center_diag + bw;
        if (j_band_lo > tlen) break;
        if (j_band_hi < 1) {
            if (j_band_hi == 0 && lane == 0) {
                ws.H[W - 1] = 0;
                ws.Hm[W - 1] = GpuCellMeta{0, 0, static_cast<uint16_t>(i), 0};
                ws.F[W - 1] = kGpuNegInf;
            }
            __syncwarp();
            continue;
        }

        const uint8_t q_raw = __ldg(&q_enc[i - 1]);
        const uint8_t qe = q_raw & 0x1Fu;
        const int8_t* srow = &c_blosum62[static_cast<int>(qe) * 24];
        uint32_t lane_row_max_matches = 0;

        int32_t carry_H = kGpuNegInf;
        uint64_t carry_Hm_raw = 0;
        int32_t carry_E = kGpuNegInf;
        uint64_t carry_Em_raw = 0;

        for (int32_t base = 0; base < W; base += 32) {
            const int32_t b = base + static_cast<int32_t>(lane);
            const int32_t j = j_band_lo + b;
            const bool valid = (b < W && j >= 1 && j <= tlen);

            int32_t diag_score = kGpuNegInf;
            GpuCellMeta diag_meta{0, 0, 0, 0};
            int32_t cur_F = kGpuNegInf;
            GpuCellMeta cur_Fm{0, 0, 0, 0};
            int32_t M = kGpuNegInf;
            GpuCellMeta M_meta{0, 0, 0, 0};

            if (valid) {
                if (b + 1 < W && ws.H[b + 1] > kGpuNegInf / 2) {
                    const int32_t open_F = ws.H[b + 1] - gap_open;
                    const int32_t ext_F  = (ws.F[b + 1] > kGpuNegInf / 2) ? (ws.F[b + 1] - gap_ext) : kGpuNegInf;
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
                diag_meta = ws.Hm[b];
                if (prev_diag_H <= 0) {
                    prev_diag_H = 0;
                    diag_meta = GpuCellMeta{0, 0, static_cast<uint16_t>(i - 1), static_cast<uint16_t>(j - 1)};
                }

                const uint8_t t_raw = __ldg(&t_enc[j - 1]);
                const uint8_t te = t_raw & 0x1Fu;
                const bool exact_eq = (q_raw == t_raw) && (qe < 20);
                diag_score = prev_diag_H + static_cast<int32_t>(srow[te]);
                diag_meta.cols += 1;
                if (exact_eq) diag_meta.matches += 1;

                M = 0;
                M_meta = GpuCellMeta{0, 0, static_cast<uint16_t>(i), static_cast<uint16_t>(j)};
                if (diag_score > M) {
                    M = diag_score;
                    M_meta = diag_meta;
                }
                if (cur_F > M) {
                    M = cur_F;
                    M_meta = cur_Fm;
                }
            }

            const uint64_t M_meta_raw = pack_meta(M_meta);
            const int32_t prev_M = __shfl_up_sync(0xFFFFFFFFu, M, 1);
            const uint64_t prev_Mm_raw = __shfl_up_sync(0xFFFFFFFFu, M_meta_raw, 1);

            int32_t scan_E = kGpuNegInf;
            uint64_t scan_Em_raw = 0;
            if (valid) {
                if (j == 1) {
                    scan_E = -gap_open;
                    scan_Em_raw = pack_meta(GpuCellMeta{0, 1, static_cast<uint16_t>(i), 0});
                } else if (b > 0) {
                    if (lane > 0) {
                        scan_E = prev_M - gap_open;
                        GpuCellMeta em = unpack_meta(prev_Mm_raw);
                        em.cols += 1;
                        scan_Em_raw = pack_meta(em);
                    } else {
                        const int32_t open_E = carry_H - gap_open;
                        const int32_t ext_E  = (carry_E > kGpuNegInf / 2) ? (carry_E - gap_ext) : kGpuNegInf;
                        GpuCellMeta em;
                        if (open_E >= ext_E) {
                            scan_E = open_E;
                            em = unpack_meta(carry_Hm_raw);
                        } else {
                            scan_E = ext_E;
                            em = unpack_meta(carry_Em_raw);
                        }
                        em.cols += 1;
                        scan_Em_raw = pack_meta(em);
                    }
                }
            }

            #pragma unroll
            for (int d = 1; d < 32; d <<= 1) {
                const int32_t from_E = __shfl_up_sync(0xFFFFFFFFu, scan_E, d);
                const uint64_t from_Em = __shfl_up_sync(0xFFFFFFFFu, scan_Em_raw, d);
                if (valid && static_cast<int>(lane) >= d && from_E > kGpuNegInf / 2) {
                    const int32_t cand = from_E - d * gap_ext;
                    if (cand > scan_E) {
                        scan_E = cand;
                        GpuCellMeta tmp = unpack_meta(from_Em);
                        tmp.cols = static_cast<uint16_t>(tmp.cols + d);
                        scan_Em_raw = pack_meta(tmp);
                    }
                }
            }

            int32_t cur_H = kGpuNegInf;
            GpuCellMeta cur_meta{0, 0, 0, 0};
            if (valid) {
                cur_H = 0;
                cur_meta = GpuCellMeta{0, 0, static_cast<uint16_t>(i), static_cast<uint16_t>(j)};
                if (diag_score > cur_H) {
                    cur_H = diag_score;
                    cur_meta = diag_meta;
                }
                if (scan_E > cur_H) {
                    cur_H = scan_E;
                    cur_meta = unpack_meta(scan_Em_raw);
                }
                if (cur_F > cur_H) {
                    cur_H = cur_F;
                    cur_meta = cur_Fm;
                }

                if (cur_H > 0 && cur_meta.matches > lane_row_max_matches) {
                    lane_row_max_matches = cur_meta.matches;
                }
                if (cur_H > best_score ||
                    (cur_H == best_score && cur_H > 0 &&
                     (i < best_q_end || (i == best_q_end && j < best_t_end)))) {
                    best_score = cur_H;
                    best_q_end = i;
                    best_t_end = j;
                    best_meta = cur_meta;
                }
            } else if (b < W && j == 0) {
                cur_H = 0;
                cur_meta = GpuCellMeta{0, 0, static_cast<uint16_t>(i), 0};
            }

            __syncwarp();
            if (b < W) {
                ws.H[b] = cur_H;
                ws.F[b] = cur_F;
                ws.Hm[b] = cur_meta;
                ws.Fm[b] = cur_Fm;
            }
            __syncwarp();

            if (base + 32 < W) {
                const uint64_t cur_Hm_raw = pack_meta(cur_meta);
                carry_H = __shfl_sync(0xFFFFFFFFu, cur_H, 31);
                carry_Hm_raw = __shfl_sync(0xFFFFFFFFu, cur_Hm_raw, 31);
                carry_E = __shfl_sync(0xFFFFFFFFu, scan_E, 31);
                carry_Em_raw = __shfl_sync(0xFFFFFFFFu, scan_Em_raw, 31);
            }
        }

        const uint32_t rem = static_cast<uint32_t>(qlen - i);
        if (!__any_sync(0xFFFFFFFFu, lane_row_max_matches + rem >= min_req_matches)) {
            int32_t g_score = best_score;
            int32_t g_q = best_q_end;
            int32_t g_t = best_t_end;
            uint64_t g_mraw = pack_meta(best_meta);
            #pragma unroll
            for (int offset = 16; offset > 0; offset >>= 1) {
                const int32_t os = __shfl_down_sync(0xFFFFFFFFu, g_score, offset);
                const int32_t oq = __shfl_down_sync(0xFFFFFFFFu, g_q, offset);
                const int32_t ot = __shfl_down_sync(0xFFFFFFFFu, g_t, offset);
                const uint64_t om = __shfl_down_sync(0xFFFFFFFFu, g_mraw, offset);
                if (os > g_score || (os == g_score && os > 0 && (oq < g_q || (oq == g_q && ot < g_t)))) {
                    g_score = os;
                    g_q = oq;
                    g_t = ot;
                    g_mraw = om;
                }
            }
            uint32_t g_matches = unpack_meta(g_mraw).matches;
            g_matches = __shfl_sync(0xFFFFFFFFu, g_matches, 0);
            if (g_matches < min_req_matches) {
                break;
            }
        }
    }

    uint64_t best_meta_raw = pack_meta(best_meta);
    #pragma unroll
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
        best_meta = unpack_meta(best_meta_raw);
        dev_finalize_result(best_score, best_q_end, best_t_end, best_meta,
                            static_cast<uint32_t>(qlen), static_cast<uint32_t>(tlen),
                            min_sim, min_cov, cov_mode, out_res);
    }
    __syncwarp();
}

// Kernel 1B-Narrow (Stage B1): High-Occupancy (`12.2 KiB/block` -> 8 blocks / 32 warps per SM!) Exact Meta Kernel
// Evaluates narrow-band (`bw <= 64`) Stage-A survivors; pushes only `< 0.5%` wide-band escalations (`| 0x80000000u`)
// into `d_wide_idx` so 99.5% of Stage-B pairs NEVER pay the 36 KiB wide-band shared-memory occupancy penalty!
__global__ void kernel_banded_sw_narrow_meta(const uint8_t* __restrict__ d_enc,
                                             const uint64_t* __restrict__ d_offsets,
                                             const uint32_t* __restrict__ d_lengths,
                                             const AlignPairTask* __restrict__ d_tasks,
                                             const uint32_t* __restrict__ d_surv_idx,
                                             const uint32_t* __restrict__ d_surv_count,
                                             uint32_t* __restrict__ d_work_counter,
                                             uint32_t* __restrict__ d_wide_idx,
                                             uint32_t* __restrict__ d_wide_count,
                                             AlignPairResult* __restrict__ d_results,
                                             float min_sim,
                                             float min_cov,
                                             uint8_t cov_mode) {
    __shared__ WarpNarrowShared smem_pool[kWideWarpsPerBlock];

    const uint32_t total_surv = *d_surv_count;
    if (total_surv == 0) return;

    const uint32_t warp_in_block = threadIdx.x >> 5;
    if (warp_in_block >= kWideWarpsPerBlock) return;
    const uint32_t lane = threadIdx.x & 31u;
    WarpNarrowShared& ws = smem_pool[warp_in_block];

    while (true) {
        uint32_t e_idx = 0;
        if (lane == 0) {
            e_idx = atomicAdd(d_work_counter, 1u);
        }
        e_idx = __shfl_sync(0xFFFFFFFFu, e_idx, 0);
        if (e_idx >= total_surv) break;

        const uint32_t task_pos = d_surv_idx[e_idx];
        const AlignPairTask task = d_tasks[task_pos];
        const uint32_t qid = task.query_id;
        const uint32_t tid = task.target_id;
        const int32_t qlen = static_cast<int32_t>(d_lengths[qid]);
        const int32_t tlen = static_cast<int32_t>(d_lengths[tid]);
        if (qlen > static_cast<int32_t>(kMaxGpuBandedLen) ||
            tlen > static_cast<int32_t>(kMaxGpuBandedLen)) {
            continue;
        }

        if (!dev_pass_length_gate(static_cast<uint32_t>(qlen), static_cast<uint32_t>(tlen), min_cov, cov_mode)) {
            if (lane == 0) {
                d_results[task_pos] = AlignPairResult{};
            }
            continue;
        }

        const int32_t bw0 = min(static_cast<int32_t>(kMaxGpuNarrowHalfWidth),
                                max(8, static_cast<int32_t>(task.band_width)));
        const int32_t center_diag = static_cast<int32_t>(task.diag_hint);
        const uint8_t* q_enc = d_enc + d_offsets[qid];
        const uint8_t* t_enc = d_enc + d_offsets[tid];

        const uint32_t min_req_cols = (cov_mode == 1)
                                          ? static_cast<uint32_t>(static_cast<float>(min(qlen, tlen)) * min_cov - 1e-3f)
                                          : static_cast<uint32_t>(static_cast<float>(max(qlen, tlen)) * min_cov - 1e-3f);
        const uint32_t min_req_matches = static_cast<uint32_t>(static_cast<float>(min_req_cols) * min_sim - 1e-3f);

        AlignPairResult out0{};
        dev_eval_row_warp_band(
            ws, lane, q_enc, t_enc, qlen, tlen, center_diag, bw0,
            min_req_matches, min_sim, min_cov, cov_mode, out0);

        if (lane == 0) {
            bool do_escalate = false;
            if (!out0.passed && min_sim < 0.80f && bw0 < 96) {
                const int32_t esc_min_score = max(90, static_cast<int32_t>(min_req_matches) * 2);
                if (out0.score >= esc_min_score &&
                    static_cast<uint32_t>(out0.q_aligned_span) * 3u >= min_req_cols) {
                    do_escalate = true;
                }
            }
            if (do_escalate) {
                const uint32_t wpos = atomicAdd(d_wide_count, 1u);
                d_wide_idx[wpos] = task_pos | 0x80000000u;
            } else {
                d_results[task_pos] = out0;
            }
        }
    }
}

// Kernel 1B-Wide (Stage B2): Wide-Band (`bw in [65..192]`) Exact Meta Kernel (`0 bytes stack frame`)
// Processes ONLY direct wide-band requests plus the `< 0.5%` `< 0.80` escalated pairs (`raw_idx & 0x80000000u`)!
__global__ void kernel_banded_sw_wide_meta(const uint8_t* __restrict__ d_enc,
                                           const uint64_t* __restrict__ d_offsets,
                                           const uint32_t* __restrict__ d_lengths,
                                           const AlignPairTask* __restrict__ d_tasks,
                                           const uint32_t* __restrict__ d_wide_idx,
                                           const uint32_t* __restrict__ d_wide_count,
                                           uint32_t* __restrict__ d_work_counter,
                                           AlignPairResult* __restrict__ d_results,
                                           float min_sim,
                                           float min_cov,
                                           uint8_t cov_mode) {
    __shared__ WarpWideShared smem_pool[kWideWarpsPerBlock];

    const uint32_t total_wide = *d_wide_count;
    if (total_wide == 0) return;

    const uint32_t warp_in_block = threadIdx.x >> 5;
    if (warp_in_block >= kWideWarpsPerBlock) return;
    const uint32_t lane = threadIdx.x & 31u;
    WarpWideShared& ws = smem_pool[warp_in_block];

    while (true) {
        uint32_t e_idx = 0;
        if (lane == 0) {
            e_idx = atomicAdd(d_work_counter, 1u);
        }
        e_idx = __shfl_sync(0xFFFFFFFFu, e_idx, 0);
        if (e_idx >= total_wide) break;

        const uint32_t raw_idx  = d_wide_idx[e_idx];
        const bool is_escalated = (raw_idx & 0x80000000u) != 0u;
        const uint32_t task_pos = raw_idx & 0x7FFFFFFFu;
        const AlignPairTask task = d_tasks[task_pos];
        const uint32_t qid = task.query_id;
        const uint32_t tid = task.target_id;
        const int32_t qlen = static_cast<int32_t>(d_lengths[qid]);
        const int32_t tlen = static_cast<int32_t>(d_lengths[tid]);
        if (qlen > static_cast<int32_t>(kMaxGpuBandedLen) ||
            tlen > static_cast<int32_t>(kMaxGpuBandedLen)) {
            continue;
        }

        if (!dev_pass_length_gate(static_cast<uint32_t>(qlen), static_cast<uint32_t>(tlen), min_cov, cov_mode)) {
            if (lane == 0) {
                d_results[task_pos] = AlignPairResult{};
            }
            continue;
        }

        const int32_t bw_use = is_escalated
                                   ? min(192, max(96, max(qlen, tlen) / 4))
                                   : min(static_cast<int32_t>(kMaxGpuBandHalfWidth),
                                         max(8, static_cast<int32_t>(task.band_width)));
        const int32_t center_diag = static_cast<int32_t>(task.diag_hint);
        const uint8_t* q_enc = d_enc + d_offsets[qid];
        const uint8_t* t_enc = d_enc + d_offsets[tid];

        const uint32_t min_req_cols = (cov_mode == 1)
                                          ? static_cast<uint32_t>(static_cast<float>(min(qlen, tlen)) * min_cov - 1e-3f)
                                          : static_cast<uint32_t>(static_cast<float>(max(qlen, tlen)) * min_cov - 1e-3f);
        const uint32_t min_req_matches = static_cast<uint32_t>(static_cast<float>(min_req_cols) * min_sim - 1e-3f);

        AlignPairResult out_w{};
        dev_eval_row_warp_band(
            ws, lane, q_enc, t_enc, qlen, tlen, center_diag, bw_use,
            min_req_matches, min_sim, min_cov, cov_mode, out_w);
        if (lane == 0) {
            out_w.escalated = is_escalated;
            d_results[task_pos] = out_w;
        }
        __syncwarp();
    }
}

// Kernel 2: Coalesced SoA + 8-Column Register-Tiled Exact Unbanded Gotoh Smith-Waterman (`band_width == 0`, qlen,tlen <= 4096)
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
        if (static_cast<size_t>(warp_base) >= num_unbanded) break;
        const size_t u_idx = static_cast<size_t>(warp_base) + lane;
        if (u_idx >= num_unbanded) continue;

        const uint32_t task_pos = d_unbanded_indices[u_idx];
        const AlignPairTask task = d_tasks[task_pos];
        const uint32_t qid = task.query_id;
        const uint32_t tid = task.target_id;
        const uint32_t qlen = d_lengths[qid];
        const uint32_t tlen = d_lengths[tid];

        if (qlen > kMaxGpuUnbandedLen || tlen > kMaxGpuUnbandedLen) {
            continue;
        }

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

        const uint32_t num_strips = (tlen + kStrip - 1) / kStrip;

        for (uint32_t s = 0; s < num_strips; ++s) {
            const uint32_t j_base = s * kStrip + 1;
            const uint32_t strip_w = min(kStrip, tlen - s * kStrip);
            const bool has_next_strip = (s + 1 < num_strips);

            uint8_t t_raw_reg[kStrip];
            #pragma unroll
            for (uint32_t c = 0; c < kStrip; ++c) {
                t_raw_reg[c] = (c < strip_w) ? __ldg(&t_enc[j_base - 1 + c]) : 22u;
            }

            int32_t H_reg[kStrip];
            int32_t F_reg[kStrip];
            GpuCellMeta Hm_reg[kStrip];
            GpuCellMeta Fm_reg[kStrip];
            #pragma unroll
            for (uint32_t c = 0; c < kStrip; ++c) {
                const uint16_t jc = static_cast<uint16_t>(j_base + c);
                H_reg[c] = 0;
                F_reg[c] = kGpuNegInf;
                Hm_reg[c] = GpuCellMeta{0, 0, 0, jc};
                Fm_reg[c] = GpuCellMeta{0, 0, 0, jc};
            }

            int32_t prev_left_H = 0;
            GpuCellMeta prev_left_Hm{0, 0, 0, static_cast<uint16_t>(j_base - 1)};

            for (uint32_t i = 1; i <= qlen; ++i) {
                const uint8_t q_raw = __ldg(&q_enc[i - 1]);
                const uint8_t qe = q_raw & 0x1Fu;
                const int8_t* srow = &c_blosum62[static_cast<int>(qe) * 24];

                const size_t soa_idx = static_cast<size_t>(i) * kPersistentExactThreads + worker_id;
                int32_t left_H = 0;
                GpuCellMeta left_Hm{0, 0, static_cast<uint16_t>(i), 0};
                int32_t E = -gap_open;
                GpuCellMeta E_meta{0, 1, static_cast<uint16_t>(i), 0};

                if (s > 0) {
                    left_H = d_H_pool[soa_idx];
                    left_Hm = d_Hm_pool[soa_idx];
                    E = d_F_pool[soa_idx];
                    E_meta = d_Fm_pool[soa_idx];
                }

                int32_t prev_H_diag = prev_left_H;
                GpuCellMeta prev_meta_diag = prev_left_Hm;
                prev_left_H = left_H;
                prev_left_Hm = left_Hm;

                #pragma unroll
                for (uint32_t c = 0; c < kStrip; ++c) {
                    if (c < strip_w) {
                        if (c > 0) {
                            const int32_t open_E = left_H - gap_open;
                            const int32_t ext_E  = E - gap_ext;
                            if (open_E >= ext_E) {
                                E = open_E;
                                E_meta = left_Hm;
                            } else {
                                E = ext_E;
                            }
                            E_meta.cols += 1;
                        }

                        const int32_t open_F = H_reg[c] - gap_open;
                        const int32_t ext_F  = F_reg[c] - gap_ext;
                        if (open_F >= ext_F) {
                            F_reg[c] = open_F;
                            Fm_reg[c] = Hm_reg[c];
                        } else {
                            F_reg[c] = ext_F;
                        }
                        Fm_reg[c].cols += 1;

                        const uint8_t t_raw = t_raw_reg[c];
                        const uint8_t te = t_raw & 0x1Fu;
                        const bool exact_eq = (q_raw == t_raw) && (qe < 20);
                        const int32_t diag_score = prev_H_diag + static_cast<int32_t>(srow[te]);
                        GpuCellMeta diag_meta = prev_meta_diag;
                        if (prev_H_diag == 0) {
                            diag_meta = GpuCellMeta{
                                0, 0, static_cast<uint16_t>(i - 1), static_cast<uint16_t>(j_base + c - 1)};
                        }
                        diag_meta.cols += 1;
                        if (exact_eq) diag_meta.matches += 1;

                        prev_H_diag = H_reg[c];
                        prev_meta_diag = Hm_reg[c];

                        const uint16_t ui = static_cast<uint16_t>(i);
                        const uint16_t uj = static_cast<uint16_t>(j_base + c);
                        int32_t cur_H = 0;
                        GpuCellMeta cur_meta{0, 0, ui, uj};
                        if (diag_score > cur_H) {
                            cur_H = diag_score;
                            cur_meta = diag_meta;
                        }
                        if (E > cur_H) {
                            cur_H = E;
                            cur_meta = E_meta;
                        }
                        if (F_reg[c] > cur_H) {
                            cur_H = F_reg[c];
                            cur_meta = Fm_reg[c];
                        }

                        H_reg[c] = cur_H;
                        Hm_reg[c] = cur_meta;
                        left_H = cur_H;
                        left_Hm = cur_meta;

                        const int32_t si = static_cast<int32_t>(i);
                        const int32_t sj = static_cast<int32_t>(j_base + c);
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

size_t query_safe_resident_vram_budget(int max_gpus) {
    int dev_cnt = 0;
    if (cudaGetDeviceCount(&dev_cnt) != cudaSuccess || dev_cnt <= 0) {
        return 12ULL * 1024 * 1024 * 1024;
    }
    const int n_gpus = (max_gpus > 0) ? std::min(dev_cnt, max_gpus) : dev_cnt;
    size_t min_free = SIZE_MAX;
    for (int g = 0; g < n_gpus; ++g) {
        if (cudaSetDevice(g) == cudaSuccess) {
            size_t free_b = 0;
            size_t total_b = 0;
            if (cudaMemGetInfo(&free_b, &total_b) == cudaSuccess && free_b > 0) {
                min_free = std::min(min_free, free_b);
            }
        }
    }
    if (min_free == SIZE_MAX) return 12ULL * 1024 * 1024 * 1024;
    // Use up to 62% of minimum free VRAM across visible cards so tasks, results, & driver workspaces never OOM
    // on 12-16 GB cards (e.g., T4 / V100-16G) while allowing 48-80 GB cards (A6000 / A100 / H100) to stay resident!
    const size_t budget = static_cast<size_t>(static_cast<double>(min_free) * 0.62);
    return std::clamp<size_t>(budget, 512ULL * 1024 * 1024, 96ULL * 1024 * 1024 * 1024);
}

}  // namespace

struct CudaBatchAligner::GpuContext {
    struct StreamSlot {
        size_t s_begin = 0;
        size_t s_n = 0;
        size_t u_cnt = 0;
        size_t enc_bytes = 0;
        bool has_banded = false;
        uint16_t max_bw = 0;
        std::vector<LocalSeqId> wave_ids;
        std::vector<uint32_t> unbanded_local;
        std::vector<uint32_t> wide_local;
        PinnedBuffer<uint64_t> h_offsets;
        PinnedBuffer<uint32_t> h_lengths;
        PinnedBuffer<uint8_t> h_enc;
        PinnedBuffer<AlignPairTask> remapped_tasks;
        PinnedBuffer<uint32_t> sorted_order;
        PinnedBuffer<AlignPairResult> sorted_results;
    };

    int device_id = 0;
    int sm_count = 64;
    uint32_t screen_grid_blocks = 512;
    uint32_t narrow_meta_grid_blocks = 512;
    uint32_t wide_meta_grid_blocks = 128;
    cudaStream_t stream = nullptr;

    uint8_t* d_enc = nullptr;
    uint64_t* d_offsets = nullptr;
    uint32_t* d_lengths = nullptr;
    size_t enc_cap = 0;
    size_t seq_cap = 0;

    uint32_t* d_screen_counter = nullptr;
    uint32_t* d_surv_count = nullptr;
    uint32_t* d_wide_count = nullptr;
    uint32_t* d_work_counter = nullptr;
    uint32_t* d_wide_work_counter = nullptr;

    int32_t* d_H_pool = nullptr;
    int32_t* d_F_pool = nullptr;
    GpuCellMeta* d_Hm_pool = nullptr;
    GpuCellMeta* d_Fm_pool = nullptr;

    AlignPairTask* d_tasks = nullptr;
    AlignPairResult* d_results = nullptr;
    uint32_t* d_unbanded_idx = nullptr;
    uint32_t* d_surv_idx = nullptr;
    uint32_t* d_wide_idx = nullptr;
    size_t task_cap = 0;

    // Double-buffered pinned staging slots for Streaming Mode + pinned staging for Resident Mode
    StreamSlot slots[2];
    std::vector<uint32_t> id_hash_keys;
    std::vector<uint32_t> id_hash_vals;
    size_t id_hash_mask = 0;

    PinnedBuffer<uint32_t> res_sorted_order;
    PinnedBuffer<AlignPairTask> res_sorted_tasks;
    PinnedBuffer<AlignPairResult> res_sorted_results;

    ~GpuContext() {
        cudaSetDevice(device_id);
        if (stream) {
            cudaStreamSynchronize(stream);
            cudaStreamDestroy(stream);
        }
        if (d_enc) cudaFree(d_enc);
        if (d_offsets) cudaFree(d_offsets);
        if (d_lengths) cudaFree(d_lengths);
        if (d_screen_counter) cudaFree(d_screen_counter);
        if (d_surv_count) cudaFree(d_surv_count);
        if (d_wide_count) cudaFree(d_wide_count);
        if (d_work_counter) cudaFree(d_work_counter);
        if (d_wide_work_counter) cudaFree(d_wide_work_counter);
        if (d_H_pool) cudaFree(d_H_pool);
        if (d_F_pool) cudaFree(d_F_pool);
        if (d_Hm_pool) cudaFree(d_Hm_pool);
        if (d_Fm_pool) cudaFree(d_Fm_pool);
        if (d_tasks) cudaFree(d_tasks);
        if (d_results) cudaFree(d_results);
        if (d_unbanded_idx) cudaFree(d_unbanded_idx);
        if (d_surv_idx) cudaFree(d_surv_idx);
        if (d_wide_idx) cudaFree(d_wide_idx);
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
    max_resident_vram_bytes_ = query_safe_resident_vram_budget(max_gpus);
    const size_t n = static_cast<size_t>(provider.num_sequences());
    const size_t total_aa = static_cast<size_t>(provider.total_residues());
    const size_t est_vram = total_aa + n * (sizeof(uint64_t) + sizeof(uint32_t));

    if (force_streaming || est_vram > max_resident_vram_bytes_) {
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
    max_resident_vram_bytes_ = query_safe_resident_vram_budget(max_gpus);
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
        cudaDeviceProp prop{};
        YCLUST_CUDA_CHECK(cudaGetDeviceProperties(&prop, g));

        auto ctx = std::make_unique<GpuContext>();
        ctx->device_id = g;
        ctx->sm_count = std::max(1, prop.multiProcessorCount);
        YCLUST_CUDA_CHECK(cudaStreamCreateWithFlags(&ctx->stream, cudaStreamNonBlocking));
        YCLUST_CUDA_CHECK(cudaMemcpyToSymbol(c_blosum62, flat_blosum, sizeof(flat_blosum)));

        // Auto-size persistent grids dynamically for ANY NVIDIA GPU (T4 40 SM -> A5000 64 SM -> A100 108 SM -> H100/L40S 142 SM):
        int max_screen_bpsm = 8;
        if (cudaOccupancyMaxActiveBlocksPerMultiprocessor(
                &max_screen_bpsm, kernel_banded_sw_screen_subwarp<16, 3, 36>, kScreenThreadsPerBlock, 0) != cudaSuccess ||
            max_screen_bpsm <= 0) {
            max_screen_bpsm = 8;
        }
        int max_narrow_bpsm = 8;
        if (cudaOccupancyMaxActiveBlocksPerMultiprocessor(
                &max_narrow_bpsm, kernel_banded_sw_narrow_meta, kWideWarpsPerBlock * 32u, 0) != cudaSuccess ||
            max_narrow_bpsm <= 0) {
            max_narrow_bpsm = 8;
        }
        int max_wide_bpsm = 2;
        if (cudaOccupancyMaxActiveBlocksPerMultiprocessor(
                &max_wide_bpsm, kernel_banded_sw_wide_meta, kWideWarpsPerBlock * 32u, 0) != cudaSuccess ||
            max_wide_bpsm <= 0) {
            max_wide_bpsm = 2;
        }
        ctx->screen_grid_blocks      = static_cast<uint32_t>(ctx->sm_count * max_screen_bpsm);
        ctx->narrow_meta_grid_blocks = static_cast<uint32_t>(ctx->sm_count * max_narrow_bpsm);
        ctx->wide_meta_grid_blocks   = static_cast<uint32_t>(ctx->sm_count * max_wide_bpsm);

        YCLUST_CUDA_CHECK(cudaMalloc(&ctx->d_screen_counter, sizeof(uint32_t)));
        YCLUST_CUDA_CHECK(cudaMalloc(&ctx->d_surv_count, sizeof(uint32_t)));
        YCLUST_CUDA_CHECK(cudaMalloc(&ctx->d_wide_count, sizeof(uint32_t)));
        YCLUST_CUDA_CHECK(cudaMalloc(&ctx->d_work_counter, sizeof(uint32_t)));
        YCLUST_CUDA_CHECK(cudaMalloc(&ctx->d_wide_work_counter, sizeof(uint32_t)));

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
    const size_t num_waves = (count + wave_stride - 1) / wave_stride;
    const auto& mat = blosum62_matrix();
    const uint8_t cmode = static_cast<uint8_t>(cov_mode_);

    std::vector<GpuCpuFallback> cpu_fallback_indices;
    std::mutex fallback_mtx;
    const int hw_threads = static_cast<int>(std::max<unsigned>(1u, std::thread::hardware_concurrency()));
    const int unpack_threads = (host_helper_threads_ > 0)
                                   ? std::max(1, host_helper_threads_)
                                   : std::max(active_gpus, hw_threads);

    std::vector<size_t> dec_batch_off(static_cast<size_t>(active_gpus + 1), 0);
    std::vector<size_t> remap_chunk_off(static_cast<size_t>(active_gpus + 1), 0);

    constexpr size_t kDecBatch = 4096;
    constexpr size_t kRemapChunk = 8192;

    // Double-Buffered Pinned-Memory Async Streaming Pipeline:
    // Overlaps Wave `w` 64-core 5-bit `AAStore` decode + O(1) hash ID remapping on CPU
    // concurrently with Wave `w - 1` PCIe Gen4 DMA H2D + Sub-Warp SW Kernels + DMA D2H on all GPUs!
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

        for (size_t w = 0; w < num_waves; ++w) {
            const size_t wave_base = w * wave_stride;
            const size_t wave_n = std::min<size_t>(wave_stride, count - wave_base);
            const int cur_slot = static_cast<int>(w & 1u);
            const int prev_slot = cur_slot ^ 1;

            // Step 1: Per-GPU unique sequence compaction, O(1) ID hash table, and length bucketing into `slots[cur_slot]`
            #pragma omp for schedule(static, 1)
            for (int g = 0; g < active_gpus; ++g) {
                auto& ctx = *gpus_[static_cast<size_t>(g)];
                auto& sl = ctx.slots[cur_slot];
                sl.s_begin = wave_base + (wave_n * static_cast<size_t>(g)) / static_cast<size_t>(active_gpus);
                const size_t s_end = wave_base + (wave_n * static_cast<size_t>(g + 1)) / static_cast<size_t>(active_gpus);
                sl.s_n = s_end - sl.s_begin;
                sl.u_cnt = 0;
                sl.enc_bytes = 0;
                sl.has_banded = false;
                sl.max_bw = 0;
                sl.wave_ids.clear();
                sl.unbanded_local.clear();
                sl.wide_local.clear();

                if (sl.s_n > 0) {
                    sl.remapped_tasks.ensure(sl.s_n);
                    sl.sorted_order.ensure(sl.s_n);
                    sl.sorted_results.ensure(sl.s_n);
                    sl.wave_ids.reserve(sl.s_n * 2);

                    uint32_t len_hist[257] = {};
                    for (size_t k = 0; k < sl.s_n; ++k) {
                        const AlignPairTask& t = tasks[sl.s_begin + k];
                        const uint32_t qlen = provider_->length(t.query_id);
                        const uint32_t tlen = provider_->length(t.target_id);
                        const uint32_t bin = 255u - std::min<uint32_t>(255u, qlen >> 4u);
                        ++len_hist[bin + 1];
                        const uint32_t max_len = (t.band_width == 0) ? kMaxGpuUnbandedLen : kMaxGpuBandedLen;
                        const bool gpu_ok = (qlen <= max_len && tlen <= max_len) &&
                                            ((t.band_width == 0) || (t.band_width <= kMaxGpuBandHalfWidth));
                        if (gpu_ok) {
                            sl.wave_ids.push_back(t.query_id);
                            sl.wave_ids.push_back(t.target_id);
                        }
                    }
                    for (size_t b = 1; b <= 256; ++b) len_hist[b] += len_hist[b - 1];
                    for (size_t k = 0; k < sl.s_n; ++k) {
                        const uint32_t ql = provider_->length(tasks[sl.s_begin + k].query_id);
                        const uint32_t bin = 255u - std::min<uint32_t>(255u, ql >> 4u);
                        sl.sorted_order.data[len_hist[bin]++] = static_cast<uint32_t>(k);
                    }

                    std::sort(sl.wave_ids.begin(), sl.wave_ids.end());
                    sl.wave_ids.erase(std::unique(sl.wave_ids.begin(), sl.wave_ids.end()), sl.wave_ids.end());

                    sl.u_cnt = sl.wave_ids.size();
                    if (sl.u_cnt > 0) {
                        sl.h_offsets.ensure(sl.u_cnt);
                        sl.h_lengths.ensure(sl.u_cnt);
                        uint64_t cur_off = 0;
                        for (size_t u = 0; u < sl.u_cnt; ++u) {
                            const uint32_t len = provider_->length(sl.wave_ids[u]);
                            sl.h_offsets.data[u] = cur_off;
                            sl.h_lengths.data[u] = len;
                            cur_off += len;
                        }
                        sl.enc_bytes = static_cast<size_t>(cur_off);
                        if (sl.enc_bytes > 0) sl.h_enc.ensure(sl.enc_bytes);

                        size_t hcap = 4096;
                        while (hcap < sl.u_cnt * 2 + 16) hcap <<= 1;
                        ctx.id_hash_mask = hcap - 1;
                        ctx.id_hash_keys.assign(hcap, UINT32_MAX);
                        ctx.id_hash_vals.resize(hcap);
                        for (size_t u = 0; u < sl.u_cnt; ++u) {
                            const uint32_t gid = sl.wave_ids[u];
                            size_t hs = ((static_cast<uint64_t>(gid) * 11400714819323198485ULL) >> 32) & ctx.id_hash_mask;
                            while (ctx.id_hash_keys[hs] != UINT32_MAX) hs = (hs + 1) & ctx.id_hash_mask;
                            ctx.id_hash_keys[hs] = gid;
                            ctx.id_hash_vals[hs] = static_cast<uint32_t>(u);
                        }
                    }
                }
            }

            #pragma omp single
            {
                dec_batch_off[0] = 0;
                remap_chunk_off[0] = 0;
                for (int g = 0; g < active_gpus; ++g) {
                    const auto& sl = gpus_[static_cast<size_t>(g)]->slots[cur_slot];
                    dec_batch_off[static_cast<size_t>(g + 1)] =
                        dec_batch_off[static_cast<size_t>(g)] + ((sl.u_cnt + kDecBatch - 1) / kDecBatch);
                    remap_chunk_off[static_cast<size_t>(g + 1)] =
                        remap_chunk_off[static_cast<size_t>(g)] + ((sl.s_n + kRemapChunk - 1) / kRemapChunk);
                }
            }

            // Step 2: 64-core sorted 5-bit decode directly into pinned `sl.h_enc.data` (`nowait` into Step 2.5!)
            const size_t total_dec_b = dec_batch_off[static_cast<size_t>(active_gpus)];
            #pragma omp for schedule(dynamic, 1) nowait
            for (size_t fb = 0; fb < total_dec_b; ++fb) {
                int g = 0;
                while (g + 1 < active_gpus && fb >= dec_batch_off[static_cast<size_t>(g + 1)]) ++g;
                auto& sl = gpus_[static_cast<size_t>(g)]->slots[cur_slot];
                const size_t b = fb - dec_batch_off[static_cast<size_t>(g)];
                const size_t start = b * kDecBatch;
                const size_t cnt = std::min<size_t>(kDecBatch, sl.u_cnt - start);
                arena.reset();
                size_t bytes = 0;
                for (size_t k = 0; k < cnt; ++k) bytes += sl.h_lengths.data[start + k];
                arena.ensure_capacity(bytes + cnt * sizeof(char*) + 65536);
                provider_->fetch_into_arena(
                    sl.wave_ids.data() + start, cnt, arena, views.data(), scratch, /*input_sorted=*/true);

                uint8_t* dst_enc = sl.h_enc.data;
                for (size_t k = 0; k < cnt; ++k) {
                    const uint64_t off = sl.h_offsets.data[start + k];
                    const std::string_view sv = views[k];
                    for (size_t p = 0; p < sv.size(); ++p) {
                        dst_enc[off + p] = pack_aa_byte(static_cast<unsigned char>(sv[p]), mat);
                    }
                }
            }

            // Step 2.5: 64-core O(1) hash task ID remapping directly into pinned `sl.remapped_tasks.data`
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
                auto& ctx = *gpus_[sg];
                auto& sl = ctx.slots[cur_slot];
                const size_t rc   = frc - remap_chunk_off[sg];
                const size_t p_lo = rc * kRemapChunk;
                const size_t p_hi = std::min<size_t>(sl.s_n, p_lo + kRemapChunk);

                const size_t hmask = ctx.id_hash_mask;
                const uint32_t* __restrict__ hkeys = ctx.id_hash_keys.data();
                const uint32_t* __restrict__ hvals = ctx.id_hash_vals.data();
                auto lookup_local = [&](uint32_t gid) noexcept -> uint32_t {
                    size_t hs = ((static_cast<uint64_t>(gid) * 11400714819323198485ULL) >> 32) & hmask;
                    while (hkeys[hs] != gid) hs = (hs + 1) & hmask;
                    return hvals[hs];
                };

                bool loc_banded = false;
                uint16_t loc_bw = 0;
                auto& loc_ub = thread_unbanded[sg];
                auto& loc_wide = thread_wide[sg];
                for (size_t pos = p_lo; pos < p_hi; ++pos) {
                    const size_t k = sl.sorted_order.data[pos];
                    AlignPairTask t = tasks[sl.s_begin + k];
                    const uint32_t qlen = provider_->length(t.query_id);
                    const uint32_t tlen = provider_->length(t.target_id);
                    const uint32_t max_len = (t.band_width == 0) ? kMaxGpuUnbandedLen : kMaxGpuBandedLen;
                    const bool gpu_ok = (qlen <= max_len && tlen <= max_len) &&
                                        ((t.band_width == 0) || (t.band_width <= kMaxGpuBandHalfWidth));
                    if (!gpu_ok) {
                        t.band_width = kMaxGpuBandHalfWidth + 1;
                        sl.remapped_tasks.data[pos] = t;
                        thread_fallbacks.push_back(GpuCpuFallback{sl.s_begin + k, 0});
                        continue;
                    }
                    t.query_id = lookup_local(t.query_id);
                    t.target_id = lookup_local(t.target_id);
                    sl.remapped_tasks.data[pos] = t;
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
                        auto& sl = gpus_[sg]->slots[cur_slot];
                        if (thread_banded[sg]) {
                            sl.has_banded = true;
                            if (thread_bw[sg] > sl.max_bw) sl.max_bw = thread_bw[sg];
                        }
                        if (!thread_unbanded[sg].empty()) {
                            sl.unbanded_local.insert(
                                sl.unbanded_local.end(), thread_unbanded[sg].begin(), thread_unbanded[sg].end());
                        }
                        if (!thread_wide[sg].empty()) {
                            sl.wide_local.insert(
                                sl.wide_local.end(), thread_wide[sg].begin(), thread_wide[sg].end());
                        }
                    }
                }
            }
            #pragma omp barrier

            // Step 2.8: Complete & scatter in-flight Wave `w - 1` (`slots[prev_slot]`) right before reusing GPU VRAM!
            if (w > 0) {
                #pragma omp for schedule(static, 1)
                for (int g = 0; g < active_gpus; ++g) {
                    auto& ctx = *gpus_[static_cast<size_t>(g)];
                    if (ctx.slots[prev_slot].u_cnt > 0) {
                        YCLUST_CUDA_CHECK(cudaSetDevice(ctx.device_id));
                        YCLUST_CUDA_CHECK(cudaStreamSynchronize(ctx.stream));
                    }
                }
                for (int g = 0; g < active_gpus; ++g) {
                    const auto& psl = gpus_[static_cast<size_t>(g)]->slots[prev_slot];
                    if (psl.u_cnt == 0) continue;
                    #pragma omp for schedule(static) nowait
                    for (size_t pos = 0; pos < psl.s_n; ++pos) {
                        if (psl.remapped_tasks.data[pos].band_width > kMaxGpuBandHalfWidth) continue;
                        results[psl.s_begin + psl.sorted_order.data[pos]] = psl.sorted_results.data[pos];
                    }
                }
                #pragma omp barrier
            }

            // Step 3: Enqueue non-blocking async H2D + Sub-Warp Screen + Exact Meta + D2H onto `ctx.stream`!
            #pragma omp for schedule(static, 1)
            for (int g = 0; g < active_gpus; ++g) {
                auto& ctx = *gpus_[static_cast<size_t>(g)];
                auto& sl = ctx.slots[cur_slot];
                if (sl.s_n == 0 || sl.u_cnt == 0) continue;

                YCLUST_CUDA_CHECK(cudaSetDevice(ctx.device_id));
                if (ctx.enc_cap < std::max<size_t>(1, sl.enc_bytes)) {
                    if (ctx.d_enc) cudaFree(ctx.d_enc);
                    ctx.enc_cap = std::max<size_t>(sl.enc_bytes + (sl.enc_bytes >> 2), 64ULL * 1024 * 1024);
                    YCLUST_CUDA_CHECK(cudaMalloc(&ctx.d_enc, ctx.enc_cap));
                }
                if (ctx.seq_cap < sl.u_cnt) {
                    if (ctx.d_offsets) cudaFree(ctx.d_offsets);
                    if (ctx.d_lengths) cudaFree(ctx.d_lengths);
                    ctx.seq_cap = std::max<size_t>(sl.u_cnt + (sl.u_cnt >> 2), 65536);
                    YCLUST_CUDA_CHECK(cudaMalloc(&ctx.d_offsets, ctx.seq_cap * sizeof(uint64_t)));
                    YCLUST_CUDA_CHECK(cudaMalloc(&ctx.d_lengths, ctx.seq_cap * sizeof(uint32_t)));
                }
                if (ctx.task_cap < sl.s_n) {
                    if (ctx.d_tasks) cudaFree(ctx.d_tasks);
                    if (ctx.d_results) cudaFree(ctx.d_results);
                    if (ctx.d_unbanded_idx) cudaFree(ctx.d_unbanded_idx);
                    if (ctx.d_surv_idx) cudaFree(ctx.d_surv_idx);
                    if (ctx.d_wide_idx) cudaFree(ctx.d_wide_idx);
                    ctx.task_cap = std::max<size_t>(sl.s_n, 65536);
                    YCLUST_CUDA_CHECK(cudaMalloc(&ctx.d_tasks, ctx.task_cap * sizeof(AlignPairTask)));
                    YCLUST_CUDA_CHECK(cudaMalloc(&ctx.d_results, ctx.task_cap * sizeof(AlignPairResult)));
                    YCLUST_CUDA_CHECK(cudaMalloc(&ctx.d_unbanded_idx, ctx.task_cap * sizeof(uint32_t)));
                    YCLUST_CUDA_CHECK(cudaMalloc(&ctx.d_surv_idx, ctx.task_cap * sizeof(uint32_t)));
                    YCLUST_CUDA_CHECK(cudaMalloc(&ctx.d_wide_idx, ctx.task_cap * sizeof(uint32_t)));
                }

                if (sl.enc_bytes > 0) {
                    YCLUST_CUDA_CHECK(cudaMemcpyAsync(
                        ctx.d_enc, sl.h_enc.data, sl.enc_bytes, cudaMemcpyHostToDevice, ctx.stream));
                }
                YCLUST_CUDA_CHECK(cudaMemcpyAsync(
                    ctx.d_offsets, sl.h_offsets.data, sl.u_cnt * sizeof(uint64_t), cudaMemcpyHostToDevice, ctx.stream));
                YCLUST_CUDA_CHECK(cudaMemcpyAsync(
                    ctx.d_lengths, sl.h_lengths.data, sl.u_cnt * sizeof(uint32_t), cudaMemcpyHostToDevice, ctx.stream));
                YCLUST_CUDA_CHECK(cudaMemcpyAsync(
                    ctx.d_tasks, sl.remapped_tasks.data, sl.s_n * sizeof(AlignPairTask), cudaMemcpyHostToDevice, ctx.stream));

                const bool need_meta_pass = sl.has_banded || !sl.wide_local.empty();
                if (need_meta_pass) {
                    const uint32_t init_wide = static_cast<uint32_t>(sl.wide_local.size());
                    YCLUST_CUDA_CHECK(cudaMemsetAsync(ctx.d_surv_count, 0, sizeof(uint32_t), ctx.stream));
                    YCLUST_CUDA_CHECK(cudaMemcpyAsync(
                        ctx.d_wide_count, &init_wide, sizeof(uint32_t), cudaMemcpyHostToDevice, ctx.stream));
                    if (init_wide > 0) {
                        YCLUST_CUDA_CHECK(cudaMemcpyAsync(
                            ctx.d_wide_idx, sl.wide_local.data(), init_wide * sizeof(uint32_t),
                            cudaMemcpyHostToDevice, ctx.stream));
                    }
                }

                if (sl.has_banded) {
                    YCLUST_CUDA_CHECK(cudaMemsetAsync(ctx.d_screen_counter, 0, sizeof(uint32_t), ctx.stream));
                    if (sl.max_bw <= 20) {
                        kernel_banded_sw_screen_subwarp<8, 3, 20>
                            <<<ctx.screen_grid_blocks, kScreenThreadsPerBlock, 0, ctx.stream>>>(
                                ctx.d_enc, ctx.d_offsets, ctx.d_lengths,
                                ctx.d_tasks, ctx.d_results, sl.s_n,
                                ctx.d_screen_counter, ctx.d_surv_idx, ctx.d_surv_count,
                                min_similarity_, min_coverage_, cmode, fail_span_mode_);
                    } else if (sl.max_bw <= 36) {
                        kernel_banded_sw_screen_subwarp<16, 3, 36>
                            <<<ctx.screen_grid_blocks, kScreenThreadsPerBlock, 0, ctx.stream>>>(
                                ctx.d_enc, ctx.d_offsets, ctx.d_lengths,
                                ctx.d_tasks, ctx.d_results, sl.s_n,
                                ctx.d_screen_counter, ctx.d_surv_idx, ctx.d_surv_count,
                                min_similarity_, min_coverage_, cmode, fail_span_mode_);
                    } else {
                        kernel_banded_sw_screen_subwarp<16, 5, 64>
                            <<<ctx.screen_grid_blocks, kScreenThreadsPerBlock, 0, ctx.stream>>>(
                                ctx.d_enc, ctx.d_offsets, ctx.d_lengths,
                                ctx.d_tasks, ctx.d_results, sl.s_n,
                                ctx.d_screen_counter, ctx.d_surv_idx, ctx.d_surv_count,
                                min_similarity_, min_coverage_, cmode, fail_span_mode_);
                    }
                    YCLUST_CUDA_CHECK(cudaGetLastError());

                    YCLUST_CUDA_CHECK(cudaMemsetAsync(ctx.d_work_counter, 0, sizeof(uint32_t), ctx.stream));
                    kernel_banded_sw_narrow_meta
                        <<<ctx.narrow_meta_grid_blocks, kWideWarpsPerBlock * 32u, 0, ctx.stream>>>(
                            ctx.d_enc, ctx.d_offsets, ctx.d_lengths,
                            ctx.d_tasks, ctx.d_surv_idx, ctx.d_surv_count,
                            ctx.d_work_counter, ctx.d_wide_idx, ctx.d_wide_count,
                            ctx.d_results, min_similarity_, min_coverage_, cmode);
                    YCLUST_CUDA_CHECK(cudaGetLastError());
                }

                if (!sl.wide_local.empty() || (sl.has_banded && min_similarity_ < 0.80f)) {
                    YCLUST_CUDA_CHECK(cudaMemsetAsync(ctx.d_wide_work_counter, 0, sizeof(uint32_t), ctx.stream));
                    kernel_banded_sw_wide_meta
                        <<<ctx.wide_meta_grid_blocks, kWideWarpsPerBlock * 32u, 0, ctx.stream>>>(
                            ctx.d_enc, ctx.d_offsets, ctx.d_lengths,
                            ctx.d_tasks, ctx.d_wide_idx, ctx.d_wide_count,
                            ctx.d_wide_work_counter,
                            ctx.d_results, min_similarity_, min_coverage_, cmode);
                    YCLUST_CUDA_CHECK(cudaGetLastError());
                }

                if (!sl.unbanded_local.empty()) {
                    if (!ctx.d_H_pool) {
                        const size_t pool_elems = static_cast<size_t>(kPersistentExactThreads) * (kMaxGpuUnbandedLen + 1);
                        YCLUST_CUDA_CHECK(cudaMalloc(&ctx.d_H_pool, pool_elems * sizeof(int32_t)));
                        YCLUST_CUDA_CHECK(cudaMalloc(&ctx.d_F_pool, pool_elems * sizeof(int32_t)));
                        YCLUST_CUDA_CHECK(cudaMalloc(&ctx.d_Hm_pool, pool_elems * sizeof(GpuCellMeta)));
                        YCLUST_CUDA_CHECK(cudaMalloc(&ctx.d_Fm_pool, pool_elems * sizeof(GpuCellMeta)));
                    }
                    YCLUST_CUDA_CHECK(cudaMemsetAsync(ctx.d_work_counter, 0, sizeof(uint32_t), ctx.stream));
                    YCLUST_CUDA_CHECK(cudaMemcpyAsync(
                        ctx.d_unbanded_idx, sl.unbanded_local.data(),
                        sl.unbanded_local.size() * sizeof(uint32_t), cudaMemcpyHostToDevice, ctx.stream));
                    const uint32_t threads = 128;
                    const uint32_t blocks = kPersistentExactThreads / threads;
                    kernel_exact_unbanded_sw<<<blocks, threads, 0, ctx.stream>>>(
                        ctx.d_enc, ctx.d_offsets, ctx.d_lengths,
                        ctx.d_tasks, ctx.d_unbanded_idx, sl.unbanded_local.size(),
                        ctx.d_work_counter,
                        ctx.d_H_pool, ctx.d_F_pool, ctx.d_Hm_pool, ctx.d_Fm_pool,
                        ctx.d_results, min_similarity_, min_coverage_, cmode);
                    YCLUST_CUDA_CHECK(cudaGetLastError());
                }

                YCLUST_CUDA_CHECK(cudaMemcpyAsync(
                    sl.sorted_results.data, ctx.d_results, sl.s_n * sizeof(AlignPairResult),
                    cudaMemcpyDeviceToHost, ctx.stream));
            }
        }

        // Drain final in-flight wave (`num_waves - 1`)
        if (num_waves > 0) {
            const int last_slot = static_cast<int>((num_waves - 1) & 1u);
            #pragma omp for schedule(static, 1)
            for (int g = 0; g < active_gpus; ++g) {
                auto& ctx = *gpus_[static_cast<size_t>(g)];
                if (ctx.slots[last_slot].u_cnt > 0) {
                    YCLUST_CUDA_CHECK(cudaSetDevice(ctx.device_id));
                    YCLUST_CUDA_CHECK(cudaStreamSynchronize(ctx.stream));
                }
            }
            for (int g = 0; g < active_gpus; ++g) {
                const auto& lsl = gpus_[static_cast<size_t>(g)]->slots[last_slot];
                if (lsl.u_cnt == 0) continue;
                #pragma omp for schedule(static) nowait
                for (size_t pos = 0; pos < lsl.s_n; ++pos) {
                    if (lsl.remapped_tasks.data[pos].band_width > kMaxGpuBandHalfWidth) continue;
                    results[lsl.s_begin + lsl.sorted_order.data[pos]] = lsl.sorted_results.data[pos];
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
                        if (ctx.d_surv_idx) cudaFree(ctx.d_surv_idx);
                        if (ctx.d_wide_idx) cudaFree(ctx.d_wide_idx);
                        ctx.task_cap = std::max<size_t>(chunk_n, 65536);
                        YCLUST_CUDA_CHECK(cudaMalloc(&ctx.d_tasks, ctx.task_cap * sizeof(AlignPairTask)));
                        YCLUST_CUDA_CHECK(cudaMalloc(&ctx.d_results, ctx.task_cap * sizeof(AlignPairResult)));
                        YCLUST_CUDA_CHECK(cudaMalloc(&ctx.d_unbanded_idx, ctx.task_cap * sizeof(uint32_t)));
                        YCLUST_CUDA_CHECK(cudaMalloc(&ctx.d_surv_idx, ctx.task_cap * sizeof(uint32_t)));
                        YCLUST_CUDA_CHECK(cudaMalloc(&ctx.d_wide_idx, ctx.task_cap * sizeof(uint32_t)));
                    }

                    ctx.res_sorted_order.ensure(chunk_n);
                    ctx.res_sorted_tasks.ensure(chunk_n);
                    ctx.res_sorted_results.ensure(chunk_n);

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

                    for (size_t k = 0; k < chunk_n; ++k) {
                        const AlignPairTask& t = tasks[chunk_begin + k];
                        const uint32_t bin = 255u - std::min<uint32_t>(255u, host_lengths_[t.query_id] >> 4u);
                        const uint32_t pos = len_hist[bin]++;
                        ctx.res_sorted_order.data[pos] = static_cast<uint32_t>(k);
                        ctx.res_sorted_tasks.data[pos] = t;
                    }

                    for (size_t pos = 0; pos < chunk_n; ++pos) {
                        const AlignPairTask& t = ctx.res_sorted_tasks.data[pos];
                        const uint32_t qlen = host_lengths_[t.query_id];
                        const uint32_t tlen = host_lengths_[t.target_id];
                        if (t.band_width == 0) {
                            if (qlen <= kMaxGpuUnbandedLen && tlen <= kMaxGpuUnbandedLen) {
                                unbanded_local.push_back(static_cast<uint32_t>(pos));
                            } else {
                                local_cpu_fallbacks.push_back(GpuCpuFallback{chunk_begin + ctx.res_sorted_order.data[pos], 0});
                            }
                        } else if (qlen <= kMaxGpuBandedLen && tlen <= kMaxGpuBandedLen &&
                                   t.band_width <= kMaxGpuNarrowHalfWidth) {
                            has_banded = true;
                            if (t.band_width > max_bw) max_bw = t.band_width;
                        } else if (qlen <= kMaxGpuBandedLen && tlen <= kMaxGpuBandedLen &&
                                   t.band_width <= kMaxGpuBandHalfWidth) {
                            wide_local.push_back(static_cast<uint32_t>(pos));
                        } else {
                            ctx.res_sorted_tasks.data[pos].band_width = kMaxGpuBandHalfWidth + 1;
                            local_cpu_fallbacks.push_back(GpuCpuFallback{chunk_begin + ctx.res_sorted_order.data[pos], 0});
                        }
                    }

                    YCLUST_CUDA_CHECK(cudaMemcpyAsync(
                        ctx.d_tasks, ctx.res_sorted_tasks.data, chunk_n * sizeof(AlignPairTask),
                        cudaMemcpyHostToDevice, ctx.stream));

                    const uint8_t cmode = static_cast<uint8_t>(cov_mode_);
                    const bool need_meta_pass = has_banded || !wide_local.empty();
                    if (need_meta_pass) {
                        const uint32_t init_wide = static_cast<uint32_t>(wide_local.size());
                        YCLUST_CUDA_CHECK(cudaMemsetAsync(ctx.d_surv_count, 0, sizeof(uint32_t), ctx.stream));
                        YCLUST_CUDA_CHECK(cudaMemcpyAsync(
                            ctx.d_wide_count, &init_wide, sizeof(uint32_t), cudaMemcpyHostToDevice, ctx.stream));
                        if (init_wide > 0) {
                            YCLUST_CUDA_CHECK(cudaMemcpyAsync(
                                ctx.d_wide_idx, wide_local.data(), init_wide * sizeof(uint32_t),
                                cudaMemcpyHostToDevice, ctx.stream));
                        }
                    }

                    if (has_banded) {
                        YCLUST_CUDA_CHECK(cudaMemsetAsync(ctx.d_screen_counter, 0, sizeof(uint32_t), ctx.stream));
                        if (max_bw <= 20) {
                            kernel_banded_sw_screen_subwarp<8, 3, 20>
                                <<<ctx.screen_grid_blocks, kScreenThreadsPerBlock, 0, ctx.stream>>>(
                                    ctx.d_enc, ctx.d_offsets, ctx.d_lengths,
                                    ctx.d_tasks, ctx.d_results, chunk_n,
                                    ctx.d_screen_counter, ctx.d_surv_idx, ctx.d_surv_count,
                                    min_similarity_, min_coverage_, cmode, fail_span_mode_);
                        } else if (max_bw <= 36) {
                            kernel_banded_sw_screen_subwarp<16, 3, 36>
                                <<<ctx.screen_grid_blocks, kScreenThreadsPerBlock, 0, ctx.stream>>>(
                                    ctx.d_enc, ctx.d_offsets, ctx.d_lengths,
                                    ctx.d_tasks, ctx.d_results, chunk_n,
                                    ctx.d_screen_counter, ctx.d_surv_idx, ctx.d_surv_count,
                                    min_similarity_, min_coverage_, cmode, fail_span_mode_);
                        } else {
                            kernel_banded_sw_screen_subwarp<16, 5, 64>
                                <<<ctx.screen_grid_blocks, kScreenThreadsPerBlock, 0, ctx.stream>>>(
                                    ctx.d_enc, ctx.d_offsets, ctx.d_lengths,
                                    ctx.d_tasks, ctx.d_results, chunk_n,
                                    ctx.d_screen_counter, ctx.d_surv_idx, ctx.d_surv_count,
                                    min_similarity_, min_coverage_, cmode, fail_span_mode_);
                        }
                        YCLUST_CUDA_CHECK(cudaGetLastError());

                        YCLUST_CUDA_CHECK(cudaMemsetAsync(ctx.d_work_counter, 0, sizeof(uint32_t), ctx.stream));
                        kernel_banded_sw_narrow_meta
                            <<<ctx.narrow_meta_grid_blocks, kWideWarpsPerBlock * 32u, 0, ctx.stream>>>(
                                ctx.d_enc, ctx.d_offsets, ctx.d_lengths,
                                ctx.d_tasks, ctx.d_surv_idx, ctx.d_surv_count,
                                ctx.d_work_counter, ctx.d_wide_idx, ctx.d_wide_count,
                                ctx.d_results, min_similarity_, min_coverage_, cmode);
                        YCLUST_CUDA_CHECK(cudaGetLastError());
                    }

                    if (!wide_local.empty() || (has_banded && min_similarity_ < 0.80f)) {
                        YCLUST_CUDA_CHECK(cudaMemsetAsync(ctx.d_wide_work_counter, 0, sizeof(uint32_t), ctx.stream));
                        kernel_banded_sw_wide_meta
                            <<<ctx.wide_meta_grid_blocks, kWideWarpsPerBlock * 32u, 0, ctx.stream>>>(
                                ctx.d_enc, ctx.d_offsets, ctx.d_lengths,
                                ctx.d_tasks, ctx.d_wide_idx, ctx.d_wide_count,
                                ctx.d_wide_work_counter,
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
                        YCLUST_CUDA_CHECK(cudaMemsetAsync(ctx.d_work_counter, 0, sizeof(uint32_t), ctx.stream));
                        YCLUST_CUDA_CHECK(cudaMemcpyAsync(
                            ctx.d_unbanded_idx, unbanded_local.data(),
                            unbanded_local.size() * sizeof(uint32_t), cudaMemcpyHostToDevice, ctx.stream));

                        const uint32_t threads = 128;
                        const uint32_t blocks = kPersistentExactThreads / threads;
                        kernel_exact_unbanded_sw<<<blocks, threads, 0, ctx.stream>>>(
                            ctx.d_enc, ctx.d_offsets, ctx.d_lengths,
                            ctx.d_tasks, ctx.d_unbanded_idx, unbanded_local.size(),
                            ctx.d_work_counter,
                            ctx.d_H_pool, ctx.d_F_pool, ctx.d_Hm_pool, ctx.d_Fm_pool,
                            ctx.d_results, min_similarity_, min_coverage_, cmode);
                        YCLUST_CUDA_CHECK(cudaGetLastError());
                    }

                    YCLUST_CUDA_CHECK(cudaMemcpyAsync(
                        ctx.res_sorted_results.data, ctx.d_results, chunk_n * sizeof(AlignPairResult),
                        cudaMemcpyDeviceToHost, ctx.stream));
                    YCLUST_CUDA_CHECK(cudaStreamSynchronize(ctx.stream));

                    for (size_t pos = 0; pos < chunk_n; ++pos) {
                        if (ctx.res_sorted_tasks.data[pos].band_width > kMaxGpuBandHalfWidth) continue;
                        results[chunk_begin + ctx.res_sorted_order.data[pos]] = ctx.res_sorted_results.data[pos];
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
