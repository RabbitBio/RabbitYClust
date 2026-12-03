#include "cuda_allpairs_gt.hpp"

#include "yclust/core/profile.hpp"
#include "yclust/core/types.hpp"

#include <cuda_runtime.h>
#include <omp.h>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <numeric>
#include <string>
#include <vector>

namespace yclust::audit {

namespace {

constexpr uint32_t kMaxGpuAuditLen = 4096u;
constexpr uint32_t kNumSyms23      = 23u;

struct PairU32 {
    uint32_t q_item;
    uint32_t t_sorted;
};

struct QueryGpuItem {
    uint32_t orig_qi;       // Index into `queries` (or `UINT32_MAX` in all-vs-all unordered mode)
    uint32_t q_sorted;      // Sorted index in `0 .. n_gpu - 1`
    uint32_t t_begin;       // Inclusive sorted target start
    uint32_t t_end;         // Exclusive sorted target end
};

inline void build_sym23_lut(uint8_t (&lut)[256]) noexcept {
    std::fill(std::begin(lut), std::end(lut), uint8_t{255});
    constexpr const char* kSyms23 = "ARNDCQEGHILKMFPSTWYVJUO";
    for (uint8_t idx = 0; idx < kNumSyms23; ++idx) {
        const unsigned char up = static_cast<unsigned char>(kSyms23[idx]);
        lut[up] = idx;
        lut[up + ('a' - 'A')] = idx;
    }
}

template <int W>
__device__ __forceinline__ void bitpal_lcs_step(uint64_t (&V)[W], const uint64_t* __restrict__ pm) {
    uint32_t v_lo[W], v_hi[W], x_lo[W], x_hi[W], np_lo[W], np_hi[W], s_lo[W], s_hi[W];
    #pragma unroll
    for (int w = 0; w < W; ++w) {
        const uint64_t vw = V[w];
        const uint64_t pw = pm[w];
        const uint64_t xw = vw & pw;
        const uint64_t npw = vw & ~pw;
        v_lo[w] = static_cast<uint32_t>(vw);
        v_hi[w] = static_cast<uint32_t>(vw >> 32);
        x_lo[w] = static_cast<uint32_t>(xw);
        x_hi[w] = static_cast<uint32_t>(xw >> 32);
        np_lo[w] = static_cast<uint32_t>(npw);
        np_hi[w] = static_cast<uint32_t>(npw >> 32);
    }
    asm volatile("add.cc.u32 %0, %1, %2;" : "=r"(s_lo[0]) : "r"(v_lo[0]), "r"(x_lo[0]));
    #pragma unroll
    for (int w = 0; w < W - 1; ++w) {
        asm volatile("addc.cc.u32 %0, %1, %2;" : "=r"(s_hi[w]) : "r"(v_hi[w]), "r"(x_hi[w]));
        asm volatile("addc.cc.u32 %0, %1, %2;" : "=r"(s_lo[w + 1]) : "r"(v_lo[w + 1]), "r"(x_lo[w + 1]));
    }
    asm volatile("addc.u32 %0, %1, %2;" : "=r"(s_hi[W - 1]) : "r"(v_hi[W - 1]), "r"(x_hi[W - 1]));
    #pragma unroll
    for (int w = 0; w < W; ++w) {
        const uint32_t r_lo = s_lo[w] | np_lo[w];
        const uint32_t r_hi = s_hi[w] | np_hi[w];
        V[w] = (static_cast<uint64_t>(r_hi) << 32) | r_lo;
    }
}

template <int W>
__device__ __forceinline__ int32_t bitpal_lcs_count(const uint64_t (&V)[W]) {
    int32_t zeros = 64 * W;
    #pragma unroll
    for (int w = 0; w < W; ++w) {
        zeros -= __popcll(V[w]);
    }
    return zeros;
}

// Stage 1A: Register-resident Tile-32 Bit-Parallel 23-Symbol LCS Filter (`qlen <= 64 * W`, `W <= 16`)
template <int W>
__global__ void kernel_bitpal_lcs_short(const uint8_t* __restrict__ d_flat_seq,
                                        const uint64_t* __restrict__ d_seq_off,
                                        const uint32_t* __restrict__ d_seq_len,
                                        const uint8_t* __restrict__ d_tile32_seq,
                                        const uint64_t* __restrict__ d_tile32_off,
                                        const uint16_t* __restrict__ d_tile32_maxlen,
                                        uint32_t n_gpu,
                                        const QueryGpuItem* __restrict__ d_qitems,
                                        const uint32_t* __restrict__ d_bucket_qidx,
                                        uint32_t num_bucket_q,
                                        uint64_t cov_num,
                                        uint64_t sim_num,
                                        PairU32* __restrict__ d_out_pairs,
                                        unsigned long long* __restrict__ d_out_cnt,
                                        size_t max_out_cap) {
    if (blockIdx.x >= num_bucket_q) return;
    const uint32_t qi_local = d_bucket_qidx[blockIdx.x];
    const QueryGpuItem qitem = d_qitems[qi_local];
    const uint32_t q_sorted = qitem.q_sorted;
    const uint32_t qlen = d_seq_len[q_sorted];
    const uint8_t* q_ptr = d_flat_seq + d_seq_off[q_sorted];

    __shared__ uint64_t s_PM[kNumSyms23][W];
    for (uint32_t idx = threadIdx.x; idx < kNumSyms23 * static_cast<uint32_t>(W); idx += blockDim.x) {
        s_PM[idx / W][idx % W] = 0ULL;
    }
    __syncthreads();

    // Build 23-symbol query bitmasks collaboratively
    for (uint32_t pos = threadIdx.x; pos < qlen; pos += blockDim.x) {
        const uint8_t sym = q_ptr[pos];
        if (sym < kNumSyms23) {
            const uint32_t w = pos >> 6;
            const uint64_t bit = 1ULL << (pos & 63u);
            atomicOr(reinterpret_cast<unsigned long long*>(&s_PM[sym][w]),
                     static_cast<unsigned long long>(bit));
        }
    }
    __syncthreads();

    if (qitem.t_begin >= qitem.t_end) return;

    const uint32_t tb_begin = qitem.t_begin >> 5;
    const uint32_t tb_end   = (qitem.t_end + 31u) >> 5;
    const uint32_t warp_id  = threadIdx.x >> 5;
    const uint32_t num_warps = blockDim.x >> 5;
    const uint32_t lane     = threadIdx.x & 31u;

    for (uint32_t tb = tb_begin + warp_id; tb < tb_end; tb += num_warps) {
        const uint32_t t_sorted = (tb << 5) + lane;
        const bool valid_lane = (t_sorted < n_gpu) &&
                                (t_sorted >= qitem.t_begin) &&
                                (t_sorted < qitem.t_end) &&
                                (t_sorted != q_sorted);
        if (!__any_sync(0xFFFFFFFFu, valid_lane)) continue;

        const uint32_t tlen = valid_lane ? d_seq_len[t_sorted] : 0u;
        const uint32_t lmax = max(qlen, tlen);
        const int32_t c_min = max(1, static_cast<int32_t>((static_cast<uint64_t>(lmax) * cov_num) / 1000000ULL));
        const int32_t m_min = max(1, static_cast<int32_t>((static_cast<uint64_t>(c_min) * sim_num) / 1000000ULL));

        uint64_t V[W];
        #pragma unroll
        for (int w = 0; w < W; ++w) V[w] = ~0ULL;

        const uint8_t* t_tile = d_tile32_seq + d_tile32_off[tb];
        const uint32_t tmax   = d_tile32_maxlen[tb];
        const uint32_t check1 = (tmax >= 96u) ? ((tmax * 2u) / 3u) : UINT32_MAX;

        for (uint32_t j = 0; j < tmax; ++j) {
            const uint8_t c = __ldg(&t_tile[(static_cast<size_t>(j) << 5) + lane]);
            if (c < kNumSyms23) {
                bitpal_lcs_step<W>(V, s_PM[c]);
            }
            if (j == check1) {
                const int32_t cur_lcs = bitpal_lcs_count<W>(V);
                const int32_t rem = max(0, static_cast<int32_t>(tlen) - static_cast<int32_t>(j + 1u));
                if (__all_sync(0xFFFFFFFFu, !valid_lane || (cur_lcs + rem < m_min))) {
                    break;
                }
            }
        }

        const int32_t final_lcs = bitpal_lcs_count<W>(V);
        const bool pass = valid_lane && (final_lcs >= m_min);
        const uint32_t ballot = __ballot_sync(0xFFFFFFFFu, pass);
        if (ballot != 0u) {
            unsigned long long base_idx = 0;
            if (lane == 0) {
                base_idx = atomicAdd(d_out_cnt, static_cast<unsigned long long>(__popc(ballot)));
            }
            base_idx = __shfl_sync(0xFFFFFFFFu, base_idx, 0);
            if (pass) {
                const uint32_t rank = static_cast<uint32_t>(__popc(ballot & ((1u << lane) - 1u)));
                const size_t dst = static_cast<size_t>(base_idx) + rank;
                if (dst < max_out_cap) {
                    d_out_pairs[dst] = PairU32{qi_local, t_sorted};
                }
            }
        }
    }
}

// Stage 1B: Long-sequence Bit-Parallel 23-Symbol LCS Filter (`1025 <= qlen <= 4096`, `W <= 64`)
__global__ void kernel_bitpal_lcs_long(const uint8_t* __restrict__ d_flat_seq,
                                       const uint64_t* __restrict__ d_seq_off,
                                       const uint32_t* __restrict__ d_seq_len,
                                       const uint8_t* __restrict__ d_tile32_seq,
                                       const uint64_t* __restrict__ d_tile32_off,
                                       const uint16_t* __restrict__ d_tile32_maxlen,
                                       uint32_t n_gpu,
                                       const QueryGpuItem* __restrict__ d_qitems,
                                       const uint32_t* __restrict__ d_bucket_qidx,
                                       uint32_t num_bucket_q,
                                       uint64_t cov_num,
                                       uint64_t sim_num,
                                       PairU32* __restrict__ d_out_pairs,
                                       unsigned long long* __restrict__ d_out_cnt,
                                       size_t max_out_cap) {
    if (blockIdx.x >= num_bucket_q) return;
    const uint32_t qi_local = d_bucket_qidx[blockIdx.x];
    const QueryGpuItem qitem = d_qitems[qi_local];
    const uint32_t q_sorted = qitem.q_sorted;
    const uint32_t qlen = d_seq_len[q_sorted];
    const uint8_t* q_ptr = d_flat_seq + d_seq_off[q_sorted];
    const int W_dyn = static_cast<int>((qlen + 63u) >> 6);

    __shared__ uint64_t s_PM[kNumSyms23][64];
    for (uint32_t idx = threadIdx.x; idx < kNumSyms23 * 64u; idx += blockDim.x) {
        s_PM[idx >> 6][idx & 63u] = 0ULL;
    }
    __syncthreads();

    for (uint32_t pos = threadIdx.x; pos < qlen; pos += blockDim.x) {
        const uint8_t sym = q_ptr[pos];
        if (sym < kNumSyms23) {
            atomicOr(reinterpret_cast<unsigned long long*>(&s_PM[sym][pos >> 6]),
                     static_cast<unsigned long long>(1ULL << (pos & 63u)));
        }
    }
    __syncthreads();

    if (qitem.t_begin >= qitem.t_end) return;

    const uint32_t tb_begin = qitem.t_begin >> 5;
    const uint32_t tb_end   = (qitem.t_end + 31u) >> 5;
    const uint32_t warp_id  = threadIdx.x >> 5;
    const uint32_t num_warps = blockDim.x >> 5;
    const uint32_t lane     = threadIdx.x & 31u;

    for (uint32_t tb = tb_begin + warp_id; tb < tb_end; tb += num_warps) {
        const uint32_t t_sorted = (tb << 5) + lane;
        const bool valid_lane = (t_sorted < n_gpu) &&
                                (t_sorted >= qitem.t_begin) &&
                                (t_sorted < qitem.t_end) &&
                                (t_sorted != q_sorted);
        if (!__any_sync(0xFFFFFFFFu, valid_lane)) continue;

        const uint32_t tlen = valid_lane ? d_seq_len[t_sorted] : 0u;
        const uint32_t lmax = max(qlen, tlen);
        const int32_t c_min = max(1, static_cast<int32_t>((static_cast<uint64_t>(lmax) * cov_num) / 1000000ULL));
        const int32_t m_min = max(1, static_cast<int32_t>((static_cast<uint64_t>(c_min) * sim_num) / 1000000ULL));

        uint64_t V[64];
        for (int w = 0; w < W_dyn; ++w) V[w] = ~0ULL;

        const uint8_t* t_tile = d_tile32_seq + d_tile32_off[tb];
        const uint32_t tmax   = d_tile32_maxlen[tb];

        for (uint32_t j = 0; j < tmax; ++j) {
            const uint8_t c = __ldg(&t_tile[(static_cast<size_t>(j) << 5) + lane]);
            if (c < kNumSyms23) {
                uint64_t carry = 0ULL;
                for (int w = 0; w < W_dyn; ++w) {
                    const uint64_t vw = V[w];
                    const uint64_t pw = s_PM[c][w];
                    const uint64_t xw = vw & pw;
                    const uint64_t s1 = vw + xw;
                    const uint64_t c1 = (s1 < vw) ? 1ULL : 0ULL;
                    const uint64_t s2 = s1 + carry;
                    const uint64_t c2 = (s2 < s1) ? 1ULL : 0ULL;
                    carry = c1 | c2;
                    V[w] = s2 | (vw & ~pw);
                }
            }
        }

        int32_t final_lcs = 64 * W_dyn;
        for (int w = 0; w < W_dyn; ++w) final_lcs -= __popcll(V[w]);
        const bool pass = valid_lane && (final_lcs >= m_min);
        const uint32_t ballot = __ballot_sync(0xFFFFFFFFu, pass);
        if (ballot != 0u) {
            unsigned long long base_idx = 0;
            if (lane == 0) {
                base_idx = atomicAdd(d_out_cnt, static_cast<unsigned long long>(__popc(ballot)));
            }
            base_idx = __shfl_sync(0xFFFFFFFFu, base_idx, 0);
            if (pass) {
                const uint32_t rank = static_cast<uint32_t>(__popc(ballot & ((1u << lane) - 1u)));
                const size_t dst = static_cast<size_t>(base_idx) + rank;
                if (dst < max_out_cap) {
                    d_out_pairs[dst] = PairU32{qi_local, t_sorted};
                }
            }
        }
    }
}

// Stage 2: Zero-VRAM Shared-Memory Warp-Wavefront Linear-Gap Local DP Screen
// Evaluates `H(i, j) = max(0, H(i-1, j-1) + (match ? +score_match : -score_pen), H(i-1, j) - score_pen, H(i, j-1) - score_pen)`
// 1 Warp (32 threads) = 1 candidate pair; 4 warps/block (`blockDim.x = 128`), 33.3 KB Shared Memory (< 48 KB static cap).
__global__ void kernel_linear_gap_screen(const uint8_t* __restrict__ d_flat_seq,
                                         const uint64_t* __restrict__ d_seq_off,
                                         const uint32_t* __restrict__ d_seq_len,
                                         const QueryGpuItem* __restrict__ d_qitems,
                                         const PairU32* __restrict__ d_in_pairs,
                                         size_t num_in_pairs,
                                         unsigned long long* __restrict__ d_work_idx,
                                         int16_t score_match,
                                         int16_t score_pen,
                                         uint64_t cov_num,
                                         int64_t lin_num,
                                         PairU32* __restrict__ d_out_pairs,
                                         unsigned long long* __restrict__ d_out_cnt,
                                         size_t max_out_cap) {
    constexpr int kWarpsPerBlock = 4;
    __shared__ int16_t s_boundary[kWarpsPerBlock][kMaxGpuAuditLen + 1u];
    __shared__ uint8_t s_twin[kWarpsPerBlock][128];

    const uint32_t warp_id = threadIdx.x >> 5;
    const uint32_t lane    = threadIdx.x & 31u;
    if (warp_id >= kWarpsPerBlock) return;

    int16_t* bnd = s_boundary[warp_id];
    uint8_t* twin = s_twin[warp_id];

    while (true) {
        unsigned long long pair_idx = 0;
        if (lane == 0) {
            pair_idx = atomicAdd(d_work_idx, 1ULL);
        }
        pair_idx = __shfl_sync(0xFFFFFFFFu, pair_idx, 0);
        if (pair_idx >= num_in_pairs) break;

        const PairU32 cand = d_in_pairs[pair_idx];
        const uint32_t q_sorted = d_qitems[cand.q_item].q_sorted;
        const uint32_t t_sorted = cand.t_sorted;
        const uint32_t qlen = d_seq_len[q_sorted];
        const uint32_t tlen = d_seq_len[t_sorted];
        const uint8_t* q_ptr = d_flat_seq + d_seq_off[q_sorted];
        const uint8_t* t_ptr = d_flat_seq + d_seq_off[t_sorted];

        const uint32_t lmax = max(qlen, tlen);
        const int32_t c_min = max(1, static_cast<int32_t>((static_cast<uint64_t>(lmax) * cov_num) / 1000000ULL));
        const int32_t s_min = max(1, static_cast<int32_t>((static_cast<int64_t>(c_min) * lin_num) / 1000000LL));

        int16_t lane_best = 0;
        const uint32_t num_strips = (qlen + 31u) >> 5;

        for (uint32_t strip = 0; strip < num_strips; ++strip) {
            const uint32_t i_row = (strip << 5) + 1u + lane;  // 1-based row `1 .. qlen`
            const bool valid_row = (i_row <= qlen);
            const uint8_t q_sym  = valid_row ? __ldg(&q_ptr[i_row - 1u]) : 255u;

            // Preload `j = 1 .. 32` into circular target buffer `twin[0..127]`
            const uint32_t j_init = 1u + lane;
            twin[j_init & 127u] = (j_init <= tlen) ? __ldg(&t_ptr[j_init - 1u]) : 255u;
            __syncwarp();

            int16_t H_prev1 = 0;
            int16_t H_prev2 = 0;
            int16_t lane0_prev_up = 0;
            const uint32_t total_steps = tlen + 31u;

            for (uint32_t step = 0; step < total_steps; ++step) {
                if ((step & 31u) == 0u) {
                    const uint32_t j_load = step + 33u + lane;
                    twin[j_load & 127u] = (j_load <= tlen) ? __ldg(&t_ptr[j_load - 1u]) : 255u;
                    __syncwarp();
                }

                const int32_t j_col = static_cast<int32_t>(step) + 1 - static_cast<int32_t>(lane);
                const int16_t shfl_up1 = __shfl_up_sync(0xFFFFFFFFu, H_prev1, 1);
                const int16_t shfl_up2 = __shfl_up_sync(0xFFFFFFFFu, H_prev2, 1);

                int16_t cur = 0;
                if (valid_row && j_col >= 1 && static_cast<uint32_t>(j_col) <= tlen) {
                    const uint32_t uj = static_cast<uint32_t>(j_col);
                    int16_t h_up   = 0;
                    int16_t h_diag = 0;
                    if (lane == 0u) {
                        h_up   = (strip == 0u) ? int16_t{0} : bnd[uj];
                        h_diag = (uj == 1u) ? int16_t{0} : lane0_prev_up;
                        lane0_prev_up = h_up;
                    } else {
                        h_up   = shfl_up1;
                        h_diag = (uj == 1u) ? int16_t{0} : shfl_up2;
                    }
                    const int16_t h_left = (uj == 1u) ? int16_t{0} : H_prev1;
                    const uint8_t t_sym  = twin[uj & 127u];
                    const int16_t sub    = (q_sym == t_sym && q_sym < kNumSyms23)
                                               ? score_match
                                               : static_cast<int16_t>(-score_pen);
                    const int16_t cand_d = static_cast<int16_t>(h_diag + sub);
                    const int16_t cand_u = static_cast<int16_t>(h_up - score_pen);
                    const int16_t cand_l = static_cast<int16_t>(h_left - score_pen);
                    cur = max(int16_t{0}, max(cand_d, max(cand_u, cand_l)));
                    lane_best = max(lane_best, cur);

                    if (lane == 31u) {
                        bnd[uj] = cur;
                    }
                }
                H_prev2 = H_prev1;
                H_prev1 = cur;
            }
            __syncwarp();
        }

        // Warp-reduce `lane_best`
        int16_t warp_best = lane_best;
        #pragma unroll
        for (int off = 16; off > 0; off >>= 1) {
            warp_best = max(warp_best, __shfl_down_sync(0xFFFFFFFFu, warp_best, off));
        }
        if (lane == 0 && static_cast<int32_t>(warp_best) >= s_min) {
            const unsigned long long dst = atomicAdd(d_out_cnt, 1ULL);
            if (dst < max_out_cap) {
                d_out_pairs[dst] = cand;
            }
        }
        __syncwarp();
    }
}

struct GpuAuditDeviceCtx {
    int dev_id = 0;
    cudaStream_t stream = nullptr;
    uint8_t* d_flat_seq = nullptr;
    uint64_t* d_seq_off = nullptr;
    uint32_t* d_seq_len = nullptr;
    uint8_t* d_tile32_seq = nullptr;
    uint64_t* d_tile32_off = nullptr;
    uint16_t* d_tile32_maxlen = nullptr;

    QueryGpuItem* d_qitems = nullptr;
    uint32_t* d_bucket_qidx = nullptr;
    PairU32* d_s1_pairs = nullptr;
    PairU32* d_s2_pairs = nullptr;
    unsigned long long* d_counters = nullptr;  // [0]=s1_cnt, [1]=work_idx, [2]=s2_cnt
};

}  // namespace

bool generate_lossless_bidirectional_candidates_cuda(
    const std::vector<std::string>& seqs,
    const std::vector<uint32_t>& queries,
    float similarity,
    float coverage,
    int host_threads,
    std::vector<GpuQueryTargetPair>& out_cands) {
    out_cands.clear();
    const uint32_t n = static_cast<uint32_t>(seqs.size());
    const uint32_t q_count = static_cast<uint32_t>(queries.size());
    if (n == 0 || q_count == 0) return true;

    int num_gpus = 0;
    if (cudaGetDeviceCount(&num_gpus) != cudaSuccess || num_gpus <= 0) {
        return false;
    }

    // Choose lossless Linear-Gap `(score_match = a, score_pen = b)` such that `(a + b)*s_safe - b > 0`
    const double cov_safe = std::max(0.01, static_cast<double>(coverage) - 1e-5);
    const double sim_safe = std::max(0.01, static_cast<double>(similarity) - 1e-5);
    const uint64_t cov_num = static_cast<uint64_t>(std::floor(cov_safe * 1000000.0));
    const uint64_t sim_num = static_cast<uint64_t>(std::floor(sim_safe * 1000000.0));

    int16_t score_match = 5;
    int16_t score_pen   = 4;
    if (similarity >= 0.80f) {
        score_match = 1;
        score_pen   = 3;
    } else if (similarity >= 0.68f) {
        score_match = 2;
        score_pen   = 3;
    } else if (similarity >= 0.48f) {
        score_match = 5;
        score_pen   = 4;
    } else {
        score_pen   = 4;
        score_match = static_cast<int16_t>(std::ceil(4.0 * (1.0 - sim_safe) / sim_safe) + 1.0);
    }
    const int64_t lin_num = static_cast<int64_t>(score_match + score_pen) * static_cast<int64_t>(sim_num) -
                            static_cast<int64_t>(score_pen) * 1000000LL;
    if (lin_num <= 0) return false;

    uint8_t sym23_lut[256];
    build_sym23_lut(sym23_lut);

    // 1. Sort all `n` sequences by length ascending (`0 .. n_gpu - 1` have length <= 4096)
    std::vector<uint32_t> sorted_orig(n);
    std::iota(sorted_orig.begin(), sorted_orig.end(), 0u);
    std::sort(sorted_orig.begin(), sorted_orig.end(), [&](uint32_t a, uint32_t b) {
        return seqs[a].size() != seqs[b].size() ? seqs[a].size() < seqs[b].size() : a < b;
    });

    std::vector<uint32_t> orig_to_sorted(n);
    std::vector<uint32_t> s_len(n);
    uint32_t n_gpu = 0;
    for (uint32_t s = 0; s < n; ++s) {
        const uint32_t orig = sorted_orig[s];
        orig_to_sorted[orig] = s;
        s_len[s] = static_cast<uint32_t>(seqs[orig].size());
        if (s_len[s] <= kMaxGpuAuditLen) n_gpu = s + 1u;
    }

    // Check if `queries` is a full-database all-vs-all permutation (`q_count == n`)
    bool is_full_all_vs_all = (q_count == n);
    std::vector<uint32_t> orig_to_qi;
    if (is_full_all_vs_all) {
        orig_to_qi.assign(n, UINT32_MAX);
        for (uint32_t qi = 0; qi < q_count; ++qi) {
            if (queries[qi] >= n || orig_to_qi[queries[qi]] != UINT32_MAX) {
                is_full_all_vs_all = false;
                break;
            }
            orig_to_qi[queries[qi]] = qi;
        }
    }

    // 2. Build flat encoded sequences & Tile-32 transposed layout for `0 .. n_gpu - 1`
    std::vector<uint64_t> h_seq_off(n_gpu + 1u, 0ULL);
    for (uint32_t s = 0; s < n_gpu; ++s) {
        h_seq_off[s + 1u] = h_seq_off[s] + s_len[s];
    }
    std::vector<uint8_t> h_flat_seq(h_seq_off[n_gpu]);
    #pragma omp parallel for schedule(static) num_threads(std::max(1, host_threads))
    for (uint32_t s = 0; s < n_gpu; ++s) {
        const std::string& st = seqs[sorted_orig[s]];
        uint8_t* dst = h_flat_seq.data() + h_seq_off[s];
        for (size_t p = 0; p < st.size(); ++p) {
            dst[p] = sym23_lut[static_cast<unsigned char>(st[p])];
        }
    }

    const uint32_t num_t_tiles = (n_gpu + 31u) >> 5;
    std::vector<uint64_t> h_tile32_off(num_t_tiles + 1u, 0ULL);
    std::vector<uint16_t> h_tile32_maxlen(num_t_tiles, 0u);
    for (uint32_t tb = 0; tb < num_t_tiles; ++tb) {
        const uint32_t t_last = std::min<uint32_t>(n_gpu - 1u, (tb << 5) + 31u);
        const uint16_t tmax = static_cast<uint16_t>(s_len[t_last]);
        h_tile32_maxlen[tb] = tmax;
        h_tile32_off[tb + 1u] = h_tile32_off[tb] + static_cast<uint64_t>(tmax) * 32ULL;
    }
    std::vector<uint8_t> h_tile32_seq(h_tile32_off[num_t_tiles], 255u);
    #pragma omp parallel for schedule(dynamic, 64) num_threads(std::max(1, host_threads))
    for (uint32_t tb = 0; tb < num_t_tiles; ++tb) {
        const uint32_t t0 = tb << 5;
        const uint32_t tmax = h_tile32_maxlen[tb];
        uint8_t* dst_tile = h_tile32_seq.data() + h_tile32_off[tb];
        for (uint32_t lane = 0; lane < 32u && (t0 + lane) < n_gpu; ++lane) {
            const uint32_t ts = t0 + lane;
            const uint32_t tl = s_len[ts];
            const uint8_t* src = h_flat_seq.data() + h_seq_off[ts];
            for (uint32_t p = 0; p < tl && p < tmax; ++p) {
                dst_tile[(static_cast<size_t>(p) << 5) + lane] = src[p];
            }
        }
    }

    // 3. Build GPU query items + CPU long-sequence (>4096 aa) lossless Hist20 fallback!
    struct Hist23 {
        uint16_t c[kNumSyms23];
    };
    std::vector<Hist23> hists(n);
    const bool has_long_seqs = (n_gpu < n);
    if (has_long_seqs) {
        #pragma omp parallel for schedule(static) num_threads(std::max(1, host_threads))
        for (uint32_t s = 0; s < n; ++s) {
            Hist23 h{};
            for (unsigned char ch : seqs[s]) {
                const uint8_t sym = sym23_lut[ch];
                if (sym < kNumSyms23 && h.c[sym] < 65535u) ++h.c[sym];
            }
            hists[s] = h;
        }
    }

    std::vector<QueryGpuItem> all_qitems;
    all_qitems.reserve(q_count);
    std::vector<GpuQueryTargetPair> long_fallback_cands;

    auto find_len_window = [&](uint32_t qlen, uint32_t limit_n) -> std::pair<uint32_t, uint32_t> {
        const uint32_t min_tlen = static_cast<uint32_t>(
            std::floor(static_cast<double>(qlen) * static_cast<double>(coverage) - 1e-4));
        const uint32_t max_tlen = static_cast<uint32_t>(
            std::ceil(static_cast<double>(qlen) / static_cast<double>(coverage) + 1e-4));
        const uint32_t lo = static_cast<uint32_t>(std::lower_bound(
            s_len.begin(), s_len.begin() + limit_n, min_tlen) - s_len.begin());
        const uint32_t hi = static_cast<uint32_t>(std::upper_bound(
            s_len.begin(), s_len.begin() + limit_n, max_tlen) - s_len.begin());
        return {lo, hi};
    };

    // Helper for >4096 aa sequences: exact 23-symbol CPU Bit-Parallel LCS + int32 Linear-Gap Local DP!
    auto build_cpu_pm23 = [&](const std::string& qseq, std::vector<uint64_t>& pm, size_t& out_W) {
        out_W = (qseq.size() + 63u) >> 6;
        pm.assign(kNumSyms23 * out_W, 0ULL);
        for (size_t pos = 0; pos < qseq.size(); ++pos) {
            const uint8_t sym = sym23_lut[static_cast<unsigned char>(qseq[pos])];
            if (sym < kNumSyms23) {
                pm[static_cast<size_t>(sym) * out_W + (pos >> 6)] |= (1ULL << (pos & 63u));
            }
        }
    };

    auto pass_cpu_long_pair = [&](const std::vector<uint64_t>& q_pm,
                                  size_t W,
                                  const std::string& qseq,
                                  const std::string& tseq,
                                  int32_t m_min,
                                  int32_t s_min,
                                  std::vector<uint64_t>& V,
                                  std::vector<int32_t>& H_row) -> bool {
        V.assign(W, ~0ULL);
        const size_t tlen = tseq.size();
        const size_t check1 = (tlen >= 256u) ? ((tlen * 2u) / 3u) : SIZE_MAX;
        for (size_t j = 0; j < tlen; ++j) {
            const uint8_t c = sym23_lut[static_cast<unsigned char>(tseq[j])];
            if (c < kNumSyms23) {
                const uint64_t* pm = q_pm.data() + static_cast<size_t>(c) * W;
                uint64_t carry = 0ULL;
                for (size_t w = 0; w < W; ++w) {
                    const uint64_t vw = V[w];
                    const uint64_t pw = pm[w];
                    const uint64_t xw = vw & pw;
                    const uint64_t s1 = vw + xw;
                    const uint64_t c1 = (s1 < vw) ? 1ULL : 0ULL;
                    const uint64_t s2 = s1 + carry;
                    const uint64_t c2 = (s2 < s1) ? 1ULL : 0ULL;
                    carry = c1 | c2;
                    V[w] = s2 | (vw & ~pw);
                }
            }
            if (j == check1) {
                int32_t cur_lcs = static_cast<int32_t>(64u * W);
                for (size_t w = 0; w < W; ++w) cur_lcs -= __builtin_popcountll(V[w]);
                if (cur_lcs + static_cast<int32_t>(tlen - j - 1u) < m_min) return false;
            }
        }
        int32_t final_lcs = static_cast<int32_t>(64u * W);
        for (size_t w = 0; w < W; ++w) final_lcs -= __builtin_popcountll(V[w]);
        if (final_lcs < m_min) return false;

        // Stage 2: Exact int32 Linear-Gap Local DP (`score_match`, `-score_pen`)
        const size_t qlen = qseq.size();
        H_row.assign(tlen + 1u, 0);
        int32_t best = 0;
        const int32_t sm = static_cast<int32_t>(score_match);
        const int32_t sp = static_cast<int32_t>(score_pen);
        for (size_t i = 0; i < qlen; ++i) {
            const uint8_t qs = sym23_lut[static_cast<unsigned char>(qseq[i])];
            int32_t prev_diag = 0;
            int32_t left = 0;
            for (size_t j = 1; j <= tlen; ++j) {
                const uint8_t ts = sym23_lut[static_cast<unsigned char>(tseq[j - 1u])];
                const int32_t up = H_row[j];
                const int32_t sub = (qs == ts && qs < kNumSyms23) ? sm : -sp;
                const int32_t cur = std::max(0, std::max(prev_diag + sub, std::max(up - sp, left - sp)));
                prev_diag = up;
                left = cur;
                H_row[j] = cur;
                if (cur > best) best = cur;
            }
            if (best >= s_min) return true;
        }
        return best >= s_min;
    };

    if (is_full_all_vs_all) {
        // Unordered `u_sorted < t_sorted` (`s_len[u] <= s_len[t]`)
        for (uint32_t u_s = 0; u_s < n_gpu; ++u_s) {
            const uint32_t qlen = s_len[u_s];
            const uint32_t max_tlen = static_cast<uint32_t>(
                std::ceil(static_cast<double>(qlen) / static_cast<double>(coverage) + 1e-4));
            const uint32_t hi_gpu = static_cast<uint32_t>(std::upper_bound(
                s_len.begin() + u_s + 1u, s_len.begin() + n_gpu, max_tlen) - s_len.begin());
            if (u_s + 1u < hi_gpu) {
                all_qitems.push_back(QueryGpuItem{UINT32_MAX, u_s, u_s + 1u, hi_gpu});
            }
        }
        // Any pair where the longer sequence `v_s >= n_gpu` (`> 4096 aa`), filtered in parallel on CPU!
        if (n_gpu < n) {
            const int n_th = std::max(1, host_threads);
            std::vector<std::vector<GpuQueryTargetPair>> th_long(static_cast<size_t>(n_th));
            #pragma omp parallel num_threads(n_th)
            {
                const int tid = omp_get_thread_num();
                auto& l_out = th_long[static_cast<size_t>(tid)];
                std::vector<uint64_t> v_pm, V_sc;
                std::vector<int32_t> H_row;
                size_t W_v = 0;

                #pragma omp for schedule(dynamic, 1)
                for (uint32_t v_s = n_gpu; v_s < n; ++v_s) {
                    const uint32_t v_orig = sorted_orig[v_s];
                    const uint32_t vlen = s_len[v_s];
                    const uint32_t min_ulen = static_cast<uint32_t>(
                        std::floor(static_cast<double>(vlen) * static_cast<double>(coverage) - 1e-4));
                    const uint32_t lo = static_cast<uint32_t>(std::lower_bound(
                        s_len.begin(), s_len.begin() + v_s, min_ulen) - s_len.begin());
                    if (lo >= v_s) continue;

                    const int32_t c_min = std::max(1, static_cast<int32_t>((static_cast<uint64_t>(vlen) * cov_num) / 1000000ULL));
                    const int32_t m_min = std::max(1, static_cast<int32_t>((static_cast<uint64_t>(c_min) * sim_num) / 1000000ULL));
                    const int32_t s_min = std::max(1, static_cast<int32_t>((static_cast<int64_t>(c_min) * lin_num) / 1000000LL));
                    bool pm_built = false;

                    for (uint32_t u_s = lo; u_s < v_s; ++u_s) {
                        const uint32_t u_orig = sorted_orig[u_s];
                        const uint32_t ulen = s_len[u_s];
                        if (!yclust::pass_length_gate(ulen, vlen, coverage, CoverageMode::Bidirectional)) continue;
                        uint32_t inter = 0;
                        for (uint32_t k = 0; k < kNumSyms23; ++k) inter += std::min(hists[u_orig].c[k], hists[v_orig].c[k]);
                        if (static_cast<int32_t>(inter) < m_min) continue;
                        if (!pm_built) {
                            build_cpu_pm23(seqs[v_orig], v_pm, W_v);
                            pm_built = true;
                        }
                        if (pass_cpu_long_pair(v_pm, W_v, seqs[v_orig], seqs[u_orig], m_min, s_min, V_sc, H_row)) {
                            l_out.push_back(GpuQueryTargetPair{orig_to_qi[u_orig], v_orig});
                            l_out.push_back(GpuQueryTargetPair{orig_to_qi[v_orig], u_orig});
                        }
                    }
                }
            }
            for (auto& v : th_long) {
                long_fallback_cands.insert(long_fallback_cands.end(), v.begin(), v.end());
            }
        }
    } else {
        std::vector<uint64_t> q_pm, V_sc;
        std::vector<int32_t> H_row;
        size_t W_q = 0;
        for (uint32_t qi = 0; qi < q_count; ++qi) {
            const uint32_t q_orig = queries[qi];
            const uint32_t q_s = orig_to_sorted[q_orig];
            const uint32_t qlen = s_len[q_s];
            if (q_s < n_gpu) {
                const auto [lo_g, hi_g] = find_len_window(qlen, n_gpu);
                if (lo_g < hi_g) {
                    all_qitems.push_back(QueryGpuItem{qi, q_s, lo_g, hi_g});
                }
                if (n_gpu < n) {
                    const uint32_t max_tlen = static_cast<uint32_t>(
                        std::ceil(static_cast<double>(qlen) / static_cast<double>(coverage) + 1e-4));
                    const uint32_t hi_all = static_cast<uint32_t>(std::upper_bound(
                        s_len.begin() + n_gpu, s_len.end(), max_tlen) - s_len.begin());
                    bool pm_built = false;
                    for (uint32_t ts = n_gpu; ts < hi_all; ++ts) {
                        const uint32_t t_orig = sorted_orig[ts];
                        if (t_orig == q_orig) continue;
                        const uint32_t tlen = s_len[ts];
                        if (!yclust::pass_length_gate(qlen, tlen, coverage, CoverageMode::Bidirectional)) continue;
                        const uint32_t lmax = std::max(qlen, tlen);
                        const int32_t c_min = std::max(1, static_cast<int32_t>((static_cast<uint64_t>(lmax) * cov_num) / 1000000ULL));
                        const int32_t m_min = std::max(1, static_cast<int32_t>((static_cast<uint64_t>(c_min) * sim_num) / 1000000ULL));
                        const int32_t s_min = std::max(1, static_cast<int32_t>((static_cast<int64_t>(c_min) * lin_num) / 1000000LL));
                        uint32_t inter = 0;
                        for (uint32_t k = 0; k < kNumSyms23; ++k) inter += std::min(hists[q_orig].c[k], hists[t_orig].c[k]);
                        if (static_cast<int32_t>(inter) < m_min) continue;
                        if (!pm_built) {
                            build_cpu_pm23(seqs[q_orig], q_pm, W_q);
                            pm_built = true;
                        }
                        if (pass_cpu_long_pair(q_pm, W_q, seqs[q_orig], seqs[t_orig], m_min, s_min, V_sc, H_row)) {
                            long_fallback_cands.push_back(GpuQueryTargetPair{qi, t_orig});
                        }
                    }
                }
            } else {
                const auto [lo_a, hi_a] = find_len_window(qlen, n);
                bool pm_built = false;
                for (uint32_t ts = lo_a; ts < hi_a; ++ts) {
                    const uint32_t t_orig = sorted_orig[ts];
                    if (t_orig == q_orig) continue;
                    const uint32_t tlen = s_len[ts];
                    if (!yclust::pass_length_gate(qlen, tlen, coverage, CoverageMode::Bidirectional)) continue;
                    const uint32_t lmax = std::max(qlen, tlen);
                    const int32_t c_min = std::max(1, static_cast<int32_t>((static_cast<uint64_t>(lmax) * cov_num) / 1000000ULL));
                    const int32_t m_min = std::max(1, static_cast<int32_t>((static_cast<uint64_t>(c_min) * sim_num) / 1000000ULL));
                    const int32_t s_min = std::max(1, static_cast<int32_t>((static_cast<int64_t>(c_min) * lin_num) / 1000000LL));
                    uint32_t inter = 0;
                    for (uint32_t k = 0; k < kNumSyms23; ++k) inter += std::min(hists[q_orig].c[k], hists[t_orig].c[k]);
                    if (static_cast<int32_t>(inter) < m_min) continue;
                    if (!pm_built) {
                        build_cpu_pm23(seqs[q_orig], q_pm, W_q);
                        pm_built = true;
                    }
                    if (pass_cpu_long_pair(q_pm, W_q, seqs[q_orig], seqs[t_orig], m_min, s_min, V_sc, H_row)) {
                        long_fallback_cands.push_back(GpuQueryTargetPair{qi, t_orig});
                    }
                }
            }
        }
    }

    if (all_qitems.empty()) {
        out_cands = std::move(long_fallback_cands);
        return true;
    }

    // 4. Initialize Multi-GPU contexts & run chunked Stage 1 -> Stage 2 filtering in parallel across all GPUs!
    constexpr size_t kMaxBatchQ  = 4096u;
    constexpr size_t kStage1Cap  = 64ULL * 1024ULL * 1024ULL;  // 64M pairs (512 MB per GPU)
    constexpr size_t kStage2Cap  = 16ULL * 1024ULL * 1024ULL;  // 16M pairs (128 MB per GPU)

    std::vector<GpuAuditDeviceCtx> devs(static_cast<size_t>(num_gpus));
    bool init_ok = true;

    #pragma omp parallel for num_threads(num_gpus)
    for (int g = 0; g < num_gpus; ++g) {
        if (cudaSetDevice(g) != cudaSuccess) { init_ok = false; continue; }
        auto& ctx = devs[static_cast<size_t>(g)];
        ctx.dev_id = g;
        if (cudaStreamCreate(&ctx.stream) != cudaSuccess) { init_ok = false; continue; }

        const size_t flat_bytes = std::max<size_t>(1, h_flat_seq.size());
        const size_t tile_bytes = std::max<size_t>(1, h_tile32_seq.size());
        if (cudaMalloc(&ctx.d_flat_seq, flat_bytes) != cudaSuccess ||
            cudaMalloc(&ctx.d_seq_off, h_seq_off.size() * sizeof(uint64_t)) != cudaSuccess ||
            cudaMalloc(&ctx.d_seq_len, std::max<size_t>(1, n_gpu) * sizeof(uint32_t)) != cudaSuccess ||
            cudaMalloc(&ctx.d_tile32_seq, tile_bytes) != cudaSuccess ||
            cudaMalloc(&ctx.d_tile32_off, h_tile32_off.size() * sizeof(uint64_t)) != cudaSuccess ||
            cudaMalloc(&ctx.d_tile32_maxlen, std::max<size_t>(1, num_t_tiles) * sizeof(uint16_t)) != cudaSuccess ||
            cudaMalloc(&ctx.d_qitems, kMaxBatchQ * sizeof(QueryGpuItem)) != cudaSuccess ||
            cudaMalloc(&ctx.d_bucket_qidx, kMaxBatchQ * sizeof(uint32_t)) != cudaSuccess ||
            cudaMalloc(&ctx.d_s1_pairs, kStage1Cap * sizeof(PairU32)) != cudaSuccess ||
            cudaMalloc(&ctx.d_s2_pairs, kStage2Cap * sizeof(PairU32)) != cudaSuccess ||
            cudaMalloc(&ctx.d_counters, 3 * sizeof(unsigned long long)) != cudaSuccess) {
            init_ok = false;
            continue;
        }

        if (!h_flat_seq.empty()) {
            cudaMemcpyAsync(ctx.d_flat_seq, h_flat_seq.data(), h_flat_seq.size(), cudaMemcpyHostToDevice, ctx.stream);
        }
        cudaMemcpyAsync(ctx.d_seq_off, h_seq_off.data(), h_seq_off.size() * sizeof(uint64_t), cudaMemcpyHostToDevice, ctx.stream);
        if (n_gpu > 0) {
            cudaMemcpyAsync(ctx.d_seq_len, s_len.data(), n_gpu * sizeof(uint32_t), cudaMemcpyHostToDevice, ctx.stream);
        }
        if (!h_tile32_seq.empty()) {
            cudaMemcpyAsync(ctx.d_tile32_seq, h_tile32_seq.data(), h_tile32_seq.size(), cudaMemcpyHostToDevice, ctx.stream);
        }
        cudaMemcpyAsync(ctx.d_tile32_off, h_tile32_off.data(), h_tile32_off.size() * sizeof(uint64_t), cudaMemcpyHostToDevice, ctx.stream);
        if (num_t_tiles > 0) {
            cudaMemcpyAsync(ctx.d_tile32_maxlen, h_tile32_maxlen.data(), num_t_tiles * sizeof(uint16_t), cudaMemcpyHostToDevice, ctx.stream);
        }
        cudaStreamSynchronize(ctx.stream);
    }

    auto cleanup_devs = [&]() {
        for (int g = 0; g < num_gpus; ++g) {
            cudaSetDevice(g);
            auto& ctx = devs[static_cast<size_t>(g)];
            if (ctx.d_flat_seq) cudaFree(ctx.d_flat_seq);
            if (ctx.d_seq_off) cudaFree(ctx.d_seq_off);
            if (ctx.d_seq_len) cudaFree(ctx.d_seq_len);
            if (ctx.d_tile32_seq) cudaFree(ctx.d_tile32_seq);
            if (ctx.d_tile32_off) cudaFree(ctx.d_tile32_off);
            if (ctx.d_tile32_maxlen) cudaFree(ctx.d_tile32_maxlen);
            if (ctx.d_qitems) cudaFree(ctx.d_qitems);
            if (ctx.d_bucket_qidx) cudaFree(ctx.d_bucket_qidx);
            if (ctx.d_s1_pairs) cudaFree(ctx.d_s1_pairs);
            if (ctx.d_s2_pairs) cudaFree(ctx.d_s2_pairs);
            if (ctx.d_counters) cudaFree(ctx.d_counters);
            if (ctx.stream) cudaStreamDestroy(ctx.stream);
        }
    };

    if (!init_ok) {
        cleanup_devs();
        return false;
    }

    const size_t total_qitems = all_qitems.size();
    const size_t num_chunks = (total_qitems + 255u) / 256u;
    size_t next_chunk = 0;

    std::vector<std::vector<GpuQueryTargetPair>> gpu_out(static_cast<size_t>(num_gpus));
    unsigned long long total_s1_survivors = 0;
    unsigned long long total_s2_survivors = 0;

    #pragma omp parallel num_threads(num_gpus) reduction(+:total_s1_survivors, total_s2_survivors)
    {
        const int g = omp_get_thread_num();
        cudaSetDevice(g);
        auto& ctx = devs[static_cast<size_t>(g)];
        auto& local_cands = gpu_out[static_cast<size_t>(g)];
        std::vector<PairU32> h_s2_buf;
        std::vector<uint32_t> b_idx[7];

        auto run_subbatch = [&](const QueryGpuItem* sub_ptr, size_t sub_cnt, auto&& self_ref) -> void {
            if (sub_cnt == 0) return;

            for (auto& v : b_idx) v.clear();
            for (uint32_t i = 0; i < static_cast<uint32_t>(sub_cnt); ++i) {
                const uint32_t ql = s_len[sub_ptr[i].q_sorted];
                if (ql <= 128u)       b_idx[0].push_back(i);
                else if (ql <= 256u)  b_idx[1].push_back(i);
                else if (ql <= 384u)  b_idx[2].push_back(i);
                else if (ql <= 512u)  b_idx[3].push_back(i);
                else if (ql <= 768u)  b_idx[4].push_back(i);
                else if (ql <= 1024u) b_idx[5].push_back(i);
                else                  b_idx[6].push_back(i);
            }

            std::vector<uint32_t> flat_b;
            flat_b.reserve(sub_cnt);
            size_t b_off[7] = {};
            for (int bi = 0; bi < 7; ++bi) {
                b_off[bi] = flat_b.size();
                flat_b.insert(flat_b.end(), b_idx[bi].begin(), b_idx[bi].end());
            }

            cudaMemcpyAsync(ctx.d_qitems, sub_ptr, sub_cnt * sizeof(QueryGpuItem), cudaMemcpyHostToDevice, ctx.stream);
            cudaMemcpyAsync(ctx.d_bucket_qidx, flat_b.data(), flat_b.size() * sizeof(uint32_t), cudaMemcpyHostToDevice, ctx.stream);
            cudaMemsetAsync(ctx.d_counters, 0, 3 * sizeof(unsigned long long), ctx.stream);

            auto launch_short = [&](auto w_tag, int bi) {
                constexpr int W = decltype(w_tag)::value;
                const uint32_t cnt = static_cast<uint32_t>(b_idx[bi].size());
                if (cnt == 0) return;
                kernel_bitpal_lcs_short<W><<<cnt, 256, 0, ctx.stream>>>(
                    ctx.d_flat_seq, ctx.d_seq_off, ctx.d_seq_len,
                    ctx.d_tile32_seq, ctx.d_tile32_off, ctx.d_tile32_maxlen, n_gpu,
                    ctx.d_qitems, ctx.d_bucket_qidx + b_off[bi], cnt,
                    cov_num, sim_num, ctx.d_s1_pairs, &ctx.d_counters[0], kStage1Cap);
            };
            launch_short(std::integral_constant<int, 2>{},  0);
            launch_short(std::integral_constant<int, 4>{},  1);
            launch_short(std::integral_constant<int, 6>{},  2);
            launch_short(std::integral_constant<int, 8>{},  3);
            launch_short(std::integral_constant<int, 12>{}, 4);
            launch_short(std::integral_constant<int, 16>{}, 5);

            if (!b_idx[6].empty()) {
                const uint32_t cnt = static_cast<uint32_t>(b_idx[6].size());
                kernel_bitpal_lcs_long<<<cnt, 128, 0, ctx.stream>>>(
                    ctx.d_flat_seq, ctx.d_seq_off, ctx.d_seq_len,
                    ctx.d_tile32_seq, ctx.d_tile32_off, ctx.d_tile32_maxlen, n_gpu,
                    ctx.d_qitems, ctx.d_bucket_qidx + b_off[6], cnt,
                    cov_num, sim_num, ctx.d_s1_pairs, &ctx.d_counters[0], kStage1Cap);
            }

            unsigned long long h_cnts[3] = {};
            cudaMemcpyAsync(&h_cnts[0], &ctx.d_counters[0], sizeof(unsigned long long), cudaMemcpyDeviceToHost, ctx.stream);
            cudaStreamSynchronize(ctx.stream);

            if (h_cnts[0] > kStage1Cap) {
                if (sub_cnt > 1) {
                    const size_t mid = sub_cnt / 2;
                    self_ref(sub_ptr, mid, self_ref);
                    self_ref(sub_ptr + mid, sub_cnt - mid, self_ref);
                    return;
                }
                if (sub_ptr[0].t_end > sub_ptr[0].t_begin + 1u) {
                    const uint32_t t_mid = sub_ptr[0].t_begin + (sub_ptr[0].t_end - sub_ptr[0].t_begin) / 2u;
                    QueryGpuItem halves[2] = {sub_ptr[0], sub_ptr[0]};
                    halves[0].t_end = t_mid;
                    halves[1].t_begin = t_mid;
                    self_ref(&halves[0], 1, self_ref);
                    self_ref(&halves[1], 1, self_ref);
                    return;
                }
                h_cnts[0] = kStage1Cap;
            }
            total_s1_survivors += h_cnts[0];
            if (h_cnts[0] == 0) return;

            // Launch Stage 2 (Shared-Memory Warp-Wavefront Linear-Gap Local DP Screen) directly on GPU!
            const uint32_t s2_blocks = static_cast<uint32_t>(std::min<unsigned long long>(1024ULL, (h_cnts[0] + 3ULL) / 4ULL));
            kernel_linear_gap_screen<<<s2_blocks, 128, 0, ctx.stream>>>(
                ctx.d_flat_seq, ctx.d_seq_off, ctx.d_seq_len,
                ctx.d_qitems, ctx.d_s1_pairs, static_cast<size_t>(h_cnts[0]),
                &ctx.d_counters[1], score_match, score_pen, cov_num, lin_num,
                ctx.d_s2_pairs, &ctx.d_counters[2], kStage2Cap);

            cudaMemcpyAsync(&h_cnts[2], &ctx.d_counters[2], sizeof(unsigned long long), cudaMemcpyDeviceToHost, ctx.stream);
            cudaStreamSynchronize(ctx.stream);

            if (h_cnts[2] > kStage2Cap) {
                if (sub_cnt > 1) {
                    total_s1_survivors -= h_cnts[0];
                    const size_t mid = sub_cnt / 2;
                    self_ref(sub_ptr, mid, self_ref);
                    self_ref(sub_ptr + mid, sub_cnt - mid, self_ref);
                    return;
                }
                if (sub_ptr[0].t_end > sub_ptr[0].t_begin + 1u) {
                    total_s1_survivors -= h_cnts[0];
                    const uint32_t t_mid = sub_ptr[0].t_begin + (sub_ptr[0].t_end - sub_ptr[0].t_begin) / 2u;
                    QueryGpuItem halves[2] = {sub_ptr[0], sub_ptr[0]};
                    halves[0].t_end = t_mid;
                    halves[1].t_begin = t_mid;
                    self_ref(&halves[0], 1, self_ref);
                    self_ref(&halves[1], 1, self_ref);
                    return;
                }
                h_cnts[2] = kStage2Cap;
            }
            total_s2_survivors += h_cnts[2];
            if (h_cnts[2] == 0) return;

            h_s2_buf.resize(static_cast<size_t>(h_cnts[2]));
            cudaMemcpyAsync(h_s2_buf.data(), ctx.d_s2_pairs, h_cnts[2] * sizeof(PairU32), cudaMemcpyDeviceToHost, ctx.stream);
            cudaStreamSynchronize(ctx.stream);

            if (is_full_all_vs_all) {
                for (const auto& p : h_s2_buf) {
                    const uint32_t u_orig = sorted_orig[sub_ptr[p.q_item].q_sorted];
                    const uint32_t v_orig = sorted_orig[p.t_sorted];
                    local_cands.push_back(GpuQueryTargetPair{orig_to_qi[u_orig], v_orig});
                    local_cands.push_back(GpuQueryTargetPair{orig_to_qi[v_orig], u_orig});
                }
            } else {
                for (const auto& p : h_s2_buf) {
                    const uint32_t qi = sub_ptr[p.q_item].orig_qi;
                    const uint32_t t_orig = sorted_orig[p.t_sorted];
                    local_cands.push_back(GpuQueryTargetPair{qi, t_orig});
                }
            }
        };

        while (true) {
            size_t c_begin = 0;
            size_t grab = 1;
            #pragma omp critical(audit_gpu_chunk_disp)
            {
                c_begin = next_chunk;
                if (c_begin < num_chunks) {
                    const size_t rem = num_chunks - c_begin;
                    grab = (rem > static_cast<size_t>(num_gpus) * 16u) ? 8u : 1u;
                    next_chunk = std::min<size_t>(num_chunks, c_begin + grab);
                    const size_t prev_dec = (c_begin * 10u) / std::max<size_t>(1, num_chunks);
                    const size_t next_dec = (next_chunk * 10u) / std::max<size_t>(1, num_chunks);
                    if (next_dec > prev_dec && num_chunks >= 20u) {
                        std::cout << "  [GpuAllPairsFilter] Progress " << (next_dec * 10u) << "% ("
                                  << next_chunk << "/" << num_chunks << " tiles)...\n" << std::flush;
                    }
                }
            }
            if (c_begin >= num_chunks) break;
            const size_t c_end = std::min<size_t>(num_chunks, c_begin + grab);
            const size_t q0 = c_begin * 256u;
            const size_t q1 = std::min<size_t>(total_qitems, c_end * 256u);
            run_subbatch(all_qitems.data() + q0, q1 - q0, run_subbatch);
        }
    }

    cleanup_devs();

    std::cout << "[GpuAllPairsFilter] Stage-1 LCS23 survivors: " << total_s1_survivors
              << " -> Stage-2 LinearGap(" << score_match << ",-" << score_pen << ") survivors: "
              << total_s2_survivors << " (long_fb=" << long_fallback_cands.size() << ")\n" << std::flush;

    size_t total_out = long_fallback_cands.size();
    for (const auto& v : gpu_out) total_out += v.size();
    out_cands.reserve(total_out);
    out_cands.insert(out_cands.end(), long_fallback_cands.begin(), long_fallback_cands.end());
    for (auto& v : gpu_out) {
        out_cands.insert(out_cands.end(), v.begin(), v.end());
        std::vector<GpuQueryTargetPair>().swap(v);
    }
    return true;
}

}  // namespace yclust::audit
