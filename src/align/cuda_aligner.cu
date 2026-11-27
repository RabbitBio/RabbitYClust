#include "yclust/align/cuda_aligner.hpp"

#ifdef YCLUST_HAS_CUDA

#include "yclust/align/banded_align.hpp"
#include "yclust/align/exact_sw.hpp"
#include "yclust/core/arena.hpp"
#include "yclust/core/profile.hpp"

#include <cuda_runtime.h>
#include <omp.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <stdexcept>
#include <string_view>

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
constexpr uint32_t kMaxGpuBandHalfWidth = 64;             // Supports band_width up to 64 (width 129)
constexpr uint32_t kMaxGpuUnbandedLen = 4096;             // Sequences > 4096 aa in unbanded mode fallback to CPU
constexpr uint32_t kPersistentExactThreads = 8192;        // 8192 concurrent unbanded SW workers per GPU

__constant__ int8_t c_blosum62[24 * 24];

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

// Kernel 1: Band-offset Gotoh Smith-Waterman (`band_width in [1..64]`, ZERO global DP traffic!)
__global__ void kernel_banded_sw(const uint8_t* __restrict__ d_enc,
                                 const uint8_t* __restrict__ d_upper,
                                 const uint64_t* __restrict__ d_offsets,
                                 const uint32_t* __restrict__ d_lengths,
                                 const AlignPairTask* __restrict__ d_tasks,
                                 AlignPairResult* __restrict__ d_results,
                                 size_t num_tasks,
                                 float min_sim,
                                 float min_cov,
                                 uint8_t cov_mode) {
    const size_t idx = static_cast<size_t>(blockIdx.x) * blockDim.x + threadIdx.x;
    if (idx >= num_tasks) return;

    const AlignPairTask task = d_tasks[idx];
    if (task.band_width == 0 || task.band_width > kMaxGpuBandHalfWidth) return;

    const uint32_t qid = task.query_id;
    const uint32_t tid = task.target_id;
    const int32_t qlen = static_cast<int32_t>(d_lengths[qid]);
    const int32_t tlen = static_cast<int32_t>(d_lengths[tid]);

    if (!dev_pass_length_gate(static_cast<uint32_t>(qlen), static_cast<uint32_t>(tlen), min_cov, cov_mode)) {
        d_results[idx] = AlignPairResult{};
        return;
    }

    const int32_t bw = (task.band_width < 8) ? 8 : static_cast<int32_t>(task.band_width);
    const int32_t center_diag = static_cast<int32_t>(task.diag_hint);
    const int32_t W = 2 * bw + 1;

    const uint8_t* q_enc = d_enc + d_offsets[qid];
    const uint8_t* t_enc = d_enc + d_offsets[tid];
    const uint8_t* q_up  = d_upper + d_offsets[qid];
    const uint8_t* t_up  = d_upper + d_offsets[tid];

    const uint32_t min_req_cols = (cov_mode == 1)
                                      ? static_cast<uint32_t>(static_cast<float>(min(qlen, tlen)) * min_cov - 1e-3f)
                                      : static_cast<uint32_t>(static_cast<float>(max(qlen, tlen)) * min_cov - 1e-3f);
    const uint32_t min_req_matches = static_cast<uint32_t>(static_cast<float>(min_req_cols) * min_sim - 1e-3f);

    int32_t H_band[2 * kMaxGpuBandHalfWidth + 1];
    int32_t F_band[2 * kMaxGpuBandHalfWidth + 1];
    GpuCellMeta H_meta[2 * kMaxGpuBandHalfWidth + 1];
    GpuCellMeta F_meta[2 * kMaxGpuBandHalfWidth + 1];

    // Row i = 0 initialization in band coordinates: j = b - center_diag - bw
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
        const uint8_t qe = q_enc[i - 1];
        const uint8_t qu = q_up[i - 1];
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

            // 1. Horizontal gap E from (i, j-1) -> index b-1 on current row i (or implicit j=0 border when j==1)
            if (j == 1 && b == 0) {
                // j-1 == 0 lies just left of band edge b=0: exact border H(i, 0) = 0!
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

            // 2. Vertical gap F from (i-1, j) -> index b+1 on row i-1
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
                    cur_F_meta = F_meta[b + 1];
                }
                cur_F_meta.cols += 1;
            }

            // 3. Diagonal from (i-1, j-1) -> index b on row i-1 (or implicit j-1=0 when j==1)
            int32_t prev_diag_H = H_band[b];
            GpuCellMeta diag_meta = H_meta[b];
            if (prev_diag_H <= kGpuNegInf / 2) {
                prev_diag_H = 0;
                diag_meta = GpuCellMeta{0, 0, static_cast<uint16_t>(i - 1), static_cast<uint16_t>(j - 1)};
            } else if (prev_diag_H == 0) {
                diag_meta = GpuCellMeta{0, 0, static_cast<uint16_t>(i - 1), static_cast<uint16_t>(j - 1)};
            }

            const uint8_t te = t_enc[j - 1];
            const bool exact_eq = (qu == t_up[j - 1]) && (qe < 20);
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

    dev_finalize_result(best_score, best_q_end, best_t_end, best_meta,
                        static_cast<uint32_t>(qlen), static_cast<uint32_t>(tlen),
                        min_sim, min_cov, cov_mode, d_results[idx]);
}

// Kernel 2: Persistent Grid-Stride Exact Unbanded Gotoh Smith-Waterman (`band_width == 0`, tlen <= 4096)
__global__ void kernel_exact_unbanded_sw(const uint8_t* __restrict__ d_enc,
                                         const uint8_t* __restrict__ d_upper,
                                         const uint64_t* __restrict__ d_offsets,
                                         const uint32_t* __restrict__ d_lengths,
                                         const AlignPairTask* __restrict__ d_tasks,
                                         const uint32_t* __restrict__ d_unbanded_indices,
                                         size_t num_unbanded,
                                         int32_t* __restrict__ d_H_pool,
                                         int32_t* __restrict__ d_F_pool,
                                         GpuCellMeta* __restrict__ d_Hm_pool,
                                         GpuCellMeta* __restrict__ d_Fm_pool,
                                         AlignPairResult* __restrict__ d_results,
                                         float min_sim,
                                         float min_cov,
                                         uint8_t cov_mode) {
    const uint32_t worker_id = blockIdx.x * blockDim.x + threadIdx.x;
    const uint32_t total_workers = gridDim.x * blockDim.x;
    if (worker_id >= kPersistentExactThreads) return;

    constexpr size_t kStride = kMaxGpuUnbandedLen + 1;
    int32_t* H = d_H_pool + static_cast<size_t>(worker_id) * kStride;
    int32_t* F = d_F_pool + static_cast<size_t>(worker_id) * kStride;
    GpuCellMeta* H_meta = d_Hm_pool + static_cast<size_t>(worker_id) * kStride;
    GpuCellMeta* F_meta = d_Fm_pool + static_cast<size_t>(worker_id) * kStride;

    constexpr int32_t gap_open = 11;
    constexpr int32_t gap_ext = 1;

    for (size_t u_idx = worker_id; u_idx < num_unbanded; u_idx += total_workers) {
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
        const uint8_t* q_up  = d_upper + d_offsets[qid];
        const uint8_t* t_up  = d_upper + d_offsets[tid];

        const uint32_t min_req_cols = (cov_mode == 1)
                                          ? static_cast<uint32_t>(static_cast<float>(min(qlen, tlen)) * min_cov - 1e-3f)
                                          : static_cast<uint32_t>(static_cast<float>(max(qlen, tlen)) * min_cov - 1e-3f);
        const uint32_t min_req_matches = static_cast<uint32_t>(static_cast<float>(min_req_cols) * min_sim - 1e-3f);

        for (uint32_t j = 0; j <= tlen; ++j) {
            H[j] = 0;
            F[j] = kGpuNegInf;
            H_meta[j] = GpuCellMeta{0, 0, 0, static_cast<uint16_t>(j)};
            F_meta[j] = GpuCellMeta{0, 0, 0, static_cast<uint16_t>(j)};
        }

        int32_t best_score = 0;
        int32_t best_q_end = 0;
        int32_t best_t_end = 0;
        GpuCellMeta best_meta{0, 0, 0, 0};

        for (uint32_t i = 1; i <= qlen; ++i) {
            const uint8_t qe = q_enc[i - 1];
            const uint8_t qu = q_up[i - 1];
            const int8_t* srow = &c_blosum62[static_cast<int>(qe) * 24];

            int32_t prev_H_diag = H[0];
            GpuCellMeta prev_meta_diag = H_meta[0];
            H[0] = 0;
            H_meta[0] = GpuCellMeta{0, 0, static_cast<uint16_t>(i), 0};

            int32_t E = kGpuNegInf;
            GpuCellMeta E_meta{0, 0, static_cast<uint16_t>(i - 1), 0};
            uint32_t row_max_matches = 0;

            for (uint32_t j = 1; j <= tlen; ++j) {
                const int32_t open_E = H[j - 1] - gap_open;
                const int32_t ext_E  = E - gap_ext;
                if (open_E >= ext_E) {
                    E = open_E;
                    E_meta = H_meta[j - 1];
                } else {
                    E = ext_E;
                }
                E_meta.cols += 1;

                const int32_t open_F = H[j] - gap_open;
                const int32_t ext_F  = F[j] - gap_ext;
                if (open_F >= ext_F) {
                    F[j] = open_F;
                    F_meta[j] = H_meta[j];
                } else {
                    F[j] = ext_F;
                }
                F_meta[j].cols += 1;

                const bool exact_eq = (qu == t_up[j - 1]) && (qe < 20);
                const int32_t diag_score = prev_H_diag + static_cast<int32_t>(srow[t_enc[j - 1]]);
                GpuCellMeta diag_meta = prev_meta_diag;
                if (prev_H_diag == 0) {
                    diag_meta = GpuCellMeta{0, 0, static_cast<uint16_t>(i - 1), static_cast<uint16_t>(j - 1)};
                }
                diag_meta.cols += 1;
                if (exact_eq) diag_meta.matches += 1;

                prev_H_diag = H[j];
                prev_meta_diag = H_meta[j];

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
                    best_q_end = static_cast<int32_t>(i);
                    best_t_end = static_cast<int32_t>(j);
                    best_meta = cur_meta;
                }
            }

            if (best_meta.matches < min_req_matches &&
                row_max_matches + (qlen - i) < min_req_matches) {
                break;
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
    uint8_t* d_upper = nullptr;
    uint64_t* d_offsets = nullptr;
    uint32_t* d_lengths = nullptr;

    // Lazily allocated persistent scratch pool for unbanded exact SW
    int32_t* d_H_pool = nullptr;
    int32_t* d_F_pool = nullptr;
    GpuCellMeta* d_Hm_pool = nullptr;
    GpuCellMeta* d_Fm_pool = nullptr;

    AlignPairTask* d_tasks = nullptr;
    AlignPairResult* d_results = nullptr;
    uint32_t* d_unbanded_idx = nullptr;
    size_t task_cap = 0;

    ~GpuContext() {
        cudaSetDevice(device_id);
        if (d_enc) cudaFree(d_enc);
        if (d_upper) cudaFree(d_upper);
        if (d_offsets) cudaFree(d_offsets);
        if (d_lengths) cudaFree(d_lengths);
        if (d_H_pool) cudaFree(d_H_pool);
        if (d_F_pool) cudaFree(d_F_pool);
        if (d_Hm_pool) cudaFree(d_Hm_pool);
        if (d_Fm_pool) cudaFree(d_Fm_pool);
        if (d_tasks) cudaFree(d_tasks);
        if (d_results) cudaFree(d_results);
        if (d_unbanded_idx) cudaFree(d_unbanded_idx);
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
                                   int max_gpus)
    : min_similarity_(min_similarity),
      min_coverage_(min_coverage),
      cov_mode_(cov_mode) {
    const size_t n = static_cast<size_t>(provider.num_sequences());
    const size_t total_aa = static_cast<size_t>(provider.total_residues());

    host_offsets_.resize(n);
    host_lengths_.resize(n);
    host_upper_.resize(total_aa);
    std::vector<uint8_t> host_enc(total_aa);

    uint64_t cur_off = 0;
    for (size_t i = 0; i < n; ++i) {
        host_offsets_[i] = cur_off;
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
                const uint64_t off = host_offsets_[sid];
                const std::string_view sv = views[k];
                for (size_t p = 0; p < sv.size(); ++p) {
                    const unsigned char ch = static_cast<unsigned char>(sv[p]);
                    host_enc[off + p] = mat.ascii_to_idx[ch];
                    host_upper_[off + p] = static_cast<uint8_t>(ch & ~0x20u);
                }
            }
        }
    }

    init_devices(host_enc.data(), host_upper_.data(), host_offsets_.data(),
                 host_lengths_.data(), n, total_aa, max_gpus);
}

CudaBatchAligner::CudaBatchAligner(const std::vector<std::string>& host_seqs,
                                   float min_similarity,
                                   float min_coverage,
                                   CoverageMode cov_mode,
                                   int max_gpus)
    : min_similarity_(min_similarity),
      min_coverage_(min_coverage),
      cov_mode_(cov_mode) {
    const size_t n = host_seqs.size();
    host_offsets_.resize(n);
    host_lengths_.resize(n);
    size_t total_aa = 0;
    for (size_t i = 0; i < n; ++i) {
        host_offsets_[i] = total_aa;
        host_lengths_[i] = static_cast<uint32_t>(host_seqs[i].size());
        total_aa += host_seqs[i].size();
    }

    host_upper_.resize(total_aa);
    std::vector<uint8_t> host_enc(total_aa);
    const auto& mat = blosum62_matrix();

    #pragma omp parallel for schedule(static)
    for (size_t i = 0; i < n; ++i) {
        const uint64_t off = host_offsets_[i];
        const std::string& s = host_seqs[i];
        for (size_t p = 0; p < s.size(); ++p) {
            const unsigned char ch = static_cast<unsigned char>(s[p]);
            host_enc[off + p] = mat.ascii_to_idx[ch];
            host_upper_[off + p] = static_cast<uint8_t>(ch & ~0x20u);
        }
    }

    init_devices(host_enc.data(), host_upper_.data(), host_offsets_.data(),
                 host_lengths_.data(), n, total_aa, max_gpus);
}

void CudaBatchAligner::init_devices(const uint8_t* flat_enc,
                                    const uint8_t* flat_upper,
                                    const uint64_t* offsets,
                                    const uint32_t* lengths,
                                    size_t num_seqs,
                                    size_t total_bytes,
                                    int max_gpus) {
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
    backend_name_ = std::to_string(num_gpus_) + "x " + prop0.name + " (CUDA)";

    gpus_.resize(static_cast<size_t>(num_gpus_));
    #pragma omp parallel for num_threads(num_gpus_)
    for (int g = 0; g < num_gpus_; ++g) {
        YCLUST_CUDA_CHECK(cudaSetDevice(g));
        auto ctx = std::make_unique<GpuContext>();
        ctx->device_id = g;

        YCLUST_CUDA_CHECK(cudaMemcpyToSymbol(c_blosum62, flat_blosum, sizeof(flat_blosum)));

        const size_t alloc_aa = std::max<size_t>(1, total_bytes);
        const size_t alloc_n  = std::max<size_t>(1, num_seqs);

        YCLUST_CUDA_CHECK(cudaMalloc(&ctx->d_enc, alloc_aa));
        YCLUST_CUDA_CHECK(cudaMalloc(&ctx->d_upper, alloc_aa));
        YCLUST_CUDA_CHECK(cudaMalloc(&ctx->d_offsets, alloc_n * sizeof(uint64_t)));
        YCLUST_CUDA_CHECK(cudaMalloc(&ctx->d_lengths, alloc_n * sizeof(uint32_t)));

        if (total_bytes > 0) {
            YCLUST_CUDA_CHECK(cudaMemcpy(ctx->d_enc, flat_enc, total_bytes, cudaMemcpyHostToDevice));
            YCLUST_CUDA_CHECK(cudaMemcpy(ctx->d_upper, flat_upper, total_bytes, cudaMemcpyHostToDevice));
        }
        if (num_seqs > 0) {
            YCLUST_CUDA_CHECK(cudaMemcpy(ctx->d_offsets, offsets, num_seqs * sizeof(uint64_t), cudaMemcpyHostToDevice));
            YCLUST_CUDA_CHECK(cudaMemcpy(ctx->d_lengths, lengths, num_seqs * sizeof(uint32_t), cudaMemcpyHostToDevice));
        }
        gpus_[static_cast<size_t>(g)] = std::move(ctx);
    }
}

void CudaBatchAligner::align_batch(const AlignPairTask* tasks,
                                   AlignPairResult* results,
                                   size_t count) {
    if (count == 0) return;

    const int active_gpus = (count < 4096) ? 1 : num_gpus_;
    std::vector<size_t> cpu_fallback_indices;

    #pragma omp parallel num_threads(active_gpus)
    {
        const int g = omp_get_thread_num();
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
                ctx.task_cap = std::max<size_t>(chunk_n, 65536);
                YCLUST_CUDA_CHECK(cudaMalloc(&ctx.d_tasks, ctx.task_cap * sizeof(AlignPairTask)));
                YCLUST_CUDA_CHECK(cudaMalloc(&ctx.d_results, ctx.task_cap * sizeof(AlignPairResult)));
                YCLUST_CUDA_CHECK(cudaMalloc(&ctx.d_unbanded_idx, ctx.task_cap * sizeof(uint32_t)));
            }

            std::vector<uint32_t> unbanded_local;
            std::vector<size_t> local_cpu_fallbacks;
            bool has_banded = false;

            for (size_t k = 0; k < chunk_n; ++k) {
                const AlignPairTask& t = tasks[chunk_begin + k];
                const uint32_t tlen = host_lengths_[t.target_id];
                if (t.band_width == 0) {
                    if (tlen <= kMaxGpuUnbandedLen) {
                        unbanded_local.push_back(static_cast<uint32_t>(k));
                    } else {
                        local_cpu_fallbacks.push_back(chunk_begin + k);
                    }
                } else if (t.band_width <= kMaxGpuBandHalfWidth) {
                    has_banded = true;
                } else {
                    local_cpu_fallbacks.push_back(chunk_begin + k);
                }
            }

            YCLUST_CUDA_CHECK(cudaMemcpy(
                ctx.d_tasks, tasks + chunk_begin, chunk_n * sizeof(AlignPairTask), cudaMemcpyHostToDevice));

            const uint8_t cmode = static_cast<uint8_t>(cov_mode_);
            if (has_banded) {
                const uint32_t threads = 128;
                const uint32_t blocks = static_cast<uint32_t>((chunk_n + threads - 1) / threads);
                kernel_banded_sw<<<blocks, threads>>>(
                    ctx.d_enc, ctx.d_upper, ctx.d_offsets, ctx.d_lengths,
                    ctx.d_tasks, ctx.d_results, chunk_n,
                    min_similarity_, min_coverage_, cmode);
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
                YCLUST_CUDA_CHECK(cudaMemcpy(
                    ctx.d_unbanded_idx, unbanded_local.data(),
                    unbanded_local.size() * sizeof(uint32_t), cudaMemcpyHostToDevice));

                const uint32_t threads = 128;
                const uint32_t blocks = kPersistentExactThreads / threads;
                kernel_exact_unbanded_sw<<<blocks, threads>>>(
                    ctx.d_enc, ctx.d_upper, ctx.d_offsets, ctx.d_lengths,
                    ctx.d_tasks, ctx.d_unbanded_idx, unbanded_local.size(),
                    ctx.d_H_pool, ctx.d_F_pool, ctx.d_Hm_pool, ctx.d_Fm_pool,
                    ctx.d_results, min_similarity_, min_coverage_, cmode);
                YCLUST_CUDA_CHECK(cudaGetLastError());
            }

            YCLUST_CUDA_CHECK(cudaDeviceSynchronize());
            YCLUST_CUDA_CHECK(cudaMemcpy(
                results + chunk_begin, ctx.d_results, chunk_n * sizeof(AlignPairResult), cudaMemcpyDeviceToHost));

            if (!local_cpu_fallbacks.empty()) {
                #pragma omp critical
                {
                    cpu_fallback_indices.insert(
                        cpu_fallback_indices.end(), local_cpu_fallbacks.begin(), local_cpu_fallbacks.end());
                }
            }
        }
    }

    // Handle any rare >4096-aa unbanded tasks on CPU OpenMP
    if (!cpu_fallback_indices.empty()) {
        #pragma omp parallel
        {
            ScratchArena arena(8ULL * 1024 * 1024);
            #pragma omp for schedule(dynamic, 1)
            for (size_t idx = 0; idx < cpu_fallback_indices.size(); ++idx) {
                const size_t k = cpu_fallback_indices[idx];
                const AlignPairTask& t = tasks[k];
                const std::string_view qv(
                    reinterpret_cast<const char*>(host_upper_.data() + host_offsets_[t.query_id]),
                    host_lengths_[t.query_id]);
                const std::string_view tv(
                    reinterpret_cast<const char*>(host_upper_.data() + host_offsets_[t.target_id]),
                    host_lengths_[t.target_id]);
                if (t.band_width == 0) {
                    results[k] = align::exact_smith_waterman(
                        qv, tv, min_similarity_, min_coverage_, cov_mode_, arena);
                } else {
                    results[k] = align::banded_smith_waterman(
                        qv, tv, t.diag_hint, t.band_width,
                        min_similarity_, min_coverage_, cov_mode_, arena);
                }
            }
        }
    }
}

}  // namespace yclust

#endif  // YCLUST_HAS_CUDA
