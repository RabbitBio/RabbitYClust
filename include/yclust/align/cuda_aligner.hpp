#pragma once

#include "yclust/align/batch_aligner.hpp"
#include "yclust/core/types.hpp"
#include "yclust/store/seq_provider.hpp"

#include <cstddef>
#include <cstdint>
#include <memory>
#include <string>
#include <vector>

namespace yclust {

#ifdef YCLUST_HAS_CUDA

// Multi-GPU VRAM-resident affine-gap BLOSUM62 Smith-Waterman batch aligner.
// Supports both:
// - Narrow-band alignment (`task.band_width > 0`) in register/L1 band-offset coordinates (O(W) memory)
// - Exact unbanded Smith-Waterman (`task.band_width == 0`) via persistent grid-stride VRAM scratch pools
// Automatically shards batches across all visible NVIDIA GPUs (e.g., 4 x RTX A5000).
class CudaBatchAligner final : public IBatchAligner {
public:
    CudaBatchAligner(const SeqProvider& provider,
                     float min_similarity,
                     float min_coverage,
                     CoverageMode cov_mode,
                     int max_gpus = 0,
                     bool force_streaming = false);

    CudaBatchAligner(const std::vector<std::string>& host_seqs,
                     float min_similarity,
                     float min_coverage,
                     CoverageMode cov_mode,
                     int max_gpus = 0);

    ~CudaBatchAligner() override;

    CudaBatchAligner(const CudaBatchAligner&) = delete;
    CudaBatchAligner& operator=(const CudaBatchAligner&) = delete;

    AlignerBackendKind backend_kind() const noexcept override { return AlignerBackendKind::CudaGpu; }
    const char* backend_name() const noexcept override { return backend_name_.c_str(); }
    int num_gpus() const noexcept { return num_gpus_; }
    bool is_streaming() const noexcept { return streaming_mode_; }

    // Update alignment thresholds between cascade stages without re-uploading VRAM resident buffers!
    void set_criteria(float min_similarity, float min_coverage, CoverageMode cov_mode) noexcept {
        min_similarity_ = min_similarity;
        min_coverage_ = min_coverage;
        cov_mode_ = cov_mode;
    }

    // Configure helper CPU thread cap for streaming sequence unpack / ultra-long fallbacks (0 = auto).
    // Setting a small cap (e.g., 8) enables lock-free CPU/GPU double-buffering without OpenMP contention!
    void set_host_helper_threads(int threads) noexcept {
        host_helper_threads_ = threads;
    }

    // Control whether Stage A must preserve exact aligned spans for non-passing pairs:
    // 0 = None (`FinalCluster`, `BoundaryCheck`, LSH w/o `root_neg_cache`),
    // 1 = RootNegOnly (LSH w/ `root_neg_cache != nullptr`),
    // 2 = SlideRetry (`SlideConsolidate` `< 0.80` wide-band retry).
    void set_fail_span_mode(uint8_t mode) noexcept {
        fail_span_mode_ = mode;
    }

    void align_batch(const AlignPairTask* tasks,
                     AlignPairResult* results,
                     size_t count) override;

    static int available_gpu_count() noexcept;

private:
    struct GpuContext;
    void init_devices(const uint8_t* flat_enc,
                      const uint64_t* offsets,
                      const uint32_t* lengths,
                      size_t num_seqs,
                      size_t total_bytes,
                      int max_gpus,
                      bool streaming);
    void align_batch_streaming(const AlignPairTask* tasks,
                               AlignPairResult* results,
                               size_t count);

    const SeqProvider* provider_ = nullptr;
    bool streaming_mode_ = false;
    uint8_t fail_span_mode_ = 2;
    float min_similarity_ = 0.90f;
    float min_coverage_ = 0.80f;
    CoverageMode cov_mode_ = CoverageMode::Bidirectional;
    int num_gpus_ = 0;
    int host_helper_threads_ = 0;
    size_t max_resident_vram_bytes_ = 12ULL * 1024 * 1024 * 1024;
    std::string backend_name_;

    // Host fallback buffers for Resident Mode when `provider_ == nullptr` (`std::vector<std::string>` ctor)
    std::vector<std::string> fallback_host_seqs_;
    std::vector<uint32_t> host_lengths_;

    std::vector<std::unique_ptr<GpuContext>> gpus_;
};

#endif  // YCLUST_HAS_CUDA

}  // namespace yclust
