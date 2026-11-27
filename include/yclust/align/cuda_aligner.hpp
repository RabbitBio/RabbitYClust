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
                     int max_gpus = 0);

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

    void align_batch(const AlignPairTask* tasks,
                     AlignPairResult* results,
                     size_t count) override;

    static int available_gpu_count() noexcept;

private:
    struct GpuContext;
    void init_devices(const uint8_t* flat_enc,
                      const uint8_t* flat_upper,
                      const uint64_t* offsets,
                      const uint32_t* lengths,
                      size_t num_seqs,
                      size_t total_bytes,
                      int max_gpus);

    float min_similarity_ = 0.90f;
    float min_coverage_ = 0.80f;
    CoverageMode cov_mode_ = CoverageMode::Bidirectional;
    int num_gpus_ = 0;
    std::string backend_name_;

    // Host fallback view for ultra-long sequences (> kMaxGpuUnbandedLen in unbanded mode)
    std::vector<uint8_t> host_upper_;
    std::vector<uint64_t> host_offsets_;
    std::vector<uint32_t> host_lengths_;

    std::vector<std::unique_ptr<GpuContext>> gpus_;
};

#endif  // YCLUST_HAS_CUDA

}  // namespace yclust
