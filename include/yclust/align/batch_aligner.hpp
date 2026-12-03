#pragma once

#include "yclust/core/types.hpp"

#include <cstddef>
#include <cstdint>

namespace yclust {

// Compact gapped-alignment request between two distinct candidate roots (`12B` for 32-bit IDs, `24B` for 64-bit IDs).
// Designed so CPU only sends integer tuples (never ASCII strings!) to VRAM-resident GPU kernels
// or multi-threaded AVX-512 worker pools.
template <typename IdT = LocalSeqId>
struct AlignPairTaskT {
    IdT query_id = invalid_seq_id<IdT>();
    IdT target_id = invalid_seq_id<IdT>();
    int16_t diag_hint = 0;       // Anchor diagonal pos_query - pos_target
    uint16_t band_width = 16;    // Half-bandwidth around diag_hint (0 = unbanded full local SW)
};

using AlignPairTask = AlignPairTaskT<LocalSeqId>;
using AlignPairTask64 = AlignPairTaskT<SeqId64>;

static_assert(sizeof(AlignPairTask) == 12, "AlignPairTask must remain compact 12 bytes");

struct AlignPairResult {
    float identity = 0.0f;       // Exact matched residues / alignment length (or shorter length)
    int32_t score = 0;           // Alignment score (BLOSUM62 affine-gap or -edit_distance)
    uint16_t matches = 0;
    uint16_t aligned_cols = 0;
    uint16_t q_aligned_span = 0;
    uint16_t t_aligned_span = 0;
    bool passed = false;
    bool escalated = false;      // True if already evaluated with wide band (`bw >= 96`)
};

enum class AlignerBackendKind : uint8_t {
    CpuSimd = 0,
    CudaGpu = 1
};

// Pluggable heterogeneous batch alignment interface (CPU AVX-512 & CUDA 5-bit VRAM backends)
class IBatchAligner {
public:
    virtual ~IBatchAligner() = default;

    virtual AlignerBackendKind backend_kind() const noexcept = 0;
    virtual const char* backend_name() const noexcept = 0;

    // Execute a deduplicated batch of gapped alignments asynchronously/in-parallel.
    virtual void align_batch(const AlignPairTask* tasks,
                             AlignPairResult* results,
                             size_t count) = 0;
};

}  // namespace yclust
