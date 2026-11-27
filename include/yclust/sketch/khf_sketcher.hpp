#pragma once

#include "yclust/core/profile.hpp"
#include "yclust/sketch/kmer_blacklist.hpp"
#include "yclust/store/seq_provider.hpp"
#include "yclust/store/sketch_store.hpp"

#include <cstddef>
#include <cstdint>
#include <string>
#include <string_view>
#include <vector>

namespace yclust {

struct SketchBuildOptions {
    uint32_t min_seq_len = 11;
    uint32_t num_hashes_override = 0;  // 0 = use profile.num_hashes
    size_t threads = 16;
    uint64_t seed = 0x9e3779b97f4a7c15ULL;
    const KmerBlacklist* blacklist = nullptr;
    bool show_progress = false;
    std::string progress_label = "Sketch";
};

struct SketchBuildStats {
    uint64_t total_sequences = 0;
    uint64_t valid_sketched_sequences = 0;
    uint64_t skipped_short_sequences = 0;
    double elapsed_seconds = 0.0;
};

// Zero-allocation, lock-free chunked AVX-512 + BMI2 PEXT KHF MinHash Sketcher.
class KHFSketcher {
public:
    static constexpr uint32_t kMaxHashes = 64;

    explicit KHFSketcher(const SimilarityProfile& profile,
                         const SketchBuildOptions& opts = {});

    uint32_t num_hashes() const noexcept { return num_hashes_; }

    // Sketch a single sequence into `out_packed[0..num_hashes_-1]` with ZERO heap allocations!
    // Returns true if at least one valid seed was hashed.
    bool sketch_sequence(std::string_view seq, PackedSketch* out_packed) const noexcept;

    // Build full columnar SketchMatrix directly from a RabbitAAStore-backed SeqProvider in parallel.
    // Writes directly to final sequence slots `[begin_id, end_id)` with ZERO mutex contention and
    // ZERO post-pass reordering!
    SketchBuildStats build_all(const SeqProvider& provider, SketchMatrix& out_matrix) const;

private:
    SimilarityProfile profile_;
    SketchBuildOptions opts_;
    uint32_t num_hashes_ = 16;
    uint32_t num_blocks8_ = 2;
    alignas(64) uint64_t lane_seeds_[kMaxHashes] = {};
};

}  // namespace yclust
