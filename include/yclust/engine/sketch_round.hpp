#pragma once

#include "yclust/core/profile.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>

namespace yclust {

// One logical LSH round, independent of physical partitioning and shard size.
// Use the rounded KHF column count and the GLOBAL number of active sequences.
struct SketchRoundKey {
    uint32_t col0 = 0;
    bool use_length = false;

    SketchRoundKey() = default;
    SketchRoundKey(const SimilarityProfile& profile, uint64_t active, uint32_t columns,
                   uint32_t band, uint32_t round, bool streamed, bool keying) noexcept {
        const uint32_t blocks = columns / 8u;
        const bool interleave = !streamed && band == 1 && blocks >= 2 && columns % 8u == 0;
        col0 = interleave ? (round % blocks) * 8u + round / blocks : round * band;
        paired_ = band >= 2;
        use_length = keying && profile.cov_mode != CoverageMode::TargetShort && profile.coverage >= 0.50f;
        use_position_ = use_length && profile.coverage >= 0.75f && active >= 250000 && band == 1;
        if (!use_length) return;
        const uint32_t shift = streamed ? round / 8u :
            (interleave && profile.num_seed_patterns > 1 ? round / blocks : 0u);
        const uint32_t phase = (round + shift) & 3u;
        const double half = -std::log(static_cast<double>(profile.coverage));
        width_ = 2.0 * half;
        origin_ = (phase & 1u) ? half : 0.0;
        pos_phase_ = phase >> 1u;
    }

    uint64_t key(PackedSketch first, PackedSketch second, uint32_t length) const noexcept {
        if (first.empty() || (paired_ && second.empty())) return UINT64_MAX;
        const double log_length = use_length ? std::log(static_cast<double>(std::max(1u, length))) : 0.0;
        return key_with_log(first, second, length, log_length);
    }

    // Row streaming can amortize one logarithm across all eight lanes.
    uint64_t key_with_log(PackedSketch first, PackedSketch second, uint32_t length,
                          double log_length) const noexcept {
        if (first.empty() || (paired_ && second.empty())) return UINT64_MAX;
        uint64_t hash = first.hash48();
        // The reference band stride can exceed two, but only the first pair is mixed.
        if (paired_) hash = simd::murmur3_fmix64(hash, second.hash48()) >> 16;
        if (!use_length) return hash;
        // At exact coverage the log-bin width is zero. Use one length bin
        // instead of converting an infinite floating-point quotient to an ID.
        const uint64_t bin = width_ > 0 ? static_cast<uint64_t>((log_length + origin_) / width_) : 0;
        uint64_t tag = bin + 1;
        if (use_position_ && first.has_exact_pos()) {
            const uint32_t q = std::min(3u, (uint32_t(first.pos16()) * 4u) / std::max(1u, length));
            tag = (tag << 3u) | ((q + pos_phase_) >> 1u);
        }
        return simd::murmur3_fmix64(hash, tag * 0x9E3779B97F4A7C15ULL) >> 16;
    }

private:
    bool paired_ = false;
    bool use_position_ = false;
    double width_ = 0, origin_ = 0;
    uint32_t pos_phase_ = 0;
};

}  // namespace yclust
