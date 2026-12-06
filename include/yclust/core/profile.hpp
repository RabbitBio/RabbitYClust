#pragma once

#include "yclust/core/simd.hpp"
#include "yclust/core/types.hpp"

#include <cstdint>
#include <vector>

namespace yclust {

inline constexpr uint8_t kInvalidResidue = 0xFFu;

// Standard BLOSUM62 24x24 substitution matrix indexed by canonical 0..23 amino acid code
// Order: A R N D C Q E G H I L K M F P S T W Y V B Z X *
struct SubstitutionMatrix {
    alignas(64) int8_t score[24][24];
    alignas(64) uint8_t ascii_to_idx[256];
    int8_t gap_open = 11;    // Standard BLAST/MMseqs2 BLOSUM62 affine gap: -11 to open first gap (-10-1)
    int8_t gap_extend = 1;   // -1 per gap extension
};

const SubstitutionMatrix& blosum62_matrix() noexcept;

// Table-driven parameterization unifying all similarity thresholds s in [0.50, 0.99]
// under ONE single algorithmic & SIMD codebase!
struct SimilarityProfile {
    float similarity = 0.90f;
    float coverage = 0.80f;
    CoverageMode cov_mode = CoverageMode::Bidirectional;
    ClusterMode cluster_mode = ClusterMode::SetCover;

    // Alphabet lookup: ASCII char -> 0..(alphabet_size-1), or kInvalidResidue (skips X/B/Z/J/U/O)
    alignas(64) uint8_t alphabet_lut[256] = {};
    uint8_t alphabet_size = 20;

    // Seed configuration (supports up to 8 complementary spaced seeds across 8-lane AVX-512 blocks!)
    uint8_t seed_span = 9;
    uint8_t seed_weight = 9;
    uint8_t num_seed_patterns = 1;
    uint16_t seed_pattern_bits = 0x01FFu;
    simd::SeedExtractPlan seed_plan{};
    simd::SeedExtractPlan block_seed_plans[8] = {};

    // Streaming LSH parameters (num_hashes is always a multiple of 8 for AVX-512 block8 alignment)
    uint32_t num_hashes = 16;
    uint32_t hashes_per_band = 1;
    float early_stop_merge_ratio = 1.0e-4f;

    // Edge validation & narrow-band alignment parameters
    float max_indel_ratio = 0.12f;
    uint16_t band_width = 16;
    float ungapped_accept_identity = 0.92f;   // Fast-path accept threshold on anchor diagonal
    int16_t ungapped_reject_blosum_per_100aa = 40;  // Fast-path reject score threshold
    bool fast_mode = false;                   // Opt-in O(L) zero-DP ungapped + 1-shift splice mode (--fast)

    // Whether top-level pipeline runs a fast 0.92 micro-core condensation pre-pass first
    bool enable_micro_core_prepass = false;
    float micro_core_similarity = 0.92f;
    float micro_core_coverage = 0.95f;

    // Compile optimal profile automatically from user-requested similarity & coverage
    static SimilarityProfile from_similarity(float similarity,
                                             float coverage = 0.80f,
                                             CoverageMode mode = CoverageMode::Bidirectional,
                                             ClusterMode cl_mode = ClusterMode::SetCover);

    // Optional experimental override for k-mer / spaced-seed weight (5..14 for 12/15-AA, 5..12 for 20-AA)
    // and alphabet size (12, 15, 20)
    void apply_seed_override(uint8_t weight_override, uint8_t alphabet_override = 0);

    // Closed-form dataset-adaptive seed weight & coarse-to-fine multi-weight schedule configurator
    // driven by measured dataset Renyi collision entropy H2 = -log2(sum p_c^2) and active sequence count N.
    void configure_adaptive_schedule(uint64_t active_sequences,
                                     double dataset_renyi_h2,
                                     bool has_length_keying = true);
};

}  // namespace yclust
