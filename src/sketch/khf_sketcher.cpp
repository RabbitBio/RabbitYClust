#include "yclust/sketch/khf_sketcher.hpp"
#include "yclust/core/progress.hpp"

#include <omp.h>

#include <algorithm>
#include <atomic>
#include <chrono>
#include <stdexcept>

namespace yclust {

namespace {

// Count distinct residue classes inside the lowest `span` `slot_bits`-bit slots of `rolling_window`.
// Rejects homopolymers (AAAA), dinucleotide/dipeptide repeats (NNNNKNNN, IIIIVVVV), and 3-class
// collagen/mucin repeats (GPPGPP) in ~2 ns using pure register bitmask ops!
inline int count_distinct_window_classes(uint64_t rolling_window,
                                         uint8_t span,
                                         uint8_t slot_bits) noexcept {
    const uint32_t slot_mask = (slot_bits == 4u) ? 0xFu : 0x1Fu;
    uint32_t mask = 0;
    for (uint8_t s = 0; s < span; ++s) {
        mask |= (1u << ((rolling_window >> (s * slot_bits)) & slot_mask));
    }
    return __builtin_popcount(mask);
}

}  // namespace

KHFSketcher::KHFSketcher(const SimilarityProfile& profile,
                         const SketchBuildOptions& opts)
    : profile_(profile), opts_(opts) {
    const uint32_t raw_m = (opts_.num_hashes_override > 0)
                               ? opts_.num_hashes_override
                               : profile_.num_hashes;
    // Round up to a multiple of 8 (capped at kMaxHashes=64) so AVX-512 processes 8 lanes per block
    num_blocks8_ = std::clamp<uint32_t>((raw_m + 7u) / 8u, 1u, kMaxHashes / 8u);
    num_hashes_ = num_blocks8_ * 8u;

    // Deterministically generate independent 64-bit lane seeds via SplitMix64
    uint64_t state = opts_.seed;
    for (uint32_t i = 0; i < num_hashes_; ++i) {
        state += 0x9e3779b97f4a7c15ULL;
        uint64_t z = state;
        z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
        z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
        lane_seeds_[i] = z ^ (z >> 31);
    }
}

bool KHFSketcher::sketch_sequence(std::string_view seq, PackedSketch* out_packed) const noexcept {
    if (seq.size() < opts_.min_seq_len || seq.size() < profile_.seed_span) {
        for (uint32_t c = 0; c < num_hashes_; ++c) {
            out_packed[c] = PackedSketch{};
        }
        return false;
    }

    alignas(64) uint64_t min_lanes[kMaxHashes];
    for (uint32_t c = 0; c < num_hashes_; ++c) {
        min_lanes[c] = PackedSketch::kEmptyRaw;
    }

    const uint8_t* lut = profile_.alphabet_lut;
    const uint8_t span = profile_.seed_span;
    const auto& seed_plan = profile_.seed_plan;
    const uint8_t slot_bits = seed_plan.bits_per_slot;
    const KmerBlacklist* bl = (opts_.blacklist && !opts_.blacklist->empty()) ? opts_.blacklist : nullptr;

    uint64_t rolling_window = 0;
    uint32_t valid_run = 0;
    bool any_valid_seed = false;

    const size_t len = seq.size();
    const char* data = seq.data();

    const bool single_pattern = (profile_.num_seed_patterns <= 1);
    const int min_distinct_classes = (span >= 8) ? 4 : 3;

    alignas(64) uint64_t fallback_lanes[kMaxHashes];
    for (uint32_t c = 0; c < num_hashes_; ++c) {
        fallback_lanes[c] = PackedSketch::kEmptyRaw;
    }
    bool any_fallback_seed = false;

    // Template-like split on `bl != nullptr` and `single_pattern` avoids inner-loop branches!
    if (!bl && single_pattern) {
        for (size_t i = 0; i < len; ++i) {
            const uint8_t code = lut[static_cast<unsigned char>(data[i])];
            if (__builtin_expect(code == kInvalidResidue, 0)) {
                valid_run = 0;
                rolling_window = 0;
                continue;
            }
            rolling_window = (rolling_window << slot_bits) | code;
            ++valid_run;
            if (valid_run >= span) {
                const int distinct = count_distinct_window_classes(rolling_window, span, slot_bits);
                const size_t start_pos = i + 1 - span;
                const uint16_t pos16 = (start_pos >= PackedSketch::kPosOverflow)
                                           ? PackedSketch::kPosOverflow
                                           : static_cast<uint16_t>(start_pos);
                const uint64_t seed_code = simd::extract_seed_code(rolling_window, seed_plan);
                if (distinct >= min_distinct_classes) {
                    for (uint32_t b = 0; b < num_blocks8_; ++b) {
                        simd::update_minhash_block8(
                            seed_code, pos16, lane_seeds_ + (b * 8), min_lanes + (b * 8));
                    }
                    any_valid_seed = true;
                } else if (!any_valid_seed && distinct >= 2) {
                    // Preserve fallback only for non-homopolymer biased peptides that lack >=4-class windows
                    for (uint32_t b = 0; b < num_blocks8_; ++b) {
                        simd::update_minhash_block8(
                            seed_code, pos16, lane_seeds_ + (b * 8), fallback_lanes + (b * 8));
                    }
                    any_fallback_seed = true;
                }
            }
        }
    } else {
        for (size_t i = 0; i < len; ++i) {
            const uint8_t code = lut[static_cast<unsigned char>(data[i])];
            if (__builtin_expect(code == kInvalidResidue, 0)) {
                valid_run = 0;
                rolling_window = 0;
                continue;
            }
            rolling_window = (rolling_window << slot_bits) | code;
            ++valid_run;
            if (valid_run >= span) {
                if (bl) {
                    const uint64_t bl_code = simd::extract_seed_code(rolling_window, seed_plan);
                    if (bl->contains(bl_code)) continue;
                }
                const int distinct = count_distinct_window_classes(rolling_window, span, slot_bits);
                const size_t start_pos = i + 1 - span;
                const uint16_t pos16 = (start_pos >= PackedSketch::kPosOverflow)
                                           ? PackedSketch::kPosOverflow
                                           : static_cast<uint16_t>(start_pos);
                if (distinct >= min_distinct_classes) {
                    for (uint32_t b = 0; b < num_blocks8_; ++b) {
                        const uint64_t seed_code = simd::extract_seed_code(
                            rolling_window, profile_.block_seed_plans[b & 7u]);
                        simd::update_minhash_block8(
                            seed_code, pos16, lane_seeds_ + (b * 8), min_lanes + (b * 8));
                    }
                    any_valid_seed = true;
                } else if (!any_valid_seed && distinct >= 2) {
                    for (uint32_t b = 0; b < num_blocks8_; ++b) {
                        const uint64_t seed_code = simd::extract_seed_code(
                            rolling_window, profile_.block_seed_plans[b & 7u]);
                        simd::update_minhash_block8(
                            seed_code, pos16, lane_seeds_ + (b * 8), fallback_lanes + (b * 8));
                    }
                    any_fallback_seed = true;
                }
            }
        }
    }

    if (!any_valid_seed && any_fallback_seed) {
        for (uint32_t c = 0; c < num_hashes_; ++c) {
            out_packed[c] = PackedSketch(fallback_lanes[c]);
        }
        return true;
    }

    for (uint32_t c = 0; c < num_hashes_; ++c) {
        out_packed[c] = PackedSketch(min_lanes[c]);
    }
    return any_valid_seed;
}

bool KHFSketcher::sketch_sequence_block8(std::string_view seq,
                                         uint32_t block_idx,
                                         PackedSketch* out_packed8) const noexcept {
    if (block_idx >= num_blocks8_ || seq.size() < opts_.min_seq_len || seq.size() < profile_.seed_span) {
        for (uint32_t l = 0; l < 8u; ++l) {
            out_packed8[l] = PackedSketch{};
        }
        return false;
    }

    alignas(64) uint64_t min_lanes8[8];
    alignas(64) uint64_t fb_lanes8[8];
    for (uint32_t l = 0; l < 8u; ++l) {
        min_lanes8[l] = PackedSketch::kEmptyRaw;
        fb_lanes8[l]  = PackedSketch::kEmptyRaw;
    }

    const uint8_t* lut = profile_.alphabet_lut;
    const uint8_t span = profile_.seed_span;
    const auto& seed_plan = profile_.seed_plan;
    const uint8_t slot_bits = seed_plan.bits_per_slot;
    const KmerBlacklist* bl = (opts_.blacklist && !opts_.blacklist->empty()) ? opts_.blacklist : nullptr;
    const uint64_t* block_seeds = lane_seeds_ + (block_idx * 8u);

    uint64_t rolling_window = 0;
    uint32_t valid_run = 0;
    bool any_valid_seed = false;
    bool any_fallback_seed = false;

    const size_t len = seq.size();
    const char* data = seq.data();
    const bool single_pattern = (profile_.num_seed_patterns <= 1);
    const int min_distinct_classes = (span >= 8) ? 4 : 3;

    if (!bl && single_pattern) {
        for (size_t i = 0; i < len; ++i) {
            const uint8_t code = lut[static_cast<unsigned char>(data[i])];
            if (__builtin_expect(code == kInvalidResidue, 0)) {
                valid_run = 0;
                rolling_window = 0;
                continue;
            }
            rolling_window = (rolling_window << slot_bits) | code;
            ++valid_run;
            if (valid_run >= span) {
                const int distinct = count_distinct_window_classes(rolling_window, span, slot_bits);
                const size_t start_pos = i + 1 - span;
                const uint16_t pos16 = (start_pos >= PackedSketch::kPosOverflow)
                                           ? PackedSketch::kPosOverflow
                                           : static_cast<uint16_t>(start_pos);
                const uint64_t seed_code = simd::extract_seed_code(rolling_window, seed_plan);
                if (distinct >= min_distinct_classes) {
                    simd::update_minhash_block8(seed_code, pos16, block_seeds, min_lanes8);
                    any_valid_seed = true;
                } else if (!any_valid_seed && distinct >= 2) {
                    simd::update_minhash_block8(seed_code, pos16, block_seeds, fb_lanes8);
                    any_fallback_seed = true;
                }
            }
        }
    } else {
        alignas(64) uint64_t codes8[8];
        for (size_t i = 0; i < len; ++i) {
            const uint8_t code = lut[static_cast<unsigned char>(data[i])];
            if (__builtin_expect(code == kInvalidResidue, 0)) {
                valid_run = 0;
                rolling_window = 0;
                continue;
            }
            rolling_window = (rolling_window << slot_bits) | code;
            ++valid_run;
            if (valid_run >= span) {
                if (bl) {
                    const uint64_t bl_code = simd::extract_seed_code(rolling_window, seed_plan);
                    if (bl->contains(bl_code)) continue;
                }
                const int distinct = count_distinct_window_classes(rolling_window, span, slot_bits);
                const size_t start_pos = i + 1 - span;
                const uint16_t pos16 = (start_pos >= PackedSketch::kPosOverflow)
                                           ? PackedSketch::kPosOverflow
                                           : static_cast<uint16_t>(start_pos);
                if (distinct >= min_distinct_classes || (!any_valid_seed && distinct >= 2)) {
                    if (profile_.num_seed_patterns == 2) {
                        const uint64_t c0 = simd::extract_seed_code(rolling_window, profile_.block_seed_plans[0]);
                        const uint64_t c1 = simd::extract_seed_code(rolling_window, profile_.block_seed_plans[1]);
                        codes8[0] = c0; codes8[1] = c1; codes8[2] = c0; codes8[3] = c1;
                        codes8[4] = c0; codes8[5] = c1; codes8[6] = c0; codes8[7] = c1;
                    } else {
                        for (uint32_t l = 0; l < 8u; ++l) {
                            codes8[l] = simd::extract_seed_code(rolling_window, profile_.block_seed_plans[l]);
                        }
                    }
                    if (distinct >= min_distinct_classes) {
                        simd::update_minhash_multi8(codes8, pos16, block_seeds, min_lanes8);
                        any_valid_seed = true;
                    } else {
                        simd::update_minhash_multi8(codes8, pos16, block_seeds, fb_lanes8);
                        any_fallback_seed = true;
                    }
                }
            }
        }
    }

    const uint64_t* src8 = (!any_valid_seed && any_fallback_seed) ? fb_lanes8 : min_lanes8;
    for (uint32_t l = 0; l < 8u; ++l) {
        out_packed8[l] = PackedSketch(src8[l]);
    }
    return any_valid_seed || any_fallback_seed;
}

SketchBuildStats KHFSketcher::build_all(const SeqProvider& provider,
                                        SketchMatrix& out_matrix) const {
    const auto t0 = std::chrono::steady_clock::now();
    const uint64_t total_n = provider.num_sequences();

    out_matrix.allocate(num_hashes_, total_n);
    out_matrix.header.min_seq_len = opts_.min_seq_len;
    out_matrix.header.alphabet_size = profile_.alphabet_size;
    out_matrix.header.seed_span = profile_.seed_span;
    out_matrix.header.seed_weight = profile_.seed_weight;
    out_matrix.header.target_similarity = profile_.similarity;
    out_matrix.header.target_coverage = profile_.coverage;

    if (total_n == 0) {
        return SketchBuildStats{};
    }

    // 8192 sequences per chunk = 64 KiB per column (exact multiple of 64B cache lines -> ZERO false sharing!)
    constexpr uint64_t kChunkSize = 8192;
    const uint64_t num_chunks = (total_n + kChunkSize - 1) / kChunkSize;
    const int nthreads = static_cast<int>(std::max<size_t>(1, opts_.threads));

    uint64_t valid_cnt = 0;
    uint64_t short_cnt = 0;
    ProgressBar pbar(opts_.progress_label, total_n, opts_.show_progress);

    #pragma omp parallel num_threads(nthreads) reduction(+:valid_cnt, short_cnt)
    {
        alignas(64) PackedSketch local_sk[kMaxHashes];

        #pragma omp for schedule(dynamic, 1)
        for (uint64_t chunk_idx = 0; chunk_idx < num_chunks; ++chunk_idx) {
            const LocalSeqId begin_id = static_cast<LocalSeqId>(chunk_idx * kChunkSize);
            const LocalSeqId end_id = static_cast<LocalSeqId>(
                std::min<uint64_t>(total_n, (chunk_idx + 1) * kChunkSize));

            // Lock-free sequential block decode via RabbitAAStore AVX-512-VBMI2 kernel
            const aastore::Batch batch = provider.fetch_range(begin_id, end_id, 1);
            const size_t chunk_len = batch.size();

            for (size_t offset = 0; offset < chunk_len; ++offset) {
                const size_t global_pos = static_cast<size_t>(begin_id) + offset;
                const std::string_view seq_view = batch.view(offset);
                if (seq_view.size() < opts_.min_seq_len) {
                    ++short_cnt;
                    for (uint32_t c = 0; c < num_hashes_; ++c) {
                        out_matrix.columns[c][global_pos] = PackedSketch{};
                    }
                    continue;
                }
                if (sketch_sequence(seq_view, local_sk)) {
                    ++valid_cnt;
                }
                for (uint32_t c = 0; c < num_hashes_; ++c) {
                    out_matrix.columns[c][global_pos] = local_sk[c];
                }
            }
            pbar.add(chunk_len);
        }
    }
    pbar.finish();

    SketchBuildStats stats{};
    stats.total_sequences = total_n;
    stats.valid_sketched_sequences = valid_cnt;
    stats.skipped_short_sequences = short_cnt;
    stats.elapsed_seconds = std::chrono::duration<double>(
        std::chrono::steady_clock::now() - t0).count();
    return stats;
}

}  // namespace yclust
