#pragma once

#include <cstddef>
#include <cstdint>

#if defined(__x86_64__) || defined(_M_X64)
#include <immintrin.h>
#endif

namespace yclust::simd {

enum class IsaLevel : uint8_t {
    Scalar = 0,
    Avx2   = 1,
    Avx512 = 2
};

inline constexpr IsaLevel compiled_isa_level() noexcept {
#if defined(__AVX512F__) && defined(__AVX512DQ__) && defined(__AVX512BW__) && defined(__AVX512VL__)
    return IsaLevel::Avx512;
#elif defined(__AVX2__)
    return IsaLevel::Avx2;
#else
    return IsaLevel::Scalar;
#endif
}

inline const char* isa_name(IsaLevel level = compiled_isa_level()) noexcept {
    switch (level) {
        case IsaLevel::Avx512: return "AVX-512 (F+DQ+BW+VL)";
        case IsaLevel::Avx2:   return "AVX2";
        case IsaLevel::Scalar: return "Scalar";
    }
    return "Unknown";
}

inline constexpr bool compiled_has_bmi2() noexcept {
#if defined(__BMI2__)
    return true;
#else
    return false;
#endif
}

// Precomputed plan for extracting spaced-seed 4-bit (`span > 12`, `alpha <= 16`) or 5-bit (`span <= 12`) slots.
struct SeedExtractPlan {
    uint64_t pext_mask = 0;
    uint8_t slot_shifts[16] = {};  // Bit shift of each active residue in the 64-bit rolling window
    uint8_t active_slots = 0;
    uint8_t bits_per_slot = 5;
};

inline SeedExtractPlan make_seed_extract_plan(uint16_t seed_pattern_bits,
                                              uint8_t span,
                                              uint8_t bits_per_slot = 0) noexcept {
    SeedExtractPlan plan{};
    const uint8_t bps = (bits_per_slot > 0) ? bits_per_slot : ((span > 12) ? uint8_t{4} : uint8_t{5});
    const uint64_t slot_mask = (bps == 4) ? 0xFULL : 0x1FULL;
    plan.bits_per_slot = bps;
    uint8_t idx = 0;
    // Bit (span - 1) is the oldest residue in the window; bit 0 is the newest residue.
    for (int pos = static_cast<int>(span) - 1; pos >= 0; --pos) {
        if ((seed_pattern_bits >> pos) & 1u) {
            const uint8_t shift = static_cast<uint8_t>(pos * static_cast<int>(bps));
            plan.pext_mask |= (slot_mask << shift);
            if (idx < 16) {
                plan.slot_shifts[idx++] = shift;
            }
        }
    }
    plan.active_slots = idx;
    return plan;
}

// Extract compact 4-bit/5-bit spaced/contiguous k-mer code from a 64-bit rolling window in 1 instruction (BMI2).
inline uint64_t extract_seed_code(uint64_t rolling_window, const SeedExtractPlan& plan) noexcept {
#if defined(__BMI2__)
    return _pext_u64(rolling_window, plan.pext_mask);
#else
    const uint64_t slot_mask = (plan.bits_per_slot == 4) ? 0xFULL : 0x1FULL;
    uint64_t out = 0;
    for (uint8_t i = 0; i < plan.active_slots; ++i) {
        out = (out << plan.bits_per_slot) | ((rolling_window >> plan.slot_shifts[i]) & slot_mask);
    }
    return out;
#endif
}

// Scalar MurmurHash3 64-bit finalizer with lane seed.
inline constexpr uint64_t murmur3_fmix64(uint64_t k, uint64_t seed) noexcept {
    k ^= seed;
    k ^= k >> 33;
    k *= 0xff51afd7ed558ccdULL;
    k ^= k >> 33;
    k *= 0xc4ceb9fe1a85ec53ULL;
    k ^= k >> 33;
    return k;
}

// Precomputed 16 independent lane seeds (golden-ratio spaced) for KHF 16-lane SIMD MinHash.
alignas(64) inline constexpr uint64_t kDefaultLaneSeeds16[16] = {
    0x9e3779b97f4a7c15ULL, 0x3c6ef372fe94f82aULL, 0xdaa66d2c7de0743fULL, 0x78dde6e5fd2bf054ULL,
    0x1715609f7c776c69ULL, 0xb54cda58fbc2e87eULL, 0x538454127b0e6493ULL, 0xf1bbcdcbfa59e0a8ULL,
    0x8ff3478579a55cbdULL, 0x2e2ac13ef8f0d8d2ULL, 0xcc623af8783c54e7ULL, 0x6a99b4b1f787d0fcULL,
    0x08d12e6b76d34d11ULL, 0xa708a824f61ec926ULL, 0x454021de756a453bULL, 0xe3779b97f4b5c150ULL
};

// Update 8 packed (hash48<<16 | pos16) MinHash lanes simultaneously using AVX-512 (or scalar fallback).
inline void update_minhash_block8(uint64_t base_code,
                                  uint16_t pos16,
                                  const uint64_t* lane_seeds8,
                                  uint64_t* min_packed8) noexcept {
#if defined(__AVX512F__) && defined(__AVX512DQ__)
    const __m512i v_base = _mm512_set1_epi64(static_cast<int64_t>(base_code));
    const __m512i v_seeds = _mm512_load_si512(reinterpret_cast<const void*>(lane_seeds8));
    const __m512i c1 = _mm512_set1_epi64(static_cast<int64_t>(0xff51afd7ed558ccdULL));
    const __m512i c2 = _mm512_set1_epi64(static_cast<int64_t>(0xc4ceb9fe1a85ec53ULL));

    __m512i x = _mm512_xor_si512(v_base, v_seeds);
    x = _mm512_xor_si512(x, _mm512_srli_epi64(x, 33));
    x = _mm512_mullo_epi64(x, c1);
    x = _mm512_xor_si512(x, _mm512_srli_epi64(x, 33));
    x = _mm512_mullo_epi64(x, c2);
    x = _mm512_xor_si512(x, _mm512_srli_epi64(x, 33));

    // Pack (hash48 << 16) | pos16 directly in ZMM registers and take unsigned 64-bit min!
    const __m512i v_h48_shifted = _mm512_and_si512(x, _mm512_set1_epi64(static_cast<int64_t>(0xFFFFFFFFFFFF0000ULL)));
    const __m512i v_packed = _mm512_or_si512(v_h48_shifted, _mm512_set1_epi64(static_cast<int64_t>(pos16)));
    const __m512i v_cur = _mm512_loadu_si512(reinterpret_cast<const void*>(min_packed8));
    const __m512i v_min = _mm512_min_epu64(v_cur, v_packed);
    _mm512_storeu_si512(reinterpret_cast<void*>(min_packed8), v_min);
#else
    for (int i = 0; i < 8; ++i) {
        const uint64_t h = murmur3_fmix64(base_code, lane_seeds8[i]);
        const uint64_t packed = (h & 0xFFFFFFFFFFFF0000ULL) | static_cast<uint64_t>(pos16);
        if (packed < min_packed8[i]) {
            min_packed8[i] = packed;
        }
    }
#endif
}

// Update 8 packed MinHash lanes where each lane `l in 0..7` hashes its own distinct spaced-seed code `base_codes8[l]`.
inline void update_minhash_multi8(const uint64_t* base_codes8,
                                  uint16_t pos16,
                                  const uint64_t* lane_seeds8,
                                  uint64_t* min_packed8) noexcept {
#if defined(__AVX512F__) && defined(__AVX512DQ__)
    const __m512i v_base = _mm512_loadu_si512(reinterpret_cast<const void*>(base_codes8));
    const __m512i v_seeds = _mm512_load_si512(reinterpret_cast<const void*>(lane_seeds8));
    const __m512i c1 = _mm512_set1_epi64(static_cast<int64_t>(0xff51afd7ed558ccdULL));
    const __m512i c2 = _mm512_set1_epi64(static_cast<int64_t>(0xc4ceb9fe1a85ec53ULL));

    __m512i x = _mm512_xor_si512(v_base, v_seeds);
    x = _mm512_xor_si512(x, _mm512_srli_epi64(x, 33));
    x = _mm512_mullo_epi64(x, c1);
    x = _mm512_xor_si512(x, _mm512_srli_epi64(x, 33));
    x = _mm512_mullo_epi64(x, c2);
    x = _mm512_xor_si512(x, _mm512_srli_epi64(x, 33));

    const __m512i v_h48_shifted = _mm512_and_si512(x, _mm512_set1_epi64(static_cast<int64_t>(0xFFFFFFFFFFFF0000ULL)));
    const __m512i v_packed = _mm512_or_si512(v_h48_shifted, _mm512_set1_epi64(static_cast<int64_t>(pos16)));
    const __m512i v_cur = _mm512_loadu_si512(reinterpret_cast<const void*>(min_packed8));
    const __m512i v_min = _mm512_min_epu64(v_cur, v_packed);
    _mm512_storeu_si512(reinterpret_cast<void*>(min_packed8), v_min);
#else
    for (int i = 0; i < 8; ++i) {
        const uint64_t h = murmur3_fmix64(base_codes8[i], lane_seeds8[i]);
        const uint64_t packed = (h & 0xFFFFFFFFFFFF0000ULL) | static_cast<uint64_t>(pos16);
        if (packed < min_packed8[i]) {
            min_packed8[i] = packed;
        }
    }
#endif
}

}  // namespace yclust::simd
