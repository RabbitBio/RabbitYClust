#pragma once

#include "yclust/core/arena.hpp"

#include <cstdint>
#include <string_view>

namespace yclust::align::detail {

// BLOSUM62's largest substitution score is 11. The existing int16
// inter-pair kernels leave headroom by limiting both lengths to 2800.
inline constexpr int32_t kSimdMaxLen = 2800;

inline constexpr bool supports_int32_band(int32_t bw) noexcept {
#if defined(__AVX512F__) || defined(__AVX2__)
    return bw > 0 && bw <= 192;
#else
    return false;
#endif
}

inline constexpr bool use_int32_sw(size_t q, size_t t, int32_t bw) noexcept {
    return (q > kSimdMaxLen || t > kSimdMaxLen) && supports_int32_band(bw);
}

struct BandedBest {
    int32_t score = 0;
    uint32_t matches = 0, cols = 0, q_span = 0, t_span = 0;
    int32_t last_row = 0;
    uint64_t issued = 0;
};

#if defined(__AVX512F__) || defined(__AVX2__)
BandedBest int32_banded_sw(std::string_view query, std::string_view target,
                           int32_t diag, int32_t bw, uint32_t min_matches,
                           ScratchArena& arena);
#endif

}  // namespace yclust::align::detail
