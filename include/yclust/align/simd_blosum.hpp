#pragma once

#include "yclust/core/profile.hpp"

#include <array>
#include <cstddef>
#include <cstdint>

namespace yclust::align::detail {

// Maps the 23 exact-matchable residue letters (20 canonical AAs + J/U/O, case-insensitive) to `0..22`,
// and all other bytes (`B, Z, X, *`, etc.) to `23` so `code < 23 && q_code == t_code` is 100% equivalent
// to `(qc_upper == tc_upper) && (q_enc < 20)` in `exact_smith_waterman` and `banded_smith_waterman`.
inline const std::array<uint8_t, 256>& exact23_table() noexcept {
    static const std::array<uint8_t, 256> tab = []() {
        std::array<uint8_t, 256> t{};
        t.fill(23u);
        constexpr const char* kAA20 = "ARNDCQEGHILKMFPSTWYV";
        for (uint8_t idx = 0; idx < 20; ++idx) {
            const unsigned char up = static_cast<unsigned char>(kAA20[idx]);
            t[up] = idx;
            t[static_cast<unsigned char>(up + ('a' - 'A'))] = idx;
        }
        t[static_cast<unsigned char>('J')] = t[static_cast<unsigned char>('j')] = 20u;
        t[static_cast<unsigned char>('U')] = t[static_cast<unsigned char>('u')] = 21u;
        t[static_cast<unsigned char>('O')] = t[static_cast<unsigned char>('o')] = 22u;
        return t;
    }();
    return tab;
}

inline uint8_t simd_pack_aa_byte(unsigned char ch, const SubstitutionMatrix& mat) noexcept {
    const uint8_t idx = mat.ascii_to_idx[ch];
    const unsigned char up = static_cast<unsigned char>(ch & ~0x20u);
    uint8_t tag = 0;
    if (up == 'J') tag = 0x20u;
    else if (up == 'U') tag = 0x40u;
    else if (up == 'O') tag = 0x60u;
    return static_cast<uint8_t>(idx | tag);
}

struct SimdBlosumTables {
    alignas(64) int8_t sym384[384];
    // The unmasked SIMD gather also reads padded lanes. Both packed
    // symbols have five bits, so a padding byte of 0xff can index 1023.
    alignas(64) int32_t flat1024[32 * 32];
    alignas(64) uint8_t pack256[256];
    alignas(64) uint8_t exact23[256];
};

inline const SimdBlosumTables& simd_blosum_tables() noexcept {
    static const SimdBlosumTables tabs = []() {
        SimdBlosumTables t{};
        const auto& mat = blosum62_matrix();
        const auto& ex  = exact23_table();
        for (int a = 0; a < 24; ++a) {
            for (int b = 0; b < 24; ++b) {
                const int8_t sc = mat.score[a][b];
                t.flat1024[(a << 5) | b] = static_cast<int32_t>(sc);
                const int u = (a < b) ? a : b;
                const int v = (a < b) ? b : a;
                const int r = (u < 12) ? u : (23 - u);
                const int c = (u < 12) ? (v + 1) : (23 - v);
                t.sym384[(r << 5) | c] = sc;
            }
        }
        for (int ch = 0; ch < 256; ++ch) {
            t.pack256[ch] = simd_pack_aa_byte(static_cast<unsigned char>(ch), mat);
            t.exact23[ch] = ex[static_cast<size_t>(ch)];
        }
        return t;
    }();
    return tabs;
}

}  // namespace yclust::align::detail
