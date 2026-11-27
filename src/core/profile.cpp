#include "yclust/core/profile.hpp"

#include <algorithm>
#include <cmath>
#include <cstring>

namespace yclust {

namespace {

// Canonical 24-residue order: A R N D C Q E G H I L K M F P S T W Y V B Z X *
constexpr int8_t kBlosum62Raw[24][24] = {
    // A   R   N   D   C   Q   E   G   H   I   L   K   M   F   P   S   T   W   Y   V   B   Z   X   *
    {  4, -1, -2, -2,  0, -1, -1,  0, -2, -1, -1, -1, -1, -2, -1,  1,  0, -3, -2,  0, -2, -1,  0, -4 }, // A
    { -1,  5,  0, -2, -3,  1,  0, -2,  0, -3, -2,  2, -1, -3, -2, -1, -1, -3, -2, -3, -1,  0, -1, -4 }, // R
    { -2,  0,  6,  1, -3,  0,  0,  0,  1, -3, -3,  0, -2, -3, -2,  1,  0, -4, -2, -3,  3,  0, -1, -4 }, // N
    { -2, -2,  1,  6, -3,  0,  2, -1, -1, -3, -4, -1, -3, -3, -1,  0, -1, -4, -3, -3,  4,  1, -1, -4 }, // D
    {  0, -3, -3, -3,  9, -3, -4, -3, -3, -1, -1, -3, -1, -2, -3, -1, -1, -2, -2, -1, -3, -3, -2, -4 }, // C
    { -1,  1,  0,  0, -3,  5,  2, -2,  0, -3, -2,  1,  0, -3, -1,  0, -1, -2, -1, -2,  0,  3, -1, -4 }, // Q
    { -1,  0,  0,  2, -4,  2,  5, -2,  0, -3, -3,  1, -2, -3, -1,  0, -1, -3, -2, -2,  1,  4, -1, -4 }, // E
    {  0, -2,  0, -1, -3, -2, -2,  6, -2, -4, -4, -2, -3, -3, -2,  0, -2, -2, -3, -3, -1, -2, -1, -4 }, // G
    { -2,  0,  1, -1, -3,  0,  0, -2,  8, -3, -3, -1, -2, -1, -2, -1, -2, -2,  2, -3,  0,  0, -1, -4 }, // H
    { -1, -3, -3, -3, -1, -3, -3, -4, -3,  4,  2, -3,  1,  0, -3, -2, -1, -3, -1,  3, -3, -3, -1, -4 }, // I
    { -1, -2, -3, -4, -1, -2, -3, -4, -3,  2,  4, -2,  2,  0, -3, -2, -1, -2, -1,  1, -4, -3, -1, -4 }, // L
    { -1,  2,  0, -1, -3,  1,  1, -2, -1, -3, -2,  5, -1, -3, -1,  0, -1, -3, -2, -2,  0,  1, -1, -4 }, // K
    { -1, -1, -2, -3, -1,  0, -2, -3, -2,  1,  2, -1,  5,  0, -2, -1, -1, -1, -1,  1, -3, -1, -1, -4 }, // M
    { -2, -3, -3, -3, -2, -3, -3, -3, -1,  0,  0, -3,  0,  6, -4, -2, -2,  1,  3, -1, -3, -3, -1, -4 }, // F
    { -1, -2, -2, -1, -3, -1, -1, -2, -2, -3, -3, -1, -2, -4,  7, -1, -1, -4, -3, -2, -2, -1, -2, -4 }, // P
    {  1, -1,  1,  0, -1,  0,  0,  0, -1, -2, -2,  0, -1, -2, -1,  4,  1, -3, -2, -2,  0,  0,  0, -4 }, // S
    {  0, -1,  0, -1, -1, -1, -1, -2, -2, -1, -1, -1, -1, -2, -1,  1,  5, -2, -2,  0, -1, -1,  0, -4 }, // T
    { -3, -3, -4, -4, -2, -2, -3, -2, -2, -3, -2, -3, -1,  1, -4, -3, -2, 11,  2, -3, -4, -3, -2, -4 }, // W
    { -2, -2, -2, -3, -2, -1, -2, -3,  2, -1, -1, -2, -1,  3, -3, -2, -2,  2,  7, -1, -3, -2, -1, -4 }, // Y
    {  0, -3, -3, -3, -1, -2, -2, -3, -3,  3,  1, -2,  1, -1, -2, -2,  0, -3, -1,  4, -3, -2, -1, -4 }, // V
    { -2, -1,  3,  4, -3,  0,  1, -1,  0, -3, -4,  0, -3, -3, -2,  0, -1, -4, -3, -3,  4,  1, -1, -4 }, // B
    { -1,  0,  0,  1, -3,  3,  4, -2,  0, -3, -3,  1, -1, -3, -1,  0, -1, -3, -2, -2,  1,  4, -1, -4 }, // Z
    {  0, -1, -1, -1, -2, -1, -1, -1, -1, -1, -1, -1, -1, -1, -2,  0,  0, -2, -1, -1, -1, -1, -1, -4 }, // X
    { -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4,  1 }  // *
};

SubstitutionMatrix make_blosum62() noexcept {
    SubstitutionMatrix m{};
    std::memcpy(m.score, kBlosum62Raw, sizeof(kBlosum62Raw));
    std::fill(std::begin(m.ascii_to_idx), std::end(m.ascii_to_idx), uint8_t{22});  // Default 'X' = 22

    constexpr const char* kOrder = "ARNDCQEGHILKMFPSTWYVBZX*";
    for (uint8_t idx = 0; idx < 24; ++idx) {
        const unsigned char upper = static_cast<unsigned char>(kOrder[idx]);
        m.ascii_to_idx[upper] = idx;
        if (upper >= 'A' && upper <= 'Z') {
            m.ascii_to_idx[upper + ('a' - 'A')] = idx;
        }
    }
    // Map non-standard J (Ile/Leu), U (Sec->Cys), O (Pyl->Lys) sensibly for alignment scoring
    m.ascii_to_idx['J'] = m.ascii_to_idx['j'] = 10;  // L
    m.ascii_to_idx['U'] = m.ascii_to_idx['u'] = 4;   // C
    m.ascii_to_idx['O'] = m.ascii_to_idx['o'] = 11;  // K
    m.gap_open = 11;
    m.gap_extend = 1;
    return m;
}

void fill_alphabet_20(uint8_t (&lut)[256]) noexcept {
    std::fill(std::begin(lut), std::end(lut), kInvalidResidue);
    constexpr const char* kAA20 = "ACDEFGHIKLMNPQRSTVWY";
    for (uint8_t code = 0; code < 20; ++code) {
        const unsigned char upper = static_cast<unsigned char>(kAA20[code]);
        lut[upper] = code;
        lut[upper + ('a' - 'A')] = code;
    }
}

// 12-class BLOSUM62 biochemical equivalence alphabet for s in [0.50, 0.75):
// 0:A, 1:C, 2:{D,E}, 3:{F,Y}, 4:G, 5:H, 6:{I,L,V,M}, 7:{K,R}, 8:{N,Q}, 9:P, 10:{S,T}, 11:W
// Captures all major positive BLOSUM62 substitution groups while skipping X/B/Z/J/U/O.
void fill_alphabet_12(uint8_t (&lut)[256]) noexcept {
    std::fill(std::begin(lut), std::end(lut), kInvalidResidue);
    auto set_pair = [&](char c, uint8_t cls) {
        const auto u = static_cast<unsigned char>(c);
        lut[u] = cls;
        lut[u + ('a' - 'A')] = cls;
    };
    set_pair('A', 0);
    set_pair('C', 1);
    set_pair('D', 2); set_pair('E', 2);
    set_pair('F', 3); set_pair('Y', 3);
    set_pair('G', 4);
    set_pair('H', 5);
    set_pair('I', 6); set_pair('L', 6); set_pair('V', 6); set_pair('M', 6);
    set_pair('K', 7); set_pair('R', 7);
    set_pair('N', 8); set_pair('Q', 8);
    set_pair('P', 9);
    set_pair('S', 10); set_pair('T', 10);
    set_pair('W', 11);
}

// Entropy-balanced 15-class BLOSUM62 equivalence alphabet (splits {I,V} and {L,M} so max class freq <= 12.4%!):
// 0:A, 1:C, 2:{D,E}, 3:{F,Y}, 4:G, 5:H, 6:{I,V}, 7:{L,M}, 8:{K,R}, 9:N, 10:Q, 11:P, 12:S, 13:T, 14:W
void fill_alphabet_15(uint8_t (&lut)[256]) noexcept {
    std::fill(std::begin(lut), std::end(lut), kInvalidResidue);
    auto set_pair = [&](char c, uint8_t cls) {
        const auto u = static_cast<unsigned char>(c);
        lut[u] = cls;
        lut[u + ('a' - 'A')] = cls;
    };
    set_pair('A', 0);
    set_pair('C', 1);
    set_pair('D', 2); set_pair('E', 2);
    set_pair('F', 3); set_pair('Y', 3);
    set_pair('G', 4);
    set_pair('H', 5);
    set_pair('I', 6); set_pair('V', 6);
    set_pair('L', 7); set_pair('M', 7);
    set_pair('K', 8); set_pair('R', 8);
    set_pair('N', 9);
    set_pair('Q', 10);
    set_pair('P', 11);
    set_pair('S', 12);
    set_pair('T', 13);
    set_pair('W', 14);
}

}  // namespace

const SubstitutionMatrix& blosum62_matrix() noexcept {
    static const SubstitutionMatrix kMatrix = make_blosum62();
    return kMatrix;
}

SimilarityProfile SimilarityProfile::from_similarity(float similarity,
                                                     float coverage,
                                                     CoverageMode mode) {
    SimilarityProfile p{};
    p.similarity = std::clamp(similarity, 0.40f, 1.00f);
    p.coverage = std::clamp(coverage, 0.10f, 1.00f);
    p.cov_mode = mode;

    if (p.similarity >= 0.85f) {
        // High-identity regime (e.g., NR90, UniRef90): 8-mer in 20-AA gives 20^8 = 2.56e10 hash space
        fill_alphabet_20(p.alphabet_lut);
        p.alphabet_size = 20;
        p.seed_span = 8;
        p.seed_weight = 8;
        p.seed_pattern_bits = 0x00FFu;  // 11111111 (contiguous 8-mer)
        p.num_hashes = 16;
        p.hashes_per_band = 1;
        p.max_indel_ratio = std::max(0.08f, 1.20f * (1.0f - p.similarity));
        p.band_width = 16;
        p.ungapped_accept_identity = std::min(0.99f, p.similarity + 0.02f);
        p.ungapped_reject_blosum_per_100aa = 35;
        p.enable_micro_core_prepass = false;
    } else if (p.similarity >= 0.75f) {
        // Upper-medium identity regime (0.75 .. 0.85)
        fill_alphabet_20(p.alphabet_lut);
        p.alphabet_size = 20;
        p.seed_span = 8;
        p.seed_weight = 8;
        p.seed_pattern_bits = 0x00FFu;  // 11111111 (contiguous 8-mer: 20^8 = 2.56e10 space)
        p.num_hashes = 24;
        p.hashes_per_band = 1;
        p.max_indel_ratio = 0.22f;
        p.band_width = 20;
        p.ungapped_accept_identity = p.similarity + 0.03f;
        p.ungapped_reject_blosum_per_100aa = 80;
        p.enable_micro_core_prepass = false;
    } else {
        // Medium / family-level homology regime (0.50 .. 0.75, e.g., UniRef50, MGnify families)
        fill_alphabet_12(p.alphabet_lut);
        p.alphabet_size = 12;
        // 6 complementary weight-8 spaced seeds across max span 12 (12^8 = 4.3e8 hash space per seed!)
        p.seed_span = 12;
        p.seed_weight = 8;
        p.num_seed_patterns = 6;
        p.seed_pattern_bits = 0b110101101101u;
        constexpr uint16_t kComplementarySeeds[8] = {
            0b001110110111u,  // span 10, weight 8: 1110110111
            0b011011010111u,  // span 11, weight 8: 11011010111
            0b011101011011u,  // span 11, weight 8: 11101011011
            0b110101101101u,  // span 12, weight 8: 110101101101
            0b101101101011u,  // span 12, weight 8: 101101101011
            0b110101011011u,  // span 12, weight 8: 110101011011
            0b101110101101u,  // span 12, weight 8: 101110101101
            0b110011011011u   // span 12, weight 8: 110011011011
        };
        for (int b = 0; b < 8; ++b) {
            p.block_seed_plans[b] = simd::make_seed_extract_plan(kComplementarySeeds[b], p.seed_span);
        }
        p.num_hashes = (p.similarity >= 0.60f) ? 32 : 48;
        p.hashes_per_band = 1;
        p.max_indel_ratio = 0.30f;
        p.band_width = (p.similarity >= 0.60f) ? 28 : 36;
        p.ungapped_accept_identity = p.similarity + 0.05f;
        p.ungapped_reject_blosum_per_100aa = 30;
        // Automatically collapse >=0.92 near-identical redundancy first to eliminate 100k-copy blowups
        p.enable_micro_core_prepass = true;
        p.micro_core_similarity = 0.92f;
        p.micro_core_coverage = std::max(0.92f, p.coverage);
    }

    p.seed_plan = simd::make_seed_extract_plan(p.seed_pattern_bits, p.seed_span);
    if (p.num_seed_patterns <= 1) {
        for (int b = 0; b < 8; ++b) {
            p.block_seed_plans[b] = p.seed_plan;
        }
    }
    return p;
}

void SimilarityProfile::apply_seed_override(uint8_t weight_override, uint8_t alphabet_override) {
    if (alphabet_override == 20) {
        fill_alphabet_20(alphabet_lut);
        alphabet_size = 20;
    } else if (alphabet_override == 15) {
        fill_alphabet_15(alphabet_lut);
        alphabet_size = 15;
    } else if (alphabet_override == 12) {
        fill_alphabet_12(alphabet_lut);
        alphabet_size = 12;
    }

    const uint8_t w = (weight_override > 0)
                          ? std::clamp<uint8_t>(weight_override, 5u, 12u)
                          : seed_weight;
    seed_weight = w;

    if (alphabet_size == 20) {
        seed_span = w;
        num_seed_patterns = 1;
        seed_pattern_bits = static_cast<uint16_t>((1u << w) - 1u);
        seed_plan = simd::make_seed_extract_plan(seed_pattern_bits, seed_span);
        for (int b = 0; b < 8; ++b) block_seed_plans[b] = seed_plan;
        return;
    }

    // Spaced seed schedules for reduced alphabets (12-class or 15-class) across weights 5..10
    if (w <= 5) {
        seed_span = 7;
        num_seed_patterns = 6;
        constexpr uint16_t kS5[8] = {
            0b00110111u, 0b01101011u, 0b01011011u, 0b01110101u,
            0b01100111u, 0b01110011u, 0b01011101u, 0b00111011u};
        seed_pattern_bits = kS5[0];
        for (int b = 0; b < 8; ++b) block_seed_plans[b] = simd::make_seed_extract_plan(kS5[b], seed_span);
    } else if (w == 6) {
        seed_span = 9;
        num_seed_patterns = 6;
        constexpr uint16_t kS6[8] = {
            0b011010111u, 0b011101011u, 0b010110111u, 0b110101011u,
            0b101101011u, 0b110011011u, 0b101100111u, 0b110110011u};
        seed_pattern_bits = kS6[0];
        for (int b = 0; b < 8; ++b) block_seed_plans[b] = simd::make_seed_extract_plan(kS6[b], seed_span);
    } else if (w == 7) {
        seed_span = 11;
        num_seed_patterns = 6;
        constexpr uint16_t kS7[8] = {
            0b00111010111u, 0b00110110111u, 0b01101011011u, 0b01011011011u,
            0b01110100111u, 0b11010101011u, 0b01101101011u, 0b10110101011u};
        seed_pattern_bits = kS7[0];
        for (int b = 0; b < 8; ++b) block_seed_plans[b] = simd::make_seed_extract_plan(kS7[b], seed_span);
    } else if (w == 8) {
        seed_span = 12;
        num_seed_patterns = 6;
        constexpr uint16_t kS8[8] = {
            0b001110110111u, 0b011011010111u, 0b011101011011u, 0b110101101101u,
            0b101101101011u, 0b110101011011u, 0b101110101101u, 0b110011011011u};
        seed_pattern_bits = kS8[3];
        for (int b = 0; b < 8; ++b) block_seed_plans[b] = simd::make_seed_extract_plan(kS8[b], seed_span);
    } else {
        // w >= 9 (span <= 12)
        const uint8_t wc = std::min<uint8_t>(w, 11u);
        if (wc == 9) {
            seed_span = 12;
            num_seed_patterns = 6;
            constexpr uint16_t kS9[8] = {
                0b011101101111u, 0b011110110111u, 0b011011101111u, 0b111010110111u,
                0b110110110111u, 0b111011010111u, 0b101110110111u, 0b111011011011u};
            seed_pattern_bits = kS9[3];
            for (int b = 0; b < 8; ++b) block_seed_plans[b] = simd::make_seed_extract_plan(kS9[b], seed_span);
        } else {
            seed_span = wc;
            num_seed_patterns = 1;
            seed_pattern_bits = static_cast<uint16_t>((1u << wc) - 1u);
            seed_plan = simd::make_seed_extract_plan(seed_pattern_bits, seed_span);
            for (int b = 0; b < 8; ++b) block_seed_plans[b] = seed_plan;
            return;
        }
    }
    seed_plan = simd::make_seed_extract_plan(seed_pattern_bits, seed_span);
}

}  // namespace yclust
