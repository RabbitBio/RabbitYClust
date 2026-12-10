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

inline const uint16_t* spaced_seed_table_8(uint8_t w, uint8_t& out_span) noexcept;

}  // namespace

const SubstitutionMatrix& blosum62_matrix() noexcept {
    static const SubstitutionMatrix kMatrix = make_blosum62();
    return kMatrix;
}

SimilarityProfile SimilarityProfile::from_similarity(float similarity,
                                                     float coverage,
                                                     CoverageMode mode,
                                                     ClusterMode cl_mode) {
    SimilarityProfile p{};
    p.similarity = std::clamp(similarity, 0.40f, 1.00f);
    p.coverage = std::clamp(coverage, 0.10f, 1.00f);
    p.cov_mode = parse_coverage_mode(static_cast<int>(mode));
    p.cluster_mode = parse_cluster_mode(static_cast<int>(cl_mode));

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
        p.ungapped_accept_identity = std::max(p.similarity, std::min(0.99f, p.similarity + 0.02f));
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
    } else if (p.similarity >= 0.48f) {
        // Medium / family-level homology regime (0.50 .. 0.75, e.g., UniRef50, NR50, MGnify families):
        // Use stereochemically balanced 15-class BLOSUM62 alphabet ({I,V} split from {L,M}, max freq <= 12.4%)
        // + default coarse-to-fine w=7 -> w=6 schedule across 64 lanes (refined dynamically via H2 & N!).
        fill_alphabet_15(p.alphabet_lut);
        p.alphabet_size = 15;
        p.seed_span = 11;
        p.seed_weight = 7;
        p.num_seed_patterns = 8;
        constexpr uint16_t kCoarse7[4] = {
            0b00111010111u,  // w=7, span=9
            0b00110110111u,  // w=7, span=9
            0b01101011011u,  // w=7, span=10
            0b11010101011u   // w=7, span=11
        };
        constexpr uint16_t kFine6[4] = {
            0b00011010111u,  // w=6, span=8
            0b00011101011u,  // w=6, span=8
            0b00110101011u,  // w=6, span=9
            0b00101101011u   // w=6, span=9
        };
        p.seed_pattern_bits = kCoarse7[0];
        if (p.similarity >= 0.62f) {
            // 32 rounds = 4 AVX-512 8-lane blocks (b = 0..3): 3 complementary w=7 blocks + 1 w=6 block!
            for (int b = 0; b < 3; ++b) {
                p.block_seed_plans[b] = simd::make_seed_extract_plan(kCoarse7[b], 11);
            }
            p.block_seed_plans[3] = simd::make_seed_extract_plan(kFine6[0], 11);
            for (int b = 4; b < 8; ++b) {
                p.block_seed_plans[b] = simd::make_seed_extract_plan(kFine6[b - 4], 11);
            }
        } else {
            for (int b = 0; b < 4; ++b) {
                p.block_seed_plans[b]     = simd::make_seed_extract_plan(kCoarse7[b], 11);
                p.block_seed_plans[b + 4] = simd::make_seed_extract_plan(kFine6[b], 11);
            }
        }
        p.num_hashes = (p.similarity >= 0.62f) ? 32 : 48;
        p.hashes_per_band = 1;
        p.early_stop_merge_ratio = 1.0e-4f;
        p.max_indel_ratio = 0.32f;
        p.band_width = (p.similarity >= 0.60f) ? 28 : 36;
        p.ungapped_accept_identity = p.similarity + 0.05f;
        p.ungapped_reject_blosum_per_100aa = 30;
        // Automatically collapse >=0.92 near-identical redundancy first to eliminate 100k-copy blowups
        p.enable_micro_core_prepass = true;
        p.micro_core_similarity = 0.92f;
        p.micro_core_coverage = std::max(0.92f, p.coverage);
    } else {
        // Deep twilight homology regime (`[0.40, 0.48)`, e.g., SCOP40 / ML fold-split benchmarks):
        // Use 12-class BLOSUM62 biochemical equivalence alphabet ({I,L,V,M} unified, {S,T} unified, {N,Q} unified)
        // + interleaved complementary `kS6` (6-of-9) and `kS5` (5-of-7) spaced seeds, wider `band_width = 48`
        // (fits GPU sub-warp register kernel `<= 64` and CPU AVX-512 SIMD `<= 192`), and `max_indel_ratio = 0.42f`.
        fill_alphabet_12(p.alphabet_lut);
        p.alphabet_size = 12;
        uint8_t sp6 = 9;
        uint8_t sp5 = 7;
        const uint16_t* tbl6 = spaced_seed_table_8(6, sp6);
        const uint16_t* tbl5 = spaced_seed_table_8(5, sp5);
        p.seed_span = std::max(sp6, sp5);  // 9
        p.seed_weight = 6;
        p.num_seed_patterns = 8;
        p.seed_pattern_bits = tbl6[0];
        for (int i = 0; i < 4; ++i) {
            p.block_seed_plans[2 * i]     = simd::make_seed_extract_plan(tbl6[i], p.seed_span, 5);
            p.block_seed_plans[2 * i + 1] = simd::make_seed_extract_plan(tbl5[i], p.seed_span, 5);
        }
        p.num_hashes = 48;
        p.hashes_per_band = 1;
        p.early_stop_merge_ratio = 1.0e-4f;
        p.max_indel_ratio = 0.42f;
        p.band_width = 48;
        p.ungapped_accept_identity = p.similarity + 0.05f;
        p.ungapped_reject_blosum_per_100aa = 25;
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

namespace {

// Overlap-complexity-minimized 8-pattern complementary spaced seed tables for 12/15-class alphabets
// across weights 5..14 (`span <= 16`, 4-bit slots fit 16*4=64 bits in a single BMI2 `_pext_u64`).
inline const uint16_t* spaced_seed_table_8(uint8_t w, uint8_t& out_span) noexcept {
    static constexpr uint16_t kS5[8] = {
        0b00110111u, 0b01101011u, 0b01011011u, 0b01110101u,
        0b01100111u, 0b01110011u, 0b01011101u, 0b00111011u};
    static constexpr uint16_t kS6[8] = {
        0b011010111u, 0b011101011u, 0b010110111u, 0b110101011u,
        0b101101011u, 0b110011011u, 0b101100111u, 0b110110011u};
    static constexpr uint16_t kS7[8] = {
        0b00111010111u, 0b00110110111u, 0b01101011011u, 0b01011011011u,
        0b01110100111u, 0b11010101011u, 0b01101101011u, 0b10110101011u};
    static constexpr uint16_t kS8[8] = {
        0b001110110111u, 0b011011010111u, 0b011101011011u, 0b110101101101u,
        0b101101101011u, 0b110101011011u, 0b101110101101u, 0b110011011011u};
    static constexpr uint16_t kS9[8] = {
        0b011101101111u, 0b011110110111u, 0b011011101111u, 0b111010110111u,
        0b110110110111u, 0b111011010111u, 0b101110110111u, 0b111011011011u};
    // Ilie & Ilie shift-overlap-minimized 10-of-14 complementary spaced seeds (4 staggered don't-cares)
    static constexpr uint16_t kS10[8] = {
        0b11101001101111u, 0b11011110101011u, 0b11100111011011u, 0b11111010010111u,
        0b11010101110111u, 0b10110111001111u, 0b11011001111011u, 0b11101110100111u};
    // Ilie & Ilie shift-overlap-minimized 11-of-15 complementary spaced seeds (4 staggered don't-cares)
    static constexpr uint16_t kS11[8] = {
        0b111010110110111u, 0b111111001010111u, 0b110101110011111u, 0b111011011101011u,
        0b111100101111011u, 0b101110111001111u, 0b111101110100111u, 0b110110100111111u};
    // 12-of-16 complementary spaced seeds (4 staggered don't-cares)
    static constexpr uint16_t kS12[8] = {
        0b1111010110110111u, 0b1110111010110111u, 0b1101110111010111u, 0b1111101001110111u,
        0b1101011110110111u, 0b1011110110101111u, 0b1110110111100111u, 0b1111001110111011u};
    // Ultra-scale (100B..1T) 13-of-16 complementary spaced seeds (3 staggered don't-cares, 64-bit 4-bit window)
    static constexpr uint16_t kS13[8] = {
        0b1111011011101111u, 0b1110111101011111u, 0b1101110111101111u, 0b1111101011110111u,
        0b1011111011011111u, 0b1110110111110111u, 0b1111011110111011u, 0b1101111011101111u};
    // Ultra-scale (100B..1T) 14-of-16 complementary spaced seeds (2 staggered don't-cares, 64-bit 4-bit window)
    static constexpr uint16_t kS14[8] = {
        0b1111101111011111u, 0b1110111110111111u, 0b1101111101111111u, 0b1111011101111111u,
        0b1011111110111111u, 0b1111110111101111u, 0b1111011111110111u, 0b1101111111011111u};

    switch (std::clamp<uint8_t>(w, 5u, 14u)) {
        case 5:  out_span = 7;  return kS5;
        case 6:  out_span = 9;  return kS6;
        case 7:  out_span = 11; return kS7;
        case 8:  out_span = 12; return kS8;
        case 9:  out_span = 12; return kS9;
        case 10: out_span = 14; return kS10;
        case 11: out_span = 15; return kS11;
        case 12: out_span = 16; return kS12;
        case 13: out_span = 16; return kS13;
        default: out_span = 16; return kS14;
    }
}

}  // namespace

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

    const uint8_t max_w = (alphabet_size == 20) ? uint8_t{12} : uint8_t{14};
    const uint8_t w = (weight_override > 0)
                          ? std::clamp<uint8_t>(weight_override, 5u, max_w)
                          : std::clamp<uint8_t>(seed_weight, 5u, max_w);
    seed_weight = w;

    if (alphabet_size == 20) {
        seed_span = w;
        num_seed_patterns = 1;
        seed_pattern_bits = static_cast<uint16_t>((1u << w) - 1u);
        seed_plan = simd::make_seed_extract_plan(seed_pattern_bits, seed_span, 5);
        for (int b = 0; b < 8; ++b) block_seed_plans[b] = seed_plan;
        return;
    }

    // 8 complementary low-cross-correlation spaced seeds across weights 5..12 (never degenerates to contiguous!)
    uint8_t sp = 12;
    const uint16_t* tbl = spaced_seed_table_8(w, sp);
    const uint8_t slot_bits = (sp > 12) ? uint8_t{4} : uint8_t{5};
    seed_span = sp;
    num_seed_patterns = 8;
    seed_pattern_bits = (w == 8 || w == 9) ? tbl[3] : tbl[0];
    for (int b = 0; b < 8; ++b) {
        block_seed_plans[b] = simd::make_seed_extract_plan(tbl[b], seed_span, slot_bits);
    }
    seed_plan = simd::make_seed_extract_plan(seed_pattern_bits, seed_span, slot_bits);
}

void SimilarityProfile::configure_adaptive_schedule(uint64_t active_sequences,
                                                    double dataset_renyi_h2,
                                                    bool has_length_keying) {
    const double h2 = std::clamp(dataset_renyi_h2, 2.2, 4.3);
    // Alternating half-shifted log-length bin adds ~2.8 bits of collision-free geometric entropy
    const double len_bits = (has_length_keying && cov_mode != CoverageMode::TargetShort) ? 2.8 : 0.0;
    const double log2_n = std::log2(std::max(1.0, static_cast<double>(active_sequences)));

    if (similarity >= 0.75f) {
        // High / upper-medium identity (`similarity in [0.75, 1.00]`, 20-AA alphabet):
        // Closed-form continuous seed weight `k*` from expected MinHash bucket-pair load, unlocking
        // `0.75 <= s < 0.85` smoothly alongside `s >= 0.85` up to `k = 10..12` at 100M..707M+ scale!
        if (similarity >= 0.85f) {
            // Smooth log-scale round & convergence schedule across [~1.5M, 16.8M] (`log2_n` in [20.5, 24.0]):
            // sparse sets allow up to 24 rounds (`tau = 1e-4`), smoothly tightening to 16 rounds (`tau = 3e-4`)
            // on dense multi-10M+ graphs with zero hardcoded step cliffs!
            const double dense_t = std::clamp((log2_n - 20.5) / 3.5, 0.0, 1.0);
            const uint32_t smooth_m = static_cast<uint32_t>(std::lround(24.0 - 8.0 * dense_t));
            num_hashes = std::max<uint32_t>(num_hashes, smooth_m);
            early_stop_merge_ratio = static_cast<float>(1.0e-4 * std::pow(3.0, dense_t));
        }
        const double h2_eff = 0.462 * h2;
        const double t_sim = std::clamp((static_cast<double>(similarity) - 0.75) / 0.15, 0.0, 1.0);
        const double k_cont = std::clamp((log2_n - 6.16 + 0.90 * t_sim - len_bits) / h2_eff, 8.0, 12.0);
        const uint8_t k_lo = static_cast<uint8_t>(std::floor(k_cont));
        const double frac = k_cont - static_cast<double>(k_lo);

        if (k_lo >= 12u || frac < 0.25) {
            apply_seed_override(std::min<uint8_t>(12u, k_lo), 20);
        } else if (frac > 0.75) {
            apply_seed_override(std::min<uint8_t>(12u, static_cast<uint8_t>(k_lo + 1u)), 20);
        } else {
            // Smooth transition zone: interleave 4 blocks of `k* = k_lo + 1` (even blocks) +
            // 4 blocks of `k* - 1 = k_lo` (odd blocks) over shared 5-bit rolling window `span = k_hi`!
            fill_alphabet_20(alphabet_lut);
            alphabet_size = 20;
            const uint8_t k_hi = static_cast<uint8_t>(k_lo + 1u);
            seed_span = k_hi;
            seed_weight = k_hi;
            num_seed_patterns = 2;
            const uint16_t mask_hi = static_cast<uint16_t>((1u << k_hi) - 1u);
            const uint16_t mask_lo = static_cast<uint16_t>((1u << k_lo) - 1u);
            seed_pattern_bits = mask_hi;
            const auto plan_hi = simd::make_seed_extract_plan(mask_hi, seed_span, 5);
            const auto plan_lo = simd::make_seed_extract_plan(mask_lo, seed_span, 5);
            for (int b = 0; b < 8; ++b) {
                block_seed_plans[b] = ((b & 1) == 0) ? plan_hi : plan_lo;
            }
            seed_plan = plan_hi;
        }
        return;
    }

    if (similarity < 0.48f) {
        // Deep twilight homology (`[0.40, 0.48)`) in 12-class biochemical BLOSUM62 alphabet (`H2(12) ~ 3.04 bits/aa`):
        // Keep 12-AA alphabet intact, unlock continuous seed weight `w_cont` down to `5.0` (interleaving `kS5` 5-of-7
        // and `kS6` 6-of-9 complementary spaced seeds on medium sets, ramping smoothly to `w >= 6..14` at scale),
        // and keep `num_hashes` in multiples of 8 (`48` default, `56` on dense multi-million+ graphs).
        fill_alphabet_12(alphabet_lut);
        alphabet_size = 12;
        num_hashes = (log2_n >= 21.25) ? 56u : 48u;

        const double h2_eff = 0.92 * h2;
        const double t_sim = std::clamp((static_cast<double>(similarity) - 0.40) / 0.08, 0.0, 1.0);
        const double w_cont = std::clamp((log2_n + 4.20 + 0.32 * t_sim - len_bits) / h2_eff, 5.0, 14.0);
        const uint8_t w_lo = static_cast<uint8_t>(std::floor(w_cont));
        const double frac = w_cont - static_cast<double>(w_lo);

        if (w_lo >= 14u || frac < 0.24) {
            apply_seed_override(std::min<uint8_t>(14u, w_lo), 12);
        } else if (frac > 0.76) {
            apply_seed_override(std::min<uint8_t>(14u, static_cast<uint8_t>(w_lo + 1u)), 12);
        } else {
            const uint8_t w_hi = static_cast<uint8_t>(w_lo + 1u);
            uint8_t sp_hi = 12;
            uint8_t sp_lo = 12;
            const uint16_t* tbl_hi = spaced_seed_table_8(w_hi, sp_hi);
            const uint16_t* tbl_lo = spaced_seed_table_8(w_lo, sp_lo);
            const uint8_t shared_span = std::max(sp_hi, sp_lo);
            const uint8_t slot_bits = (shared_span > 12) ? uint8_t{4} : uint8_t{5};

            seed_span = shared_span;
            seed_weight = w_hi;
            num_seed_patterns = 8;
            seed_pattern_bits = tbl_hi[0];
            for (int i = 0; i < 4; ++i) {
                block_seed_plans[2 * i]     = simd::make_seed_extract_plan(tbl_hi[i], shared_span, slot_bits);
                block_seed_plans[2 * i + 1] = simd::make_seed_extract_plan(tbl_lo[i], shared_span, slot_bits);
            }
            seed_plan = simd::make_seed_extract_plan(seed_pattern_bits, seed_span, slot_bits);
        }
        return;
    }

    // Medium / twilight homology (`0.50 .. 0.75`) in 15-class balanced BLOSUM62 alphabet:
    // Closed-form collision-entropy seed weight `w*` with zero discrete `45M / 180M / 250M` cliffs!
    fill_alphabet_15(alphabet_lut);
    alphabet_size = 15;
    if (similarity < 0.62f) {
        // Smooth monotonic log-scale round cap across [~1.5M, 16.8M] (`log2_n` in [20.5, 24.0]):
        // sparse/small sets converge cleanly in 28 rounds, ramping smoothly up to 48 rounds on dense
        // multi-10M+ evolutionary graphs with zero non-monotonic windows or step cliffs!
        const double scale_t = std::clamp((log2_n - 20.5) / 3.5, 0.0, 1.0);
        num_hashes = static_cast<uint32_t>(std::lround(28.0 + 20.0 * scale_t));
    }

    const double h2_eff = 0.92 * h2;
    const double t_sim = std::clamp((static_cast<double>(similarity) - 0.50) / 0.22, 0.0, 1.0);
    const double w_cont = std::clamp((log2_n + 5.32 + 0.32 * t_sim - len_bits) / h2_eff, 6.0, 14.0);
    const uint8_t w_lo = static_cast<uint8_t>(std::floor(w_cont));
    const double frac = w_cont - static_cast<double>(w_lo);

    if (w_lo >= 14u || frac < 0.24) {
        apply_seed_override(std::min<uint8_t>(14u, w_lo), 15);
    } else if (frac > 0.76) {
        apply_seed_override(std::min<uint8_t>(14u, static_cast<uint8_t>(w_lo + 1u)), 15);
    } else {
        // Transition interval `[w_lo + 0.24, w_lo + 0.78]`: interleave 4 complementary patterns of `w* = w_lo + 1`
        // (even blocks `0,2,4,6`) and 4 complementary patterns of `w* - 1 = w_lo` (odd blocks `1,3,5,7`) so any
        // prefix of `M = 16, 24, 32, 48, 64` rounds executes an exact 50/50 coarse-to-fine balance!
        const uint8_t w_hi = static_cast<uint8_t>(w_lo + 1u);
        uint8_t sp_hi = 12;
        uint8_t sp_lo = 12;
        const uint16_t* tbl_hi = spaced_seed_table_8(w_hi, sp_hi);
        const uint16_t* tbl_lo = spaced_seed_table_8(w_lo, sp_lo);
        const uint8_t shared_span = std::max(sp_hi, sp_lo);
        const uint8_t slot_bits = (shared_span > 12) ? uint8_t{4} : uint8_t{5};

        seed_span = shared_span;
        seed_weight = w_hi;
        num_seed_patterns = 8;
        seed_pattern_bits = tbl_hi[0];
        for (int i = 0; i < 4; ++i) {
            block_seed_plans[2 * i]     = simd::make_seed_extract_plan(tbl_hi[i], shared_span, slot_bits);
            block_seed_plans[2 * i + 1] = simd::make_seed_extract_plan(tbl_lo[i], shared_span, slot_bits);
        }
        seed_plan = simd::make_seed_extract_plan(seed_pattern_bits, seed_span, slot_bits);
    }
}

}  // namespace yclust
