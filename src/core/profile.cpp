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

void SimilarityProfile::configure_adaptive_schedule(uint64_t active_sequences,
                                                    double dataset_renyi_h2,
                                                    bool has_length_keying) {
    const double h2 = std::clamp(dataset_renyi_h2, 2.2, 4.3);
    // Alternating half-shifted log-length bin adds ~2.8 bits of collision-free entropy
    const double len_bits = (has_length_keying && cov_mode != CoverageMode::TargetShort) ? 2.8 : 0.0;

    if (similarity >= 0.75f) {
        // High/upper-medium identity (20-AA contiguous k-mer):
        // Scale k from 8 -> 9 (>= 20M) -> 10 (>= 80M, s>=0.85) -> 11 (>= 250M, s>=0.85) for full 700M+ NR!
        uint8_t k_opt = 8;
        if (active_sequences >= 250000000ULL && similarity >= 0.85f) {
            k_opt = 11;
        } else if (active_sequences >= 80000000ULL && similarity >= 0.85f) {
            k_opt = 10;
        } else if (active_sequences >= 20000000ULL) {
            k_opt = 9;
        } else if (active_sequences <= 5000000ULL && similarity >= 0.85f) {
            // Give <=5M datasets 6 full 4-phase (log-length, rel-pos) cycles (24 rounds) for peak [0.90-0.92] recall
            num_hashes = std::max<uint32_t>(num_hashes, 24u);
            early_stop_merge_ratio = 1.0e-4f;
        }
        apply_seed_override(k_opt, 20);
        return;
    }

    // Medium/twilight homology (0.50 .. 0.75) in 15-class balanced alphabet:
    // Keep collision buckets small as N scales from 10^5 -> 10^9:
    const double entropy_inflate = std::pow(2.0, std::max(0.0, (3.50 - h2) * 6.0));
    const double eff_n = static_cast<double>(active_sequences) * entropy_inflate *
                         (len_bits > 0.0 ? 1.0 : 4.0);

    if (eff_n < 250000.0) {
        apply_seed_override(6, 15);
        return;
    }
    if (eff_n < 2500000.0) {
        if (eff_n >= 500000.0 && similarity < 0.62f) {
            // At ~0.5M..2.5M active centroids in twilight zone (e.g., 1M NR s=0.50), interleave
            // 6 complementary w=7 patterns + 2 complementary w=6 patterns over 40 rounds: preserves
            // 10 full w=6 twilight rounds while avoiding 800k-pair w=6 bucket blowups!
            constexpr uint16_t kW7[6] = {
                0b00111010111u, 0b00110110111u, 0b01101011011u,
                0b01011011011u, 0b01110100111u, 0b11010101011u};
            constexpr uint16_t kW6[2] = {0b00011010111u, 0b00110101011u};
            seed_span = 11;
            seed_weight = 7;
            num_seed_patterns = 8;
            seed_pattern_bits = kW7[0];
            for (int b = 0; b < 6; ++b) block_seed_plans[b] = simd::make_seed_extract_plan(kW7[b], 11);
            for (int b = 0; b < 2; ++b) block_seed_plans[6 + b] = simd::make_seed_extract_plan(kW6[b], 11);
            seed_plan = simd::make_seed_extract_plan(seed_pattern_bits, seed_span);
            num_hashes = 32;
        }
        // Otherwise preserve `from_similarity`'s interleaved 4x w=7 (`kCoarse7`) + 4x w=6 (`kFine6`) schedule!
        return;
    }
    if (eff_n >= 180000000.0) {
        // Full-NR scale (e.g., 200M..800M active centroids in nr-2024):
        // - For s >= 0.62 (e.g. s=0.70 / Pass 2 s=0.68): interleave 4 w=10 + 4 w=9 spaced seeds over span 12
        // - For s <  0.62 (e.g. Pass 3 s=0.50): use 8 complementary w=9 spaced seeds (38.4B x 25 geo space!)
        if (similarity >= 0.62f) {
            constexpr uint16_t kMix10[4] = {0b111101101111u, 0b111011101111u, 0b110111011111u, 0b111110110111u};
            constexpr uint16_t kMix9[4]  = {0b011101101111u, 0b011110110111u, 0b111010110111u, 0b110110110111u};
            seed_span = 12;
            seed_weight = 10;
            num_seed_patterns = 8;
            seed_pattern_bits = kMix10[0];
            for (int b = 0; b < 4; ++b) {
                block_seed_plans[b]     = simd::make_seed_extract_plan(kMix10[b], 12);
                block_seed_plans[b + 4] = simd::make_seed_extract_plan(kMix9[b], 12);
            }
            seed_plan = simd::make_seed_extract_plan(seed_pattern_bits, seed_span);
        } else {
            apply_seed_override(9, 15);
        }
        return;
    }
    if (eff_n >= 45000000.0) {
        // At >= 45M active centroids (e.g., 100M..600M NR), interleave 4 w=9 patterns (15^9 = 38.4B keys)
        // with 4 w=8 patterns (15^8 = 2.56B keys) to keep buckets tiny while maintaining full recall!
        constexpr uint16_t kMix9[4] = {0b011101101111u, 0b011110110111u, 0b111010110111u, 0b110110110111u};
        constexpr uint16_t kMix8[4] = {0b001110110111u, 0b011011010111u, 0b110101101101u, 0b101101101011u};
        seed_span = 12;
        seed_weight = 9;
        num_seed_patterns = 8;
        seed_pattern_bits = kMix9[0];
        for (int b = 0; b < 4; ++b) {
            block_seed_plans[b]     = simd::make_seed_extract_plan(kMix9[b], 12);
            block_seed_plans[b + 4] = simd::make_seed_extract_plan(kMix8[b], 12);
        }
        seed_plan = simd::make_seed_extract_plan(seed_pattern_bits, seed_span);
        return;
    }
    // For 2.5M .. 45M active sequences (e.g., nr_10m), maintain 8 complementary w=8 spaced seeds
    apply_seed_override(8, 15);
}

}  // namespace yclust
