#pragma once

#include <cstddef>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <string>

namespace yclust {

// Local sequence index within a single node/shard (supports up to 4.29B sequences per shard)
using LocalSeqId = uint32_t;
inline constexpr LocalSeqId kInvalidLocalId = std::numeric_limits<LocalSeqId>::max();

// Global sequence identifier across distributed shards: (shard_id:16 << 48) | local_id:48
using GlobalSeqId = uint64_t;
inline constexpr GlobalSeqId kInvalidGlobalId = std::numeric_limits<GlobalSeqId>::max();

constexpr GlobalSeqId make_global_id(uint16_t shard_id, uint64_t local_id) noexcept {
    return (static_cast<GlobalSeqId>(shard_id) << 48) | (local_id & 0x0000FFFFFFFFFFFFULL);
}

constexpr uint16_t shard_of(GlobalSeqId gid) noexcept {
    return static_cast<uint16_t>(gid >> 48);
}

constexpr uint64_t local_of(GlobalSeqId gid) noexcept {
    return gid & 0x0000FFFFFFFFFFFFULL;
}

// Sequence length sentinel for proteins >= 65535 aa (falls back to full offset table)
inline constexpr uint16_t kLengthOverflowSentinel = 0xFFFFu;

// Compact 8-byte MinHash entry: high 48 bits = uniform hash, low 16 bits = 0-based k-mer start pos.
// Zero extra storage/network cost over raw 64-bit hash while enabling 1-ns geometric overhang
// filtering and O(L) diagonal-anchored alignment!
struct PackedSketch {
    static constexpr uint16_t kPosOverflow = 0xFFFEu;
    static constexpr uint16_t kPosInvalid  = 0xFFFFu;
    static constexpr uint64_t kEmptyRaw    = std::numeric_limits<uint64_t>::max();

    uint64_t raw = kEmptyRaw;

    constexpr PackedSketch() noexcept = default;
    constexpr explicit PackedSketch(uint64_t raw_val) noexcept : raw(raw_val) {}

    static constexpr PackedSketch pack(uint64_t full_hash, uint32_t pos) noexcept {
        const uint16_t pos16 = (pos >= kPosOverflow) ? kPosOverflow : static_cast<uint16_t>(pos);
        // Reserve UINT64_MAX for empty sketch
        uint64_t h48 = full_hash >> 16;
        if (h48 == 0xFFFFFFFFFFFFULL && pos16 == kPosInvalid) {
            h48 -= 1;
        }
        return PackedSketch((h48 << 16) | static_cast<uint64_t>(pos16));
    }

    constexpr bool empty() const noexcept { return raw == kEmptyRaw; }
    constexpr uint64_t hash48() const noexcept { return raw >> 16; }
    constexpr uint16_t pos16() const noexcept { return static_cast<uint16_t>(raw & 0xFFFFu); }
    constexpr bool has_exact_pos() const noexcept { return pos16() < kPosOverflow; }

    constexpr bool operator<(const PackedSketch& other) const noexcept { return raw < other.raw; }
    constexpr bool operator==(const PackedSketch& other) const noexcept { return raw == other.raw; }
    constexpr bool operator!=(const PackedSketch& other) const noexcept { return raw != other.raw; }
};

static_assert(sizeof(PackedSketch) == sizeof(uint64_t), "PackedSketch must be 8 bytes");

// Alignment coverage enforcement mode (aligned with MMseqs2 / CD-HIT conventions)
enum class CoverageMode : uint8_t {
    Bidirectional = 0,  // Alignment covers >= cov of BOTH query and target (default, prevents domain chaining)
    TargetShort   = 1,  // Alignment covers >= cov of shorter/member sequence (CD-HIT -aS style)
    QueryRep      = 2   // Alignment covers >= cov of longer/representative sequence (CD-HIT -aL style)
};

// Intra-basin centroid selection mode (aligned with MMseqs2 --cluster-mode conventions):
// - 0 (`SetCover`) & 2 (`LongestFirst`) are the main pairwise/star-verified benchmark modes.
// - 1 (`ConnectedComponent`) is an optional fast coarse single-linkage mode for family/superfamily
//   or downstream MSA/structure pre-grouping (does NOT guarantee intra-cluster pairwise similarity).
enum class ClusterMode : uint8_t {
    SetCover           = 0,  // Greedy Set-Cover (degree / consensus-centrality first; MMseqs2 mode 0)
    ConnectedComponent = 1,  // Connected components of verified homology edges (single-linkage, skips FinalCluster)
    LongestFirst       = 2   // Longest sequence first (CD-HIT / UniRef canonical seed definition, default)
};

inline constexpr bool is_valid_coverage_mode(int raw) noexcept {
    return raw == 0 || raw == 1 || raw == 2;
}

inline CoverageMode parse_coverage_mode(int raw) {
    switch (raw) {
        case 0: return CoverageMode::Bidirectional;
        case 1: return CoverageMode::TargetShort;
        case 2: return CoverageMode::QueryRep;
        default:
            throw std::invalid_argument(
                "Invalid --cov-mode value " + std::to_string(raw) +
                " (expected 0=bidirectional, 1=short, or 2=rep)");
    }
}

inline constexpr bool is_valid_cluster_mode(int raw) noexcept {
    return raw == 0 || raw == 1 || raw == 2;
}

inline ClusterMode parse_cluster_mode(int raw) {
    switch (raw) {
        case 0: return ClusterMode::SetCover;
        case 1: return ClusterMode::ConnectedComponent;
        case 2: return ClusterMode::LongestFirst;
        default:
            throw std::invalid_argument(
                "Invalid --cluster-mode value " + std::to_string(raw) +
                " (expected 0=set-cover, 1=connected-component, or 2=longest-first)");
    }
}

inline constexpr bool cluster_mode_runs_final(ClusterMode m) noexcept {
    return m != ClusterMode::ConnectedComponent;
}

// Check whether two sequence lengths can ever satisfy the coverage mode without massive indels.
inline constexpr bool pass_length_gate(uint32_t len_a,
                                       uint32_t len_b,
                                       float coverage,
                                       CoverageMode mode) noexcept {
    if (len_a == 0 || len_b == 0) return false;
    if (mode != CoverageMode::Bidirectional) {
        // Note: In TargetShort mode, cross-length pairs are ONLY allowed during final leaf attachment,
        // NOT during symmetric transitive Union-Find merging!
        return true;
    }
    const uint32_t min_l = (len_a < len_b) ? len_a : len_b;
    const uint32_t max_l = (len_a < len_b) ? len_b : len_a;
    return static_cast<float>(min_l) >= coverage * static_cast<float>(max_l);
}

// 1-ns Geometric Overhang Filter using only (len_a, pos_a, len_b, pos_b) before reading sequences!
inline constexpr bool pass_geometric_overhang(uint32_t len_a,
                                              uint16_t pos_a,
                                              uint32_t len_b,
                                              uint16_t pos_b,
                                              float coverage,
                                              uint32_t max_indel_slack,
                                              CoverageMode mode) noexcept {
    if (pos_a >= PackedSketch::kPosOverflow || pos_b >= PackedSketch::kPosOverflow) {
        return true;  // Ultra-long protein sentinel: fall through safely to sequence check
    }
    const uint32_t left_span = (pos_a < pos_b) ? pos_a : pos_b;
    const uint32_t rem_a = (len_a > pos_a) ? (len_a - pos_a) : 0;
    const uint32_t rem_b = (len_b > pos_b) ? (len_b - pos_b) : 0;
    const uint32_t right_span = (rem_a < rem_b) ? rem_a : rem_b;
    const uint32_t max_colinear_overlap = left_span + right_span + max_indel_slack;

    const uint32_t min_l = (len_a < len_b) ? len_a : len_b;
    const uint32_t max_l = (len_a < len_b) ? len_b : len_a;

    switch (mode) {
        case CoverageMode::Bidirectional:
        case CoverageMode::QueryRep:
            return static_cast<float>(max_colinear_overlap) >= coverage * static_cast<float>(max_l);
        case CoverageMode::TargetShort:
            return static_cast<float>(max_colinear_overlap) >= coverage * static_cast<float>(min_l);
    }
    return true;
}

}  // namespace yclust
