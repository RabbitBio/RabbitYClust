#pragma once

#include <cstddef>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <vector>

namespace yclust {

// Compact 32-bit sequence index (used automatically when shard/DB sequence count < 4.29B)
using LocalSeqId = uint32_t;
inline constexpr LocalSeqId kInvalidLocalId = std::numeric_limits<LocalSeqId>::max();

// Extended 64-bit sequence index (used automatically for ultra-scale 4.29B .. 30B+ single-DB runs)
using SeqId64 = uint64_t;
inline constexpr SeqId64 kInvalidSeqId64 = std::numeric_limits<SeqId64>::max();

template <typename IdT>
inline constexpr IdT invalid_seq_id() noexcept {
    static_assert(std::is_same_v<IdT, uint32_t> || std::is_same_v<IdT, uint64_t>,
                  "IdT must be uint32_t or uint64_t");
    return std::numeric_limits<IdT>::max();
}

// Fast avalanche mixer preserving all 64 bits of a sequence ID (safe for IDs > 4.29B).
inline constexpr uint64_t mix_seq_id64(uint64_t x) noexcept {
    x ^= x >> 33;
    x *= 0xff51afd7ed558ccdULL;
    x ^= x >> 33;
    x *= 0xc4ceb9fe1a85ec53ULL;
    x ^= x >> 33;
    return x;
}

// Collision-free 64-bit canonical pair mixer safe for full 64-bit sequence IDs (10B .. 30B+).
inline constexpr uint64_t mix_seq_pair64(uint64_t lo, uint64_t hi) noexcept {
    return mix_seq_id64(lo ^ (mix_seq_id64(hi + 0x9E3779B97F4A7C15ULL) << 1));
}

// Runtime dual-width cluster assignment buffer (`4 B/seq` when < 4.29B, `8 B/seq` when >= 4.29B).
class DualWidthIdBuffer {
public:
    bool is_64bit() const noexcept { return use_u64_; }

    size_t size() const noexcept { return use_u64_ ? u64_.size() : u32_.size(); }
    bool empty() const noexcept { return size() == 0; }

    void clear() noexcept {
        u32_.clear();
        u64_.clear();
    }

    void init_u32() noexcept {
        use_u64_ = false;
        u32_.clear();
        std::vector<uint64_t>().swap(u64_);
    }

    void init_u64() noexcept {
        use_u64_ = true;
        u64_.clear();
        std::vector<uint32_t>().swap(u32_);
    }

    std::vector<uint32_t>& u32() noexcept { return u32_; }
    const std::vector<uint32_t>& u32() const noexcept { return u32_; }

    std::vector<uint64_t>& u64() noexcept { return u64_; }
    const std::vector<uint64_t>& u64() const noexcept { return u64_; }

    uint64_t get(size_t idx) const noexcept {
        return use_u64_ ? u64_[idx] : static_cast<uint64_t>(u32_[idx]);
    }

    uint64_t operator[](size_t idx) const noexcept { return get(idx); }

private:
    bool use_u64_ = false;
    std::vector<uint32_t> u32_;
    std::vector<uint64_t> u64_;
};

// Global sequence identifier across distributed shards: (shard_id:22 << 42) | local_id:42
// Supports up to 4,194,303 MPI ranks x 4.40 trillion sequences per single rank!
using GlobalSeqId = uint64_t;
using ShardId = uint32_t;
inline constexpr uint32_t kGlobalLocalBits = 42u;
inline constexpr uint32_t kGlobalShardBits = 64u - kGlobalLocalBits;
inline constexpr ShardId  kMaxGlobalShards = (1u << kGlobalShardBits) - 1u;  // 4,194,303 MPI ranks
inline constexpr uint64_t kGlobalLocalMask = (1ULL << kGlobalLocalBits) - 1ULL;
inline constexpr GlobalSeqId kInvalidGlobalId = std::numeric_limits<GlobalSeqId>::max();

constexpr GlobalSeqId make_global_id(ShardId shard_id, uint64_t local_id) noexcept {
    return (static_cast<GlobalSeqId>(shard_id) << kGlobalLocalBits) | (local_id & kGlobalLocalMask);
}

constexpr ShardId shard_of(GlobalSeqId gid) noexcept {
    return static_cast<ShardId>(gid >> kGlobalLocalBits);
}

constexpr uint64_t local_of(GlobalSeqId gid) noexcept {
    return gid & kGlobalLocalMask;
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
    SetCover           = 0,  // Greedy Set-Cover (degree / consensus-centrality first; MMseqs2 mode 0, default)
    ConnectedComponent = 1,  // Connected components of verified homology edges (single-linkage, skips FinalCluster)
    LongestFirst       = 2   // Longest sequence first (CD-HIT / UniRef canonical seed definition)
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
