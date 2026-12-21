#pragma once

#include "yclust/cluster/edge_validator.hpp"

namespace yclust {

struct LshRoundTiming;

// Decisions made once per pass using the full active count, never the size of
// a physical shard. The projection and partition boundaries are CPU semantics.
struct BucketPlan {
    SimilarityProfile profile;
    uint64_t active;
    uint32_t columns, band, radix_bits;
    bool streamed, row_spill, blacklist;
};

// This is the CPU's existing raw-task path. Decide per pass using the
// global active count so dropping below the threshold restores cache replay.
inline constexpr bool raw_lsh_wave(uint64_t active, uint32_t band, size_t waves) noexcept {
    return active >= 50000000ULL && band == 1 && waves == 1;
}

inline CoverageMode lsh_alignment_coverage(const SimilarityProfile& profile) noexcept {
    return profile.cluster_mode == ClusterMode::ConnectedComponent
        ? profile.cov_mode : CoverageMode::Bidirectional;
}

struct BucketCounts {
    uint64_t collisions = 0, large = 0, spans = 0;
    uint32_t largest = 0;
};

template<class IdT>
struct FilteredWave {
    std::vector<AlignPairTaskT<IdT>>& tasks;
    std::vector<VerifiedEdgeT<IdT>>& accepted;
    std::vector<DeferredNegCacheUpdateT<IdT>>& deferred;
    EdgeValidationStats& stats;
    uint64_t remaining;
    size_t& retained;
    double& alignment_seconds;
};

// One invocation per logical wave. Pair and component negatives are frozen
// during filtering. The caller commits results before starting another wave.
struct BucketExecutor {
    virtual ~BucketExecutor() = default;
    virtual double begin(const BucketPlan&, const std::vector<uint32_t>*) = 0;
    virtual double begin(const BucketPlan&, const std::vector<uint64_t>*) = 0;
    virtual BucketCounts partition(uint32_t round, uint32_t part, LshRoundTiming* timing) = 0;
    virtual void filter(unsigned wave, unsigned waves, NegativePairCache*, RootPairNegCache*,
                        FilteredWave<uint32_t>) = 0;
    virtual void filter(unsigned wave, unsigned waves, NegativePairCache*, RootPairNegCache*,
                        FilteredWave<uint64_t>) = 0;
    virtual double finish() = 0;
};

}  // namespace yclust
