#pragma once

#include "yclust/cluster/edge_validator.hpp"

namespace yclust {

// Decisions made once per pass using the full active count, never the size of
// a physical shard. The projection and partition boundaries are CPU semantics.
struct BucketPlan {
    SimilarityProfile profile;
    uint64_t active;
    uint32_t columns, band, radix_bits;
    bool streamed, row_spill, blacklist;
};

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
};

// One invocation per logical wave. Pair and component negatives are frozen
// during filtering. The caller commits results before starting another wave.
struct BucketExecutor {
    virtual ~BucketExecutor() = default;
    virtual double begin(const BucketPlan&, const std::vector<uint32_t>*) = 0;
    virtual double begin(const BucketPlan&, const std::vector<uint64_t>*) = 0;
    virtual BucketCounts partition(uint32_t round, uint32_t part) = 0;
    virtual void filter(unsigned wave, unsigned waves, NegativePairCache*, RootPairNegCache*,
                        FilteredWave<uint32_t>) = 0;
    virtual void filter(unsigned wave, unsigned waves, NegativePairCache*, RootPairNegCache*,
                        FilteredWave<uint64_t>) = 0;
    virtual double finish() = 0;
};

}  // namespace yclust
