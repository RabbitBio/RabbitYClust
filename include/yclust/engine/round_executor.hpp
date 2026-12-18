#pragma once

#include "yclust/engine/basin_executor.hpp"

#include <algorithm>
#include <functional>

namespace yclust {

// MPI must reject a row-spilled batch collectively before starting the
// workers. Use the same eight-column memory rule as the CPU sketch driver.
inline constexpr uint64_t sketch_resident_budget(uint64_t limit) noexcept {
    if (!limit) return UINT64_MAX;
    return std::max<uint64_t>(2ULL << 30, limit / 4 * 3 + (limit % 4) * 3 / 4);
}

inline constexpr bool needs_row_spill(uint64_t active, uint32_t band, uint64_t limit) noexcept {
    return band == 1 && limit && active > sketch_resident_budget(limit) / 72;
}

// A pass uses one globally chosen profile, active order and sketch layout.
// Physical rank counts affect placement only.
struct RoundPlan {
    SimilarityProfile profile;
    uint64_t active;
    uint32_t columns;
    bool subset, streamed, last;
};

struct RoundNegative {
    uint32_t slot = 0;
    uint8_t is_root = 0;
    uint64_t val = 0;
};

struct RoundSummary {
    EdgeValidationStats vst{};
    uint64_t count = 0, large = 0;
    uint32_t largest = 0;
    double filter_s = 0, align_s = 0;
};

using ReplayNegatives = std::function<void(const std::vector<RoundNegative>&)>;

template<class IdT>
struct RoundChannel {
    virtual ~RoundChannel() = default;
    virtual void start(const RoundPlan&, const std::vector<IdT>*) = 0;
    virtual void snapshot(std::vector<IdT>&) = 0;
    // Each rank contributes at most one round. All ranks, including idle
    // ranks in a short tail, receive the same aggregate and retained count.
    virtual size_t commit(const std::vector<IdT>* active, std::vector<OrderedEdge<IdT>>& edges,
                          const std::vector<VerifiedEdgeT<IdT>>& retained, size_t remaining,
                          RoundSummary& summary, const std::vector<RoundNegative>& negative,
                          const ReplayNegatives& replay) = 0;
    virtual uint64_t flatten() = 0;
};

struct RoundExecutor {
    virtual ~RoundExecutor() = default;
    virtual int rank() const = 0;
    virtual int size() const = 0;
    virtual RoundChannel<uint32_t>& channel(uint32_t) = 0;
    virtual RoundChannel<uint64_t>& channel(uint64_t) = 0;
    virtual void finish_rounds() = 0;
};

// Non-coordinator ranks return to the distributed basin service after LSH.
template<class IdT>
void execute_round_worker(const SeqProvider&, const PipelineOptions&, const RoundPlan&,
                          const std::vector<IdT>* active);

} // namespace yclust
