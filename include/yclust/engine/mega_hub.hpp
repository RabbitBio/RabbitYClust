#pragma once

#include "yclust/engine/cascade_store.hpp"

namespace yclust {

inline constexpr size_t kMaxMegaHubs = 4096;
inline constexpr uint32_t kMinMegaHubSize = 16;
inline constexpr uint32_t kMaxSourceClusterSize = 96;

template<class IdT>
struct MegaHubInfo {
    IdT rep_id;
    uint32_t sz;
    uint32_t len;
};

template<class IdT>
struct MegaHubWinner {
    IdT seq_id;
    IdT new_rep;
};

template<class IdT>
struct MegaHubQueries {
    const std::vector<MegaHubInfo<IdT>>& hubs;
    const std::vector<IdT>& assignments;
    // Owners know the size of each local query's original cluster. The
    // unpartitioned path indexes this table by the original representative.
    const std::vector<uint8_t>& sizes;
    const std::vector<uint64_t>& singleton_bits;
    uint64_t first;
    size_t count;
    bool singletons_only;
};

template<class IdT>
struct MegaHubScan {
    std::vector<MegaHubWinner<IdT>> winners;
    uint64_t dp = 0;
    uint64_t candidates = 0;
};

// Build the same ordered hub index and score a disjoint range of queries.
// The owner variant uses local sequence views for both DP and retries.
template<bool Owner, class IdT>
void scan_mega_hubs(const SeqProvider&, const SimilarityProfile&, const MegaHubQueries<IdT>&,
                    MegaHubScan<IdT>&, size_t threads, bool progress,
                    CascadeStore<IdT>* cascade = nullptr, LshBatchExecutor* executor = nullptr);

}  // namespace yclust
