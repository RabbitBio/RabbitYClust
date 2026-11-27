#pragma once

#include "yclust/core/types.hpp"

#include <cstddef>
#include <cstdint>
#include <vector>

namespace yclust {

// Compact routing record exchanged across radix partitions (Single-Node) or MPI ranks (Distributed).
struct SketchRouteTuple {
    PackedSketch sketch;         // (hash48 << 16) | pos16
    GlobalSeqId seq_id = 0;      // Global sequence ID (encodes source shard + local offset)
    GlobalSeqId prior_root = 0;  // Current connected-component root for O(1) prior-edge skipping
    uint16_t seq_len = 0;        // Sequence length (or kLengthOverflowSentinel) for 1-ns length gating
    uint16_t flags = 0;          // Bit flags (e.g., pre-condensed local representative)
};

// Homogeneous communication & partitioning abstraction:
// - SharedMemRadixExchange:NumRanks == 1, in-memory / NVMe bucketed MSB radix partitioning
// - MpiPartitionExchange:  NumRanks >= 2, hash-routed MPI_Alltoallv with hot-bucket pre-condensation
class IPartitionExchange {
public:
    virtual ~IPartitionExchange() = default;

    virtual int rank() const noexcept = 0;
    virtual int num_ranks() const noexcept = 0;

    // Route local tuples by sketch.hash48() so identical MinHash values land in the same worker bucket.
    virtual void route_round_tuples(uint32_t round_idx,
                                    std::vector<SketchRouteTuple>& local_in_out) = 0;

    // Global sum reduction (e.g., to detect global convergence / Early-Stop across all ranks).
    virtual uint64_t all_reduce_sum(uint64_t local_value) = 0;
};

// Abstract Disjoint-Set / Connected-Components engine unifying Wait-Free Atomic Union-Find (1 node)
// and Distributed Shiloach-Vishkin / Label Propagation (multi-node MPI).
class IDisjointSetEngine {
public:
    virtual ~IDisjointSetEngine() = default;

    virtual GlobalSeqId find_root(GlobalSeqId id) const noexcept = 0;
    virtual bool same_component(GlobalSeqId a, GlobalSeqId b) const noexcept = 0;

    // Commit validated edges discovered in the current round and return newly merged component count.
    virtual uint64_t commit_validated_edges(
        const std::pair<GlobalSeqId, GlobalSeqId>* edges,
        size_t edge_count) = 0;

    virtual uint64_t count_components() const = 0;
};

}  // namespace yclust
