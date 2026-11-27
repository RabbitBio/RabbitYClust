#pragma once

#include "yclust/engine/exchange.hpp"

#include <cstddef>
#include <cstdint>
#include <utility>
#include <vector>

#ifdef YCLUST_HAS_MPI
#include <mpi.h>
#endif

namespace yclust {

#ifdef YCLUST_HAS_MPI

// Distributed multi-node MPI partition exchange with hierarchical local hot-bucket pre-condensation.
// Before invoking `MPI_Alltoallv`, identical `(hash48, prior_root)` entries on the local rank are
// deduplicated down to at most `kMaxLocalRepsPerPriorRoot` longest sequences, eliminating O(N)
// hot-bucket network skew caused by massive viral/bacterial repeats!
class MpiPartitionExchange final : public IPartitionExchange {
public:
    static constexpr size_t kMaxLocalRepsPerPriorRoot = 2;

    explicit MpiPartitionExchange(MPI_Comm comm = MPI_COMM_WORLD);
    ~MpiPartitionExchange() override = default;

    int rank() const noexcept override { return rank_; }
    int num_ranks() const noexcept override { return num_ranks_; }
    MPI_Comm comm() const noexcept { return comm_; }

    void route_round_tuples(uint32_t round_idx,
                            std::vector<SketchRouteTuple>& local_in_out) override;

    uint64_t all_reduce_sum(uint64_t local_value) override;

    uint64_t last_precondensed_dropped() const noexcept { return last_dropped_; }

private:
    MPI_Comm comm_;
    int rank_ = 0;
    int num_ranks_ = 1;
    uint64_t last_dropped_ = 0;
};

// Distributed Shiloach-Vishkin / Label-Propagation Disjoint-Set Engine across MPI shards.
// Rank `p` owns local sequence shard `p` (`shard_of(gid) == p`). Multi-hop cross-node components
// converge deterministically to the minimum `GlobalSeqId` root in O(log D) supersteps.
class DistributedLabelPropDSU final : public IDisjointSetEngine {
public:
    DistributedLabelPropDSU(uint64_t local_num_sequences, MPI_Comm comm = MPI_COMM_WORLD);
    ~DistributedLabelPropDSU() override = default;

    // Query local parent/root for a sequence owned by THIS rank (`shard_of(id) == rank_`)
    GlobalSeqId find_root(GlobalSeqId id) const noexcept override;
    bool same_component(GlobalSeqId a, GlobalSeqId b) const noexcept override;

    // Synchronize arbitrary cross-node validated edges `(u, v)` discovered on any rank via
    // iterative hook + pointer-jumping supersteps, returning global newly merged component count.
    uint64_t commit_validated_edges(
        const std::pair<GlobalSeqId, GlobalSeqId>* edges,
        size_t edge_count) override;

    // Global connected component count across all MPI ranks (`sum_p |{i : parent_[i] == self}|`)
    uint64_t count_components() const override;

    // Batch-resolve current `prior_root` for an arbitrary array of local shard indices `[0..local_n)`
    const std::vector<GlobalSeqId>& local_parents() const noexcept { return parent_; }

private:
    MPI_Comm comm_;
    int rank_ = 0;
    int num_ranks_ = 1;
    uint64_t local_n_ = 0;
    uint64_t cached_global_components_ = 0;
    std::vector<GlobalSeqId> parent_;
};

#endif  // YCLUST_HAS_MPI

}  // namespace yclust
