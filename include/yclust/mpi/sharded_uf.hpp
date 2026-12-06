#pragma once

#ifdef YCLUST_HAS_MPI

#include "yclust/core/types.hpp"
#include "yclust/mpi/dist_store.hpp"
#include "yclust/mpi/mpi_grid.hpp"

#include <cstddef>
#include <cstdint>
#include <vector>

namespace yclust::mpi {

struct DistUfEdge {
    GlobalSeqId u = 0;
    GlobalSeqId v = 0;
    uint32_t len_u = 0;
    uint32_t len_v = 0;
};

// Strictly canonical root comparator: longer sequence wins; ties broken by smaller GlobalSeqId.
inline constexpr bool is_better_canonical_root(GlobalSeqId a,
                                               uint32_t len_a,
                                               GlobalSeqId b,
                                               uint32_t len_b) noexcept {
    return (len_a != len_b) ? (len_a > len_b) : (a < b);
}

// O(N/P)-per-node Distributed Shiloach-Vishkin Disjoint-Set:
// - Stores ONLY local shard parents (`12 B/seq` = ~60 MB/node at 100B sequences / 20,000 nodes).
// - Converges exact connected components with residual root-bridge forwarding (zero lost merges)
//   and restores 100% 1-hop flat `parent_local_[i]` at the end of every Superstep Epoch.
class ShardedSVUnionFind {
public:
    ShardedSVUnionFind() = default;

    // Initialize all local sequences `[0 .. store.local_num_sequences())` (or an active subset) as singleton roots.
    void init_all(const DistSeqStore& store);

    // Initialize only an active subset `active_local_ids` (`parent` indexed by `0 .. active_local_ids.size()-1`,
    // or full shard with inactive nodes left as self-roots). Using full-shard indexing keeps O(1) `local_of(gid)`!
    ShardId my_shard_id() const noexcept { return shard_id_; }
    size_t local_size() const noexcept { return parent_gid_.size(); }

    GlobalSeqId parent_gid(uint64_t local_id) const noexcept {
        return parent_gid_[static_cast<size_t>(local_id)];
    }

    uint32_t parent_length(uint64_t local_id) const noexcept {
        return parent_len_[static_cast<size_t>(local_id)];
    }

    bool is_root(uint64_t local_id) const noexcept {
        return parent_gid_[static_cast<size_t>(local_id)] == make_global_id(shard_id_, local_id);
    }

    // Apply verified undirected homology edges across all ranks and flatten every vertex to its exact 1-hop root.
    // Returns the global number of newly merged root components in this Epoch.
    uint64_t apply_edges_and_flatten(const MpiGrid& grid,
                                     const std::vector<DistUfEdge>& local_edges,
                                     int omp_threads = 1);

    const std::vector<GlobalSeqId>& raw_parents() const noexcept { return parent_gid_; }

private:
    void resolve_current_parents(const MpiGrid& grid,
                                 std::vector<DistUfEdge>& inout_edges,
                                 int omp_threads) const;
    void flatten_pointer_jumping(const MpiGrid& grid, int omp_threads);

    ShardId shard_id_ = 0;
    std::vector<GlobalSeqId> parent_gid_;
    std::vector<uint32_t> parent_len_;
};

}  // namespace yclust::mpi

#endif  // YCLUST_HAS_MPI
