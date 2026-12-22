#pragma once

#ifdef YCLUST_HAS_MPI

#include <cstdint>
#include <vector>

namespace yclust { struct PipelineOptions; }

namespace yclust::mpi {

class MpiGrid;
class DistSeqStore;
struct DistPipelineOptions;

// Collective on the grid. Input shards have already been charged to RAM.
void check_memory_plan(const MpiGrid&, const DistSeqStore&, const DistPipelineOptions&);

namespace memory_detail {

// One record per rank and scope. Device/inode zero denotes the physical host.
struct Sample {
    uint64_t device, inode, available;
    uint64_t resident, replica, released, workspace;
};

// Aggregate ranks before comparing the copy and computation peaks. Exposed
// separately to test nested limits with synthetic capacities.
bool check_scopes(const std::vector<Sample>& samples, bool optional = false);
uint64_t replica_share(uint64_t bytes, int rank, int size);
uint64_t round_workspace(const PipelineOptions&, uint64_t total, uint32_t rank);
void check_input_allocation(const MpiGrid&, uint64_t bytes);
bool can_stage_shm_copy(const MpiGrid&, uint64_t bytes);

} // namespace memory_detail
} // namespace yclust::mpi

#endif
