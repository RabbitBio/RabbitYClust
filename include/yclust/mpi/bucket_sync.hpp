#pragma once

#ifdef YCLUST_HAS_MPI

#include <cstdint>

namespace yclust::mpi {

struct StaticBucketStats {
    uint64_t before = 0, after = 0, sent = 0, received = 0, bytes = 0;
};

struct NodeDpStats {
    uint64_t tasks = 0, helped = 0, bytes = 0, fallback = 0;
    double prepare_s = 0, begin_s = 0, end_s = 0, mpi_s = 0;
    int peer = -1;
};

// Rank-local elapsed seconds, accumulated across calls in one wave. Entry
// and count are reductions. The *_mpi_s values are subsets of their phase,
// measured inside MPI calls (including any wait for other ranks).
struct CommitTiming {
    double enter_s = 0, dedup_s = 0, count_s = 0, budget_s = 0, connect_s = 0, retain_s = 0;
    double budget_mpi_s = 0, connect_mpi_s = 0, retain_mpi_s = 0;
};

struct CcTiming {
    double enter_s = 0, local_s = 0, global_s = 0, publish_s = 0;
    double local_mpi_s = 0, global_mpi_s = 0, publish_mpi_s = 0;
};

}  // namespace yclust::mpi

#endif  // YCLUST_HAS_MPI
