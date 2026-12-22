#pragma once

#ifdef YCLUST_HAS_MPI

#include "yclust/mpi/mpi_grid.hpp"

#include <cstdio>
#include <exception>
#include <limits>
#include <new>

namespace yclust::mpi {

// Run local I/O only. No collective may be called inside work because a peer that
// failed must meet the others at the error reduction, before their next MPI call.
template<class Fn>
void checked_io(MPI_Comm comm, Fn work) {
    int failed = std::numeric_limits<int>::max();
    char message[1024]{};
    try {
        work();
    } catch (const std::bad_alloc&) {
        MPI_Comm_rank(comm, &failed);
        std::snprintf(message, sizeof(message), "rank %d: insufficient memory, request more memory or nodes", failed);
    } catch (const std::exception& e) {
        MPI_Comm_rank(comm, &failed);
        std::snprintf(message, sizeof(message), "rank %d: %s", failed, e.what());
    }
    int first;
    MPI_Allreduce(&failed, &first, 1, MPI_INT, MPI_MIN, comm);
    if (first == std::numeric_limits<int>::max()) return;
    MPI_Bcast(message, sizeof(message), MPI_CHAR, first, comm);
    throw CollectiveValidationError(message);
}

}  // namespace yclust::mpi
#endif  // YCLUST_HAS_MPI
