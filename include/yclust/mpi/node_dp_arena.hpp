#pragma once

#ifdef YCLUST_HAS_MPI

#include "yclust/mpi/mpi_grid.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>

#ifdef __linux__
#include <sys/statvfs.h>
#endif

namespace yclust::mpi {

// Construct collectively on shm_comm. Only the two partners synchronize
// during a wave, even when other pairs on the node skip balancing.
class NodeDpArena {
public:
    static constexpr size_t capacity = 128ULL << 20;

private:
    static constexpr size_t alignment = std::max<size_t>(64, alignof(std::max_align_t));
    static constexpr MPI_Aint segment = capacity + alignment;
    const MpiGrid& grid_;
    MPI_Comm pair_ = MPI_COMM_NULL;
    MPI_Win window_ = MPI_WIN_NULL;
    void* local_ = nullptr;
    void* peer_ = nullptr;

    static int padding(void* p) noexcept {
        return static_cast<int>(-reinterpret_cast<uintptr_t>(p) % alignment);
    }

    bool has_space() const noexcept {
#ifdef __linux__
        struct statvfs fs{};
        if (::statvfs("/dev/shm", &fs) != 0 || !fs.f_frsize) return false;
        // --mpi-shm-size can split one host into independent groups. Bound
        // their total without introducing a world collective for discovery.
        const uint64_t bytes = uint64_t(grid_.host_size() / 2) * 2 * segment;
        const uint64_t reserve = (1ULL << 20) + bytes / 16;
        return (bytes + reserve - 1) / fs.f_frsize < fs.f_bavail;
#else
        return true;
#endif
    }

    void check(int status) const noexcept {
        if (status == MPI_SUCCESS) return;
        std::fprintf(stderr, "[MPI] rank %d failed to synchronize node DP arena (%d)\n",
                     grid_.rank(), status);
        MPI_Abort(grid_.comm(), 1);
        std::abort();
    }

public:
    explicit NodeDpArena(const MpiGrid& grid) : grid_(grid) {
        if (grid.shm_size() < 2) return;
        const int rank = grid.shm_rank();
        const int color = (rank ^ 1) < grid.shm_size() ? rank / 2 : MPI_UNDEFINED;
        check(MPI_Comm_split(grid.shm_comm(), color, rank, &pair_));
        if (pair_ == MPI_COMM_NULL) return;
        check(MPI_Comm_set_errhandler(pair_, MPI_ERRORS_RETURN));
        int enough = has_space();
        check(MPI_Allreduce(MPI_IN_PLACE, &enough, 1, MPI_INT, MPI_MIN, pair_));
        if (!enough) return;

        void* mine = nullptr;
        MPI_Win win = MPI_WIN_NULL;
        const int status = MPI_Win_allocate_shared(segment, 1, MPI_INFO_NULL, pair_, &mine, &win);
        // Use each owner's offset in both mappings. A partial allocation
        // cannot be freed collectively on the pair.
        const int offset = status == MPI_SUCCESS && win != MPI_WIN_NULL ? padding(mine) : -1;
        int offsets[2]{};
        check(MPI_Allgather(&offset, 1, MPI_INT, offsets, 1, MPI_INT, pair_));
        if (offsets[0] < 0 && offsets[1] < 0) return;
        if (offsets[0] < 0 || offsets[1] < 0) check(MPI_ERR_WIN);

        const int other = (rank & 1) ^ 1;
        void* peer = nullptr;
        int *model = nullptr, found = 0, unit = 0;
        MPI_Aint bytes = 0;
        const bool usable = mine && MPI_Win_set_errhandler(win, MPI_ERRORS_RETURN) == MPI_SUCCESS &&
            MPI_Win_get_attr(win, MPI_WIN_MODEL, &model, &found) == MPI_SUCCESS &&
            found && model && *model == MPI_WIN_UNIFIED &&
            MPI_Win_shared_query(win, other, &bytes, &unit, &peer) == MPI_SUCCESS &&
            peer && bytes == segment && unit == 1 && padding(peer) == offsets[other];
        const bool locked = usable && MPI_Win_lock_all(MPI_MODE_NOCHECK, win) == MPI_SUCCESS;
        int ready = locked && MPI_Win_sync(win) == MPI_SUCCESS;
        check(MPI_Allreduce(MPI_IN_PLACE, &ready, 1, MPI_INT, MPI_MIN, pair_));
        if (!ready) {
            if (locked) check(MPI_Win_unlock_all(win));
            check(MPI_Win_free(&win));
            return;
        }
        window_ = win;
        local_ = static_cast<char*>(mine) + offset;
        peer_ = static_cast<char*>(peer) + offsets[other];
    }

    NodeDpArena(const NodeDpArena&) = delete;
    NodeDpArena& operator=(const NodeDpArena&) = delete;
    ~NodeDpArena() {
        if (pair_ == MPI_COMM_NULL) return;
        int finalized = 0;
        MPI_Finalized(&finalized);
        if (finalized) return;
        if (enabled()) {
            check(MPI_Win_unlock_all(window_));
            check(MPI_Win_free(&window_));
        }
        check(MPI_Comm_free(&pair_));
    }

    bool enabled() const noexcept { return window_ != MPI_WIN_NULL; }
    void* local() const noexcept { return local_; }
    void* peer() const noexcept { return peer_; }

    double fence() const noexcept {
        if (!enabled()) return 0.;
        auto call = grid_.metrics().mpi();
        check(MPI_Win_sync(window_));
        const double start = MPI_Wtime();
        check(MPI_Barrier(pair_));
        const double elapsed = MPI_Wtime() - start;
        check(MPI_Win_sync(window_));
        return elapsed;
    }
};

}  // namespace yclust::mpi
#endif  // YCLUST_HAS_MPI
