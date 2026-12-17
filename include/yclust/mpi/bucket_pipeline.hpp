#pragma once
#ifdef YCLUST_HAS_MPI

#include "yclust/mpi/mpi_grid.hpp"

#include <chrono>
#include <condition_variable>
#include <cstdio>
#include <future>
#include <mutex>
#include <thread>

#ifdef __linux__
#include <sched.h>
#endif

namespace yclust::mpi {

// Reuse a single OpenMP host across windows. Only the original MPI thread
// posts/progresses collectives. There is never more than one outstanding job.
class BucketWorker {
    std::mutex mutex_;
    std::condition_variable ready_;
    std::packaged_task<void()> job_;
    bool stop_ = false;
    std::thread host_;
public:
    BucketWorker() : host_([this] {
        for (;;) {
            std::unique_lock<std::mutex> lock(mutex_);
            ready_.wait(lock, [&]{ return stop_ || job_.valid(); });
            if (stop_) return;
            auto task = std::move(job_);
            lock.unlock();
            task();
        }
    }) {}
    ~BucketWorker() {
        {
            std::lock_guard<std::mutex> lock(mutex_);
            stop_ = true;
        }
        ready_.notify_one();
        host_.join();
    }
    template<class F>
    std::future<void> start(F work) {
        std::packaged_task<void()> task(std::move(work));
        auto result = task.get_future();
        {
            std::lock_guard<std::mutex> lock(mutex_);
            job_ = std::move(task);
        }
        ready_.notify_one();
        return result;
    }
};

// The worker inherits the primary's place. With close binding use the last
// place for MPI and the preceding places for temporary packing helpers.
// Never select a CPU outside the MPI rank's OpenMP partition.
class BucketProgressPlace {
#ifdef __linux__
    cpu_set_t original_;
    bool moved_ = false;
#endif
public:
    explicit BucketProgressPlace(int threads, int helper = 0) {
#ifdef __linux__
        if (threads <= helper || omp_get_proc_bind() != omp_proc_bind_close ||
            omp_get_place_num() != helper ||
            omp_get_partition_num_places() < threads || sched_getaffinity(0, sizeof original_, &original_))
            return;
        std::vector<int> places(omp_get_partition_num_places());
        omp_get_partition_place_nums(places.data());
        const int target = places[threads - 1 - helper];
        std::vector<int> ids(omp_get_place_num_procs(target));
        omp_get_place_proc_ids(target, ids.data());
        cpu_set_t mask;
        CPU_ZERO(&mask);
        for (int id : ids) {
            if (id < 0 || id >= CPU_SETSIZE) return;
            CPU_SET(id, &mask);
        }
        moved_ = !sched_setaffinity(0, sizeof mask, &mask);
#else
        (void)threads;
        (void)helper;
#endif
    }
    ~BucketProgressPlace() {
#ifdef __linux__
        if (moved_) sched_setaffinity(0, sizeof original_, &original_);
#endif
    }
};

struct BucketInterval {
    using Clock = std::chrono::steady_clock;
    Clock::time_point begin{}, end{};
    double seconds() const { return std::chrono::duration<double>(end - begin).count(); }
    double overlap(const BucketInterval& other) const {
        return std::max(0., BucketInterval{std::max(begin, other.begin), std::min(end, other.end)}.seconds());
    }
};

// Only the MPI thread updates the summary, after the worker has joined.
// Intervals are rank-local. In particular, concurrent time is not a speedup.
struct BucketProfile {
    BucketTransferStats transfer;
    uint64_t windows = 0, overlapped = 0, launched = 0, worker_dp_tasks = 0, drained = 0;
    double gate = 0;
    double fetch = 0, compute = 0, concurrent = 0, first = 0, tail = 0, max_fetch = 0;

    void record(const BucketInterval& io, const BucketInterval& work, bool initial, bool last,
                double retry = 0) {
        const auto hidden = io.overlap(work);
        windows += !last;
        overlapped += hidden > 0;
        concurrent += hidden;
        fetch += io.seconds() + retry;
        compute += work.seconds();
        max_fetch = std::max(max_fetch, io.seconds() + retry);
        if (initial) first += io.seconds();
        if (last) tail += work.seconds();
    }
    void report(const MpiGrid& grid, bool verbose, bool enabled) const {
        std::vector<BucketProfile> rows(grid.rank() ? 0 : grid.size());
        MPI_Gather(this, sizeof(*this), MPI_BYTE, rows.data(), sizeof(*this), MPI_BYTE, 0, grid.comm());
        if (grid.rank() || !verbose) return;
        for (size_t r = 0; r < rows.size(); ++r) {
            const auto& a = rows[r];
            const auto& t = a.transfer;
            std::fprintf(stderr, "[MPI bucket profile] rank=%zu enabled=%d windows=%llu overlapped=%llu "
                "launched=%llu fetch_s=%.6f request_s=%.6f pack_s=%.6f reply_s=%.6f wait_s=%.6f "
                "compute_s=%.6f overlap_s=%.6f exposed_s=%.6f first_s=%.6f tail_s=%.6f "
                "max_fetch_s=%.6f overlap_fraction=%.6f gate_s=%.6f worker_dp_tasks=%llu drained=%llu\n",
                r, int(enabled), (unsigned long long)a.windows, (unsigned long long)a.overlapped,
                (unsigned long long)a.launched, a.fetch, t.request_s, t.pack_s, t.reply_s, t.wait_s, a.compute, a.concurrent,
                a.fetch - a.concurrent, a.first, a.tail, a.max_fetch, a.fetch ? a.concurrent / a.fetch : 0.,
                a.gate, (unsigned long long)a.worker_dp_tasks, (unsigned long long)a.drained);
        }
    }
};

} // namespace yclust::mpi
#endif
