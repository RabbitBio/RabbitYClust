#pragma once

#ifdef YCLUST_HAS_MPI

#include <mpi.h>

#include <array>
#include <cstddef>
#include <cstdint>

namespace yclust::mpi {

enum class MetricStage : size_t {
    Sketch, Partition, Filter, LocalDP, CoordinatorDP, Commit, Cascade, Basin,
    BasinSchedule, BasinPrepare, BasinCompute, Refinement, CommandWait, Other, Count
};

// MPI_THREAD_FUNNELED: only the main thread changes stages or records work.
// A stage accounts for its own time, excluding nested stages. No per-stage
// collectives or per-task timers are needed. All ranks report once at the end.
class PipelineMetrics {
    struct Sample {
        uint64_t work = 0, max_batch = 0;
        uint64_t sent = 0, received = 0;
        double elapsed = 0, mpi = 0;
    };
    struct Snapshot {
        std::array<Sample, static_cast<size_t>(MetricStage::Count)> stages{};
        uint64_t rss_kib = 0;
    } local_;
    Sample* active_ = nullptr;
    double since_ = 0;
    bool print_ = false;

    void switch_to(Sample* next) noexcept {
        const double now = MPI_Wtime();
        active_->elapsed += now - since_;
        active_ = next;
        since_ = now;
    }

public:
    class Scope {
        PipelineMetrics& owner_;
        Sample* previous_;
        Sample& sample_;
    public:
        Scope(PipelineMetrics& owner, MetricStage stage) noexcept
            : owner_(owner), previous_(owner.active_),
              sample_(owner.local_.stages[static_cast<size_t>(stage)]) {
            if (previous_) owner_.switch_to(&sample_);
        }
        Scope(const Scope&) = delete;
        Scope& operator=(const Scope&) = delete;
        ~Scope() {
            if (previous_) owner_.switch_to(previous_);
        }
        void add_work(uint64_t n) noexcept {
            sample_.work += n;
            if (n > sample_.max_batch) sample_.max_batch = n;
        }
        // Explicit payloads outside MpiGrid routing. Exclude the local copy.
        void add_bytes(uint64_t sent, uint64_t received) noexcept {
            sample_.sent += sent;
            sample_.received += received;
        }
    };

    // Time spent in the instrumented MPI calls, including blocking and
    // transport. This is a subset of elapsed time, not an idle time estimate.
    class MpiCall {
        Sample* sample_;
        double start_;
    public:
        explicit MpiCall(PipelineMetrics* owner) noexcept
            : sample_(owner ? owner->active_ : nullptr), start_(sample_ ? MPI_Wtime() : 0) {}
        MpiCall(const MpiCall&) = delete;
        MpiCall& operator=(const MpiCall&) = delete;
        ~MpiCall() {
            if (sample_) sample_->mpi += MPI_Wtime() - start_;
        }
    };

    PipelineMetrics() = default;
    PipelineMetrics(const PipelineMetrics&) = delete;
    PipelineMetrics& operator=(const PipelineMetrics&) = delete;

    // Verbosity is rank-local. Only rank zero uses this flag, for printing.
    void start(bool verbose = true) noexcept {
        local_ = {};
        print_ = verbose;
        active_ = &local_.stages[static_cast<size_t>(MetricStage::Other)];
        since_ = MPI_Wtime();
    }
    Scope scope(MetricStage stage) noexcept { return Scope(*this, stage); }
    MpiCall mpi() noexcept { return MpiCall(this); }
    void add_bytes(uint64_t sent, uint64_t received) noexcept {
        if (active_) {
            active_->sent += sent;
            active_->received += received;
        }
    }
    // Call collectively after the last Scope on all ranks, even when quiet.
    void report(MPI_Comm comm);
};

}  // namespace yclust::mpi
#endif  // YCLUST_HAS_MPI
