#pragma once

#ifdef YCLUST_HAS_MPI

#include <mpi.h>

#include <array>
#include <cstddef>
#include <cstdint>

namespace yclust::mpi {

enum class MetricStage : size_t {
    Sketch, Partition, Filter, LocalDP, CoordinatorDP, Commit, Cascade, Basin,
    BasinSchedule, BasinPrepare, BasinCompute, Refinement, CommandWait, Other, ProfileScan, Count
};

// Orthogonal subdivisions of Partition and Filter. Keep the original parent
// stage clocks and payload accounting intact for cross-version comparisons.
enum class MetricDetail : size_t {
    Index, Exchange, Sort, Runs, Labels, Prune, Spans, Collect, Fetch, Count
};

// MPI_THREAD_FUNNELED: only the main thread changes stages or records work.
// A stage accounts for its own time, excluding nested stages. No per-stage
// collectives or per-task timers are needed. All ranks report once at the end.
class PipelineMetrics {
    struct Sample {
        uint64_t work = 0, max_batch = 0;
        uint64_t sent = 0, received = 0;
        uint64_t grid_calls = 0, route_sent = 0, route_received = 0;
        uint64_t route_messages = 0, max_route_message = 0;
        double elapsed = 0, mpi = 0;
    };
    struct Snapshot {
        std::array<Sample, static_cast<size_t>(MetricStage::Count)> stages{};
        std::array<double, static_cast<size_t>(MetricDetail::Count)> details{};
        uint64_t rss_kib = 0;
    } local_;
    Sample* active_ = nullptr;
    double since_ = 0;
    bool print_ = false;
    bool profiling_ = false;

    void switch_to(Sample* next) noexcept {
        const double now = MPI_Wtime();
        active_->elapsed += now - since_;
        active_ = next;
        since_ = now;
    }

public:
    class Detail {
        Snapshot* target_;
        MetricDetail key_;
        double start_;
    public:
        Detail(Snapshot* target, MetricDetail key) noexcept
            : target_(target), key_(key), start_(target ? MPI_Wtime() : 0) {}
        Detail(const Detail&) = delete;
        Detail& operator=(const Detail&) = delete;
        void next(MetricDetail key) noexcept {
            if (!target_) return;
            const double now = MPI_Wtime();
            target_->details[static_cast<size_t>(key_)] += now - start_;
            key_ = key;
            start_ = now;
        }
        ~Detail() { next(key_); }
    };
    Detail detail(MetricDetail key) noexcept { return Detail(active_ ? &local_ : nullptr, key); }

    // Only called after a window joins. Charge the worker's DP time once,
    // leaving the uncovered transfer time in Filter. The MPI and Fetch
    // counters remain inclusive and can overlap LocalDP.
    void worker_dp(double seconds, uint64_t work, uint64_t largest) noexcept {
        if (!active_) return;
        auto& dp = local_.stages[static_cast<size_t>(MetricStage::LocalDP)];
        active_->elapsed -= seconds;
        dp.elapsed += seconds;
        dp.work += work;
        if (largest > dp.max_batch) dp.max_batch = largest;
    }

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

    // Keep a bounded prefix of small full-grid collectives in call order.
    // Overflow remains part of MPI time without an arrival-skew estimate.
    struct SyncSamples {
        int ranks = 0;
        size_t count = 0;
        std::array<double, 128> seconds{};
    };

private:
    SyncSamples* sync_ = nullptr;

public:
    class SyncScope {
        PipelineMetrics& owner_;
        SyncSamples* previous_;
    public:
        SyncScope(PipelineMetrics& owner, SyncSamples* samples) noexcept
            : owner_(owner), previous_(owner.sync_) { owner_.sync_ = samples; }
        SyncScope(const SyncScope&) = delete;
        ~SyncScope() { owner_.sync_ = previous_; }
    };

    // Time spent in the instrumented MPI calls, including blocking and
    // transport. This is a subset of elapsed time, not an idle time estimate.
    class MpiCall {
        Sample* sample_;
        SyncSamples* sync_;
        double start_;
    public:
        explicit MpiCall(PipelineMetrics* owner, int control_ranks = 0) noexcept
            : sample_(owner ? owner->active_ : nullptr),
              sync_(owner && owner->sync_ && owner->sync_->ranks == control_ranks ? owner->sync_ : nullptr),
              start_(sample_ ? MPI_Wtime() : 0) {}
        MpiCall(const MpiCall&) = delete;
        MpiCall& operator=(const MpiCall&) = delete;
        ~MpiCall() {
            if (!sample_) return;
            const double elapsed = MPI_Wtime() - start_;
            sample_->mpi += elapsed;
            if (sync_) {
                const auto i = sync_->count++;
                if (i < sync_->seconds.size()) sync_->seconds[i] = elapsed;
            }
        }
    };

    PipelineMetrics() = default;
    PipelineMetrics(const PipelineMetrics&) = delete;
    PipelineMetrics& operator=(const PipelineMetrics&) = delete;

    // Main-thread snapshot for intervals which may cross nested stage scopes.
    double mpi_seconds() const noexcept {
        double total = 0;
        for (const auto& s : local_.stages) total += s.mpi;
        return total;
    }

    // Verbosity is rank-local. Only rank zero uses this flag, for printing.
    void start(bool verbose = true, bool profiling = false) noexcept {
        local_ = {};
        print_ = verbose;
        profiling_ = profiling;
        active_ = &local_.stages[static_cast<size_t>(MetricStage::Other)];
        since_ = MPI_Wtime();
    }
    // Readers may inspect the stage while the main thread holds it constant
    // for the lifetime of their parallel region.
    MetricStage current_stage() const noexcept {
        return active_ ? static_cast<MetricStage>(active_ - local_.stages.data()) : MetricStage::Other;
    }
    static const char* stage_name(MetricStage stage) noexcept {
        static constexpr const char* names[] = {
            "Sketch", "Partition", "Filter", "LocalDP", "CoordinatorDP", "Commit",
            "Cascade", "Basin", "BasinSchedule", "BasinPrepare", "BasinCompute",
            "Refinement", "CommandWait", "Other", "ProfileScan"
        };
        constexpr size_t count = sizeof(names) / sizeof(*names);
        static_assert(count == static_cast<size_t>(MetricStage::Count));
        const size_t index = static_cast<size_t>(stage);
        return index < count ? names[index] : "Unknown";
    }
    bool profiling() const noexcept { return profiling_; }
    Scope scope(MetricStage stage) noexcept { return Scope(*this, stage); }
    MpiCall mpi(int control_ranks = 0) noexcept { return MpiCall(this, control_ranks); }
    void add_bytes(uint64_t sent, uint64_t received) noexcept {
        if (active_) {
            active_->sent += sent;
            active_->received += received;
        }
    }
    // Count actual communication API calls in the timed MpiGrid wrappers.
    // One timing scope can contain several calls, including Waitall.
    void add_grid_calls(uint64_t count) noexcept {
        if (profiling_ && active_) active_->grid_calls += count;
    }
    // Routing is a subset of the payload accounting above. Include relay
    // hops and their frame headers, exclude self copies and control traffic.
    void add_route_bytes(uint64_t sent, uint64_t received) noexcept {
        add_bytes(sent, received);
        if (profiling_ && active_) {
            active_->route_sent += sent;
            active_->route_received += received;
        }
    }
    // One nonempty remote destination in Alltoallv or one explicit send
    // chunk. The transport may split or coalesce these payloads internally.
    void add_route_message(uint64_t bytes) noexcept {
        if (!profiling_ || !active_ || !bytes) return;
        ++active_->route_messages;
        if (bytes > active_->max_route_message) active_->max_route_message = bytes;
    }
    // Call collectively after the last Scope on all ranks, even when quiet.
    void report(MPI_Comm comm);
};

}  // namespace yclust::mpi
#endif  // YCLUST_HAS_MPI
