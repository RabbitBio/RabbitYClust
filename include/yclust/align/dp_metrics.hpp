#pragma once

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cstddef>
#include <cstdint>
#include <ctime>
#include <list>
#include <mutex>
#include <vector>

namespace yclust::align {

// Cumulative mean time between each worker finishing its last item and
// the last worker finishing, summed over parallel regions. No MPI waiting
// or time spent leaving the team is included.
struct BatchProfile {
    uint64_t scalar_tasks = 0, parallel_batches = 0, scalar_last = 0;
    double tail_s = 0, scalar_tail_s = 0;
};

class WorkerFinish {
    using Clock = std::chrono::steady_clock;
    struct Stamp { Clock::time_point time{}; bool scalar = false; };
    std::vector<Stamp> stamps_;
public:
    explicit WorkerFinish(int threads) : stamps_(threads) {}
    void record(int tid, bool scalar = false) noexcept {
        stamps_[tid] = {Clock::now(), scalar};
    }
    double mean_gap(bool* scalar_last = nullptr) const {
        const auto last = std::max_element(stamps_.begin(), stamps_.end(),
            [](const Stamp& a, const Stamp& b) { return a.time < b.time; });
        if (last == stamps_.end()) return 0;
        if (scalar_last) *scalar_last = last->scalar;
        double gap = 0;
        int count = 0;
        for (const auto& s : stamps_) {
            if (s.time == Clock::time_point{}) continue;
            gap += std::chrono::duration<double>(last->time - s.time).count();
            ++count;
        }
        return count ? gap / count : 0;
    }
};

// Counts actual kernel passes. A pair can enter several screens, an exact
// alignment and a wide retry. Screens are a subset of the cell/pair totals.
struct DpCounters {
    uint64_t estimated_cells = 0;
    uint64_t simd_cells = 0, simd_issued = 0, scalar_cells = 0;
    uint64_t simd_pairs = 0, scalar_pairs = 0;
    uint64_t screen_cells = 0, screen_pairs = 0, packets = 0;
    double thread_seconds = 0;
    uint64_t cpu_ns = 0;

    DpCounters& operator+=(const DpCounters& c) noexcept {
        estimated_cells += c.estimated_cells;
        simd_cells += c.simd_cells;
        simd_issued += c.simd_issued;
        scalar_cells += c.scalar_cells;
        simd_pairs += c.simd_pairs;
        scalar_pairs += c.scalar_pairs;
        screen_cells += c.screen_cells;
        screen_pairs += c.screen_pairs;
        packets += c.packets;
        thread_seconds += c.thread_seconds;
        cpu_ns += c.cpu_ns;
        return *this;
    }
};

// One session per process, bracketed by the caller outside parallel regions.
// Keep slots until stop() even when temporary worker threads have exited.
// A persistent worker registers once per session and updates only its own slot.
class DpMetrics {
    struct alignas(64) Slot { DpCounters counts; };
    inline static std::list<Slot> slots_;
    inline static std::mutex lock_;
    inline static uint64_t generation_ = 0;
    inline static std::atomic<uint64_t> active_{0};

public:
    static void start() {
        slots_.clear();
        active_.store(++generation_, std::memory_order_release);
    }

    static DpCounters stop() {
        active_.store(0, std::memory_order_release);
        DpCounters total;
        for (const auto& s : slots_) total += s.counts;
        slots_.clear();
        return total;
    }

    static DpCounters* current() {
        const auto generation = active_.load(std::memory_order_acquire);
        if (!generation) return nullptr;
        static thread_local uint64_t seen = 0;
        static thread_local DpCounters* local = nullptr;
        if (seen != generation) {
            std::lock_guard<std::mutex> guard(lock_);
            local = &slots_.emplace_back().counts;
            seen = generation;
        }
        return local;
    }
};

namespace detail {

// Count in-bounds cells through a given row without walking the matrix.
// For each i in [1, rows], the right boundary contributes clamp(i+k,0,cols).
// Its rising segment is an arithmetic series, followed by a flat tail.
inline uint64_t band_cells(int32_t rows, int32_t columns, int32_t diagonal,
                           int32_t half_width) noexcept {
    const int64_t n = rows, m = columns, d = diagonal, w = half_width;
    const auto prefix = [n, m](int64_t k) {
        const int64_t first = std::clamp<int64_t>(-k, 0, n);
        const int64_t last = std::clamp<int64_t>(m-k, 0, n);
        return (last-first) * (first + 1 + last + 2*k) / 2 + (n-last)*m;
    };
    return static_cast<uint64_t>(prefix(w-d) - prefix(-w-d-1));
}

// A kernel timer includes encoding/packing. Stop before recording cell
// totals or calling another kernel, in particular before a wider retry.
class DpKernel {
    using Clock = std::chrono::steady_clock;
    Clock::time_point begin_;
    uint64_t cpu_begin_;

    static uint64_t thread_cpu_ns() noexcept {
        timespec ts{};
        if (clock_gettime(CLOCK_THREAD_CPUTIME_ID, &ts) != 0) return 0;
        return static_cast<uint64_t>(ts.tv_sec) * 1000000000ULL + ts.tv_nsec;
    }

protected:
    DpCounters* const counts_ = DpMetrics::current();

    void finish_timer() const {
        const auto end = thread_cpu_ns();
        if (cpu_begin_ && end >= cpu_begin_) counts_->cpu_ns += end - cpu_begin_;
        counts_->thread_seconds += std::chrono::duration<double>(Clock::now() - begin_).count();
    }

public:
    DpKernel() {
        if (counts_) {
            begin_ = Clock::now();
            cpu_begin_ = thread_cpu_ns();
        }
    }

    void scalar(int32_t q, int32_t t, int32_t diag, int32_t bw, int32_t rows,
                bool screen = false) const {
        if (!counts_) return;
        finish_timer();
        const auto full = band_cells(q, t, diag, bw);
        const auto cells = rows == q ? full : band_cells(rows, t, diag, bw);
        counts_->estimated_cells += full;
        counts_->scalar_cells += cells;
        ++counts_->scalar_pairs;
        if (screen) {
            counts_->screen_cells += cells;
            ++counts_->screen_pairs;
        }
    }

    // A single pair evaluated along anti-diagonals. Padded lanes and
    // speculative rows after the stopping row count only as issued cells.
    void simd_pair(int32_t q, int32_t t, int32_t diag, int32_t bw,
                   int32_t rows, uint64_t issued) const {
        if (!counts_) return;
        finish_timer();
        counts_->estimated_cells += band_cells(q, t, diag, bw);
        counts_->simd_cells += band_cells(rows, t, diag, bw);
        counts_->simd_issued += issued;
        ++counts_->simd_pairs;
        ++counts_->packets;
    }

    void unbanded(uint32_t q, uint32_t t) const {
        if (!counts_) return;
        finish_timer();
        const uint64_t cells = uint64_t{q} * t;
        counts_->estimated_cells += cells;
        counts_->scalar_cells += cells;
        ++counts_->scalar_pairs;
    }
};

template<size_t Lanes>
class DpPacket : private DpKernel {
    // SIMD query lengths are capped at 2,800. Each lane retires exactly
    // once, either by early exit or on reaching its effective query length.
    uint16_t rows_[Lanes];

public:
    DpPacket() {
        if (counts_) std::fill_n(rows_, Lanes, uint16_t{0});
    }

    void retire(uint64_t retired, int32_t row) {
        if (counts_ && retired) {
            do {
                rows_[__builtin_ctzll(retired)] = static_cast<uint16_t>(row);
                retired &= retired - 1;
            } while (retired);
        }
    }

    template<class Item>
    void finish(const Item* items, size_t n, int32_t width, bool screen) const {
        if (!counts_) return;
        finish_timer();
        uint64_t estimated = 0, cells = 0;
        int32_t issued_rows = 0;
        for (size_t p = 0; p < n; ++p) {
            const auto& item = items[p];
            const auto q = static_cast<int32_t>(item.qv.size());
            const auto t = static_cast<int32_t>(item.tv.size());
            // Screens share the full packet band. Exact passes can mask
            // off part of that band for narrower lanes in the same packet.
            const auto bw = screen ? width / 2 : std::max<int32_t>(8, item.bw);
            const int32_t rows = rows_[p];
            issued_rows = std::max(issued_rows, rows);
            const auto full = band_cells(q, t, item.diag, bw);
            estimated += full;
            cells += rows >= q ? full : band_cells(rows, t, item.diag, bw);
        }
        counts_->estimated_cells += estimated;
        counts_->simd_cells += cells;
        counts_->simd_issued += static_cast<uint64_t>(issued_rows) * width * Lanes;
        counts_->simd_pairs += n;
        ++counts_->packets;
        if (screen) {
            counts_->screen_cells += cells;
            counts_->screen_pairs += n;
        }
    }
};

}  // namespace detail
}  // namespace yclust::align
