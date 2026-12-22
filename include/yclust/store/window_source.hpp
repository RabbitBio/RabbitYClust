#pragma once

#include "yclust/store/seq_provider.hpp"

#include <algorithm>
#include <atomic>
#include <cerrno>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <exception>
#include <omp.h>
#include <sched.h>
#include <stdexcept>
#include <system_error>
#include <vector>

namespace yclust {

namespace aa_io {

inline int cpu_base(int io_threads) {
    if (io_threads < 1) throw std::invalid_argument("Need at least one I/O thread");
    int base = -1;
    if (const auto* value = std::getenv("YCLUST_AA_IO_BASE")) {
        char* end = nullptr;
        const auto cpu = std::strtol(value, &end, 10);
        if (end == value || *end || cpu < 0 || cpu > CPU_SETSIZE - io_threads)
            throw std::invalid_argument("Invalid CPU range for YCLUST_AA_IO_BASE");
        base = static_cast<int>(cpu);
    }
    return base;
}

// Linux CPU IDs on the benchmark host are consecutive, one hardware
// thread per core. Restore the runtime's placement even for a reused team.
struct Binding {
    std::atomic<int>& error;
    cpu_set_t saved;
    bool changed = false;
    Binding(int base, std::atomic<int>& err) noexcept : error(err) {
        if (base < 0) return;
        cpu_set_t mask;
        CPU_ZERO(&mask);
        CPU_SET(base + omp_get_thread_num(), &mask);
        if (::sched_getaffinity(0, sizeof(saved), &saved) != 0 ||
            ::sched_setaffinity(0, sizeof(mask), &mask) != 0)
            error.store(errno);
        else
            changed = true;
    }
    ~Binding() {
        if (changed && ::sched_setaffinity(0, sizeof(saved), &saved) != 0)
            error.store(errno);
    }
};

} // namespace aa_io

// A read-only view of a selected set of AAStore sequences. Keep the original
// IDs so that scoring and tie breaks never depend on the physical read order.
// Each pipeline slot owns a separate instance. Finish all readers of this
// slot before reusing it. The dense lookup table costs one pointer per ID.
class WindowSource final : public SequenceSource {
public:
    explicit WindowSource(const SeqProvider& backing) : backing_(backing) {}
    WindowSource(const WindowSource&) = delete;
    WindowSource& operator=(const WindowSource&) = delete;
    WindowSource(WindowSource&&) = default;

    uint64_t size() const noexcept override { return backing_.num_sequences(); }
    uint32_t length(uint64_t id) const override { return backing_.length(id); }
    uint64_t requested() const noexcept { return requested_; }
    uint64_t unique() const noexcept { return unique_; }
    uint64_t residues() const noexcept { return residues_; }

    void decode(uint64_t id, char* dst) const override {
        if (id >= by_id_.size() || !by_id_[id])
            throw std::out_of_range("Sequence missing from AAStore window");
        std::memcpy(dst, by_id_[id], length(id));
    }

    void load(std::vector<aastore::SequenceId> ids, int io_threads) {
        const int base = aa_io::cpu_base(io_threads);
        std::atomic<int> bind_error{0};
        const auto check_binding = [&] {
            if (const int err = bind_error.load())
                throw std::system_error(err, std::generic_category(), "AAStore I/O thread affinity");
        };
        const size_t n = size();
        const auto& store = backing_.raw_store();
        requested_ = ids.size();
        // A bit per sequence handles repeated anchors and gives an increasing
        // sequence-ID traversal without sorting millions of random 64-bit IDs.
        std::vector<uint64_t> marked((n + 63) / 64, 0);
        bool invalid = false;
        #pragma omp parallel num_threads(io_threads) reduction(||:invalid)
        {
            aa_io::Binding binding(base, bind_error);
            #pragma omp for schedule(static)
            for (size_t i = 0; i < ids.size(); ++i) {
                const auto id = ids[i];
                if (id >= n) {
                    invalid = true;
                    continue;
                }
                const uint64_t mask = uint64_t{1} << (id % 64);
                #pragma omp atomic update
                marked[id / 64] |= mask;
            }
        }
        check_binding();
        if (invalid) throw std::out_of_range("Invalid AAStore window ID");
        std::vector<aastore::SequenceId>().swap(ids);

        constexpr size_t chunk = 1u << 17;
        const size_t chunks = (n + chunk - 1) / chunk;
        const auto visit = [&](size_t c, auto&& fn) {
            const auto end = std::min(marked.size(), (c + 1) * (chunk / 64));
            for (size_t w = c * (chunk / 64); w < end; ++w) {
                for (auto bits = marked[w]; bits; bits &= bits - 1)
                    fn(w * 64 + static_cast<size_t>(__builtin_ctzll(bits)));
            }
        };
        std::vector<size_t> offsets(chunks + 1, 0);
        uint64_t total = 0;
        #pragma omp parallel num_threads(io_threads) reduction(+:total)
        {
            aa_io::Binding binding(base, bind_error);
            #pragma omp for schedule(static)
            for (size_t c = 0; c < chunks; ++c) {
                size_t bytes = 0, count = 0;
                visit(c, [&](size_t id) {
                    bytes += length(id);
                    ++count;
                });
                offsets[c + 1] = bytes;
                total += count;
            }
        }
        check_binding();
        for (size_t c = 0; c < chunks; ++c) offsets[c + 1] += offsets[c];
        unique_ = total;
        residues_ = offsets.back();
        pool_.resize(std::max<size_t>(1, residues_));
        by_id_.resize(n);

        // Parallelism across chunks. Each AAStore call can merge adjacent
        // reads directly into the disjoint slices of the uninitialized pool.
        aastore::ReadOptions ro;
        ro.threads = 1;
        ro.input_sorted = true;
        ro.merge_gap_bytes = 16384;
        ro.max_merged_range_bytes = 1u << 20;
        std::atomic<bool> failed{false};
        std::exception_ptr error;
        #pragma omp parallel num_threads(io_threads)
        {
            aa_io::Binding binding(base, bind_error);
            std::vector<aastore::SequenceId> ordered;
            std::vector<char*> targets;
            #pragma omp for schedule(dynamic, 1)
            for (size_t c = 0; c < chunks; ++c) {
                if (failed.load(std::memory_order_relaxed)) continue;
                try {
                    ordered.clear();
                    targets.clear();
                    std::fill(by_id_.begin() + c * chunk,
                              by_id_.begin() + std::min(n, (c + 1) * chunk), nullptr);
                    auto* next = pool_.data() + offsets[c];
                    visit(c, [&](size_t id) {
                        ordered.push_back(id);
                        targets.push_back(next);
                        by_id_[id] = next;
                        next += length(id);
                    });
                    if (!ordered.empty()) store.get_into(ordered, targets, ro);
                } catch (...) {
                    if (!failed.exchange(true)) error = std::current_exception();
                }
            }
        }
        if (error) std::rethrow_exception(error);
        check_binding();
    }

private:
    const SeqProvider& backing_;
    std::vector<char*, aastore::NoInitAllocator<char*>> by_id_;
    std::vector<char, aastore::NoInitAllocator<char>> pool_;
    uint64_t requested_ = 0, unique_ = 0, residues_ = 0;
};

} // namespace yclust
