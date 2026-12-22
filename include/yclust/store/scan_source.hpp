#pragma once

#include "yclust/store/window_source.hpp"

#include <array>
#include <sys/mman.h>

namespace yclust {

// One producer loads physical stripes or follows AAStore's merged range plan.
// After publication the decoded bytes in each prefix remain immutable.
class ScanSource final : public SequenceSource {
    static constexpr size_t chunk = 4096; // sequence IDs per decode task
    static constexpr size_t quantum = 5 * 4096; // page and codec-group boundary
    static constexpr size_t read_size = 2u << 20;
public:
    static constexpr size_t max_stripes = 24;

    explicit ScanSource(const SeqProvider& file)
        : file_(file), store_(file.raw_store()), n_(file.num_sequences()),
          chunks_((n_ + chunk - 1) / chunk),
          stride_(std::max<size_t>(1, (chunks_ + max_stripes - 1) / max_stripes)),
          marks_((n_ + 63) / 64), offsets_(chunks_ + 1) {}

    uint64_t size() const noexcept override { return n_; }
    uint32_t length(uint64_t id) const override { return file_.length(id); }
    void decode(uint64_t id, char* dst) const override {
        if (id >= visible_end_ || (retirement_ && last_use_[id] < retired_) || !by_id_[id])
            throw std::out_of_range("Missing sequence in scan prefix");
        std::memcpy(dst, by_id_[id], length(id));
    }
    size_t stripes() const { return (chunks_ + stride_ - 1) / stride_; }
    size_t stripe(size_t id) const { return id / (stride_ * chunk); }
    // Consumer only, after future::get and before entering its OpenMP team.
    void expose(size_t count) { visible_end_ = std::min(n_, count * stride_ * chunk); }
    uint64_t unique() const { return unique_; }
    uint64_t residues() const { return offsets_.back(); }

    void select(size_t id) {
        const auto mask = uint64_t{1} << (id % 64);
        #pragma omp atomic update
        marks_[id / 64] |= mask;
    }

    // Enable before the parallel selection pass. IDs can be shared across
    // buckets and must survive through their last consumer, not just the
    // first one to become ready.
    void enable_retirement() {
        last_use_.assign(n_, 0);
        retirement_ = true;
    }

    void select_until(size_t id, size_t last_stripe) {
        if (!retirement_ || id >= n_ || last_stripe >= stripes())
            throw std::out_of_range("Invalid scan lifetime");
        select(id);
        auto& last = last_use_[id];
        const auto wanted = static_cast<uint8_t>(last_stripe);
        auto old = __atomic_load_n(&last, __ATOMIC_RELAXED);
        while (old < wanted && !__atomic_compare_exchange_n(
                &last, &old, wanted, true, __ATOMIC_RELAXED, __ATOMIC_RELAXED)) {}
    }

    // Consumer only, after joining all validation workers for this prefix.
    // The producer publishes a stripe only after completing all writes to its
    // IDs. A later stripe never writes an earlier lifetime's mapping. Keep
    // by_id_ immutable and check the lifetime before touching its pointers.
    uint64_t retire_before(size_t count) {
        if (!retirement_) return 0;
        if (count > stripes() || std::min(n_, count * stride_ * chunk) > visible_end_)
            throw std::logic_error("Cannot retire an unpublished scan stripe");
        uint64_t released = 0;
        while (retired_ < count) {
            released += groups_[retired_].release();
            ++retired_;
        }
        return released;
    }

    // Compute the exact decoded allocation for the union of all selected IDs.
    void prepare(int threads, bool native) {
        if (retirement_ && !native)
            throw std::invalid_argument("Retirement requires native ready batches");
        using Counts = std::array<size_t, max_stripes>;
        std::vector<Counts> starts(retirement_ ? chunks_ : 0, Counts{});
        by_id_.resize(n_);
        uint64_t count = 0;
        #pragma omp parallel for num_threads(threads) schedule(static) reduction(+:count)
        for (size_t c = 0; c < chunks_; ++c) {
            std::fill(by_id_.begin() + c * chunk,
                      by_id_.begin() + std::min((c+1)*chunk, n_), nullptr);
            size_t bytes = 0;
            visit(c, [&](size_t id) {
                const auto len = length(id);
                if (retirement_) {
                    // Even an empty or repeated selection cannot retire before
                    // the physical stripe providing this sequence is ready.
                    auto& last = last_use_[id];
                    last = std::max(last, static_cast<uint8_t>(c / stride_));
                    starts[c][last] += len;
                }
                bytes += len;
                ++count;
            });
            offsets_[c+1] = bytes;
        }
        for (size_t i = 1; i <= chunks_; ++i) offsets_[i] += offsets_[i-1];
        unique_ = count;
        if (retirement_) {
            Counts totals{};
            for (auto& row : starts) {
                for (size_t s = 0; s < stripes(); ++s) {
                    const size_t bytes = row[s];
                    row[s] = totals[s];
                    totals[s] += bytes;
                }
            }
            retired_ = visible_end_ = 0;
            for (size_t s = 0; s < stripes(); ++s) groups_[s].allocate(totals[s]);
            #pragma omp parallel for num_threads(threads) schedule(static)
            for (size_t c = 0; c < chunks_; ++c) {
                visit(c, [&](size_t id) {
                    const auto s = last_use_[id];
                    by_id_[id] = groups_[s].data + starts[c][s];
                    starts[c][s] += length(id);
                });
            }
            return;
        }
        decoded_.resize_uninitialized(std::max<size_t>(1, residues()));
        if (native) {
            #pragma omp parallel for num_threads(threads) schedule(static)
            for (size_t c = 0; c < chunks_; ++c) {
                auto* dst = decoded_.data() + offsets_[c];
                visit(c, [&](size_t id) {
                    by_id_[id] = dst;
                    dst += length(id);
                });
            }
        }
    }

    // The bitmap is the union over all surviving buckets. Notification cuts
    // affect publication only. They never split an AAStore request range.
    template<class Publish>
    void native_ready(int io, Publish publish) {
        const int base = aa_io::cpu_base(io);
        aastore::ReadOptions opts;
        opts.threads = io;
        opts.io_backend = aastore::IoBackend::Pread;
        opts.input_sorted = true;
        opts.merge_gap_bytes = 16384;
        opts.max_merged_range_bytes = 1u << 20;
        std::vector<uint64_t> cuts(stripes());
        for (size_t s = 0; s < stripes(); ++s)
            cuts[s] = std::min(n_, (s + 1) * stride_ * chunk);
        // These workers, including the producer itself, live only for this load.
        const auto bind = [base, io](size_t tid) {
            if (base < 0) return;
            if (tid >= static_cast<size_t>(io)) throw std::out_of_range("Invalid reader index");
            cpu_set_t mask;
            CPU_ZERO(&mask);
            CPU_SET(base + tid, &mask);
            if (::sched_setaffinity(0, sizeof(mask), &mask))
                throw std::system_error(errno, std::generic_category(), "AAStore reader affinity");
        };
        store_.get_into_ready(marks_, by_id_.data(), cuts, opts, publish, bind);
    }

    // Read disjoint consecutive 2 MiB extents, with up to io requests in
    // flight. Carry the single shared boundary block in RAM between stripes.
    // No producer scratch is exposed to the consumer.
    template<class Publish>
    void scan(int io, Publish publish) {
        const int base = aa_io::cpu_base(io);
        std::atomic<int> bind_error{0};
        std::atomic<bool> failed{false};
        std::exception_ptr error;
        aastore::ByteArena buf;
        std::vector<char> carry(quantum);
        uint64_t cursor = 0;
        uint64_t decoded_count = 0;
        for (size_t s = 0; s < stripes(); ++s) {
            const size_t c0 = s * stride_, c1 = std::min(chunks_, c0 + stride_);
            const uint64_t a = store_.sequence_offset(c0 * chunk);
            const uint64_t b = store_.sequence_offset(std::min(n_, c1 * chunk));
            const uint64_t begin = (a * 5 / 8) / quantum * quantum;
            const uint64_t stop = std::min<uint64_t>(store_.packed_bytes(),
                ((b * 5 + 7) / 8 + quantum - 1) / quantum * quantum);
            if (begin > cursor || stop < cursor || cursor - begin > quantum)
                throw std::logic_error("Non-contiguous AAStore scan");
            buf.resize_uninitialized(std::max<uint64_t>(1, stop - begin));
            if (cursor > begin) std::memcpy(buf.data(), carry.data(), cursor - begin);
            const auto* src = reinterpret_cast<const uint8_t*>(buf.data());
            const uint64_t origin = begin / 5 * 8;
            uint64_t count = 0;
            #pragma omp parallel num_threads(io) reduction(+:count)
            {
                aa_io::Binding binding(base, bind_error);
                #pragma omp for schedule(dynamic,1)
                for (uint64_t off = cursor; off < stop; off += read_size) {
                    if (failed.load(std::memory_order_relaxed)) continue;
                    try {
                        store_.read_packed(off, std::min<uint64_t>(read_size, stop-off),
                                           buf.data() + (off - begin));
                    } catch (...) {
                        if (!failed.exchange(true)) error = std::current_exception();
                    }
                }
                // Implicit barrier above makes the entire stripe available.
                #pragma omp for schedule(dynamic,1)
                for (size_t c = c0; c < c1; ++c) {
                    if (failed.load(std::memory_order_relaxed)) continue;
                    try {
                        char* dst = decoded_.data() + offsets_[c];
                        visit(c, [&](size_t id) {
                            const auto pos = store_.sequence_offset(id);
                            const auto len = length(id);
                            if (pos < origin || pos + len > b)
                                throw std::logic_error("Sequence outside scan stripe");
                            aastore::Store::decode_packed(src, pos - origin, len, dst);
                            by_id_[id] = dst;
                            dst += len;
                            ++count;
                        });
                    } catch (...) {
                        if (!failed.exchange(true)) error = std::current_exception();
                    }
                }
            }
            if (error) std::rethrow_exception(error);
            if (const int err = bind_error.load())
                throw std::system_error(err, std::generic_category(), "Scan reader affinity");
            const uint64_t next = (b * 5 / 8) / quantum * quantum;
            if (stop > next) std::memcpy(carry.data(), buf.data() + (next-begin), stop-next);
            cursor = stop;
            decoded_count += count;
            publish(s, count, cursor);
        }
        if (cursor != store_.packed_bytes() || decoded_count != unique_)
            throw std::logic_error("Incomplete scan or decoded ID mismatch");
    }

private:
    // Explicit anonymous mappings avoid allocator-dependent retention of
    // multi-GB decoded buffers. Report logical bytes, excluding page padding.
    struct Group {
        char* data = nullptr;
        size_t bytes = 0;
        Group() = default;
        Group(const Group&) = delete;
        Group& operator=(const Group&) = delete;
        ~Group() { if (data) ::munmap(data, std::max<size_t>(1, bytes)); }
        void allocate(size_t n) {
            release();
            auto* ptr = ::mmap(nullptr, std::max<size_t>(1, n), PROT_READ | PROT_WRITE,
                               MAP_PRIVATE | MAP_ANONYMOUS, -1, 0);
            if (ptr == MAP_FAILED)
                throw std::system_error(errno, std::generic_category(), "mmap scan stripe");
            data = static_cast<char*>(ptr);
            bytes = n;
        }
        size_t release() {
            if (data && ::munmap(data, std::max<size_t>(1, bytes)) != 0)
                throw std::system_error(errno, std::generic_category(), "munmap scan stripe");
            data = nullptr;
            const size_t released = bytes;
            bytes = 0;
            return released;
        }
    };

    template<class F>
    void visit(size_t c, F fn) const {
        const size_t end = std::min(marks_.size(), (c+1) * (chunk / 64));
        for (size_t w = c * (chunk / 64); w < end; ++w)
            for (auto bits = marks_[w]; bits; bits &= bits-1)
                fn(w * 64 + static_cast<size_t>(__builtin_ctzll(bits)));
    }

    const SeqProvider& file_;
    const aastore::Store& store_;
    const size_t n_, chunks_, stride_;
    std::vector<uint64_t> marks_;
    std::vector<size_t> offsets_;
    std::vector<char*, aastore::NoInitAllocator<char*>> by_id_;
    aastore::ByteArena decoded_;
    std::array<Group, max_stripes> groups_;
    std::vector<uint8_t> last_use_;
    bool retirement_ = false;
    size_t retired_ = 0;
    uint64_t unique_ = 0;
    size_t visible_end_ = 0;
};

} // namespace yclust
