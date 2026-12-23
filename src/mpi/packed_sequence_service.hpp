#pragma once
#include "yclust/mpi/sequence_rma.hpp"
#include "yclust/mpi/bucket_pipeline.hpp"

#include <array>
#include <thread>

namespace yclust::mpi {

// Only the requesting thread records intervals. Append before posting MPI
// operations so allocation never delays the end timestamp.
template<class F>
inline void trace_request_mpi(std::vector<BucketInterval>* spans, F call) {
    if (!spans) return call();
    auto& span = spans->emplace_back();
    span.begin = BucketInterval::Clock::now();
    call();
    span.end = BucketInterval::Clock::now();
}

// A client progresses its own transfers while a separate owner thread
// answers peers, even when the main thread is waiting at a CC collective.
// Exactly one client submits batches per rank. Misses still use passive RMA.
class PackedSequenceService {
public:
    PackedSequenceService(const DistSeqStore& store, const std::vector<uint32_t>& lengths,
                          int rank_threads);
    void start(MPI_Comm base);
    ~PackedSequenceService();
    int threads() const noexcept { return pack_threads_; }

    // Requests may span several owners. Payloads land in the retained batch
    // without an unpack. Keep that allocation stable until finish() returns.
    void lengths(const SequenceRma::Request* rows, size_t n, uint32_t* dst);
    void submit(const SequenceRma::Request* rows, const PulledPackedSeqBatch& layout,
                uint8_t* dst);
    void submit_rotated(const std::vector<const SequenceRma::Request*>& blocks,
                        SequenceRma::Batches& batches, int first_peer);
    void finish();
    void trace_bucket_mpi(std::vector<BucketInterval>* spans) noexcept { spans_ = spans; }

    uint64_t requests() const noexcept { return requests_; }
    uint64_t request_bytes() const noexcept { return request_bytes_; }
    uint64_t length_requests() const noexcept { return length_requests_; }
    uint64_t pack_ns() const noexcept { return pack_ns_.load(std::memory_order_relaxed); }

private:
    static constexpr int request_tag = 1, reply_tag = 2;
    static constexpr size_t max_records = 32768, max_payload = 2u << 20;
    struct Slot {
        std::vector<uint64_t> ids;
        int expected = 0;
        MPI_Datatype type = MPI_BYTE;
    };
    struct Reply {
        std::vector<uint32_t> storage;
        MPI_Request pending = MPI_REQUEST_NULL;
    };
    void transfer(const SequenceRma::Request*, size_t, const uint64_t* offsets, void* dst);
    size_t post(size_t slot, const SequenceRma::Request* rows, size_t first, size_t n,
                const uint64_t* offsets, void* dst);
    void wait(size_t slot);
    void serve() noexcept;

    const DistSeqStore& store_;
    const std::vector<uint32_t>& lengths_;
    const int rank_threads_, pack_threads_;
    MPI_Comm comm_ = MPI_COMM_NULL;
    // Fixed total depth, independent of the number of ranks.
    static constexpr size_t depth = 8;
    std::array<Slot, depth> slots_;
    // One contiguous array for MPI_Waitsome, ordered as (receive, send) pairs.
    std::array<MPI_Request, 2 * depth> pending_;
    std::vector<BucketInterval>* spans_ = nullptr;
    size_t next_ = 0;
    uint64_t requests_ = 0, request_bytes_ = 0, length_requests_ = 0;
    std::atomic<uint64_t> pack_ns_{0};
    std::atomic<bool> stop_{false};
    std::thread owner_;
};

} // namespace yclust::mpi
