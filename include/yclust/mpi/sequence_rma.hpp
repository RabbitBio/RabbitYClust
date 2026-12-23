#pragma once

#ifdef YCLUST_HAS_MPI

#include "yclust/mpi/dist_store.hpp"

#include <atomic>
#include <memory>
#include <mutex>

namespace yclust::mpi {

class PackedSequenceService;
struct BucketInterval;

// The offset and payload windows borrow the immutable *local* shard.
// Full lengths are kept on the owner so overflow records need no global index.
class SequenceRma {
public:
    struct Request {
        GlobalSeqId gid;
        uint32_t length;  // Zero means read the exact length from the owner.
    };
    using Batches = std::vector<PulledPackedSeqBatch>;
    SequenceRma(const MpiGrid&, const DistSeqStore&, uint64_t budget, int threads, bool verbose,
                bool packed = false, bool rotate = false);
    ~SequenceRma();
    SequenceRma(const SequenceRma&) = delete;
    SequenceRma& operator=(const SequenceRma&) = delete;

    // Called by the progress thread. The active batch stays immutable until
    // its workers join. No other rank has to submit a matching window.
    void fetch(std::vector<Request>& requests, Batches& out, uint64_t live, int threads, bool bucket,
               std::vector<BucketInterval>* spans = nullptr);
    uint32_t length(GlobalSeqId gid) const;
    uint32_t decode(GlobalSeqId gid, char* dst) const;
    void report(bool verbose) const;
    struct Traffic {
        uint64_t records, bytes, request_bytes, metadata_bytes, miss_bytes;
    };
    // Requester-side logical bytes. Snapshot only at wave boundaries,
    // when the prefetch and verification threads have joined.
    Traffic traffic(bool buckets_only = true) const noexcept;
    int service_threads() const noexcept;

private:
    const MpiGrid& grid_;
    const uint64_t budget_;
    const bool rotate_;
    std::vector<uint32_t> lengths_;
    std::vector<uint64_t> packed_sizes_;
    MPI_Win offsets_ = MPI_WIN_NULL, sizes_ = MPI_WIN_NULL, data_ = MPI_WIN_NULL;
    std::unique_ptr<PackedSequenceService> service_;
    uint64_t records_ = 0, bytes_ = 0, peak_ = 0, bucket_records_ = 0, bucket_bytes_ = 0;
    uint64_t blocks_ = 0, metadata_ = 0, skipped_ = 0;
    mutable std::atomic<uint64_t> miss_lengths_{0}, miss_decodes_{0}, miss_bytes_{0};
    mutable std::mutex misses_;
};

} // namespace yclust::mpi
#endif
