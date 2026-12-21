#include "packed_sequence_service.hpp"
#include "yclust/mpi/bucket_pipeline.hpp"
#include "yclust/mpi/checked_io.hpp"

#include <algorithm>
#include <chrono>
#include <climits>
#include <cstdio>
#include <cstdlib>
#include <cstring>

namespace yclust::mpi {
namespace {

// A protocol error cannot unwind into the next collective. Other ranks
// can still be waiting for a reply from this owner.
[[noreturn]] void fail(const char* message) {
    std::fprintf(stderr, "[P13 packed] %s\n", message);
    MPI_Abort(MPI_COMM_WORLD, 1);
    std::abort();
}
void check(int rc) {
    if (rc != MPI_SUCCESS) fail("MPI point-to-point operation failed");
}
int elements(const MPI_Status& status, MPI_Datatype type) {
    int count = 0;
    check(MPI_Get_count(&status, type, &count));
    return count;
}
uint64_t wire_id(uint64_t local, uint32_t length) {
    // Exact lengths for long rows have already been obtained from this owner.
    static_assert(kGlobalLocalBits <= 48);
    return local | (uint64_t(std::min<uint32_t>(length, kLengthOverflowSentinel)) << 48);
}
} // namespace

PackedSequenceService::PackedSequenceService(const DistSeqStore& store,
        const std::vector<uint32_t>& lengths, int rank_threads)
    : store_(store), lengths_(lengths), rank_threads_(rank_threads),
      pack_threads_(std::clamp(rank_threads / 16, 1, 4)) {}

void PackedSequenceService::start(MPI_Comm base) {
    // Isolate tags from other MPI phases. The communicator lasts through
    // all independent request streams, including final clustering.
    check(MPI_Comm_dup(base, &comm_));
    checked_io(base, [&] { owner_ = std::thread([this] { serve(); }); });
}

PackedSequenceService::~PackedSequenceService() {
    if (comm_ == MPI_COMM_NULL) return;
    // All local callers have drained their receives before this one-time
    // fence. Early finishers must continue answering requests until then.
    check(MPI_Barrier(comm_));
    stop_.store(true, std::memory_order_release);
    if (owner_.joinable()) owner_.join();
    check(MPI_Comm_free(&comm_));
}

void PackedSequenceService::Slot::wait() {
    if (pending[0] == MPI_REQUEST_NULL) return;
    MPI_Status status[2];
    check(MPI_Waitall(2, pending, status));
    if (elements(status[0], type) != expected) fail("reply length mismatch");
}

void PackedSequenceService::finish() {
    for (auto& slot : slots_) slot.wait();
}

void PackedSequenceService::lengths(const SequenceRma::Request* rows, size_t n, uint32_t* dst) {
    transfer(rows, n, nullptr, dst);
    finish(); // Admission depends on the exact lengths.
}

void PackedSequenceService::submit(const SequenceRma::Request* rows,
                                    const PulledPackedSeqBatch& layout, uint8_t* dst) {
    transfer(rows, layout.size(), layout.byte_offsets.data(), dst);
}

void PackedSequenceService::transfer(const SequenceRma::Request* rows, size_t n,
                                     const uint64_t* offsets, void* dst) {
    size_t first = 0;
    while (first < n) {
        const int peer = int(shard_of(rows[first].gid));
        auto& slot = slots_[next_++ % slots_.size()];
        slot.wait();
        slot.ids.clear();
        // A single request tag gives FIFO order across length and data
        // requests. The owner sends the replies in that same order.
        slot.ids.push_back(offsets ? 1 : 0);
        size_t end = first;
        while (end < n && end - first < max_records && int(shard_of(rows[end].gid)) == peer) {
            if (offsets && end > first && offsets[end+1] - offsets[first] > max_payload) break;
            slot.ids.push_back(wire_id(local_of(rows[end].gid), offsets ? rows[end].length : 0));
            ++end;
        }
        const uint64_t count = offsets ? offsets[end] - offsets[first] : end - first;
        if (count > INT_MAX) fail("reply exceeds MPI count limit");
        slot.type = offsets ? MPI_BYTE : MPI_UINT32_T;
        slot.expected = int(count);
        void* target = offsets ? static_cast<void*>(count ? static_cast<uint8_t*>(dst) + offsets[first] : nullptr)
                               : static_cast<void*>(static_cast<uint32_t*>(dst) + first);
        // Post the exact receive before making this request visible. Slots
        // keep all send buffers alive even for rendezvous-sized messages.
        check(MPI_Irecv(target, slot.expected, slot.type, peer, reply_tag, comm_, &slot.pending[0]));
        check(MPI_Isend(slot.ids.data(), int(slot.ids.size()), MPI_UINT64_T, peer,
                        request_tag, comm_, &slot.pending[1]));
        ++requests_;
        request_bytes_ += slot.ids.size() * sizeof(uint64_t);
        if (!offsets) ++length_requests_;
        first = end;
    }
}

void PackedSequenceService::serve() noexcept try {
    using Clock = std::chrono::steady_clock;
    std::vector<uint64_t> ids(max_records + 1);
    std::vector<uint32_t> offsets(max_records + 1);
    std::array<Reply, 2> replies;
    static_assert(max_records * sizeof(uint32_t) <= max_payload);
    for (auto& reply : replies) reply.storage.resize(max_payload / sizeof(uint32_t));

    // Enter OpenMP once before binding the service team. Starting a new
    // parallel region for each packet can rebind the service thread to
    // place 0, where it competes with the verification team.
    const auto* data = store_.local_packed_data();
    const auto* starts = store_.local_byte_offsets();
    uint8_t* packed = nullptr;
    int copy_count = 0;
    const auto copy_row = [&](int i) {
        const auto id = local_of(ids[i+1]);
        const size_t bytes = offsets[i+1] - offsets[i];
        if (bytes) std::memcpy(packed + offsets[i], data + starts[id], bytes);
    };
    // All lanes enter the same pair of barriers for a large packet. The
    // first publishes IDs, offsets and the destination. The implicit end
    // barrier protects all three until the last copy has completed.
    const auto copy_packet = [&] {
        #pragma omp barrier
        if (!copy_count) return false;
        #pragma omp for schedule(static)
        for (int i = 0; i < copy_count; ++i) copy_row(i);
        return true;
    };

    const auto handle_requests = [&] {
        size_t next = 0;
        while (!stop_.load(std::memory_order_acquire)) {
            int ready = 0;
            MPI_Status status;
            check(MPI_Iprobe(MPI_ANY_SOURCE, request_tag, comm_, &ready, &status));
            if (!ready) {
                // Leave the socket available for sketching, CC and idle windows.
                std::this_thread::sleep_for(std::chrono::microseconds(25));
                continue;
            }
            const int peer = status.MPI_SOURCE;
            check(MPI_Recv(ids.data(), int(ids.size()), MPI_UINT64_T, peer, request_tag, comm_, &status));
            const int words_received = elements(status, MPI_UINT64_T);
            if (words_received < 2 || size_t(words_received) > ids.size() || ids[0] > 1)
                fail("bad request header");
            const int n = words_received - 1;
            auto& reply = replies[next++ % replies.size()];
            check(MPI_Wait(&reply.pending, MPI_STATUS_IGNORE));
            const auto begin = Clock::now();
            const bool payload = ids[0] != 0;
            uint64_t total = 0;
            for (int i = 0; i < n; ++i) {
                const uint64_t id = local_of(ids[i+1]);
                if (id >= lengths_.size()) fail("invalid owner ordinal");
                const auto len = lengths_[id];
                if (payload) {
                    if (ids[i+1] != wire_id(id, len)) fail("invalid requested length");
                    total += DistSeqStore::packed_byte_length(len);
                    if (total > INT_MAX || (total > max_payload && n > 1)) fail("invalid payload size");
                    offsets[i+1] = uint32_t(total);
                } else {
                    reply.storage[i] = len;
                }
            }
            const void* src = reply.storage.data();
            if (payload && n == 1 && total) {
                // Even an exceptional long sequence cannot grow the reply buffers.
                src = store_.local_packed_data() + store_.local_byte_offsets()[local_of(ids[1])];
            } else if (payload && total) {
                packed = reinterpret_cast<uint8_t*>(reply.storage.data());
                if (n >= 2048 && pack_threads_ > 1) {
                    copy_count = n;
                    copy_packet();
                } else {
                    for (int i = 0; i < n; ++i) copy_row(i);
                }
                src = packed;
            }
            pack_ns_.fetch_add(std::chrono::duration_cast<std::chrono::nanoseconds>(
                Clock::now() - begin).count(), std::memory_order_relaxed);
            check(MPI_Isend(src, payload ? int(total) : n, payload ? MPI_BYTE : MPI_UINT32_T,
                            peer, reply_tag, comm_, &reply.pending));
        }
    };
    #pragma omp parallel num_threads(pack_threads_)
    {
        const int lane = omp_get_thread_num();
        BucketProgressPlace pin(rank_threads_ - 1, lane);
        if (lane == 0) {
            handle_requests();
            copy_count = 0;
            copy_packet();  // Release helpers waiting for another packet.
        } else {
            while (copy_packet()) {}
        }
    }
    for (auto& reply : replies) check(MPI_Wait(&reply.pending, MPI_STATUS_IGNORE));
} catch (...) {
    fail("owner could not prepare a sequence reply");
}

} // namespace yclust::mpi
