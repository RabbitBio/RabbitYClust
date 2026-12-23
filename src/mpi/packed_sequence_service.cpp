#include "packed_sequence_service.hpp"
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
    pending_.fill(MPI_REQUEST_NULL);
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

void PackedSequenceService::wait(size_t i) {
    auto* requests = pending_.data() + 2*i;
    const bool receiving = requests[0] != MPI_REQUEST_NULL;
    if (!receiving && requests[1] == MPI_REQUEST_NULL) return;
    MPI_Status status[2];
    trace_request_mpi(spans_, [&] { check(MPI_Waitall(2, requests, status)); });
    if (receiving && elements(status[0], slots_[i].type) != slots_[i].expected)
        fail("reply length mismatch");
}

void PackedSequenceService::finish() {
    for (size_t i = 0; i < depth; ++i) wait(i);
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
        const size_t i = next_++ % depth;
        wait(i);
        first = post(i, rows, first, n, offsets, dst);
    }
}

size_t PackedSequenceService::post(size_t i, const SequenceRma::Request* rows, size_t first,
                                   size_t n, const uint64_t* offsets, void* dst) {
    const int peer = int(shard_of(rows[first].gid));
    auto& slot = slots_[i];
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
    trace_request_mpi(spans_, [&] {
        check(MPI_Irecv(target, slot.expected, slot.type, peer, reply_tag, comm_, &pending_[2*i]));
        check(MPI_Isend(slot.ids.data(), int(slot.ids.size()), MPI_UINT64_T, peer,
                        request_tag, comm_, &pending_[2*i+1]));
    });
    ++requests_;
    request_bytes_ += slot.ids.size() * sizeof(uint64_t);
    if (!offsets) ++length_requests_;
    return end;
}

// A 65,536-row block often contains only one owner. Schedule the whole
// window, without moving the sorted directory or allocating a second payload.
void PackedSequenceService::submit_rotated(const std::vector<const SequenceRma::Request*>& blocks,
                                            SequenceRma::Batches& batches, int first_peer) {
    struct Owner {
        ShardId peer;
        size_t block, row, active = 0;
    };
    std::vector<Owner> owners;
    for (size_t b = 0; b < batches.size(); ++b) {
        const auto& ids = batches[b].gids;
        for (size_t row = 0; row < ids.size();) {
            const auto peer = shard_of(ids[row]);
            if (owners.empty() || owners.back().peer != peer)
                owners.push_back({peer, b, row});
            row = std::upper_bound(ids.begin()+row, ids.end(), peer,
                [](ShardId p, GlobalSeqId gid) { return p < shard_of(gid); }) - ids.begin();
        }
    }
    if (owners.empty()) return;
    size_t cursor = std::lower_bound(owners.begin(), owners.end(), ShardId(first_peer),
        [](const Owner& owner, ShardId peer) { return owner.peer < peer; }) - owners.begin();
    size_t remaining = owners.size();
    std::array<size_t, depth> assigned;
    assigned.fill(owners.size());
    while (remaining) {
        // Allow two packets per peer for the double-buffered service. Raise
        // this limit as peers drain so a sparse tail can use the full depth.
        const size_t limit = std::max<size_t>(2, (depth + remaining - 1) / remaining);
        for (size_t i = 0; i < depth && remaining; ++i) {
            if (assigned[i] != owners.size()) continue;
            for (size_t tried = 0; tried < owners.size(); ++tried) {
                if (cursor == owners.size()) cursor = 0;
                const size_t k = cursor++;
                auto& o = owners[k];
                if (o.block == batches.size() || o.active >= limit) continue;
                auto& batch = batches[o.block];
                o.row = post(i, blocks[o.block], o.row, batch.size(), batch.byte_offsets.data(),
                             batch.packed_bytes.data());
                assigned[i] = k;
                ++o.active;
                if (o.row == batch.size()) {
                    ++o.block;
                    o.row = 0;
                }
                if (o.block == batches.size() || shard_of(batches[o.block].gids[o.row]) != o.peer) {
                    o.block = batches.size();
                    --remaining;
                }
                break;
            }
        }
        if (!remaining) break; // SequenceRma's drain owns the last replies.
        int completed = 0, indices[2*depth];
        MPI_Status statuses[2*depth];
        trace_request_mpi(spans_, [&] {
            check(MPI_Waitsome(int(pending_.size()), pending_.data(), &completed, indices, statuses));
        });
        if (completed == MPI_UNDEFINED) fail("no outstanding rotated request");
        for (int j = 0; j < completed; ++j) {
            const size_t i = indices[j] / 2;
            if (indices[j] % 2 == 0 && elements(statuses[j], MPI_BYTE) != slots_[i].expected)
                fail("rotated reply length mismatch");
        }
        // Both the ID buffer and the reply must be free before reusing a slot.
        for (size_t i = 0; i < depth; ++i) {
            if (assigned[i] != owners.size() && pending_[2*i] == MPI_REQUEST_NULL &&
                pending_[2*i+1] == MPI_REQUEST_NULL) {
                --owners[assigned[i]].active;
                assigned[i] = owners.size();
            }
        }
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
