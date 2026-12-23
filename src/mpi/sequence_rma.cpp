#include "yclust/mpi/sequence_rma.hpp"
#include "yclust/mpi/checked_io.hpp"
#include "packed_sequence_service.hpp"
#include "ips2ra.hpp"

#include <algorithm>
#include <array>
#include <climits>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <limits>

namespace yclust::mpi {
namespace {

// RMA failures are not collective. A peer may be validating a different
// window or already waiting at commit. Never consume a partially read row.
void check(int result) {
    if (result == MPI_SUCCESS) return;
    char message[MPI_MAX_ERROR_STRING];
    int n = 0;
    MPI_Error_string(result, message, &n);
    std::fprintf(stderr, "[P13] MPI RMA failed: %.*s\n", n, message);
    MPI_Abort(MPI_COMM_WORLD, result);
    std::abort();
}

void get_bytes(MPI_Win window, int owner, MPI_Aint offset, void* dst, int bytes) {
    check(MPI_Get(dst, bytes, MPI_BYTE, owner, offset, bytes, MPI_BYTE, window));
    check(MPI_Win_flush_local(owner, window));
}

// Sorted requests have increasing displacements within each target.
// Coalesce adjacent ranges, then describe the remaining scatter with a
// bounded target datatype. The origin always receives contiguous bytes.
// There are no per-sequence flushes and no all-to-all request lists.
template<class Range>
void gather(MPI_Win window, const SequenceRma::Request* requests, size_t n,
            void* dst, Range range, uint64_t& blocks, std::vector<BucketInterval>* spans) {
    constexpr int max_ranges = 512;
    std::array<int, max_ranges> sizes;
    std::array<MPI_Aint, max_ranges> at;
    auto* out = static_cast<uint8_t*>(dst);
    size_t i = 0;
    while (i < n) {
        const auto owner = shard_of(requests[i].gid);
        int count = 0, total = 0;
        MPI_Aint base = 0;
        while (i < n && shard_of(requests[i].gid) == owner && count < max_ranges) {
            const auto [offset, bytes] = range(i);
            if (!bytes) { ++i; continue; }
            if (bytes > size_t(INT_MAX - total)) break;
            if (!count) base = static_cast<MPI_Aint>(offset);
            const MPI_Aint disp = static_cast<MPI_Aint>(offset) - base;
            if (count && disp == at[count-1] + sizes[count-1]) {
                sizes[count-1] += int(bytes);
            } else {
                at[count] = disp;
                sizes[count++] = int(bytes);
            }
            total += int(bytes);
            ++i;
        }
        if (!count) continue;
        trace_request_mpi(spans, [&] {
            if (count == 1) {
                get_bytes(window, owner, base, out, total);
            } else {
                MPI_Datatype type = MPI_DATATYPE_NULL;
                check(MPI_Type_create_hindexed(count, sizes.data(), at.data(), MPI_BYTE, &type));
                check(MPI_Type_commit(&type));
                check(MPI_Get(out, total, MPI_BYTE, owner, base, 1, type, window));
                check(MPI_Win_flush_local(owner, window));
                check(MPI_Type_free(&type));
            }
        });
        out += total;
        ++blocks;
    }
}

} // namespace

SequenceRma::SequenceRma(const MpiGrid& grid, const DistSeqStore& store, uint64_t budget,
                         int threads, bool verbose, bool packed, bool rotate)
    : grid_(grid), budget_(budget), rotate_(packed && rotate) {
    int provided = MPI_THREAD_SINGLE;
    MPI_Query_thread(&provided);
    if (grid.allreduce_max_u64(provided < MPI_THREAD_MULTIPLE))
        throw CollectiveValidationError("Sharded sequence access needs MPI_THREAD_MULTIPLE");
    const auto n = store.local_num_sequences(), bytes = store.local_packed_bytes();
    const auto limit = uint64_t(std::numeric_limits<MPI_Aint>::max());
    if (grid.allreduce_max_u64(!budget || n > limit / 8 || bytes > limit))
        throw CollectiveValidationError("Invalid sequence RMA window size or cache budget");
    checked_io(grid.comm(), [&] {
        packed_sizes_.resize(grid.size());
        lengths_.resize(n);
        #pragma omp parallel for num_threads(threads) schedule(static) if(n >= 65536)
        for (size_t i = 0; i < n; ++i) lengths_[i] = store.length(i);
        if (packed) service_ = std::make_unique<PackedSequenceService>(store, lengths_, threads);
    });
    if (service_) service_->start(grid.comm());
    check(MPI_Allgather(&bytes, 1, MPI_UINT64_T, packed_sizes_.data(), 1, MPI_UINT64_T, grid.comm()));
    const auto expose = [&](const void* p, uint64_t count, MPI_Win& window) {
        check(MPI_Win_create(const_cast<void*>(p), MPI_Aint(count), 1, MPI_INFO_NULL, grid.comm(), &window));
        check(MPI_Win_lock_all(MPI_MODE_NOCHECK, window));
    };
    expose(store.local_byte_offsets(), n * sizeof(uint64_t), offsets_);
    expose(lengths_.data(), n * sizeof(uint32_t), sizes_);
    expose(store.local_packed_data(), bytes, data_);
    const auto largest = grid.allreduce_max_u64(bytes);
    const auto index = grid.allreduce_max_u64(n * sizeof(uint32_t));
    if (verbose && !grid.rank())
        std::cerr << "[P13] sequence RMA max_local_packed=" << largest << " max_length_index=" << index
                  << " cache_bytes_per_rank=" << budget << " thread_multiple=1"
                  << " transport=" << (packed ? "packed" : "get")
                  << " service_threads=" << service_threads() << '\n';
}

int SequenceRma::service_threads() const noexcept {
    return service_ ? service_->threads() : 0;
}

SequenceRma::~SequenceRma() {
    service_.reset();
    for (auto* window : {&data_, &sizes_, &offsets_}) {
        check(MPI_Win_unlock_all(*window));
        check(MPI_Win_free(window));
    }
}

void SequenceRma::fetch(std::vector<Request>& requests, Batches& out, uint64_t live,
                        int threads, bool bucket, std::vector<BucketInterval>* spans) {
    Batches().swap(out);
    if (requests.empty()) return;
    if (threads > 1 && requests.size() >= 16384)
        ips2ra::parallel::sort(requests.begin(), requests.end(),
                               [](const Request& r) { return r.gid; }, threads);
    else
        std::sort(requests.begin(), requests.end(), [](const auto& a, const auto& b) { return a.gid < b.gid; });
    requests.erase(std::unique(requests.begin(), requests.end(),
        [](const Request& a, const Request& b) { return a.gid == b.gid; }), requests.end());

    // Bound the directory as well as the payload. Scratch for remote
    // offsets and lengths is reused and never grows with the database.
    constexpr size_t chunk = 65536;
    constexpr uint64_t index = sizeof(GlobalSeqId) + sizeof(uint32_t) + sizeof(uint64_t);
    const auto directory = (requests.size() + chunk - 1) / chunk;
    if (live > budget_ || directory > (budget_ - live) / sizeof(PulledPackedSeqBatch)) {
        skipped_ += requests.size();
        return;
    }
    out.reserve(directory);
    uint64_t used = live + out.capacity() * sizeof(PulledPackedSeqBatch);
    std::vector<uint64_t> offsets;
    std::vector<uint32_t> lengths;
    // Each admitted block is compacted in place, but different blocks can
    // have holes between them. Remember the first request of each block.
    const bool rotate = bucket && rotate_;
    std::vector<const Request*> blocks;
    if (rotate) blocks.reserve(directory);
    // The reply targets (including the length scratch) must outlive posted
    // receives even when allocating a later packet or batch fails.
    struct Drain {
        PackedSequenceService* service;
        ~Drain() {
            if (!service) return;
            // On unwinding, drain outstanding replies without allocating.
            service->trace_bucket_mpi(nullptr);
            service->finish();
        }
    } drain{service_.get()};
    if (service_) service_->trace_bucket_mpi(spans);
    for (size_t first = 0; first < requests.size(); first += chunk) {
        auto* r = requests.data() + first;
        const size_t n = std::min(chunk, requests.size() - first);
        if (used >= budget_ || budget_ - used < index + sizeof(uint64_t)) {
            skipped_ += requests.size() - first;
            break;
        }
        if (std::any_of(r, r+n, [](const auto& row) { return !row.length; })) {
            lengths.resize(n);
            if (service_) {
                service_->lengths(r, n, lengths.data());
            } else {
                gather(sizes_, r, n, lengths.data(), [&](size_t i) {
                    return std::pair{local_of(r[i].gid) * sizeof(uint32_t), sizeof(uint32_t)};
                }, blocks_, spans);
            }
            metadata_ += n * sizeof(uint32_t);
            for (size_t i = 0; i < n; ++i) r[i].length = lengths[i];
        }
        uint64_t left = budget_ - used - sizeof(uint64_t);
        size_t count = 0, packed = 0;
        for (size_t i = 0; i < n; ++i) {
            const auto size = DistSeqStore::packed_byte_length(r[i].length);
            if (size > INT_MAX || size + index > left) continue;
            left -= size + index;
            packed += size;
            r[count++] = r[i];
        }
        skipped_ += n - count;
        if (!count) continue;
        if (!service_) {
            offsets.resize(count);
            gather(offsets_, r, count, offsets.data(), [&](size_t i) {
                return std::pair{local_of(r[i].gid) * sizeof(uint64_t), sizeof(uint64_t)};
            }, blocks_, spans);
            metadata_ += count * sizeof(uint64_t);
        }
        auto& batch = out.emplace_back();
        batch.gids.resize(count);
        batch.residue_lengths.resize(count);
        batch.byte_offsets.resize(count + 1);
        batch.packed_bytes.resize(packed);
        for (size_t i = 0; i < count; ++i) {
            const auto size = DistSeqStore::packed_byte_length(r[i].length);
            if (!service_) {
                const auto available = packed_sizes_[shard_of(r[i].gid)];
                if (offsets[i] > available || size > available - offsets[i])
                    throw std::runtime_error("Remote sequence exceeds owner window");
            }
            batch.gids[i] = r[i].gid;
            batch.residue_lengths[i] = r[i].length;
            batch.byte_offsets[i+1] = batch.byte_offsets[i] + size;
        }
        if (rotate) {
            blocks.push_back(r);
        } else if (service_) {
            service_->submit(r, batch, batch.packed_bytes.data());
        } else {
            gather(data_, r, count, batch.packed_bytes.data(), [&](size_t i) {
                return std::pair{offsets[i], batch.packed_size(i)};
            }, blocks_, spans);
        }
        used += batch.gids.capacity() * sizeof(GlobalSeqId) + batch.residue_lengths.capacity() * sizeof(uint32_t)
              + batch.byte_offsets.capacity() * sizeof(uint64_t) + batch.packed_bytes.capacity();
        if (used > budget_) throw std::runtime_error("RMA batch exceeded sequence cache budget");
        records_ += count;
        bytes_ += packed;
        if (bucket) { bucket_records_ += count; bucket_bytes_ += packed; }
    }
    if (rotate && !out.empty()) {
        // For contiguous ranks, the same NUMA lane on the next host goes first.
        const int stride = grid_.shm_ranks_contiguous() ? grid_.shm_size() : 1;
        service_->submit_rotated(blocks, out, (grid_.rank() + stride) % grid_.size());
    }
    if (service_ && spans) {
        service_->finish();  // Include the final waits before detaching the trace.
        service_->trace_bucket_mpi(nullptr);
        drain.service = nullptr;
    }
    peak_ = std::max(peak_, used);
}

// Exact slow path for metadata outside a window, overflow lengths, and
// sequences too large to admit. Keep the per-miss temporary storage bounded.
uint32_t SequenceRma::length(GlobalSeqId gid) const {
    std::lock_guard<std::mutex> guard(misses_);
    uint32_t len = 0;
    get_bytes(sizes_, shard_of(gid), local_of(gid) * sizeof(uint32_t), &len, sizeof(len));
    ++miss_lengths_;
    return len;
}

uint32_t SequenceRma::decode(GlobalSeqId gid, char* dst) const {
    std::lock_guard<std::mutex> guard(misses_);
    const auto owner = shard_of(gid);
    const auto index = local_of(gid);
    uint32_t len = 0;
    uint64_t offset = 0;
    get_bytes(sizes_, owner, index * sizeof(uint32_t), &len, sizeof(len));
    get_bytes(offsets_, owner, index * sizeof(uint64_t), &offset, sizeof(offset));
    if (offset > packed_sizes_[owner] ||
        DistSeqStore::packed_byte_length(len) > packed_sizes_[owner] - offset) {
        std::fprintf(stderr, "[P13] rank %d invalid sequence payload on owner %d\n",
                     grid_.rank(), int(owner));
        MPI_Abort(grid_.comm(), 1);
        std::abort();
    }
    std::array<uint8_t, 40960> scratch;
    constexpr size_t residues = 65536; // An integral number of 5-byte blocks.
    for (size_t i = 0; i < len; i += residues) {
        const auto n = std::min<size_t>(residues, len-i);
        const auto bytes = DistSeqStore::packed_byte_length(n);
        get_bytes(data_, owner, offset, scratch.data(), int(bytes));
        DistSeqStore::unpack_5bit_sequence(scratch.data(), n, dst+i);
        offset += bytes;
    }
    ++miss_decodes_;
    miss_bytes_ += DistSeqStore::packed_byte_length(len);
    return len;
}

SequenceRma::Traffic SequenceRma::traffic(bool buckets_only) const noexcept {
    return {buckets_only ? bucket_records_ : records_, buckets_only ? bucket_bytes_ : bytes_,
            service_ ? service_->request_bytes() : 0, metadata_,
            miss_bytes_.load() + 4 * miss_lengths_.load() + 12 * miss_decodes_.load()};
}

void SequenceRma::report(bool verbose) const {
    const uint64_t local[] = {records_, bytes_, bucket_records_, bucket_bytes_, blocks_, metadata_,
                              skipped_, miss_lengths_, miss_decodes_, miss_bytes_,
                              service_ ? service_->requests() : 0, service_ ? service_->length_requests() : 0,
                              service_ ? service_->request_bytes() : 0, service_ ? service_->pack_ns() : 0};
    uint64_t sums[std::size(local)]{};
    grid_.allreduce_sum_u64_array(local, sums, std::size(local));
    const auto peak = grid_.allreduce_max_u64(peak_);
    if (!grid_.rank() && verbose) {
        std::cerr << "[P13] RMA records=" << sums[0] << " packed_bytes=" << sums[1]
                  << " bucket_records=" << sums[2] << " bucket_bytes=" << sums[3]
                  << " batch_gets=" << sums[4] << " metadata_bytes=" << sums[5]
                  << " skipped=" << sums[6] << " miss_length=" << sums[7]
                  << " miss_decode=" << sums[8] << " miss_bytes=" << sums[9]
                  << " miss_metadata_bytes=" << (sums[7] * 4 + sums[8] * 12)
                  << " peak_cache_bytes=" << peak;
        if (service_)
            std::cerr << " packed_requests=" << sums[10] << " length_requests=" << sums[11]
                      << " request_bytes=" << sums[12] << " owner_pack_ns=" << sums[13];
        std::cerr << '\n';
    }
}

} // namespace yclust::mpi
