#pragma once

#ifdef YCLUST_HAS_MPI

#include "yclust/mpi/bucket_push.hpp"
#include "yclust/mpi/bucket_pipeline.hpp"
#include "yclust/mpi/bucket_trace.hpp"
#include "yclust/mpi/checked_io.hpp"
#include "yclust/mpi/cache_profile.hpp"
#include "yclust/mpi/dist_store.hpp"
#include "yclust/mpi/sequence_cache.hpp"
#include "yclust/mpi/sequence_rma.hpp"
#include "yclust/store/seq_provider.hpp"
#include "ips2ra.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <vector>

namespace yclust::mpi {

struct ReplayLength { uint64_t id; uint32_t length; };

// The CPU coordinator reads arbitrary input ordinals. Workers only need the
// ordinals in the current alignment batch or set of complete basins. All MPI
// collectives stay on the caller. Only opt-in RMA misses can read a
// passive window on an OpenMP thread.
class OrdinalSource final : public SequenceSource {
    struct Replica {
        std::vector<uint32_t> lengths;
        std::vector<uint64_t> offsets;
        std::vector<uint8_t> packed;
    };
    const MpiGrid& grid_;
    const DistSeqStore& store_;
    const std::vector<uint64_t>& offsets_;
    std::vector<uint8_t> missing_;
    std::vector<Replica> replicas_;  // Only populated on rank 0.
    using Batches = std::vector<PulledPackedSeqBatch>;
    mutable Batches batches_;
    // Coordinator replay may sort accepted edges after the DP windows
    // containing their endpoints have been evicted. Only lengths survive.
    mutable std::vector<ReplayLength> replay_lengths_;
    std::unique_ptr<BucketProfile> bucket_profile_;
    std::unique_ptr<BucketTraces> traces_;
    const bool prune_;
    std::unique_ptr<BucketWorker> worker_;
    std::unique_ptr<CacheProfile> profile_;
    std::unique_ptr<SequenceCache> cache_;
    std::unique_ptr<SequenceRma> rma_;
    bool push_requested_;
    std::unique_ptr<BucketPush> push_;
    const bool parallel_buckets_, demand_requested_;
    const int pull_threads_, window_batches_, rank_threads_;
    static constexpr size_t index_bytes = sizeof(GlobalSeqId) + sizeof(uint32_t) + sizeof(uint64_t);
    static constexpr size_t batch_bytes = sizeof(PulledPackedSeqBatch) + sizeof(uint64_t);
    uint64_t prefetch_budget_ = 0;
    mutable uint64_t prefetched_ = 0, prefetched_bytes_ = 0, peak_prefetch_ = 0;
    mutable uint64_t bucket_records_ = 0, bucket_bytes_ = 0, bucket_waves_ = 0, bucket_fallbacks_ = 0;
    mutable uint64_t bucket_windows_ = 0;
    static constexpr size_t bucket_window_limit = 1u << 22;

    static uint64_t retained_bytes(const Batches& batches) {
        uint64_t bytes = batches.capacity() * batch_bytes;
        for (const auto& b : batches)
            bytes += b.gids.capacity() * sizeof(GlobalSeqId) + b.residue_lengths.capacity() * sizeof(uint32_t)
                   + (b.byte_offsets.capacity() - 1) * sizeof(uint64_t) + b.packed_bytes.capacity();
        return bytes;
    }

    // Passive epochs have no matching receive or collective error check.
    // A local error must not unwind into a collective window destructor
    // while peers are still in their independent verification loops.
    template<class T>
    void prepare_rma(const T* rows, size_t n, Batches* next = nullptr,
                     const std::function<bool()>& start_work = {},
                     const uint8_t* selected = nullptr) const try {
        constexpr bool bucket = !std::is_integral_v<T>;
        if (n && !rows) throw std::invalid_argument("Missing sequence requests");
        const auto live = next ? retained_bytes(batches_) : 0;
        const bool concurrent = start_work && start_work();
        auto& dest = next ? *next : batches_;
        std::vector<SequenceRma::Request> remote;
        const auto count = std::min(n, prefetch_rows());
        remote.reserve(count);
        for (size_t i = 0; i < count; ++i) {
            uint64_t id;
            uint32_t len = 0;
            if constexpr (bucket) {
                if (selected && !selected[i]) continue;
                id = rows[i].seq_id;
                if (rows[i].compact_len != kLengthOverflowSentinel) len = rows[i].compact_len;
            } else {
                id = rows[i];
            }
            if (id >= size()) throw std::out_of_range("Invalid sequence ordinal");
            const auto gid = global_id(id);
            if (missing_[shard_of(gid)]) remote.push_back({gid, len});
        }
        const auto submitted = remote.size();
        rma_->fetch(remote, dest, live, concurrent ? 1 : pull_threads_, bucket);
        if (profile_) {
            uint64_t records = 0, bytes = 0;
            for (const auto& batch : dest) {
                records += batch.size();
                bytes += batch.packed_bytes.size();
            }
            profile_->requests(submitted, remote.size(), remote.size() - records);
            profile_->fetched(records, bytes);
        }
    } catch (const std::exception& e) {
        std::fprintf(stderr, "[P13] rank %d sequence prefetch failed: %s\n", grid_.rank(), e.what());
        MPI_Abort(grid_.comm(), 1);
        std::abort();
    }

    // Charge actual allocation capacities, even on a library that rounds up.
    // The directory already accounts for the terminal offset of each batch.
    void retain(PulledPackedSeqBatch&& batch, uint64_t& used, Batches& dest, uint64_t budget) const {
        const uint64_t cost = batch.gids.capacity() * sizeof(GlobalSeqId) +
            batch.residue_lengths.capacity() * sizeof(uint32_t) +
            (batch.byte_offsets.capacity() - 1) * sizeof(uint64_t) + batch.packed_bytes.capacity();
        if (cost > budget - used || dest.size() == dest.capacity()) return;
        used += cost;
        prefetched_ += batch.size();
        prefetched_bytes_ += batch.packed_bytes.size();
        if (profile_) profile_->fetched(batch.size(), batch.packed_bytes.size());
        dest.push_back(std::move(batch));
    }

    // File-backed jobs only. First ask the owners for lengths without reading
    // the shared filesystem. A second pull contains just the records that fit.
    // Both phases use the same grid routing, including relay deduplication.
    void prefetch(const std::vector<GlobalSeqId>& requests) const {
        using Batch = PulledPackedSeqBatch;
        const size_t ranks = grid_.size();
        // Bound even a wave in which every requester hits the same owner.
        const size_t block = std::clamp<size_t>((8u << 20) / ranks, 1, 65536);
        const size_t limit = std::clamp<size_t>((1u << 30) / ranks, 1, 16u << 20);
        const size_t blocks = (requests.size() + block - 1) / block;
        // Within a block each two consecutive payloads together exceed limit.
        // Charge the vector directory and final offset of every possible batch
        // before admitting any records. Free capacity from the preceding wave.
        std::vector<Batch>().swap(batches_);
        const size_t directory = std::min<size_t>(requests.size(), blocks + 2 * (prefetch_budget_ / limit + 1));
        if (directory <= prefetch_budget_ / batch_bytes) batches_.reserve(directory);
        if (batches_.capacity() > prefetch_budget_ / batch_bytes) std::vector<Batch>().swap(batches_);
        uint64_t used = batches_.capacity() * batch_bytes;
        uint64_t left = prefetch_budget_ - used;
        const GlobalSeqId dummy = 0;
        for (size_t step = 0; ; ++step) {
            // Stagger sorted ID ranges across ranks, then restore lookup order.
            const bool active = step < blocks && left >= index_bytes && batches_.size() < batches_.capacity();
            if (!grid_.allreduce_max_u64(active)) break;
            const size_t start = active ? (step + blocks * grid_.rank() / ranks) % blocks * block : 0;
            const size_t count = active ? std::min(block, requests.size() - start) : 0;
            Batch header;
            grid_.pull_5bit_sequences(count ? requests.data() + start : &dummy, count,
                [&](uint64_t lid, uint32_t& len, const uint8_t*& data, size_t& bytes) {
                    len = store_.length(lid);
                    bytes = 0;
                    data = nullptr;
                }, header, pull_threads_);
            std::vector<size_t> cuts{0};
            size_t n = 0, payload = 0;
            for (size_t i = 0; i < count; ++i) {
                const size_t bytes = DistSeqStore::packed_byte_length(header.residue_lengths[i]);
                if (bytes > limit || bytes + index_bytes > left) continue;
                if (bytes + payload > limit) {
                    cuts.push_back(n);
                    payload = 0;
                }
                payload += bytes;
                left -= bytes + index_bytes;
                header.gids[n++] = header.gids[i];
            }
            if (n) cuts.push_back(n);
            const auto waves = grid_.allreduce_max_u64(cuts.size() - 1);
            for (size_t k = 0; k < waves; ++k) {
                const auto len = k + 1 < cuts.size() ? cuts[k + 1] - cuts[k] : 0;
                Batch batch;
                grid_.pull_5bit_sequences(len ? header.gids.data() + cuts[k] : &dummy, len,
                    [&](uint64_t lid, uint32_t& l, const uint8_t*& data, size_t& bytes) {
                        store_.packed_slice(lid, l, data, bytes);
                    }, batch, pull_threads_);
                if (len) retain(std::move(batch), used, batches_, prefetch_budget_);
            }
        }
        std::sort(batches_.begin(), batches_.end(), [](const Batch& a, const Batch& b) {
            return a.gids.front() < b.gids.front();
        });
        peak_prefetch_ = std::max(peak_prefetch_, used);
    }

    struct BucketRequest {
        GlobalSeqId gid;
        uint32_t length;
    };

    // All known-length requests can be admitted locally. Each collective
    // transfers both the request IDs and their replies via the existing grid.
    // Limit the incast at one owner even if every peer needs the same shard.
    bool pull_bucket(std::vector<BucketRequest>& requests, int status,
                     Batches& dest, const std::function<bool()>& start_work) const {
        auto budget = prefetch_budget_;
        const size_t ranks = grid_.size();
        const bool flat = grid_.num_groups() == 1;
        // On a flat grid even an all-to-one wave fits in 1 GiB of packed
        // replies and 8M requests. Keep the old limits for relay buffers.
        const size_t records = std::min<size_t>((8u << 20) / ranks, size_t(window_batches_) << 19);
        const size_t limit = std::min<size_t>((1u << 30) / ranks, window_batches_ > 1 ? 512u << 20 : 128u << 20);
        std::vector<size_t> cuts{0};
        std::vector<size_t> payloads;
        size_t distinct = 0, admitted = 0;
        uint64_t left = budget;
        if (!status) {
            if (pull_threads_ > 1 && requests.size() >= 16384) {
                ips2ra::parallel::sort(requests.begin(), requests.end(),
                    [](const BucketRequest& r) { return r.gid; }, pull_threads_);
            } else {
                std::sort(requests.begin(), requests.end(),
                    [](const BucketRequest& a, const BucketRequest& b) { return a.gid < b.gid; });
            }
            GlobalSeqId prev = kInvalidGlobalId;
            size_t payload = 0;
            for (const auto r : requests) {
                if (r.gid == prev) continue;
                prev = r.gid;
                ++distinct;
                const size_t bytes = DistSeqStore::packed_byte_length(r.length);
                // Oversize and clipped IDs still resolve through SequenceCache.
                if (bytes > limit) continue;
                const bool split = admitted - cuts.back() >= records || payload + bytes > limit;
                const auto cost = bytes + index_bytes + ((split || !admitted) ? batch_bytes : 0);
                if (cost > left) continue;
                if (split) {
                    cuts.push_back(admitted);
                    payloads.push_back(payload);
                    payload = 0;
                }
                requests[admitted++] = r;
                payload += bytes;
                left -= cost;
            }
            if (admitted) {
                cuts.push_back(admitted);
                payloads.push_back(payload);
            }
        }

        // One global decision includes empty owners and propagates invalid
        // ordinals or overflow lengths before anybody enters a pull.
        // Admit the same records as a single-buffered pull. If both slots
        // cannot coexist on any rank, drain first and retry with one slot.
        const auto live = start_work ? retained_bytes(batches_) : 0;
        const auto waves = grid_.allreduce_max_u64(status == 2 ? UINT64_MAX :
            (status == 1 || live > left) ? UINT64_MAX - 1 : cuts.size() - 1);
        if (waves == UINT64_MAX) throw CollectiveValidationError("Invalid bucket sequence request");
        if (waves == UINT64_MAX - 1) return false;
        budget -= live;
        left -= live;
        if (profile_) profile_->requests(requests.size(), distinct, 0);
        bucket_waves_ += waves;
        // Sort and deduplicate with the regular team before handing the
        // primary to MPI. Once readers start, only touch the standby buffer.
        const bool busy = start_work && waves && start_work();
        const int nt = busy ? progress_threads() : pull_threads_;
        // Reuse the receive buffers across consecutive windows only when
        // their entire capacity fits alongside all newly admitted records.
        std::vector<PulledPackedSeqBatch> previous;
        previous.swap(dest);
        const size_t local_waves = payloads.size();
        previous.resize(flat ? std::min(previous.size(), local_waves) : 0);
        for (size_t i = 0; i < previous.size(); ++i) {
            auto& buf = previous[i].packed_bytes;
            const size_t capacity = buf.capacity();
            if (capacity < payloads[i] || capacity - payloads[i] > left)
                std::vector<uint8_t>().swap(buf);
            else
                left -= capacity - payloads[i];
        }
        dest.reserve(local_waves);
        if (dest.capacity() > budget / batch_bytes)
            std::vector<PulledPackedSeqBatch>().swap(dest);
        uint64_t used = dest.capacity() * batch_bytes;
        const auto lookup = [&](uint64_t lid, uint32_t& len, const uint8_t*& data, size_t& bytes) {
            if (lid >= store_.local_num_sequences()) {
                len = 0;
                data = nullptr;
                bytes = 0;
                return;
            }
            store_.packed_slice(lid, len, data, bytes);
        };
        for (size_t step = 0; step < waves; ++step) {
            // Stagger sorted owner ranges. Ranks without a local wave still
            // serve incoming requests and participate in validation.
            const size_t k = step < local_waves ? (step + local_waves * grid_.rank() / ranks) % local_waves : local_waves;
            const size_t count = k < local_waves ? cuts[k+1] - cuts[k] : 0;
            PulledPackedSeqBatch batch;
            std::vector<GlobalSeqId> relay;
            auto& gids = flat ? batch.gids : relay;
            gids.resize(count);
            if (flat) batch.residue_lengths.resize(count);
            #pragma omp parallel for schedule(static) num_threads(nt) if(count >= 16384 && nt > 1 && !busy)
            for (size_t j = 0; j < count; ++j) {
                const auto& r = requests[cuts[k]+j];
                gids[j] = r.gid;
                if (flat) batch.residue_lengths[j] = r.length;
            }
            if (flat) {
                if (k < previous.size()) batch.packed_bytes.swap(previous[k].packed_bytes);
                grid_.pull_known_5bit_sequences(batch, lookup, nt,
                    bucket_profile_ ? &bucket_profile_->transfer : nullptr, bool(start_work),
                    busy ? rank_threads_ : 0);
            } else {
                const GlobalSeqId dummy = 0;
                grid_.pull_5bit_sequences(count ? relay.data() : &dummy, count, lookup, batch, pull_threads_);
            }
            if (count) retain(std::move(batch), used, dest, budget);
        }
        std::sort(dest.begin(), dest.end(), [](const auto& a, const auto& b) {
            return a.gids.front() < b.gids.front();
        });
        used += live;
        peak_prefetch_ = std::max(peak_prefetch_, used);
        return true;
    }

    // OpenMP readers cannot enter MPI or unwind through a parallel region.
    // After startup an unreadable record invalidates the job. Exit with the
    // rank and ordinal so the launcher can stop peers, never substitute data.
    [[noreturn]] void failed_read(uint64_t id, const std::exception& e) const noexcept {
        std::fprintf(stderr, "[MPI] rank %d failed reading ordinal %llu: %s\n",
                     grid_.rank(), static_cast<unsigned long long>(id), e.what());
        std::fflush(stderr);
        std::_Exit(EXIT_FAILURE);
    }

    // Send missing shards directly to rank 0. An owner only needs a bounded
    // length buffer. Its packed records already form one contiguous byte range.
    void supply_coordinator() {
        uint8_t send = 0;
        MPI_Scatter(missing_.data(), 1, MPI_UINT8_T, &send, 1, MPI_UINT8_T, 0, grid_.comm());
        constexpr size_t chunk = 1u << 16;
        constexpr int length_tag = 3000;
        if (grid_.rank() != 0) {
            if (!send) return;
            const size_t count = store_.local_num_sequences();
            std::vector<uint32_t> lengths(std::min(chunk, count));
            for (size_t i = 0; i < count; i += chunk) {
                const size_t n = std::min(chunk, count - i);
                for (size_t j = 0; j < n; ++j) lengths[j] = store_.length(i + j);
                MPI_Send(lengths.data(), static_cast<int>(n), MPI_UINT32_T, 0, length_tag, grid_.comm());
            }
            const uint8_t* data;
            uint32_t len;
            size_t bytes;
            store_.packed_slice(0, len, data, bytes);
            MpiGrid::sendrecv_bytes(grid_.comm(), 0, data, store_.local_packed_bytes(),
                                    MPI_PROC_NULL, nullptr, 0);
            return;
        }

        replicas_.resize(grid_.size());
        for (int r = 1; r < grid_.size(); ++r) {
            if (!missing_[r]) continue;
            const size_t count = offsets_[r + 1] - offsets_[r];
            auto& copy = replicas_[r];
            copy.lengths.resize(count);
            for (size_t i = 0; i < count; i += chunk) {
                const int n = static_cast<int>(std::min(chunk, count - i));
                MPI_Recv(copy.lengths.data() + i, n, MPI_UINT32_T, r, length_tag,
                         grid_.comm(), MPI_STATUS_IGNORE);
            }
            copy.offsets.resize(count + 1);
            for (size_t i = 0; i < count; ++i)
                copy.offsets[i + 1] = copy.offsets[i] + DistSeqStore::packed_byte_length(copy.lengths[i]);
            copy.packed.resize(copy.offsets.back() + 16);
            MpiGrid::sendrecv_bytes(grid_.comm(), MPI_PROC_NULL, nullptr, 0,
                                    r, copy.packed.data(), copy.offsets.back());
        }
    }

    template<bool Decode>
    SequencePath lookup(uint64_t id, const uint8_t*& data, uint32_t& len) const {
        if (id >= size()) throw std::out_of_range("Invalid canonical sequence ordinal");
        const GlobalSeqId gid = global_id(id);
        size_t bytes;
        if (Decode ? store_.try_local_or_shm_packed_slice(gid, len, data, bytes)
                   : store_.try_local_or_shm_length(gid, len))
            return shard_of(gid) == store_.my_shard_id() ? SequencePath::Local : SequencePath::Shared;
        if (push_ && push_->find(id, data, len)) return SequencePath::Batch;
        if (cache_ && !prefetch_budget_) return SequencePath::File;
        if (!cache_ && !rma_ && grid_.rank() == 0) {
            const auto& copy = replicas_.at(shard_of(gid));
            const size_t i = local_of(gid);
            if constexpr (Decode) data = copy.packed.data() + copy.offsets.at(i);
            len = copy.lengths[i];
            return SequencePath::Replica;
        }
        const auto block = std::lower_bound(batches_.begin(), batches_.end(), gid,
            [](const PulledPackedSeqBatch& b, GlobalSeqId g) { return b.gids.back() < g; });
        if (block != batches_.end()) {
            const auto it = std::lower_bound(block->gids.begin(), block->gids.end(), gid);
            if (it != block->gids.end() && *it == gid) {
                const size_t i = static_cast<size_t>(it - block->gids.begin());
                len = block->residue_lengths[i];
                if constexpr (Decode) data = len ? block->packed_ptr(i) : nullptr;
                return SequencePath::Batch;
            }
        }
        if (cache_) return SequencePath::File;
        if (rma_) return SequencePath::RmaMiss;
        throw std::logic_error("Worker accessed a remote sequence outside the prepared batch");
    }

public:
    OrdinalSource(const MpiGrid& grid, const DistSeqStore& store, uint64_t budget, bool verbose,
                  bool prefetch_sequences = false, bool push_sequences = false,
                  int threads = 1, bool parallel_buckets = false, bool bucket_on_demand = false,
                  int window_batches = 8, bool bucket_overlap = false, bool bucket_profile = false,
                  bool sequence_rma = false, bool sequence_packed = false, bool bucket_rotate = false,
                  bool bucket_prune = false, bool bucket_sync_profile = false)
        : grid_(grid), store_(store), offsets_(store.shard_offsets()),
          prune_(bucket_prune),
          push_requested_(push_sequences),
          parallel_buckets_(parallel_buckets), demand_requested_(bucket_on_demand),
          // Pulls are bounded batches. Avoid launching a full socket team per
          // 64K records. The grid also skips parallel loops on small inputs.
          pull_threads_(parallel_buckets ? std::clamp(threads, 1, 16) : 1),
          window_batches_(grid.num_groups() == 1 ? std::clamp(window_batches, 1, 8) : 1),
          rank_threads_(threads) {
        if (bucket_profile) bucket_profile_ = std::make_unique<BucketProfile>();
        if (bucket_sync_profile) traces_ = std::make_unique<BucketTraces>();
        if (grid.metrics().profiling()) checked_io(grid.comm(), [&] {
            profile_ = std::make_unique<CacheProfile>(grid.metrics());
        });
        if (!needs_pull()) {
            if (sequence_rma && !grid.rank() && verbose)
                std::cerr << "[P13] All shards reachable via shared memory, sequence RMA bypassed\n";
            return;
        }
        const uint64_t local_bytes = store.local_packed_bytes();
        std::vector<uint64_t> packed(grid.size());
        MPI_Allgather(&local_bytes, 1, MPI_UINT64_T, packed.data(), 1, MPI_UINT64_T, grid.comm());
        uint64_t records = 0, bytes = 0;
        missing_.resize(grid.size());
        for (int r = 0; r < grid.size(); ++r) {
            if (offsets_[r] == offsets_[r + 1]) continue;
            const uint8_t* ptr;
            uint32_t len;
            size_t size;
            missing_[r] = !store_.try_local_or_shm_packed_slice(make_global_id(r, 0), len, ptr, size);
            if (missing_[r]) {
                records += offsets_[r + 1] - offsets_[r];
                bytes += packed[r];
                if (!grid.rank()) bytes += 24;  // Final offset and replica padding
            }
        }
        // Every owner publishes only its own slice. In particular, never
        // supply rank zero even when the small input fits the cache budget.
        if (sequence_rma) {
            prefetch_budget_ = budget;
            rma_ = std::make_unique<SequenceRma>(grid, store, budget, threads, verbose, sequence_packed,
                                                 bucket_rotate);
            if (bucket_overlap && !grid.allreduce_max_u64(threads < 2 || grid.metrics().profiling()))
                checked_io(grid.comm(), [&] { worker_ = std::make_unique<BucketWorker>(); });
            return;
        }
        // The receiver knows which shared windows it actually mapped.
        if (push_requested_) {
            checked_io(grid.comm(), [&] { push_ = std::make_unique<BucketPush>(grid, store); });
            MPI_Alltoall(missing_.data(), 1, MPI_UINT8_T, push_->destinations.data(),
                         1, MPI_UINT8_T, grid.comm());
        }
        // Rank 0 keeps a length and offset per record. A worker can retain
        // all missing records in a single basin pass, including their GIDs.
        bytes += records * 12;
        if (grid.rank()) bytes += records * 8 + ((records + 65535) / 65536) * 8;
        const uint64_t worst = grid.allreduce_max_u64(bytes);
        // All ranks must agree on whether the pull collectives are active.
        if (grid.allreduce_max_u64(worst > budget)) {
            if (store.disk_shards().empty())
                throw CollectiveValidationError(
                    "Remote sequence data and index require up to " + std::to_string(worst) +
                    " bytes per rank, above --mpi-cache-mib. Build a shared .dist_aastore "
                    "with MPI makedb --sharded-db and use that directory as input.");
            checked_io(grid.comm(), [&] {
                const auto pages = prefetch_sequences ? budget / 4 : budget;
                cache_ = std::make_unique<SequenceCache>(store.disk_shards(), pages, profile_.get());
                if (prefetch_sequences) prefetch_budget_ = budget - cache_->capacity_bytes();
                // Lazy lengths skip the old coordinator scan. Check the
                // archive mount before readers enter non-throwing OMP loops.
                for (const auto& shard : store.disk_shards())
                    if (shard.begin < shard.end) (void)cache_->length(shard.begin);
            });
            // Thread limits can be rank-local. All ranks must agree before
            // switching collective types. The cache profiler uses team-local
            // lanes, so keep its accesses on the synchronous path.
            if (bucket_overlap) {
                int provided = MPI_THREAD_SINGLE;
                MPI_Query_thread(&provided);
                if (!grid.allreduce_max_u64(provided < MPI_THREAD_FUNNELED || threads < 2 ||
                        grid.num_groups() != 1 || grid.metrics().profiling() || !this->bucket_on_demand()))
                    checked_io(grid.comm(), [&] { worker_ = std::make_unique<BucketWorker>(); });
            }
            if (grid.rank() == 0 && verbose)
                std::cerr << "[MPI] Sequence cache: file, capacity=" << cache_->capacity_bytes()
                          << " bytes/rank, prefetch capacity=" << prefetch_budget_
                          << " bytes/rank, rank 0 replica avoided=" << bytes
                          << " bytes, largest remote set=" << worst << " bytes\n";
            return;
        }
        if (grid.rank() == 0 && verbose)
            std::cerr << "[MPI] Sequence cache: resident, rank 0 replica=" << bytes
                      << " bytes, largest remote set=" << worst << " bytes\n";
        supply_coordinator();
    }

    BucketPush* bucket_push() const noexcept { return push_.get(); }
    bool parallel_buckets() const noexcept { return parallel_buckets_; }
    bool bucket_on_demand() const noexcept {
        return demand_requested_ && !push_requested_ && (cache_ || rma_) && prefetch_budget_;
    }
    BucketProfile* bucket_profile() const { return bucket_profile_.get(); }
    BucketTraces* bucket_traces() const noexcept { return traces_.get(); }
    bool bucket_prune() const noexcept { return prune_ && rma_ && bucket_on_demand(); }
    SequenceRma::Traffic bucket_traffic() const noexcept {
        return rma_ ? rma_->traffic() : SequenceRma::Traffic{};
    }
    BucketWorker* bucket_worker() const { return worker_.get(); }
    // Reserve at most one in sixteen cores for progress and packing on
    // large teams. The primary alone handles small teams and serial pulls.
    int progress_threads() const {
        // One requester plus the local owner team, leaving at least one
        // compute lane. Small teams share a core with the service thread.
        if (rma_ && rma_->service_threads())
            return std::max(1, std::min(rank_threads_ - 1, 1 + rma_->service_threads()));
        return std::clamp(rank_threads_ / 16, 1, std::min(4, pull_threads_));
    }
    void advance_bucket(Batches& next) const { batches_.swap(next); }
    int bucket_window_batches() const noexcept { return bucket_on_demand() ? window_batches_ : 0; }
    size_t bucket_window_rows() const noexcept {
        return std::min(prefetch_rows(), size_t(window_batches_) << 19);
    }

    bool needs_pull() const noexcept {
        return !store_.all_shards_local_or_shm() && (!cache_ || prefetch_budget_);
    }
    bool wants_ids() const noexcept { return needs_pull() && (cache_ || rma_ || grid_.rank() != 0); }
    bool rma_enabled() const noexcept { return rma_ != nullptr; }

    void clear_replay_lengths() const {
        decltype(replay_lengths_)().swap(replay_lengths_);
    }
    void set_replay_lengths(std::vector<ReplayLength> lengths) const {
        if (lengths.size() > 1)
            ips2ra::parallel::sort(lengths.begin(), lengths.end(),
                [](const auto& item) { return item.id; }, rank_threads_);
        replay_lengths_ = std::move(lengths);
    }

    // A planning estimate only. Exact lengths govern admission, and a
    // single job larger than the budget can still read individual records.
    // Use the same global mean on all ranks, including empty shards.
    size_t prefetch_rows() const noexcept {
        if (!prefetch_budget_) return 0;
        const uint64_t mean = store_.global_residues() / std::max<uint64_t>(1, size());
        const uint64_t row = index_bytes + (mean * 5 + 7) / 8;
        if (rma_) return std::clamp<uint64_t>(prefetch_budget_ / (2 * std::max<uint64_t>(row, 64)),
                                              2, bucket_window_limit);
        return std::max<uint64_t>(2, prefetch_budget_ / row);
    }

    void report_profile(bool verbose) const {
        if (profile_) profile_->report(grid_.comm(), verbose);
    }

    void report_cache(bool verbose) const {
        if (rma_) rma_->report(verbose);
        if (bucket_profile_) bucket_profile_->report(grid_, verbose, worker_ != nullptr);
        if (traces_) traces_->report(grid_, verbose);
        if (push_requested_) {
            const auto n = grid_.allreduce_sum_u64(push_ ? push_->records : 0);
            const auto bytes = grid_.allreduce_sum_u64(push_ ? push_->packed_bytes : 0);
            if (!grid_.rank() && verbose)
                std::cerr << "[MPI] Bucket push: records=" << n << ", packed bytes=" << bytes << '\n';
        }
        if (!cache_) return;
        const auto stats = cache_->stats();
        const auto peak = grid_.allreduce_max_u64(stats.resident_pages);
        const auto reads = grid_.allreduce_sum_u64(stats.reads);
        const auto bytes = grid_.allreduce_sum_u64(stats.bytes_read);
        if (grid_.rank() == 0 && verbose)
            std::cerr << "[MPI] Sequence cache: max pages/rank=" << peak
                      << ", total fills=" << reads << ", total bytes read=" << bytes << '\n';
        if (!prefetch_budget_) return;
        if (bucket_on_demand()) {
            const auto n = grid_.allreduce_sum_u64(bucket_records_);
            const auto bytes = grid_.allreduce_sum_u64(bucket_bytes_);
            if (!grid_.rank() && verbose)
                std::cerr << "[MPI] Bucket pull: records=" << n << ", packed bytes=" << bytes
                          << ", waves=" << bucket_waves_ << ", fallback_batches=" << bucket_fallbacks_
                          << ", windows=" << bucket_windows_ << ", protocol="
                          << (grid_.num_groups() == 1 ? "known-length" : "relay") << '\n';
        }
        const auto prefetched = grid_.allreduce_sum_u64(prefetched_);
        const auto packed = grid_.allreduce_sum_u64(prefetched_bytes_);
        const auto high = grid_.allreduce_max_u64(peak_prefetch_);
        if (grid_.rank() == 0 && verbose) {
            std::cerr << "[MPI] Sequence prefetch: records=" << prefetched
                      << ", packed bytes=" << packed << ", rank 0 records=" << prefetched_
                      << ", peak bytes/rank=" << high << '\n';
        }
    }

    // Only RMA may skip empty ranks. Join all readers of the previous batch
    // before replacing it. Worker SeqProviders must use lazy lengths.
    template<class IdT>
    void prepare(const IdT* ids, size_t n) const {
        if (!needs_pull()) return;
        if (rma_) return prepare_rma(ids, n);
        batches_.clear();
        std::vector<GlobalSeqId> requests;
        bool invalid = n && !ids;
        if (wants_ids() && !invalid) {
            // Do not collect a full wave of GIDs when even the index cannot fit.
            const auto cap = cache_ ? std::min<uint64_t>(n, prefetch_budget_ / index_bytes) : n;
            if (cache_) requests.reserve(cap);
            uint64_t clipped = 0;
            for (size_t i = 0; i < n; ++i) {
                if (ids[i] >= size()) {
                    invalid = true;
                    break;
                }
                if (requests.size() >= cap) {
                    if (profile_ && missing_[shard_of(global_id(ids[i]))]) ++clipped;
                    continue;
                }
                const auto gid = global_id(ids[i]);
                if (missing_[shard_of(gid)]) requests.push_back(gid);
            }
            const auto submitted = requests.size();
            std::sort(requests.begin(), requests.end());
            requests.erase(std::unique(requests.begin(), requests.end()), requests.end());
            if (profile_) profile_->requests(submitted, requests.size(), clipped);
        }
        const uint64_t max_count = grid_.allreduce_max_u64(invalid ? UINT64_MAX : requests.size());
        if (max_count == UINT64_MAX) throw CollectiveValidationError("Invalid worker sequence request");
        if (cache_) return prefetch(requests);

        // Limit temporary relay/owner buffers per exchange. The retained
        // batches contain only the unique remote records of this work unit.
        constexpr size_t block_size = 1u << 16;
        const GlobalSeqId dummy = 0;
        for (size_t start = 0; start < max_count; start += block_size) {
            const size_t count = start < requests.size() ? std::min(block_size, requests.size() - start) : 0;
            PulledPackedSeqBatch empty;
            auto& out = count ? batches_.emplace_back() : empty;
            grid_.pull_5bit_sequences(count ? requests.data() + start : &dummy, count,
                [&](uint64_t lid, uint32_t& len, const uint8_t*& data, size_t& bytes) {
                    store_.packed_slice(lid, len, data, bytes);
                }, out, pull_threads_);
        }
    }

    void prepare(std::nullptr_t, size_t n) const { prepare<uint64_t>(nullptr, n); }

    // RMA can resolve overflow lengths without synchronizing. The request /
    // reply protocol must agree on any fallback across all workers.
    template<class Item>
    bool prepare_bucket(const Item* items, size_t n, Batches* next = nullptr,
                        const std::function<bool()>& start_work = {},
                        const uint8_t* selected = nullptr) const {
        if (rma_) {
            prepare_rma(items, n, next, start_work, selected);
            return true;
        }
        const auto previous_records = prefetched_, previous_bytes = prefetched_bytes_;
        int status = n && !items ? 2 : n > bucket_window_limit ? 1 : 0;
        std::vector<BucketRequest> requests;
        if (!status) {
            requests.resize(n);
            #pragma omp parallel for schedule(static) num_threads(pull_threads_) if(n >= 16384 && pull_threads_ > 1) reduction(max:status)
            for (size_t i = 0; i < n; ++i) {
                const auto& item = items[i];
                requests[i].gid = kInvalidGlobalId;
                if (item.seq_id >= size()) {
                    status = 2;
                    continue;
                }
                const auto gid = global_id(item.seq_id);
                if (!missing_[shard_of(gid)]) continue;
                if (!item.compact_len || item.compact_len == kLengthOverflowSentinel) {
                    status = std::max(status, 1);
                    continue;
                }
                requests[i] = {gid, item.compact_len};
            }
            requests.erase(std::remove_if(requests.begin(), requests.end(),
                [](const BucketRequest& r) { return r.gid == kInvalidGlobalId; }), requests.end());
        }
        if (!pull_bucket(requests, status, next ? *next : batches_, start_work)) {
            if (next) return false;  // No transfer or worker has started.
            ++bucket_fallbacks_;
            std::vector<uint64_t> ids(n);
            for (size_t i = 0; i < n; ++i) ids[i] = items[i].seq_id;
            prepare(ids.data(), n);
        }
        ++bucket_windows_;
        bucket_records_ += prefetched_ - previous_records;
        bucket_bytes_ += prefetched_bytes_ - previous_bytes;
        return true;
    }

    GlobalSeqId global_id(uint64_t ordinal) const noexcept {
        const auto end = std::upper_bound(offsets_.begin(), offsets_.end(), ordinal);
        const auto rank = static_cast<ShardId>(end - offsets_.begin() - 1);
        return make_global_id(rank, ordinal - offsets_[rank]);
    }
    uint64_t size() const noexcept override { return store_.global_num_sequences(); }
    const DistSeqStore& input_shards() const noexcept { return store_; }
    uint32_t length(uint64_t id) const override {
        const uint8_t* data = nullptr;
        uint32_t len;
        const auto path = lookup<false>(id, data, len);
        if (path == SequencePath::RmaMiss) {
            if (!replay_lengths_.empty()) {
                const auto it = std::lower_bound(replay_lengths_.begin(), replay_lengths_.end(), id,
                    [](const auto& item, uint64_t key) { return item.id < key; });
                if (it != replay_lengths_.end() && it->id == id) return it->length;
            }
            len = rma_->length(global_id(id));
        } else if (path == SequencePath::File) {
            try {
                len = cache_->length(id);
            } catch (const std::exception& e) {
                failed_read(id, e);
            }
        }
        if (profile_) profile_->access(path, false, id, len);
        return len;
    }
    void decode(uint64_t id, char* dst) const override {
        const uint8_t* data = nullptr;
        uint32_t len;
        const auto path = lookup<true>(id, data, len);
        if (path == SequencePath::RmaMiss) {
            len = rma_->decode(global_id(id), dst);
        } else if (path != SequencePath::File) {
            if (len) DistSeqStore::unpack_5bit_sequence(data, len, dst);
        } else {
            try {
                len = cache_->decode(id, dst);
            } catch (const std::exception& e) {
                failed_read(id, e);
            }
        }
        if (profile_) profile_->access(path, true, id, len);
    }
};

}  // namespace yclust::mpi

#endif  // YCLUST_HAS_MPI
