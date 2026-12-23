#pragma once

#ifdef YCLUST_HAS_MPI

#include "yclust/mpi/bucket_push.hpp"
#include "yclust/mpi/bucket_pipeline.hpp"
#include "yclust/mpi/bucket_trace.hpp"
#include "yclust/mpi/checked_io.hpp"
#include "yclust/mpi/cache_profile.hpp"
#include "yclust/mpi/dist_store.hpp"
#include "yclust/mpi/sequence_rma.hpp"
#include "yclust/mpi/node_dp_arena.hpp"
#include "yclust/mpi/static_buckets.hpp"

#include <optional>
#include "yclust/store/seq_provider.hpp"
#include "ips2ra.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <functional>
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
// collectives stay on the caller. A miss outside the prepared batch reads
// the owner's resident shard through a passive MPI window.
class OrdinalSource final : public SequenceSource {
    const MpiGrid& grid_;
    const DistSeqStore& store_;
    const std::vector<uint64_t>& offsets_;
    std::vector<uint8_t> missing_;
    using Batches = std::vector<PulledPackedSeqBatch>;
    mutable Batches batches_;
    // Coordinator replay may sort accepted edges after the DP windows
    // containing their endpoints have been evicted. Only lengths survive.
    mutable std::vector<ReplayLength> replay_lengths_;
    std::unique_ptr<BucketProfile> bucket_profile_;
    std::unique_ptr<BucketTraces> traces_;
    std::optional<NodeDpArena> node_dp_;
    mutable std::optional<StaticBuckets> static_buckets_;
    const bool prune_;
    std::unique_ptr<BucketWorker> worker_;
    std::unique_ptr<CacheProfile> profile_;
    std::unique_ptr<SequenceRma> rma_;
    bool push_requested_;
    std::unique_ptr<BucketPush> push_;
    const bool parallel_buckets_;
    const int pull_threads_, window_batches_, rank_threads_;
    static constexpr size_t index_bytes = sizeof(GlobalSeqId) + sizeof(uint32_t) + sizeof(uint64_t);
    static constexpr size_t batch_bytes = sizeof(PulledPackedSeqBatch) + sizeof(uint64_t);
    uint64_t prefetch_budget_ = 0;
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
                     const uint8_t* selected = nullptr, std::vector<BucketInterval>* spans = nullptr) const try {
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
        rma_->fetch(remote, dest, live, concurrent ? 1 : pull_threads_, bucket, spans);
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

    template<bool Decode>
    SequencePath lookup(uint64_t id, const uint8_t*& data, uint32_t& len) const {
        if (id >= size()) throw std::out_of_range("Invalid canonical sequence ordinal");
        const GlobalSeqId gid = global_id(id);
        size_t bytes;
        if (Decode ? store_.try_local_or_shm_packed_slice(gid, len, data, bytes)
                   : store_.try_local_or_shm_length(gid, len))
            return shard_of(gid) == store_.my_shard_id() ? SequencePath::Local : SequencePath::Shared;
        if (push_ && push_->find(id, data, len)) return SequencePath::Batch;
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
        if (rma_) return SequencePath::RmaMiss;
        throw std::logic_error("Worker accessed a remote sequence outside the prepared batch");
    }

public:
    // Keep the old prefetch/on-demand argument positions. Remote shards now
    // always use bounded reads, including when neither flag was specified.
    OrdinalSource(const MpiGrid& grid, const DistSeqStore& store, uint64_t budget, bool verbose,
                  bool /*prefetch_sequences*/ = false, bool push_sequences = false,
                  int threads = 1, bool parallel_buckets = false, bool /*bucket_on_demand*/ = false,
                  int window_batches = 8, bool bucket_overlap = false, bool bucket_profile = false,
                  bool sequence_rma = false, bool sequence_packed = false, bool bucket_rotate = false,
                  bool bucket_prune = false, bool bucket_sync_profile = false, bool node_dp = false,
                  bool static_buckets = false)
        : grid_(grid), store_(store), offsets_(store.shard_offsets()),
          prune_(bucket_prune),
          push_requested_(push_sequences),
          parallel_buckets_(parallel_buckets),
          // Pulls are bounded batches. Avoid launching a full socket team per
          // 64K records. The grid also skips parallel loops on small inputs.
          pull_threads_(parallel_buckets ? std::clamp(threads, 1, 16) : 1),
          window_batches_(grid.num_groups() == 1 ? std::clamp(window_batches, 1, 8) : 1),
          rank_threads_(threads) {
        checked_io(grid.comm(), [&] {
            if (bucket_profile) bucket_profile_ = std::make_unique<BucketProfile>();
            if (bucket_sync_profile) traces_ = std::make_unique<BucketTraces>();
            if (grid.metrics().profiling()) profile_ = std::make_unique<CacheProfile>(grid.metrics());
        });

        if (static_buckets) static_buckets_.emplace(grid);
        if (node_dp && grid.shm_size() > 1) node_dp_.emplace(grid);
        // Creating (and freeing) the windows is collective. Even a rank that
        // can see every shard may have to serve a peer without shared access.
        if (!grid.allreduce_max_u64(!store.all_shards_local_or_shm())) {
            if (sequence_rma && !grid.rank() && verbose)
                std::cerr << "[P13] All shards reachable via shared memory, sequence RMA bypassed\n";
            return;
        }
        checked_io(grid.comm(), [&] {
            missing_.resize(grid.size());
            for (int r = 0; r < grid.size(); ++r) {
                if (offsets_[r] == offsets_[r + 1]) continue;
                uint32_t len;
                missing_[r] = !store_.try_local_or_shm_length(make_global_id(r, 0), len);
            }
            if (push_requested_) push_ = std::make_unique<BucketPush>(grid, store);
        });
        if (push_)
            MPI_Alltoall(missing_.data(), 1, MPI_UINT8_T, push_->destinations.data(),
                         1, MPI_UINT8_T, grid.comm());

        // Both explicit transports set sequence_rma. With no selection, use
        // owner-packed replies. A pushed bucket still needs remote access for
        // replay and refinement, which may outlive that bucket's payload.
        const bool packed = !sequence_rma || sequence_packed;
        prefetch_budget_ = budget;
        rma_ = std::make_unique<SequenceRma>(grid, store, budget, threads, verbose, packed, bucket_rotate);
        if (bucket_overlap && !grid.allreduce_max_u64(threads < 2 || grid.metrics().profiling()))
            checked_io(grid.comm(), [&] { worker_ = std::make_unique<BucketWorker>(); });
    }

    BucketPush* bucket_push() const noexcept { return push_.get(); }
    bool parallel_buckets() const noexcept { return parallel_buckets_; }
    bool bucket_on_demand() const noexcept {
        return rma_ && !push_requested_;
    }
    BucketProfile* bucket_profile() const { return bucket_profile_.get(); }
    BucketTraces* bucket_traces() const noexcept { return traces_.get(); }
    bool bucket_prune() const noexcept { return prune_ && bucket_on_demand(); }
    SequenceRma::Traffic sequence_traffic() const noexcept {
        return rma_ ? rma_->traffic(false) : SequenceRma::Traffic{};
    }
    SequenceRma::Traffic bucket_traffic() const noexcept {
        return rma_ ? rma_->traffic() : SequenceRma::Traffic{};
    }
    StaticBuckets* static_buckets() const noexcept {
        return static_buckets_ ? &*static_buckets_ : nullptr;
    }
    const NodeDpArena* node_dp() const noexcept {
        return node_dp_ && node_dp_->enabled() ? &*node_dp_ : nullptr;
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

    bool needs_pull() const noexcept { return rma_ != nullptr; }
    bool wants_ids() const noexcept { return needs_pull(); }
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
        return std::clamp<uint64_t>(prefetch_budget_ / (2 * std::max<uint64_t>(row, 64)),
                                    2, bucket_window_limit);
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
    }

    // Join all readers of the previous batch before replacing it.
    template<class IdT>
    void prepare(const IdT* ids, size_t n) const {
        if (rma_) prepare_rma(ids, n);
    }

    void prepare(std::nullptr_t, size_t n) const { prepare<uint64_t>(nullptr, n); }

    template<class Item>
    bool prepare_bucket(const Item* items, size_t n, Batches* next = nullptr,
                        const std::function<bool()>& start_work = {},
                        const uint8_t* selected = nullptr, std::vector<BucketInterval>* spans = nullptr) const {
        if (rma_) prepare_rma(items, n, next, start_work, selected, spans);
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
        } else if (len) {
            DistSeqStore::unpack_5bit_sequence(data, len, dst);
        }
        if (profile_) profile_->access(path, true, id, len);
    }
};

}  // namespace yclust::mpi

#endif  // YCLUST_HAS_MPI
