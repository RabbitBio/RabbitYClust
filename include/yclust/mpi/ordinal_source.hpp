#pragma once

#ifdef YCLUST_HAS_MPI

#include "yclust/mpi/checked_io.hpp"
#include "yclust/mpi/dist_store.hpp"
#include "yclust/mpi/sequence_cache.hpp"
#include "yclust/store/seq_provider.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <vector>

namespace yclust::mpi {

// The CPU coordinator reads arbitrary input ordinals. Workers only need the
// ordinals in the current alignment batch or set of complete basins. All MPI
// calls stay on the calling thread, outside the parallel read-only phase.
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
    mutable std::vector<PulledPackedSeqBatch> batches_;
    std::unique_ptr<SequenceCache> cache_;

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

    uint32_t lookup(uint64_t id, const uint8_t*& data) const {
        if (id >= size()) throw std::out_of_range("Invalid canonical sequence ordinal");
        const GlobalSeqId gid = global_id(id);
        uint32_t len;
        size_t bytes;
        if (store_.try_local_or_shm_packed_slice(gid, len, data, bytes)) return len;
        if (grid_.rank() == 0) {
            const auto& copy = replicas_.at(shard_of(gid));
            const size_t i = local_of(gid);
            data = copy.packed.data() + copy.offsets.at(i);
            return copy.lengths[i];
        }
        const auto block = std::lower_bound(batches_.begin(), batches_.end(), gid,
            [](const PulledPackedSeqBatch& b, GlobalSeqId g) { return b.gids.back() < g; });
        if (block != batches_.end()) {
            const auto it = std::lower_bound(block->gids.begin(), block->gids.end(), gid);
            if (it != block->gids.end() && *it == gid) {
                const size_t i = static_cast<size_t>(it - block->gids.begin());
                data = block->residue_lengths[i] ? block->packed_ptr(i) : nullptr;
                return block->residue_lengths[i];
            }
        }
        throw std::logic_error("Worker accessed a remote sequence outside the prepared batch");
    }

public:
    OrdinalSource(const MpiGrid& grid, const DistSeqStore& store, uint64_t budget, bool verbose)
        : grid_(grid), store_(store), offsets_(store.shard_offsets()) {
        if (!needs_pull()) return;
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
                cache_ = std::make_unique<SequenceCache>(store.disk_shards(), budget);
                // Lazy lengths skip the old coordinator scan. Check the
                // archive mount before readers enter non-throwing OMP loops.
                for (const auto& shard : store.disk_shards())
                    if (shard.begin < shard.end) (void)cache_->length(shard.begin);
            });
            if (grid.rank() == 0 && verbose)
                std::cerr << "[MPI] Sequence cache: file, capacity=" << cache_->capacity_bytes()
                          << " bytes/rank, rank 0 replica avoided=" << bytes
                          << " bytes, largest remote set=" << worst << " bytes\n";
            return;
        }
        if (grid.rank() == 0 && verbose)
            std::cerr << "[MPI] Sequence cache: resident, rank 0 replica=" << bytes
                      << " bytes, largest remote set=" << worst << " bytes\n";
        supply_coordinator();
    }

    bool needs_pull() const noexcept { return !cache_ && !store_.all_shards_local_or_shm(); }

    void report_cache(bool verbose) const {
        if (!cache_) return;
        const auto stats = cache_->stats();
        const auto peak = grid_.allreduce_max_u64(stats.resident_pages);
        const auto reads = grid_.allreduce_sum_u64(stats.reads);
        const auto bytes = grid_.allreduce_sum_u64(stats.bytes_read);
        if (grid_.rank() == 0 && verbose)
            std::cerr << "[MPI] Sequence cache: max pages/rank=" << peak
                      << ", total fills=" << reads << ", total bytes read=" << bytes << '\n';
    }

    // Collective, including ranks with no work. Call only after all readers of
    // the previous batch have joined. Worker SeqProviders must use lazy lengths.
    template<class IdT>
    void prepare(const IdT* ids, size_t n) const {
        if (!needs_pull()) return;
        batches_.clear();
        std::vector<GlobalSeqId> requests;
        bool invalid = n && !ids;
        if (grid_.rank() != 0 && !invalid) {
            for (size_t i = 0; i < n; ++i) {
                if (ids[i] >= size()) {
                    invalid = true;
                    break;
                }
                const auto gid = global_id(ids[i]);
                if (missing_[shard_of(gid)]) requests.push_back(gid);
            }
            std::sort(requests.begin(), requests.end());
            requests.erase(std::unique(requests.begin(), requests.end()), requests.end());
        }
        const uint64_t max_count = grid_.allreduce_max_u64(invalid ? UINT64_MAX : requests.size());
        if (max_count == UINT64_MAX) throw CollectiveValidationError("Invalid worker sequence request");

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
                }, out);
        }
    }

    void prepare(std::nullptr_t, size_t n) const { prepare<uint64_t>(nullptr, n); }

    GlobalSeqId global_id(uint64_t ordinal) const noexcept {
        const auto end = std::upper_bound(offsets_.begin(), offsets_.end(), ordinal);
        const auto rank = static_cast<ShardId>(end - offsets_.begin() - 1);
        return make_global_id(rank, ordinal - offsets_[rank]);
    }
    uint64_t size() const noexcept override { return store_.global_num_sequences(); }
    const DistSeqStore& input_shards() const noexcept { return store_; }
    uint32_t length(uint64_t id) const override {
        if (cache_ && id < size() && missing_[shard_of(global_id(id))]) {
            try {
                return cache_->length(id);
            } catch (const std::exception& e) {
                failed_read(id, e);
            }
        }
        const uint8_t* data;
        return lookup(id, data);
    }
    void decode(uint64_t id, char* dst) const override {
        if (cache_ && id < size() && missing_[shard_of(global_id(id))]) {
            try {
                return cache_->decode(id, dst);
            } catch (const std::exception& e) {
                failed_read(id, e);
            }
        }
        const uint8_t* data;
        const auto len = lookup(id, data);
        if (len) DistSeqStore::unpack_5bit_sequence(data, len, dst);
    }
};

}  // namespace yclust::mpi

#endif  // YCLUST_HAS_MPI
