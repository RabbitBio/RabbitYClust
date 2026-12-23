#pragma once

#ifdef YCLUST_HAS_MPI

#include "yclust/cluster/edge_validator.hpp"
#include "yclust/mpi/mpi_grid.hpp"
#include "ips2ra.hpp"

#include <algorithm>
#include <cstdint>
#include <memory>
#include <vector>

namespace yclust::mpi {

// key is the diagonal rejection ordinal or the deduplicated DP sort key.
// value is a pair fingerprint or an unpacked 56-bit root tag.
struct WaveCacheUpdate {
    uint64_t key, value;
    uint32_t slot;
    uint8_t root, dp;
};

// Filters read a frozen replica throughout the wave. Each slot has exactly
// one writer at commit, and only its final state is sent to the other ranks.
class WaveCache {
    using Update = WaveCacheUpdate;
    struct Delta { uint64_t id, value; };
    std::unique_ptr<NegativePairCache> local_pairs_;
    std::unique_ptr<RootPairNegCache> local_roots_;
    NegativePairCache* pairs_ = nullptr;
    RootPairNegCache* roots_ = nullptr;

    template<class Cache>
    static void seed(const MpiGrid& grid, Cache* cache) {
        if (!cache || grid.size() == 1) return;
        const size_t slots = size_t{1} << cache->log2_slots();
        std::vector<uint64_t> block(std::min<size_t>(slots, 1u << 18));
        for (size_t base = 0; base < slots; base += block.size()) {
            const size_t n = std::min(block.size(), slots - base);
            if (!grid.rank())
                for (size_t i = 0; i < n; ++i) block[i] = cache->load_entry(base + i);
            {
                auto call = grid.metrics().mpi();
                MPI_Bcast(block.data(), static_cast<int>(n), MPI_UINT64_T, 0, grid.comm());
            }
            if (grid.rank())
                for (size_t i = 0; i < n; ++i) cache->store_entry(base + i, block[i]);
        }
        grid.metrics().add_bytes(grid.rank() ? 0 : slots * 8 * (grid.size()-1), grid.rank() ? slots * 8 : 0);
    }

    // Keep the local prefix in place on two ranks. Exchange the tail in
    // bounded pieces so a heavily skewed wave needs no full routing copy.
    void route(const MpiGrid& grid, std::vector<Update>& updates, int threads) const {
        if (grid.size() == 1) return;
        const auto owner = [&](const Update& u) {
            const auto bits = u.root ? roots_->log2_slots() : pairs_->log2_slots();
            return int((uint64_t(u.slot) * grid.size()) >> bits);
        };
        if (grid.size() != 2) {
            std::vector<Update> incoming;
            grid.route_2d_pods(updates.data(), updates.size(), owner, incoming, threads);
            updates.swap(incoming);
            return;
        }
        const auto split = std::partition(updates.begin(), updates.end(),
            [&](const Update& u) { return owner(u) == grid.rank(); });
        const size_t kept = split - updates.begin();
        const uint64_t sent = updates.size() - kept;
        uint64_t received = 0;
        const int peer = 1 - grid.rank();
        {
            auto call = grid.metrics().mpi();
            MPI_Sendrecv(&sent, 1, MPI_UINT64_T, peer, 3110, &received, 1, MPI_UINT64_T,
                         peer, 3110, grid.comm(), MPI_STATUS_IGNORE);
        }
        grid.metrics().add_bytes(sent * sizeof(Update), received * sizeof(Update));
        if (received > sent) {
            updates.reserve(kept + received);
            updates.resize(kept + received);
        }
        const auto common = std::min(sent, received);
        {
            auto call = grid.metrics().mpi();
            constexpr uint64_t step = 1u << 18;
            for (uint64_t i = 0; i < common; i += step) {
                const int bytes = static_cast<int>(std::min(common-i, step) * sizeof(Update));
                MPI_Sendrecv_replace(updates.data() + kept + i, bytes, MPI_BYTE, peer, 3111,
                                     peer, 3111, grid.comm(), MPI_STATUS_IGNORE);
            }
            if (sent != received) {
                auto* tail = updates.data() + kept + common;
                MpiGrid::sendrecv_bytes(grid.comm(), peer, tail, (sent-common)*sizeof(Update),
                                        peer, tail, (received-common)*sizeof(Update), 3112);
            }
        }
        updates.resize(kept + received);
    }

    static uint64_t id(const Update& u) noexcept {
        return (uint64_t(u.root) << 32) | u.slot;
    }

    // Group by slot, then order collisions by phase and the full 64-bit key.
    // Pair slots only keep the last writer. Root slots also need every tag
    // transition, even when the first and final tags happen to match.
    std::vector<Delta> replay(std::vector<Update>& updates, int threads) {
        if (updates.empty()) return {};
        const size_t n = updates.size();
        const int nt = n >= 16384 ? threads : 1;
        if (nt > 1)
            ips2ra::parallel::sort(updates.begin(), updates.end(), id, nt);
        else
            std::sort(updates.begin(), updates.end(), [](const Update& a, const Update& b) {
                return id(a) < id(b);
            });
        const auto earlier = [](const Update& a, const Update& b) {
            return a.dp != b.dp ? a.dp < b.dp : a.key < b.key;
        };
        std::vector<size_t> cuts(nt+1), offsets(nt+1);
        for (int t = 1; t < nt; ++t) {
            const size_t k = n*t/nt;
            cuts[t] = std::lower_bound(updates.begin()+cuts[t-1], updates.begin()+k, id(updates[k]),
                [](const Update& u, uint64_t target) { return id(u) < target; }) - updates.begin();
        }
        cuts[nt] = n;
        // Compact each slice in its own input space. Allocate the outgoing
        // buffer only after the exact number of changed slots is known.
        #pragma omp parallel for schedule(static) num_threads(nt) if(nt > 1)
        for (int t = 0; t < nt; ++t) {
            size_t write = cuts[t];
            for (size_t i = cuts[t], j; i < cuts[t+1]; i = j) {
                const auto key = id(updates[i]);
                const auto slot = updates[i].slot;
                j = i + 1;
                while (j < cuts[t+1] && id(updates[j]) == key) ++j;
                uint64_t value;
                if (updates[i].root) {
                    const auto prev = roots_->load_entry(slot);
                    if (j > i+1) std::sort(updates.begin()+i, updates.begin()+j, earlier);
                    for (size_t k = i; k < j; ++k)
                        roots_->record_tag_exclusive(slot, updates[k].value);
                    value = roots_->load_entry(slot);
                    if (value == prev) continue;
                } else {
                    value = std::max_element(updates.begin()+i, updates.begin()+j, earlier)->value;
                    if (value == pairs_->load_entry(slot)) continue;
                    pairs_->store_entry(slot, value);
                }
                updates[write++] = {key, value, 0, 0, 0};
            }
            offsets[t+1] = write - cuts[t];
        }
        for (int t = 0; t < nt; ++t) offsets[t+1] += offsets[t];
        std::vector<Delta> changes(offsets.back());
        #pragma omp parallel for schedule(static) num_threads(nt) if(nt > 1)
        for (int t = 0; t < nt; ++t) {
            for (size_t i = offsets[t]; i < offsets[t+1]; ++i) {
                const auto& u = updates[cuts[t] + (i-offsets[t])];
                changes[i] = {u.key, u.value};
            }
        }
        return changes;
    }

    void publish(const MpiGrid& grid, const std::vector<Delta>& changes, int threads) {
        if (grid.size() == 1) return;
        const uint64_t local = changes.size();
        std::vector<uint64_t> sizes(grid.size());
        {
            auto call = grid.metrics().mpi(grid.size());
            MPI_Allgather(&local, 1, MPI_UINT64_T, sizes.data(), 1, MPI_UINT64_T, grid.comm());
        }
        const auto peak = *std::max_element(sizes.begin(), sizes.end());
        if (!peak) return;
        // Use bounded byte counts and displacements even with skewed owners.
        const uint64_t step = std::max(1, (1 << 20) / grid.size());
        std::vector<int> counts(grid.size()), displs(grid.size());
        std::vector<Delta> batch;
        for (uint64_t start = 0; start < peak; start += step) {
            size_t total = 0;
            for (int r = 0; r < grid.size(); ++r) {
                const auto n = sizes[r] > start ? std::min(sizes[r]-start, step) : 0;
                counts[r] = static_cast<int>(n * sizeof(Delta));
                displs[r] = static_cast<int>(total * sizeof(Delta));
                total += n;
            }
            batch.resize(total);
            const auto mine = counts[grid.rank()];
            grid.metrics().add_bytes(uint64_t(mine) * (grid.size()-1), total * sizeof(Delta) - mine);
            {
                auto call = grid.metrics().mpi();
                MPI_Allgatherv(mine ? changes.data()+start : nullptr, mine, MPI_BYTE,
                               batch.data(), counts.data(), displs.data(), MPI_BYTE, grid.comm());
            }
            const size_t own = displs[grid.rank()] / sizeof(Delta);
            const size_t skip = mine / sizeof(Delta);
            #pragma omp parallel for schedule(static) num_threads(threads) if(total-skip >= 16384)
            for (size_t i = 0; i < total-skip; ++i) {
                const auto& change = batch[i < own ? i : i+skip];
                const auto slot = static_cast<uint32_t>(change.id);
                if (change.id >> 32) roots_->store_entry(slot, change.value);
                else pairs_->store_entry(slot, change.value);
            }
        }
    }

public:
    NegativePairCache* pairs() const noexcept { return pairs_; }
    RootPairNegCache* roots() const noexcept { return roots_; }

    void reset() {
        pairs_ = nullptr;
        roots_ = nullptr;
        local_pairs_.reset();
        local_roots_.reset();
    }

    // All ranks enter the first prepare of each pass together. Rank zero's
    // actual caches stay current for subsequent stages and local fallback.
    void prepare(const MpiGrid& grid, NegativePairCache* neg, RootPairNegCache* roots) {
        if (pairs_) return;
        int bits[] = {neg ? int(neg->log2_slots()) : -1, roots ? int(roots->log2_slots()) : -1};
        {
            auto call = grid.metrics().mpi();
            MPI_Bcast(bits, 2, MPI_INT, 0, grid.comm());
        }
        if (bits[0] < 0 || bits[0] > 32 || bits[1] > 32)
            throw CollectiveValidationError("Invalid wave cache dimensions");
        if (grid.rank()) {
            local_pairs_ = std::make_unique<NegativePairCache>(bits[0]);
            if (bits[1] >= 0) local_roots_ = std::make_unique<RootPairNegCache>(bits[1]);
            neg = local_pairs_.get();
            roots = local_roots_.get();
        }
        pairs_ = neg;
        roots_ = roots;
        seed(grid, pairs_);
        seed(grid, roots_);
    }

    // Consumes the local vector. Empty senders still own and publish slots.
    void commit(const MpiGrid& grid, std::vector<WaveCacheUpdate>& updates, int threads) {
        if (!roots_) {
            updates.erase(std::remove_if(updates.begin(), updates.end(),
                [](const Update& u) { return u.root != 0; }), updates.end());
        }
        route(grid, updates, threads);
        auto changes = replay(updates, threads);
        std::vector<Update>().swap(updates);
        publish(grid, changes, threads);
    }
};

}  // namespace yclust::mpi

#endif  // YCLUST_HAS_MPI
