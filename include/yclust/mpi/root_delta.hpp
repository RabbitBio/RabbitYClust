#pragma once

#ifdef YCLUST_HAS_MPI

#include "yclust/mpi/checked_io.hpp"

#include <algorithm>
#include <cstdint>
#include <limits>
#include <numeric>
#include <vector>

namespace yclust::mpi {

// A round begins with a flat forest. Only then-roots can acquire a new
// parent, and a root can lose that status only once per pass. Collect those
// changes across all windows, including windows separated by a shortcut.
template<class IdT>
class RootDelta {
    struct Change { IdT root, target; };
    static_assert(sizeof(Change) == 2 * sizeof(IdT));
    uint64_t budget_ = 0, local_count_ = 0;
    int threads_ = 1;
    std::vector<IdT> offsets_;

    // Map every changed root to its final surviving root before applying
    // it to the shard. A member may still point to a root lost many windows
    // ago, even if the member did not occur in any edge this round.
    void apply(const MpiGrid& grid, std::vector<Change>& changes,
               uint64_t first, std::vector<IdT>& parents) const {
        const size_t n = changes.size();
        std::vector<uint32_t> slots;
        std::vector<IdT> next;
        checked_io(grid.comm(), [&] {
            slots.assign(2 * n, UINT32_MAX);
            next.resize(n);
        });
        auto home = [&](IdT key) {
            const uint64_t hash = uint64_t(key) * 0x9e3779b97f4a7c15ULL;
            return static_cast<size_t>((__uint128_t(hash) * slots.size()) >> 64);
        };
        // Only slot claims race. The byte cap also bounds indices below
        // UINT32_MAX. Keys are unique by the single-writer hook rule.
        #pragma omp parallel for schedule(static) num_threads(threads_) if(n >= 16384)
        for (size_t i = 0; i < n; ++i) {
            size_t j = home(changes[i].root);
            for (;;) {
                uint32_t empty = UINT32_MAX;
                if (__atomic_compare_exchange_n(&slots[j], &empty, static_cast<uint32_t>(i),
                                                false, __ATOMIC_RELAXED, __ATOMIC_RELAXED)) break;
                if (++j == slots.size()) j = 0;
            }
        }
        auto lookup = [&](IdT key) {
            size_t j = home(key);
            while (slots[j] != UINT32_MAX) {
                const auto& c = changes[slots[j]];
                if (c.root == key) return c.target;
                if (++j == slots.size()) j = 0;
            }
            return key;
        };
        // Hook priority is strictly monotone. Double the distance traversed
        // per iteration using an immutable snapshot of all targets.
        for (;;) {
            int moved = 0;
            #pragma omp parallel for schedule(static) num_threads(threads_) if(n >= 16384) reduction(|:moved)
            for (size_t i = 0; i < n; ++i) {
                next[i] = lookup(changes[i].target);
                moved |= next[i] != changes[i].target;
            }
            if (!moved) break;
            #pragma omp parallel for schedule(static) num_threads(threads_) if(n >= 16384)
            for (size_t i = 0; i < n; ++i) changes[i].target = next[i];
        }
        #pragma omp parallel for schedule(static) num_threads(threads_) if(parents.size() >= 16384)
        for (size_t i = 0; i < parents.size(); ++i)
            if (parents[i] != first + i) parents[i] = lookup(parents[i]);
    }

public:
    void enable(uint64_t bytes, int threads) noexcept {
        budget_ = std::min<uint64_t>(bytes, std::numeric_limits<int>::max());
        threads_ = std::max(1, threads);
    }
    bool enabled() const noexcept { return budget_ != 0; }
    void clear() noexcept {
        local_count_ = 0;
        offsets_.clear();
    }
    void release() noexcept {
        clear();
        std::vector<IdT>().swap(offsets_);
    }
    void record(IdT local_offset) {
        if (local_count_++ < budget_ / sizeof(Change)) offsets_.push_back(local_offset);
    }

    // All ranks choose the same path, even ranks without local changes.
    // Read the current parent only at round close, after competing proposals
    // and shortcuts have been processed. An over-budget round sends no IDs.
    bool try_apply(const MpiGrid& grid, uint64_t first, std::vector<IdT>& parents,
                   uint64_t& changed) const {
        std::vector<uint64_t> sizes;
        checked_io(grid.comm(), [&] { sizes.resize(grid.size()); });
        {
            auto call = grid.metrics().mpi();
            MPI_Allgather(&local_count_, 1, MPI_UINT64_T, sizes.data(), 1, MPI_UINT64_T, grid.comm());
        }
        changed = std::accumulate(sizes.begin(), sizes.end(), uint64_t(0));
        if (!changed) return true;
        if (changed > budget_ / sizeof(Change)) return false;
        std::vector<int> counts, displs;
        std::vector<Change> changes;
        checked_io(grid.comm(), [&] {
            counts.resize(grid.size());
            displs.resize(grid.size());
            changes.resize(changed);
        });
        for (int r = 0; r < grid.size(); ++r) counts[r] = static_cast<int>(sizes[r] * sizeof(Change));
        std::exclusive_scan(counts.begin(), counts.end(), displs.begin(), 0);
        auto* mine = changes.data() + displs[grid.rank()] / sizeof(Change);
        #pragma omp parallel for schedule(static) num_threads(threads_) if(local_count_ >= 16384)
        for (size_t i = 0; i < local_count_; ++i) {
            const IdT k = offsets_[i];
            mine[i] = {static_cast<IdT>(first + k), parents[k]};
        }
        grid.metrics().add_bytes(local_count_ * sizeof(Change) * (grid.size() - 1),
                                 (changed - local_count_) * sizeof(Change));
        {
            auto call = grid.metrics().mpi();
            MPI_Allgatherv(MPI_IN_PLACE, 0, MPI_BYTE, changes.data(), counts.data(), displs.data(),
                           MPI_BYTE, grid.comm());
        }
        apply(grid, changes, first, parents);
        return true;
    }
};

}  // namespace yclust::mpi
#endif
