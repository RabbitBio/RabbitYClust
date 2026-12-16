#pragma once

#ifdef YCLUST_HAS_MPI

#include "yclust/engine/basin_executor.hpp"
#include "yclust/mpi/mpi_grid.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <functional>
#include <limits>
#include <numeric>
#include <utility>
#include <vector>

namespace yclust::mpi {

// Longest processing time first. An owner advances through the other
// owners' equal-sized jobs without materializing their assignments.
class BasinQueue {
    using Slot = std::pair<uint64_t, int>;
    std::vector<Slot> heap_;
    std::vector<uint64_t> loads_;

public:
    explicit BasinQueue(int ranks) : loads_(ranks) {
        for (int r = 0; r < ranks; ++r) heap_.emplace_back(0, r);
    }

    Slot next(uint64_t length) {
        std::pop_heap(heap_.begin(), heap_.end(), std::greater<Slot>{});
        const auto result = heap_.back();
        heap_.back().first += length;
        std::push_heap(heap_.begin(), heap_.end(), std::greater<Slot>{});
        return result;
    }

    void skip(uint64_t length, uint64_t copies) {
        if (!length) return;  // Zero-cost jobs leave the same rank on top.
        if (copies <= 4 * heap_.size()) {
            for (uint64_t i = 0; i < copies; ++i) next(length);
            return;
        }
        // The sequence of popped slots is the sorted merge of
        // (load[r] + k*length, r), k >= 0. Find the last selected load,
        // then take exactly the ties needed there in increasing rank order.
        // All products are bounded by the total cost in this pass.
        for (const auto& slot : heap_) loads_[slot.second] = slot.first;
        uint64_t lo = heap_.front().first;
        uint64_t hi = lo + (copies - 1) * length;
        while (lo < hi) {
            const uint64_t mid = lo + (hi - lo) / 2;
            uint64_t count = 0;
            for (auto x : loads_) {
                if (x <= mid) count += 1 + (mid - x) / length;
                if (count >= copies) break;
            }
            if (count >= copies) hi = mid;
            else lo = mid + 1;
        }
        for (auto& x : loads_) {
            if (x >= lo) continue;
            const uint64_t before = 1 + (lo - 1 - x) / length;
            x += before * length;
            copies -= before;
        }
        for (size_t r = 0; r < loads_.size(); ++r) {
            if (copies && loads_[r] == lo) {
                loads_[r] += length;
                --copies;
            }
            heap_[r] = {loads_[r], static_cast<int>(r)};
        }
        std::make_heap(heap_.begin(), heap_.end(), std::greater<Slot>{});
    }
};

// Descriptors stay on the flattened root's owner. start addresses the
// first child in that owner's sorted list. dst is a member offset at owner.
struct BasinJob {
    uint64_t start;
    uint32_t length;
    int owner = 0;
    uint64_t dst = 0;
};

// Parent ranges are contiguous, so ties are ordered by owner rank then
// local root position. A dense histogram through sqrt(total cost) and the
// sparse tail each use O(sqrt(total cost)) words, even for 64-bit weights.
class BasinHistogram {
    size_t cutoff_;
    std::vector<uint64_t> tail_, local_, counts_;

    uint64_t value(size_t i) const {
        return i <= cutoff_ ? i : tail_[i - cutoff_ - 1];
    }

public:
    template<class Weight>
    BasinHistogram(const MpiGrid& grid, size_t n, Weight weight) {
        uint64_t input[2]{n, 0}, totals[2];
        for (size_t i = 0; i < n; ++i) input[1] += weight(i);
        grid.allreduce_sum_u64_array(input, totals, 2);
        if (!totals[0]) return;
        cutoff_ = std::min<uint64_t>(totals[0], 1 + static_cast<uint64_t>(std::sqrt(double(totals[1]))));

        std::vector<uint64_t> sparse;
        for (size_t i = 0; i < n; ++i)
            if (weight(i) > cutoff_) sparse.push_back(weight(i));
        std::sort(sparse.begin(), sparse.end());
        sparse.erase(std::unique(sparse.begin(), sparse.end()), sparse.end());
        const auto size = grid.allreduce_sum_u64(sparse.size());
        if (cutoff_ + 1 + size > static_cast<uint64_t>(std::numeric_limits<int>::max()))
            throw CollectiveValidationError("Basin cost distribution exceeds MPI count range");
        if (size) {
            tail_.resize(size);
            const int nt = static_cast<int>(sparse.size());
            std::vector<int> lengths(grid.size()), offsets(grid.size());
            auto call = grid.metrics().mpi();
            MPI_Allgather(&nt, 1, MPI_INT, lengths.data(), 1, MPI_INT, grid.comm());
            std::exclusive_scan(lengths.begin(), lengths.end(), offsets.begin(), 0);
            MPI_Allgatherv(sparse.data(), nt, MPI_UINT64_T, tail_.data(), lengths.data(),
                           offsets.data(), MPI_UINT64_T, grid.comm());
        }
        std::sort(tail_.begin(), tail_.end());
        tail_.erase(std::unique(tail_.begin(), tail_.end()), tail_.end());
        local_.resize(cutoff_ + 1 + tail_.size());
        counts_.resize(local_.size());
        for (size_t i = 0; i < n; ++i) {
            const auto w = weight(i);
            if (w <= cutoff_) ++local_[w];
            else ++local_[cutoff_ + 1 + (std::lower_bound(tail_.begin(), tail_.end(), w) - tail_.begin())];
        }
        grid.allreduce_sum_u64_array(local_.data(), counts_.data(), counts_.size());
    }

    // The callback gets the local position in descending cost order.
    template<class Assign>
    void place(const MpiGrid& grid, Assign assign) const {
        if (counts_.empty()) return;
        std::vector<uint64_t> preceding(counts_.size());
        {
            auto call = grid.metrics().mpi();
            MPI_Exscan(local_.data(), preceding.data(), static_cast<int>(counts_.size()),
                       MPI_UINT64_T, MPI_SUM, grid.comm());
        }
        if (!grid.rank()) std::fill(preceding.begin(), preceding.end(), 0);

        BasinQueue queue(grid.size());
        size_t cursor = 0;
        for (size_t i = counts_.size(); i-- > 0;) {
            if (!counts_[i]) continue;
            const auto cost = value(i);
            if (!local_[i]) {
                queue.skip(cost, counts_[i]);
                continue;
            }
            queue.skip(cost, preceding[i]);
            for (uint64_t j = 0; j < local_[i]; ++j) assign(cursor++, queue.next(cost));
            queue.skip(cost, counts_[i] - preceding[i] - local_[i]);
        }
    }

    // Only called on the member-count histogram. Quantiles consume counts_.
    BasinSummary summarize() && {
        BasinSummary summary;
        for (size_t i = counts_.size(); i-- > 2;)
            if (counts_[i]) summary.add(static_cast<uint32_t>(value(i)), counts_[i]);
        std::partial_sum(counts_.begin(), counts_.end(), counts_.begin());
        summary.quantiles([&](uint64_t k) {
            return static_cast<uint32_t>(value(std::upper_bound(counts_.begin(), counts_.end(), k) - counts_.begin()));
        });
        return summary;
    }
};

// The optional order vector keeps the unweighted descriptor layout intact.
struct ResidueCost {
    uint64_t residues;
    size_t job;
};

inline BasinSummary schedule_basins(const MpiGrid& grid, std::vector<BasinJob>& jobs,
                                    std::vector<ResidueCost>* order = nullptr) {
    BasinSummary summary;
    {
        BasinHistogram sizes(grid, jobs.size(), [&](size_t i) { return jobs[i].length; });
        if (!order) {
            std::sort(jobs.begin(), jobs.end(), [](const auto& a, const auto& b) {
                return a.length != b.length ? a.length > b.length : a.start < b.start;
            });
            sizes.place(grid, [&](size_t i, auto slot) {
                jobs[i].owner = slot.second;
                jobs[i].dst = slot.first;
            });
        }
        summary = std::move(sizes).summarize();
    }
    if (!order || !summary.count) return summary;

    // Keep jobs in original root order. The queue's load is now measured
    // in residues, so it cannot serve as the destination member offset.
    BasinHistogram weights(grid, order->size(), [&](size_t i) { return (*order)[i].residues; });
    std::sort(order->begin(), order->end(), [](const auto& a, const auto& b) {
        return a.residues != b.residues ? a.residues > b.residues : a.job < b.job;
    });
    weights.place(grid, [&](size_t i, auto slot) {
        jobs[(*order)[i].job].owner = slot.second;
    });

    // Root-ordered placement makes member offsets deterministic tie keys
    // when each worker restores the CPU's member-count tier order.
    std::vector<uint64_t> sent(grid.size()), next(grid.size());
    for (const auto& j : jobs) sent[j.owner] += j.length;
    {
        auto call = grid.metrics().mpi();
        MPI_Exscan(sent.data(), next.data(), grid.size(), MPI_UINT64_T, MPI_SUM, grid.comm());
    }
    if (!grid.rank()) std::fill(next.begin(), next.end(), 0);
    for (auto& j : jobs) {
        j.dst = next[j.owner];
        next[j.owner] += j.length;
    }
    return summary;
}

} // namespace yclust::mpi
#endif // YCLUST_HAS_MPI
