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

    Slot next(uint32_t length) {
        std::pop_heap(heap_.begin(), heap_.end(), std::greater<Slot>{});
        const auto result = heap_.back();
        heap_.back().first += length;
        std::push_heap(heap_.begin(), heap_.end(), std::greater<Slot>{});
        return result;
    }

    void skip(uint32_t length, uint64_t copies) {
        if (copies <= 4 * heap_.size()) {
            for (uint64_t i = 0; i < copies; ++i) next(length);
            return;
        }
        // The sequence of popped slots is the sorted merge of
        // (load[r] + k*length, r), k >= 0. Find the last selected load,
        // then take exactly the ties needed there in increasing rank order.
        // All products are bounded by the member count in this pass.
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

// Parent ranges are contiguous, so equal sizes appear by owner rank then
// local root position. Only length frequencies and prefix counts cross
// ranks. O(sqrt(M)) words per rank suffice for M non-singleton members.
inline BasinSummary schedule_basins(const MpiGrid& grid, std::vector<BasinJob>& jobs) {
    uint64_t members = 0;
    for (const auto& job : jobs) members += job.length;
    const auto total = grid.allreduce_sum_u64(members);
    if (!total) return {};
    const size_t cutoff = 1 + static_cast<size_t>(std::sqrt(static_cast<double>(total)));

    std::sort(jobs.begin(), jobs.end(), [](const auto& a, const auto& b) {
        return a.length != b.length ? a.length > b.length : a.start < b.start;
    });
    // At most M/(cutoff+1) lengths lie above the dense histogram. Gather
    // only the distinct sizes present on each shard in this sparse tail.
    std::vector<uint32_t> tail;
    for (const auto& job : jobs) {
        if (job.length <= cutoff) break;
        if (tail.empty() || tail.back() != job.length) tail.push_back(job.length);
    }
    const auto n = grid.allreduce_sum_u64(tail.size());
    const auto max_count = static_cast<uint64_t>(std::numeric_limits<int>::max());
    if (cutoff + 1 + n > max_count)
        throw CollectiveValidationError("Basin size distribution exceeds MPI count range");
    std::vector<uint32_t> sizes(n);
    if (n) {
        const int nt = static_cast<int>(tail.size());
        std::vector<int> lengths(grid.size()), offsets(grid.size());
        auto call = grid.metrics().mpi();
        MPI_Allgather(&nt, 1, MPI_INT, lengths.data(), 1, MPI_INT, grid.comm());
        std::exclusive_scan(lengths.begin(), lengths.end(), offsets.begin(), 0);
        MPI_Allgatherv(tail.data(), nt, MPI_UINT32_T, sizes.data(), lengths.data(),
                       offsets.data(), MPI_UINT32_T, grid.comm());
    }
    std::sort(sizes.begin(), sizes.end());
    sizes.erase(std::unique(sizes.begin(), sizes.end()), sizes.end());
    const size_t bins = cutoff + 1 + sizes.size();
    std::vector<uint64_t> local(bins), counts(bins), preceding(bins);
    for (const auto& job : jobs) {
        if (job.length <= cutoff) ++local[job.length];
        else ++local[cutoff + 1 + (std::lower_bound(sizes.begin(), sizes.end(), job.length) - sizes.begin())];
    }
    grid.allreduce_sum_u64_array(local.data(), counts.data(), bins);
    {
        auto call = grid.metrics().mpi();
        MPI_Exscan(local.data(), preceding.data(), static_cast<int>(bins), MPI_UINT64_T, MPI_SUM, grid.comm());
    }
    if (grid.rank() == 0) std::fill(preceding.begin(), preceding.end(), 0);

    const auto length = [&](size_t i) {
        return i <= cutoff ? static_cast<uint32_t>(i) : sizes[i - cutoff - 1];
    };
    BasinSummary summary;
    BasinQueue queue(grid.size());
    size_t cursor = 0;
    for (size_t i = bins; i-- > 2;) {
        if (!counts[i]) continue;
        const auto len = length(i);
        summary.add(len, counts[i]);
        if (!local[i]) {
            queue.skip(len, counts[i]);
            continue;
        }
        queue.skip(len, preceding[i]);
        for (uint64_t j = 0; j < local[i]; ++j) {
            const auto [offset, rank] = queue.next(len);
            auto& job = jobs[cursor++];
            job.owner = rank;
            job.dst = offset;
        }
        queue.skip(len, counts[i] - preceding[i] - local[i]);
    }
    std::partial_sum(counts.begin(), counts.end(), counts.begin());
    summary.quantiles([&](uint64_t k) {
        return length(std::upper_bound(counts.begin(), counts.end(), k) - counts.begin());
    });
    return summary;
}

} // namespace yclust::mpi
#endif // YCLUST_HAS_MPI
