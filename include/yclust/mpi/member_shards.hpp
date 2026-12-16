#pragma once

#ifdef YCLUST_HAS_MPI

#include "yclust/mpi/basin_schedule.hpp"
#include "yclust/mpi/parent_shards.hpp"
#include "ips2ra.hpp"

#include <algorithm>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <vector>

namespace yclust::mpi {

// Route only non-self links to the owner of the flattened root. Each
// owner constructs and schedules its own non-singletons.
template<class IdT>
class MemberShards {
    using Pair = RootMemberPairT<IdT>;
    const MpiGrid& grid_;
    std::vector<Pair> children_;
    std::vector<BasinJob> jobs_;

    template<class T>
    void transfer(const T* src, T* dst, size_t n, int from, int to) const {
        static_assert(std::is_trivially_copyable_v<T>);
        if (!n) return;
        const bool sending = grid_.rank() == from;
        MpiGrid::sendrecv_bytes(grid_.comm(), sending ? to : MPI_PROC_NULL,
                                src, sending ? n*sizeof(T) : 0, sending ? MPI_PROC_NULL : from,
                                dst, sending ? 0 : n*sizeof(T));
    }

public:
    explicit MemberShards(const MpiGrid& grid) : grid_(grid) {}

    size_t job_count() const noexcept { return jobs_.size(); }

    BasinSummary group(const ParentShards<IdT>& parents, const std::vector<IdT>* active,
                       int threads, bool local_active = false) {
        const int rank = grid_.rank();
        const size_t n = parents.local_size();
        const uint64_t first = parents.begin_id(rank);
        const auto* p = parents.local_data();
        int subset = active != nullptr;
        MPI_Bcast(&subset, 1, MPI_INT, 0, grid_.comm());
        std::vector<IdT> slice;
        if (local_active) {
            // BucketShards has already converted from input to parent ranges.
            const bool invalid = bool(subset) != (active != nullptr) || (active && active->size() != n);
            if (grid_.allreduce_max_u64(invalid))
                throw CollectiveValidationError("Invalid active slice for basin grouping");
        } else if (subset) {
            if (rank) slice.resize(n);
            for (int r = 1; r < grid_.size(); ++r) {
                if (rank && rank != r) continue;
                const auto lo = parents.begin_id(r);
                transfer<IdT>(rank ? nullptr : active->data()+lo, slice.data(),
                              parents.begin_id(r+1)-lo, 0, r);
            }
        }
        const auto ordinal = [&](size_t i) -> IdT {
            if (!subset) return static_cast<IdT>(first+i);
            return rank && !local_active ? slice[i] : (*active)[i];
        };
        {
            std::vector<Pair> outgoing;
            for (size_t i = 0; i < n; ++i)
                if (p[i] != first+i) outgoing.push_back({p[i], ordinal(i)});
            grid_.route_2d_pods(outgoing.data(), outgoing.size(),
                [&](const Pair& x) { return parents.owner_of(x.root_id); }, children_, threads);
        }
        if (children_.size() > 1)
            ips2ra::parallel::sort(children_.begin(), children_.end(),
                                   [](const Pair& x) { return x.root_id; }, threads);

        jobs_.clear();
        size_t cursor = 0;
        bool overflow = false;
        for (size_t i = 0; i < n; ++i) {
            if (p[i] != first+i) continue;
            const size_t start = cursor;
            while (cursor < children_.size() && children_[cursor].root_id == first+i) ++cursor;
            if (cursor > start) {
                const size_t count = cursor-start+1;
                overflow |= count > std::numeric_limits<uint32_t>::max();
                // Save the original root ordinal alongside its first child
                // before the parent and active-ID shards are released.
                jobs_.push_back({start, static_cast<uint32_t>(count)});
                children_[start].root_id = ordinal(i);
            }
        }
        if (grid_.allreduce_max_u64(overflow || cursor != children_.size()))
            throw std::logic_error("Invalid or oversized flattened MPI basin");

        auto scheduling = grid_.metrics().scope(MetricStage::BasinSchedule);
        scheduling.add_work(jobs_.size());
        return schedule_basins(grid_, jobs_);
    }

    // Preserve the CPU's largest-first order within each worker's queue.
    // Explicit destination positions make arrival order irrelevant.
    void distribute(std::vector<RangeSpan>& spans, std::vector<IdT>& ids, int threads) {
        struct Item { IdT id, dst; uint32_t length; int owner; };
        std::vector<Item> incoming;
        {
            std::vector<Item> outgoing;
            outgoing.reserve(children_.size()+jobs_.size());
            for (const auto& job : jobs_) {
                const auto* block = children_.data()+job.start;
                outgoing.push_back({block->root_id, static_cast<IdT>(job.dst), job.length, job.owner});
                for (uint32_t k = 1; k < job.length; ++k)
                    outgoing.push_back({block[k-1].seq_id, static_cast<IdT>(job.dst+k), 0, job.owner});
            }
            std::vector<BasinJob>().swap(jobs_);
            std::vector<Pair>().swap(children_);
            grid_.route_2d_pods(outgoing.data(), outgoing.size(),
                                [](const Item& x) { return x.owner; }, incoming, threads);
        }
        ids.resize(incoming.size());
        spans.clear();
        for (const auto& x : incoming) {
            ids[x.dst] = x.id;
            if (x.length) spans.push_back({x.dst, x.length});
        }
        if (spans.size() > 1)
            ips2ra::parallel::sort(spans.begin(), spans.end(),
                                   [](const RangeSpan& x) { return x.offset; }, threads);
    }
};

}  // namespace yclust::mpi

#endif  // YCLUST_HAS_MPI
