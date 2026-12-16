#pragma once

#ifdef YCLUST_HAS_MPI

#include "yclust/engine/basin_executor.hpp"
#include "yclust/mpi/parent_shards.hpp"
#include "ips2ra.hpp"

#include <algorithm>
#include <cstdint>
#include <functional>
#include <limits>
#include <queue>
#include <stdexcept>
#include <vector>

namespace yclust::mpi {

// Route only non-self links to the owner of the flattened root. The
// coordinator receives one descriptor per non-singleton, never all N pairs.
template<class IdT>
class MemberShards {
    using Pair = RootMemberPairT<IdT>;
    const MpiGrid& grid_;
    std::vector<Pair> children_;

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

    void group(const ParentShards<IdT>& parents, const std::vector<IdT>* active,
               std::vector<RangeSpan>* output, int threads, bool local_active = false) {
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

        // Keep the same logical offset as the CPU sort, including skipped
        // singleton roots. The offset breaks ties when scheduling equal sizes.
        size_t roots = 0;
        for (size_t i = 0; i < n; ++i) roots += p[i] == first+i;
        const auto prefix = grid_.exscan_sum_u64(roots + children_.size());
        std::vector<RangeSpan> local;
        size_t cursor = 0;
        uint64_t prior_roots = 0;
        bool overflow = false;
        for (size_t i = 0; i < n; ++i) {
            if (p[i] != first+i) continue;
            const size_t start = cursor;
            while (cursor < children_.size() && children_[cursor].root_id == first+i) ++cursor;
            if (cursor > start) {
                const size_t count = cursor-start+1;
                overflow |= count > std::numeric_limits<uint32_t>::max();
                // head_count and head_offset locate the owning shard and
                // the first child. Keep the actual root ID alongside it.
                local.push_back({prefix+prior_roots+start, static_cast<uint32_t>(count),
                                 static_cast<uint32_t>(rank), start});
                children_[start].root_id = ordinal(i);
            }
            ++prior_roots;
        }
        if (grid_.allreduce_max_u64(overflow || cursor != children_.size()))
            throw std::logic_error("Invalid or oversized flattened MPI basin");

        if (output) output->swap(local);
        for (int r = 1; r < grid_.size(); ++r) {
            if (rank && rank != r) continue;
            uint64_t count = local.size();
            if (rank) MPI_Send(&count, 1, MPI_UINT64_T, 0, 3600, grid_.comm());
            else MPI_Recv(&count, 1, MPI_UINT64_T, r, 3600, grid_.comm(), MPI_STATUS_IGNORE);
            if (!count) continue;
            if (!rank) output->resize(output->size()+count);
            transfer<RangeSpan>(local.data(), rank ? nullptr : output->data()+output->size()-count,
                                count, r, 0);
        }
    }

    // Preserve the CPU's largest-first order within each worker's queue.
    // Explicit destination positions make arrival order irrelevant.
    void distribute(const std::vector<RangeSpan>* schedule, std::vector<RangeSpan>& spans,
                    std::vector<IdT>& ids, int threads) {
        struct Job { uint64_t start, dst; uint32_t length; int owner; };
        struct Item { IdT id, dst; uint32_t length; int owner; };
        std::vector<Job> jobs;
        if (schedule) {
            using Load = std::pair<uint64_t, int>;
            std::priority_queue<Load, std::vector<Load>, std::greater<Load>> queue;
            std::vector<std::vector<Job>> plan(grid_.size());
            for (int r = 0; r < grid_.size(); ++r) queue.emplace(0, r);
            for (const auto& span : *schedule) {
                const auto [load, r] = queue.top();
                queue.pop();
                plan[span.head_count].push_back({span.head_offset, load, span.length, r});
                queue.emplace(load+span.length, r);
            }
            for (int r = 1; r < grid_.size(); ++r) {
                const uint64_t count = plan[r].size();
                MPI_Send(&count, 1, MPI_UINT64_T, r, 3601, grid_.comm());
                transfer<Job>(plan[r].data(), nullptr, count, 0, r);
            }
            jobs.swap(plan[0]);
        } else {
            uint64_t count = 0;
            MPI_Recv(&count, 1, MPI_UINT64_T, 0, 3601, grid_.comm(), MPI_STATUS_IGNORE);
            jobs.resize(count);
            transfer<Job>(nullptr, jobs.data(), count, 0, grid_.rank());
        }
        std::vector<Item> incoming;
        {
            std::vector<Item> outgoing;
            outgoing.reserve(children_.size()+jobs.size());
            for (const auto& job : jobs) {
                const auto* block = children_.data()+job.start;
                outgoing.push_back({block->root_id, static_cast<IdT>(job.dst), job.length, job.owner});
                for (uint32_t k = 1; k < job.length; ++k)
                    outgoing.push_back({block[k-1].seq_id, static_cast<IdT>(job.dst+k), 0, job.owner});
            }
            std::vector<Job>().swap(jobs);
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
