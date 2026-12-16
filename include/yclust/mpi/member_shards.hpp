#pragma once

#ifdef YCLUST_HAS_MPI

#include "yclust/mpi/basin_schedule.hpp"
#include "yclust/mpi/parent_shards.hpp"
#include "ips2ra.hpp"

#include <algorithm>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <type_traits>
#include <vector>

namespace yclust::mpi {

// Route only non-self links to the owner of the flattened root. Each
// owner constructs and schedules its own non-singletons.
template<class IdT>
class MemberShards {
    using Pair = RootMemberPairT<IdT>;
    struct WeightedPair { IdT root_id, seq_id; uint32_t residues; };
    const MpiGrid& grid_;
    bool by_residues_ = false;
    std::vector<Pair> children_;
    std::vector<WeightedPair> weighted_children_;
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
                       int threads, bool local_active = false,
                       const std::vector<uint32_t>* lengths = nullptr) {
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
        // Component priorities hold pass-local sequence lengths, including
        // in later cascades whose pass and input ordinals differ. Only send
        // this extra column when residue scheduling was requested.
        by_residues_ = lengths != nullptr;
        std::vector<ResidueCost> costs;
        jobs_.clear();
        const auto collect = [&](auto& children) {
            using Row = typename std::decay_t<decltype(children)>::value_type;
            constexpr bool weighted = std::is_same_v<Row, WeightedPair>;
            bool invalid = false;
            const auto length = [&](size_t i) {
                // A no-edge pass may never initialize its priority table.
                if (lengths->size() == n) return (*lengths)[i];
                invalid = true;
                return uint32_t{0};
            };
            {
                std::vector<Row> outgoing;
                for (size_t i = 0; i < n; ++i) {
                    if (p[i] == first+i) continue;
                    if constexpr (weighted) outgoing.push_back({p[i], ordinal(i), length(i)});
                    else outgoing.push_back({p[i], ordinal(i)});
                }
                grid_.route_2d_pods(outgoing.data(), outgoing.size(),
                    [&](const Row& x) { return parents.owner_of(x.root_id); }, children, threads);
            }
            if (children.size() > 1)
                ips2ra::parallel::sort(children.begin(), children.end(),
                                       [](const Row& x) { return x.root_id; }, threads);

            size_t cursor = 0;
            for (size_t i = 0; i < n; ++i) {
                if (p[i] != first+i) continue;
                const size_t start = cursor;
                uint64_t residues = 0;
                while (cursor < children.size() && children[cursor].root_id == first+i) {
                    if constexpr (weighted) residues += children[cursor].residues;
                    ++cursor;
                }
                if (cursor == start) continue;
                const size_t count = cursor-start+1;
                invalid |= count > std::numeric_limits<uint32_t>::max();
                if constexpr (weighted) costs.push_back({residues + length(i), jobs_.size()});
                // Preserve the root ordinal before the parent and active-ID
                // shards are released.
                jobs_.push_back({start, static_cast<uint32_t>(count)});
                children[start].root_id = ordinal(i);
            }
            if (grid_.allreduce_max_u64(invalid || cursor != children.size()))
                throw std::logic_error("Invalid lengths or oversized flattened MPI basin");
        };
        if (by_residues_) collect(weighted_children_);
        else collect(children_);

        auto scheduling = grid_.metrics().scope(MetricStage::BasinSchedule);
        scheduling.add_work(jobs_.size());
        return schedule_basins(grid_, jobs_, by_residues_ ? &costs : nullptr);
    }

    // Preserve the CPU's largest-first order within each worker's queue.
    // Explicit destination positions make arrival order irrelevant.
    void distribute(std::vector<RangeSpan>& spans, std::vector<IdT>& ids, int threads) {
        struct Item { IdT id, dst; uint32_t length; int owner; };
        std::vector<Item> incoming;
        {
            std::vector<Item> outgoing;
            const auto pack = [&](auto& children) {
                outgoing.reserve(children.size()+jobs_.size());
                for (const auto& job : jobs_) {
                    const auto* block = children.data()+job.start;
                    outgoing.push_back({block->root_id, static_cast<IdT>(job.dst), job.length, job.owner});
                    for (uint32_t k = 1; k < job.length; ++k)
                        outgoing.push_back({block[k-1].seq_id, static_cast<IdT>(job.dst+k), 0, job.owner});
                }
                std::decay_t<decltype(children)>().swap(children);
            };
            if (by_residues_) pack(weighted_children_);
            else pack(children_);
            std::vector<BasinJob>().swap(jobs_);
            grid_.route_2d_pods(outgoing.data(), outgoing.size(),
                                [](const Item& x) { return x.owner; }, incoming, threads);
        }
        ids.resize(incoming.size());
        spans.clear();
        for (const auto& x : incoming) {
            ids[x.dst] = x.id;
            if (x.length) spans.push_back({x.dst, x.length});
        }
        // Weighted placement writes contiguous members in root order.
        // The refinement tiers consume spans by cardinality, indexing each
        // one by its independent offset. Break ties by the original root.
        if (by_residues_)
            std::sort(spans.begin(), spans.end(), [](const auto& a, const auto& b) {
                return a.length != b.length ? a.length > b.length : a.offset < b.offset;
            });
        else if (spans.size() > 1)
            ips2ra::parallel::sort(spans.begin(), spans.end(),
                                   [](const RangeSpan& x) { return x.offset; }, threads);
    }
};

}  // namespace yclust::mpi

#endif  // YCLUST_HAS_MPI
