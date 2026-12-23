#pragma once

#ifdef YCLUST_HAS_MPI

#include "yclust/cluster/greedy_clusterer.hpp"
#include "yclust/core/simd.hpp"
#include "yclust/mpi/ordinal_source.hpp"
#include "yclust/mpi/cascade_shards.hpp"
#include "ips2ra.hpp"

#include <algorithm>
#include <cstring>
#include <exception>
#include <optional>
#include <stdexcept>
#include <utility>
#include <vector>

namespace yclust::mpi {

// The input owner knows which members drifted. A hash of the old final
// representative assigns all its drifted siblings to one greedy invocation.
template<class IdT>
void rehome_boundary(const MpiGrid& grid, const SeqProvider& provider, const OrdinalSource& source,
                     CascadeShards<IdT>& cascade, const SimilarityProfile& profile,
                     std::vector<std::pair<IdT, IdT>>& drifted, int threads) {
    struct Record { IdT root, member; };
    const int ranks = grid.size();
    const auto owner = [ranks](const auto& pair) noexcept {
        return simd::murmur3_fmix64(pair.first, 0x9e3779b97f4a7c15ULL) % ranks;
    };
    if (drifted.size() > 1)
        ips2ra::parallel::sort(drifted.begin(), drifted.end(), owner, threads);

    std::vector<Record> groups;
    {
        // Split every source/destination stream proportionally, bounding
        // both relay and receiver scratch even for a single very hot root.
        std::vector<uint64_t> counts(ranks), cursor(ranks), bytes(ranks);
        for (const auto& x : drifted) ++counts[owner(x)];
        for (int r = 1; r < ranks; ++r) cursor[r] = cursor[r-1] + counts[r-1];
        const auto peak = cascade_detail::writeback_peak(grid, counts);
        if (!peak) return;  // Globally empty.
        const auto waves = cascade_detail::writeback_waves(peak, ranks);
        uint64_t local = 0;
        MPI_Reduce_scatter_block(counts.data(), &local, 1, MPI_UINT64_T, MPI_SUM, grid.comm());
        groups.resize(local);
        size_t filled = 0;
        std::vector<Record> send;
        std::vector<uint8_t> received;
        for (uint64_t w = 0; w < waves; ++w) {
            send.clear();
            for (int r = 0; r < ranks; ++r) {
                const auto n = counts[r] / waves + (w < counts[r] % waves);
                bytes[r] = n * sizeof(Record);
                for (uint64_t j = 0; j < n; ++j) {
                    const auto& x = drifted[cursor[r]++];
                    send.push_back({x.first, x.second});
                }
            }
            grid.route_2d_variable_bytes(bytes, reinterpret_cast<const uint8_t*>(send.data()), received, threads);
            const auto n = received.size() / sizeof(Record);
            if (received.size() % sizeof(Record) || n > local - filled)
                throw std::logic_error("Invalid boundary transfer");
            if (n) std::memcpy(groups.data()+filled, received.data(), received.size());
            filled += n;
        }
        if (filled != local) throw std::logic_error("Incomplete boundary transfer");
    }
    size_t first = 0;
    std::vector<std::pair<IdT, IdT>>().swap(drifted);
    if (groups.size() > 1)
        ips2ra::parallel::sort(groups.begin(), groups.end(), [](const Record& x) { return x.root; }, threads);

    // Keep a whole sibling group in a single prefetch batch. A group larger
    // than the cache is processed alone and excess reads use ordinary RMA.
    const auto rows = source.prefetch_rows();
    const size_t cap = rows ? std::min(rows, CascadeStore<IdT>::window) : CascadeStore<IdT>::window;
    struct Job { size_t base, offset, count; };
    std::vector<Job> jobs;
    std::vector<IdT> members;
    LocalGreedyClustererT<IdT> greedy(profile, provider);
    while (first < groups.size()) {
        jobs.clear();
        members.clear();
        while (first < groups.size() && members.size() < cap) {
            auto end = first + 1;
            while (end < groups.size() && groups[end].root == groups[first].root) ++end;
            const auto n = end - first;
            if (n == 1) {
                groups[first].root = groups[first].member;
            } else {
                if (!members.empty() && n > cap - members.size()) break;
                if (n > UINT32_MAX) throw std::length_error("Boundary group exceeds RangeSpan width");
                jobs.push_back({first, members.size(), n});
                for (auto j = first; j < end; ++j) members.push_back(groups[j].member);
            }
            first = end;
        }
        if (jobs.empty()) continue;
        source.prepare(members.data(), members.size());
        std::exception_ptr failure;
        #pragma omp parallel num_threads(threads) if(jobs.size() > 1)
        {
            std::optional<GreedyClusterWorkspaceT<IdT>> workspace;
            std::vector<std::pair<IdT, IdT>> assignments;
            #pragma omp for schedule(dynamic, 1)
            for (size_t i = 0; i < jobs.size(); ++i) {
                try {
                    const auto job = jobs[i];
                    auto* ids = members.data() + job.offset;
                    std::sort(ids, ids + job.count);
                    if (!workspace) workspace.emplace();
                    assignments.clear();
                    greedy.cluster_group(ids, job.count, *workspace, assignments);
                    if (assignments.size() != job.count)
                        throw std::logic_error("Incomplete boundary assignments");
                    // Overwrite the consumed group with (member, new representative).
                    for (size_t j = 0; j < job.count; ++j)
                        groups[job.base+j] = {assignments[j].first, assignments[j].second};
                } catch (...) {
                    #pragma omp critical(yclust_boundary_rehome_error)
                    { if (!failure) failure = std::current_exception(); }
                }
            }
        }
        if (failure) std::rethrow_exception(failure);
    }
    source.prepare(nullptr, 0);
    if (groups.size() > 1)
        ips2ra::parallel::sort(groups.begin(), groups.end(), [](const Record& x) { return x.root; }, threads);
    std::vector<IdT> ids(groups.size()), reps(groups.size());
    #pragma omp parallel for schedule(static) num_threads(threads) if(groups.size() >= 65536)
    for (size_t i = 0; i < groups.size(); ++i) {
        ids[i] = groups[i].root;
        reps[i] = groups[i].member;
    }
    std::vector<Record>().swap(groups);
    cascade.collect(ids, reps);
}

} // namespace yclust::mpi

#endif
