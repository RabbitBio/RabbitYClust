#pragma once

#ifdef YCLUST_HAS_MPI

#include "yclust/engine/mega_hub.hpp"
#include "yclust/mpi/dist_store.hpp"

#include <algorithm>
#include <cstdint>
#include <iterator>
#include <vector>

namespace yclust::mpi::mega_hub_detail {

// Both the initial assignments and the sparse list of departing members
// contain original input ordinals. Count each occurrence on its input owner.
template<class IdT>
std::vector<uint32_t> count_by_owner(const MpiGrid& grid, const DistSeqStore& input,
                                     const std::vector<IdT>& ids, int threads) {
    const auto& offsets = input.shard_offsets();
    const auto first = input.global_id_offset(), end = first + input.local_num_sequences();
    const auto owner = [&](IdT id) {
        return int(std::upper_bound(offsets.begin(), offsets.end(), id) - offsets.begin() - 1);
    };
    std::vector<uint32_t> counts(input.local_num_sequences());
    bool overflow = false;
    const auto increment = [&](IdT id) {
        auto& n = counts[id - first];
        if (n == UINT32_MAX) overflow = true;
        else ++n;
    };

    // Even if all members have the same remote representative, at most
    // 2^23 ordinals arrive in one exchange. Empty owners still participate.
    const size_t batch = std::clamp<size_t>((1u << 23) / grid.size(), 1, 1u << 20);
    std::vector<IdT> remote, received;
    remote.reserve(std::min(batch, ids.size()));
    size_t i = 0;
    for (;;) {
        bool invalid = false;
        remote.clear();
        while (i < ids.size() && remote.size() < batch) {
            const auto id = ids[i++];
            if (id >= input.global_num_sequences()) { invalid = true; break; }
            if (id >= first && id < end) increment(id);
            else remote.push_back(id);
        }
        const auto state = grid.allreduce_max_u64(invalid ? 3 : overflow ? 2 : !remote.empty());
        if (state == 3) throw CollectiveValidationError("Mega-hub representative outside input");
        if (state == 2) throw CollectiveValidationError("Mega-hub membership exceeds uint32_t");
        if (!state) break;
        grid.route_2d_pods(remote.data(), remote.size(), owner, received, threads);
        for (const auto id : received) increment(id);
    }
    return counts;
}

template<class IdT>
std::vector<MegaHubInfo<IdT>> top_hubs(const MpiGrid& grid, const DistSeqStore& input,
                                       const std::vector<IdT>& direct,
                                       const std::vector<uint32_t>& counts, bool singletons_only) {
    using Hub = MegaHubInfo<IdT>;
    if (grid.allreduce_max_u64(direct.size() != input.local_num_sequences() || counts.size() != direct.size()))
        throw CollectiveValidationError("Mega-hub counts do not match the local input shard");
    const auto better = [](const Hub& a, const Hub& b) {
        return a.sz != b.sz ? a.sz > b.sz : a.rep_id < b.rep_id;
    };
    // Keep the worst retained candidate at the heap root. Apply the CPU's
    // saturation before ranking so ties across shards use the same ordinals.
    const auto first = input.global_id_offset();
    std::vector<Hub> best;
    best.reserve(kMaxMegaHubs);
    for (size_t i = 0; i < direct.size(); ++i) {
        if (direct[i] != first + i || counts[i] < kMinMegaHubSize) continue;
        const auto size = singletons_only ? std::min<uint32_t>(counts[i], UINT16_MAX) : counts[i];
        const Hub hub{direct[i], size, 0};
        if (best.size() == kMaxMegaHubs) {
            if (!better(hub, best.front())) continue;
            std::pop_heap(best.begin(), best.end(), better);
            best.pop_back();
        }
        best.push_back(hub);
        std::push_heap(best.begin(), best.end(), better);
    }
    std::sort_heap(best.begin(), best.end(), better);

    // Top K of a union depends only on the top K of each child. A tree
    // keeps coordinator memory independent of rank count, including odd P.
    constexpr int tag = 3120;
    const int rank = grid.rank();
    std::vector<Hub> incoming, merged;
    for (int stride = 1; stride < grid.size(); stride *= 2) {
        if (rank & stride) {
            const int bytes = static_cast<int>(best.size() * sizeof(Hub));
            auto call = grid.metrics().mpi();
            MPI_Send(best.data(), bytes, MPI_BYTE, rank - stride, tag, grid.comm());
            grid.metrics().add_bytes(bytes, 0);
            break;
        }
        if (rank + stride >= grid.size()) continue;
        incoming.resize(kMaxMegaHubs);
        int bytes = 0;
        {
            auto call = grid.metrics().mpi();
            MPI_Status status;
            MPI_Recv(incoming.data(), static_cast<int>(incoming.size() * sizeof(Hub)), MPI_BYTE,
                     rank + stride, tag, grid.comm(), &status);
            MPI_Get_count(&status, MPI_BYTE, &bytes);
            grid.metrics().add_bytes(0, bytes);
        }
        incoming.resize(bytes / sizeof(Hub));
        merged.clear();
        merged.reserve(best.size() + incoming.size());
        std::merge(best.begin(), best.end(), incoming.begin(), incoming.end(),
                   std::back_inserter(merged), better);
        merged.resize(std::min(kMaxMegaHubs, merged.size()));
        best.swap(merged);
    }
    int count = static_cast<int>(best.size());
    {
        auto call = grid.metrics().mpi();
        MPI_Bcast(&count, 1, MPI_INT, 0, grid.comm());
        best.resize(count);
        MPI_Bcast(best.data(), static_cast<int>(count * sizeof(Hub)), MPI_BYTE, 0, grid.comm());
    }
    return best;
}

} // namespace yclust::mpi::mega_hub_detail

#endif
