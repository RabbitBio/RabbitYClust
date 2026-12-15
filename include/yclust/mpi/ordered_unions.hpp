#pragma once

#ifdef YCLUST_HAS_MPI

#include "yclust/cluster/union_find.hpp"
#include "yclust/engine/basin_executor.hpp"
#include "yclust/mpi/mpi_grid.hpp"
#include "ips2ra.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <stdexcept>
#include <vector>

namespace yclust::mpi {

// Direct addressing makes a short ancestor walk cheaper than building a
// hash table. Sort once to number the endpoints and every intermediate parent
// in increasing ID order. Deep paths fall back to the bounded serial walk.
template<class IdT>
bool stage_shared_window(const IdT* shared, const OrderedEdge<IdT>* edges, size_t n,
                         detail::ParentWindow<IdT>& w) {
    struct Ref { IdT id; uint32_t slot, parent; };
    const size_t limit = std::min(8*n + 1024, 4*ParentStore<IdT>::batch);
    std::vector<Ref> nodes;
    nodes.reserve(2*n);
    for (uint32_t i = 0; i < n; ++i) {
        nodes.push_back({edges[i].u, 2*i, 2*i});
        nodes.push_back({edges[i].v, 2*i+1, 2*i+1});
    }
    for (size_t i = 0; i < nodes.size(); ++i) {
        const IdT p = shared[nodes[i].id];
        if (p == nodes[i].id) continue;
        if (nodes.size() == limit) return false;
        const auto j = static_cast<uint32_t>(nodes.size());
        nodes[i].parent = j;
        nodes.push_back({p, j, j});
    }
    ips2ra::sort(nodes.begin(), nodes.end(), [](const Ref& x) { return x.id; });
    w.slots.resize(nodes.size());
    uint32_t count = 0;
    for (const Ref x : nodes) {
        if (!count || nodes[count-1].id != x.id) nodes[count++] = x;
        w.slots[x.slot] = count-1;
    }
    w.ids.resize(count);
    w.local.reset(count, 1);
    for (uint32_t i = 0; i < count; ++i) {
        w.ids[i] = nodes[i].id;
        w.local.assign_final_representative(i, w.slots[nodes[i].parent]);
    }
    w.slots.resize(2*n);
    return true;
}

// Collective on a compact, ordered window. Only rank zero has the input edges,
// length lookup and window-local UF. The return value counts work, not merges.
template<class IdT, class Length>
uint64_t commit_ordered_unions(const MpiGrid& grid, WaitFreeUnionFindT<IdT>* uf,
                               const OrderedEdge<IdT>* edges, size_t n,
                               float ratio, Length length) {
    if (!n) return 0;
    if (n > BasinExecutor::window) throw std::invalid_argument("Ordered union window too large");
    const int ranks = grid.size();
    const bool coordinator = grid.rank() == 0;
    auto serial = [&]() -> uint64_t {
        if (!coordinator) return 0;
        for (size_t i = 0; i < n; ++i)
            uf->unite_length_bounded(edges[i].u, edges[i].v, length, ratio);
        return n;
    };
    if (ranks == 1 || n == 1) return serial();

    // A worker receives pairs of uint32_t: (direct parent, length) for each
    // touched vertex, followed by (u, v) in input order. All indices are local
    // to its window, including when the input uses 64-bit active IDs.
    std::vector<std::array<int, 2>> sizes;
    std::vector<int> send_counts, send_starts, recv_counts, recv_starts;
    std::vector<IdT> original;
    std::vector<uint32_t> payload;
    if (coordinator) {
        // The caller already compacted the endpoint and ancestor closure.
        // Do not build another snapshot or reorder the vertices again.
        const auto count = static_cast<uint32_t>(uf->size());
        sizes.resize(ranks);
        // Find connected components of the *unconstrained* window plus
        // previous parent links. No bounded decision can cross these
        // components. Their labels are for scheduling only.
        std::vector<uint32_t> group(count), weight(count);
        for (uint32_t i = 0; i < count; ++i) group[i] = static_cast<uint32_t>(uf->direct_parent(i));
        const auto root = [&](uint32_t i) {
            while (i != group[i]) {
                group[i] = group[group[i]];
                i = group[i];
            }
            return i;
        };
        for (size_t i = 0; i < n; ++i) {
            auto a = root(static_cast<uint32_t>(edges[i].u)), b = root(static_cast<uint32_t>(edges[i].v));
            if (a != b) {
                if (weight[a] < weight[b]) std::swap(a, b);
                group[b] = a;
                weight[a] += weight[b];
            }
            ++weight[a];
        }
        // Assign whole groups by their edge-count midpoint. Never split a
        // group, even if its size exceeds the balanced per-rank share.
        std::vector<int> owner(count);
        uint64_t offset = 0;
        for (uint32_t i = 0; i < count; ++i) {
            group[i] = root(i);
            if (group[i] != i || !weight[i]) continue;
            const int r = static_cast<int>(((2 * offset + weight[i]) * ranks) / (2 * n));
            owner[i] = r;
            sizes[r][1] += static_cast<int>(weight[i]);
            offset += weight[i];
        }
        std::vector<uint32_t> slot(count);
        for (uint32_t i = 0; i < count; ++i) {
            owner[i] = owner[group[i]];
            slot[i] = sizes[owner[i]][0]++;
        }
        send_counts.resize(ranks);
        send_starts.resize(ranks);
        recv_counts.resize(ranks);
        recv_starts.resize(ranks);
        std::vector<int> cursor(ranks);
        int in = 0, out = 0;
        for (int r = 0; r < ranks; ++r) {
            const auto [vertices, num_edges] = sizes[r];
            send_counts[r] = 2 * (vertices + num_edges);
            send_starts[r] = in;
            cursor[r] = in + 2 * vertices;
            recv_counts[r] = vertices;
            recv_starts[r] = out;
            in += send_counts[r];
            out += vertices;
        }
        payload.resize(in);
        original.resize(out);
        for (uint32_t i = 0; i < count; ++i) {
            const int r = owner[i];
            const auto pos = send_starts[r] + 2 * slot[i];
            const auto parent = static_cast<uint32_t>(uf->direct_parent(i));
            payload[pos] = slot[parent];
            if (i == parent) payload[pos + 1] = length(i);
            original[recv_starts[r] + slot[i]] = i;
        }
        for (size_t i = 0; i < n; ++i) {
            const auto u = static_cast<uint32_t>(edges[i].u), v = static_cast<uint32_t>(edges[i].v);
            int& pos = cursor[owner[u]];
            payload[pos++] = slot[u];
            payload[pos++] = slot[v];
        }
    }

    std::array<int, 2> mine{};
    MPI_Scatter(sizes.data(), 2, MPI_INT, mine.data(), 2, MPI_INT, 0, grid.comm());
    const auto [vertices, num_edges] = mine;
    const int words = 2 * (vertices + num_edges);
    if (!coordinator) payload.resize(words);
    MPI_Scatterv(coordinator ? payload.data() : nullptr, send_counts.data(), send_starts.data(), MPI_UINT32_T,
                 coordinator ? MPI_IN_PLACE : static_cast<void*>(payload.data()),
                 words, MPI_UINT32_T, 0, grid.comm());
    if (vertices) {
        WaitFreeUnionFindT<uint32_t> local;
        local.reset(vertices, 1);
        for (int i = 0; i < vertices; ++i)
            local.assign_final_representative(i, payload[2 * i]);
        const auto len = [&](uint32_t i) { return payload[2 * i + 1]; };
        for (int pos = 2 * vertices; pos < words; pos += 2)
            local.unite_length_bounded(payload[pos], payload[pos + 1], len, ratio);
        for (int i = 0; i < vertices; ++i) payload[i] = local.direct_parent(i);
    }
    std::vector<uint32_t> parents(original.size());
    MPI_Gatherv(payload.data(), vertices, MPI_UINT32_T, parents.data(),
                recv_counts.data(), recv_starts.data(), MPI_UINT32_T, 0, grid.comm());
    if (coordinator) {
        for (int r = 0; r < ranks; ++r) {
            const int begin = recv_starts[r];
            for (int i = begin; i < begin + recv_counts[r]; ++i)
                uf->assign_final_representative(original[i], original[begin + parents[i]]);
        }
    }
    return static_cast<uint64_t>(num_edges);
}

}  // namespace yclust::mpi

#endif  // YCLUST_HAS_MPI
