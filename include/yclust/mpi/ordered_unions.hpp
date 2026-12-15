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

// Collective on an already ordered window. Only rank zero has the input edges,
// length lookup and persistent UF. The return value counts work, not merges.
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
        // Snapshot the entire path of each endpoint without calling find().
        // The CPU uses direct_parent() in later radix partitions, so even the
        // exact path-halving writes of unsuccessful unions matter.
        struct Ref { IdT id; uint32_t slot, parent; };
        std::vector<Ref> nodes;
        nodes.reserve(2 * n);
        for (uint32_t i = 0; i < n; ++i) {
            nodes.push_back({edges[i].u, 2 * i, 2 * i});
            nodes.push_back({edges[i].v, 2 * i + 1, 2 * i + 1});
        }
        // Bound scratch space even for pathological repeated deep paths.
        // The negative count tells every rank to use the serial window.
        const size_t limit = 8 * n + 1024;
        for (size_t i = 0; i < nodes.size(); ++i) {
            const IdT p = uf->direct_parent(nodes[i].id);
            if (p == nodes[i].id) continue;
            if (nodes.size() >= limit) {
                nodes.clear();
                break;
            }
            const auto j = static_cast<uint32_t>(nodes.size());
            nodes[i].parent = j;
            nodes.push_back({p, j, j});
        }
        sizes.resize(ranks);
        if (nodes.empty()) {
            for (auto& s : sizes) s[0] = -1;
        } else {
            // Sorted compression preserves the smaller-ID tie breaker. at[]
            // maps both original endpoints and ancestor references to vertices.
            ips2ra::sort(nodes.begin(), nodes.end(), [](const Ref& x) { return x.id; });
            std::vector<uint32_t> at(nodes.size());
            uint32_t count = 0;
            for (const Ref x : nodes) {
                if (!count || nodes[count - 1].id != x.id) nodes[count++] = x;
                at[x.slot] = count - 1;
            }
            nodes.resize(count);

            // Find connected components of the *unconstrained* window plus
            // previous parent links. No bounded decision can cross these
            // components. Their labels are for scheduling only.
            std::vector<uint32_t> group(count), weight(count);
            for (uint32_t i = 0; i < count; ++i) group[i] = at[nodes[i].parent];
            const auto root = [&](uint32_t i) {
                while (i != group[i]) {
                    group[i] = group[group[i]];
                    i = group[i];
                }
                return i;
            };
            for (size_t i = 0; i < n; ++i) {
                auto a = root(at[2 * i]), b = root(at[2 * i + 1]);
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
                if (group[i] != i) continue;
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
                const auto parent = at[nodes[i].parent];
                payload[pos] = slot[parent];
                if (i == parent) payload[pos + 1] = length(nodes[i].id);
                original[recv_starts[r] + slot[i]] = nodes[i].id;
            }
            for (size_t i = 0; i < n; ++i) {
                const auto u = at[2 * i], v = at[2 * i + 1];
                int& pos = cursor[owner[u]];
                payload[pos++] = slot[u];
                payload[pos++] = slot[v];
            }
        }
    }

    std::array<int, 2> mine{};
    MPI_Scatter(sizes.data(), 2, MPI_INT, mine.data(), 2, MPI_INT, 0, grid.comm());
    const auto [vertices, num_edges] = mine;
    if (vertices < 0) return serial();
    const int words = 2 * (vertices + num_edges);
    if (!coordinator) payload.resize(words);
    MPI_Scatterv(coordinator ? payload.data() : nullptr, send_counts.data(), send_starts.data(), MPI_UINT32_T,
                 coordinator ? MPI_IN_PLACE : static_cast<void*>(payload.data()),
                 words, MPI_UINT32_T, 0, grid.comm());
    if (vertices) {
        WaitFreeUnionFindT<uint32_t> local(vertices);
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
