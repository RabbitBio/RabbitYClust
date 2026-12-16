#include "yclust/engine/basin_executor.hpp"
#include "yclust/mpi/component_shards.hpp"

#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <random>
#include <stdexcept>
#include <string_view>
#include <utility>
#include <vector>

namespace {

void require(bool ok, const char* message) {
    if (ok) return;
    std::cerr << "Component shard test failed: " << message << '\n';
    MPI_Abort(MPI_COMM_WORLD, 1);
    std::abort();
}

// Traverse the undirected graph independently of either production forest.
template<class IdT>
std::vector<IdT> reference(const std::vector<uint32_t>& lengths,
                           const std::vector<yclust::OrderedEdge<IdT>>& edges) {
    std::vector<std::vector<IdT>> neighbors(lengths.size());
    for (const auto& e : edges) {
        neighbors[e.u].push_back(e.v);
        neighbors[e.v].push_back(e.u);
    }
    constexpr IdT missing = std::numeric_limits<IdT>::max();
    std::vector<IdT> labels(lengths.size(), missing), component;
    for (IdT i = 0; i < lengths.size(); ++i) {
        if (labels[i] != missing) continue;
        IdT best = i;
        component.assign(1, i);
        labels[i] = i;
        for (size_t j = 0; j < component.size(); ++j) {
            const IdT u = component[j];
            if (lengths[u] > lengths[best] || (lengths[u] == lengths[best] && u < best))
                best = u;
            for (const IdT v : neighbors[u]) {
                if (labels[v] != missing) continue;
                labels[v] = i;
                component.push_back(v);
            }
        }
        for (const auto u : component) labels[u] = best;
    }
    return labels;
}

template<class IdT>
bool check(const yclust::mpi::MpiGrid& grid, bool shared) {
    using Edge = yclust::OrderedEdge<IdT>;
    const bool root = grid.rank() == 0;
    yclust::mpi::ParentShards<IdT> parents(grid);
    yclust::mpi::ComponentShards<IdT> cc(grid, parents);
    std::vector<uint32_t> lengths;
    std::vector<Edge> history;
    auto length = [&](IdT i) {
        require(root && i < lengths.size(), "invalid length request");
        return lengths[i];
    };
    auto reset = [&](std::vector<uint32_t> fresh) {
        lengths = std::move(fresh);
        history.clear();
        parents.reset(lengths.size());
        cc.reset();
        if (!shared) require(!parents.shared(), "message test unexpectedly used shared memory");
    };
    auto apply = [&](const std::vector<Edge>& edges, bool expect_worker = false) {
        const auto local = cc.connect(root && !edges.empty() ? edges.data() : nullptr, edges.size(), length);
        const auto total = grid.allreduce_sum_u64(local);
        require(total == edges.size(), "incorrect number of processed edges");
        if (!root) return;
        if (expect_worker && grid.size() > 1)
            require(local < total, "rank zero processed the entire window");
        history.insert(history.end(), edges.begin(), edges.end());
    };
    auto verify = [&]() {
        const auto count = parents.flatten_and_count();
        std::vector<IdT> actual(root ? lengths.size() : 0);
        parents.read_range(0, root ? actual.data() : nullptr, lengths.size());
        if (!root) return;
        const auto expected = reference(lengths, history);
        require(actual == expected, "root labels differ from graph traversal");
        size_t roots = 0;
        for (size_t i = 0; i < expected.size(); ++i) roots += expected[i] == i;
        require(roots == count, "incorrect number of connected components");
    };

    reset({});
    apply({});
    verify();
    reset({47, 47});  // Three ranks, two vertices.
    apply({{1, 0}});
    verify();
    reset({17, 93, 56, 32, 9, 93, 18, 42, 107, 3, 9, 11, 5});
    if (shared && !parents.shared()) return false;
    apply({{0, 5}, {1, 6}, {7, 3}, {10, 2}, {2, 4}, {0, 0}, {5, 0}});
    apply({{0, 6}, {3, 0}, {4, 6}, {6, 4}});  // Bridges use non-root endpoints.
    verify();
    apply({{10, 8}, {8, 8}});
    apply({});
    verify();
    // The same active count can have different lengths on the next pass.
    reset({200, 93, 56, 32, 9, 93, 18, 42, 107, 3, 9, 11, 5});
    apply({{0, 5}, {6, 1}, {0, 6}});
    verify();

    // All ranks must see invalid input even if only one receives the bad edge.
    const IdT invalid = sizeof(IdT) == 8 ? static_cast<IdT>((1ULL << 32) + 1) : IdT{13};
    const Edge bad[] = {{0, 1}, {4, 7}, {2, invalid}};
    bool rejected = false;
    try {
        cc.connect(root ? bad : nullptr, 3, length);
    } catch (const std::logic_error&) {
        rejected = true;
    }
    require(grid.allreduce_sum_u64(rejected) == static_cast<uint64_t>(grid.size()),
            "invalid endpoint was not rejected collectively");

    // Reverse and permute a long chain that spans all parent owners.
    std::vector<uint32_t> chain_lengths(4097);
    std::vector<Edge> chain;
    for (IdT i = 0; i < chain_lengths.size(); ++i) {
        chain_lengths[i] = 80000u - static_cast<uint32_t>(i);
        if (i) chain.push_back({i, static_cast<IdT>(i - 1)});
    }
    std::reverse(chain.begin(), chain.end());
    reset(chain_lengths);
    apply(chain);
    verify();
    // Extend a root through separate one-edge windows. The next edge must
    // traverse a pre-existing deep path, including across rank boundaries.
    reset(std::vector<uint32_t>(97, 42));
    for (IdT i = 96; i > 1; --i) apply({{i, static_cast<IdT>(i - 1)}});
    apply({{96, 0}});
    verify();
    reset(chain_lengths);
    std::mt19937 rng(8503);
    std::shuffle(chain.begin(), chain.end(), rng);
    for (size_t i = 0; i < chain.size(); i += 311) {
        const auto end = std::min(chain.size(), i + 311);
        apply(std::vector<Edge>(chain.begin() + i, chain.begin() + end));
    }
    verify();

    // All slices compete to hook a short hub to different long leaves.
    // Two winners tie above 16-bit length, and an earlier ID is just shorter.
    constexpr size_t leaves = yclust::BasinExecutor::window / 4;
    std::vector<uint32_t> star(leaves + 1, 120);
    star[0] = 70;
    star[1] = 70000;
    star[leaves / 2] = star[leaves] = 70001;
    reset(std::move(star));
    std::vector<Edge> edges;
    edges.reserve(yclust::BasinExecutor::window);
    for (IdT i = 1; i <= leaves; ++i) {
        edges.push_back({0, i});
        edges.push_back({i, 0});
        edges.push_back({0, i});
        edges.push_back({i, i});
    }
    apply(edges, true);
    verify();
    reset({});
    return true;
}

}  // namespace

int main(int argc, char** argv) {
    yclust::mpi::MpiSession session(&argc, &argv);
    const bool shared = argc == 2 && std::string_view(argv[1]) == "--auto-shm";
    require(argc == 1 || shared, "usage: test_component_shards [--auto-shm]");
    yclust::mpi::MpiGrid grid(MPI_COMM_WORLD, 0, shared ? 0 : 1);
    omp_set_num_threads(1);
    if (!check<uint32_t>(grid, shared) || !check<uint64_t>(grid, shared)) {
        if (!grid.rank()) std::cout << "Shared windows unavailable, skipping shared CC test.\n";
        return 77;
    }
    if (!grid.rank()) std::cout << "Distributed connected components match graph traversal.\n";
}
