#include "yclust/engine/basin_executor.hpp"
#include "yclust/mpi/component_shards.hpp"
#include "yclust/mpi/edge_shards.hpp"
#include "yclust/mpi/wave_cache.hpp"
#include "yclust/mpi/wave_dedup.hpp"

#include <algorithm>
#include <array>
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

template<class Id>
void check_wave_dedup(const yclust::mpi::MpiGrid& grid) {
    using Task = yclust::AlignPairTaskT<Id>;
    std::vector<Task> tasks;
    std::vector<uint8_t> expected, keep;
    uint64_t unique = 0;
    auto add = [&](int rank, Task task, bool winner) {
        unique += winner;
        if (rank != grid.rank()) return;
        tasks.push_back(task);
        expected.push_back(winner);
    };
    auto check = [&] {
        require(yclust::mpi::select_wave_tasks(grid, tasks, keep, 2) == unique,
                "wrong global number of unique wave tasks");
        require(keep == expected, "wrong canonical task or source for a wave key");
        tasks.clear();
        expected.clear();
        unique = 0;
    };
    check();  // Empty on every rank.
    const int last = grid.size() - 1;
    // A reversed pair flips the diagonal. The bin for zero spans [-4, 3].
    // Only one rank has input and no cross-rank comparisons are necessary.
    add(last, {7, 9, -5, 32}, true);
    add(last, {7, 9, -4, 32}, true);
    add(last, {9, 7, -3, 32}, false);
    add(last, {7, 9, 4, 32}, true);
    check();
    // Cache replay depends on the CPU's full unsigned sort key, including
    // its 16-bit negative diagonal bin and the ID width for small ordinals.
    const auto pair = sizeof(Id) == 4 ? (7ULL << 32) | 9 : yclust::mix_seq_pair64(7, 9);
    const auto key = yclust::simd::murmur3_fmix64(pair, 0xffffULL * 0x9E3779B97F4A7C15ULL);
    require(yclust::mpi::wave_task_key(Task{7, 9, -5, 32}) == key, "incorrect DP replay sort key");

    // Cover all routed key ranges, including ties within and across ranks.
    // The canonical minimum is chosen by directed pair, diagonal and band.
    const Id high = sizeof(Id) == 8 ? static_cast<Id>(1ULL << 35) : 0;
    for (int i = 0; i < 8192; ++i) {
        const Id a = high + 2*i, b = a + 1;
        const int rank = i % grid.size();
        add(rank, {b, a, 4, 8}, false);
        add(rank, {a, b, 3, 8}, false);
        add(rank, {a, b, -4, 32}, false);
        add(last, {a, b, -4, 16}, true);
        add(last, {a, b, -4, 16}, false);
        add(0, {a, b, -5, 16}, true);
        add(last, {a, b, -5, 16}, false);
    }
    if (high) add(0, {0, 1, -4, 16}, true);  // Same low bits as the first pair.
    check();
}

void check_wave_cache(const yclust::mpi::MpiGrid& grid) {
    yclust::NegativePairCache pairs(3);
    yclust::RootPairNegCache roots(2);
    yclust::mpi::WaveCache cache;
    const int me = grid.rank(), last = grid.size() - 1;
    constexpr uint64_t hi = 1ULL << 40;
    if (!me) {
        pairs.store_entry(1, 17);
        roots.store_entry(3, (91ULL << 8) | 12);
    }
    cache.prepare(grid, me ? nullptr : &pairs, me ? nullptr : &roots);
    require(cache.pairs()->load_entry(1) == 17 && cache.roots()->load_entry(3) == (91ULL << 8) + 12,
            "missing initial cache replica");

    // Diagonal rejects precede DP failures even if their keys are larger.
    // A -> B -> A -> A must leave count 2, independent of arrival order.
    std::vector<yclust::mpi::WaveCacheUpdate> updates;
    if (!me) {
        updates.push_back({9, 31, 7, 0, 1});
        updates.push_back({UINT64_MAX, 33, 7, 0, 0});
        updates.push_back({hi + 2, 91, 3, 1, 1});
        updates.push_back({UINT64_MAX, 91, 3, 1, 0});
    }
    if (me == last) {
        updates.push_back({hi + 1, 35, 7, 0, 1});
        updates.push_back({hi + 1, 91, 3, 1, 1});
        updates.push_back({5, 63, 3, 1, 1});
        // Force a parallel replay slice to cut through one hot slot.
        for (uint64_t key = 0; key < 16385; ++key)
            updates.push_back({key, 71, 0, 1, 1});
    }
    cache.commit(grid, updates, 2);
    require(cache.pairs()->load_entry(7) == 35 && cache.pairs()->load_entry(1) == 17,
            "pair cache lost the last DP writer or changed an untouched slot");
    require(cache.roots()->load_entry(3) == (91ULL << 8) + 2 &&
            cache.roots()->load_entry(0) == (71ULL << 8) + 255,
            "root cache lost a tag transition or failed to saturate");
    if (!me) require(pairs.load_entry(7) == 35 && roots.load_entry(3) == (91ULL << 8) + 2,
                     "coordinator cache diverged from replicas");
    updates.clear();
    cache.commit(grid, updates, 2);
    require(cache.roots()->load_entry(3) == (91ULL << 8) + 2, "empty wave changed root counts");

    // The next pass has no root cache. Ignore root updates and retain pair
    // updates even when the publishing rank has no tasks of its own.
    cache.reset();
    cache.prepare(grid, me ? nullptr : &pairs, nullptr);
    if (me == last) updates = {{1, 41, 0, 0, 1}, {2, 51, 0, 1, 1}};
    cache.commit(grid, updates, 2);
    require(!cache.roots() && cache.pairs()->load_entry(0) == 41 && cache.pairs()->load_entry(7) == 35,
            "pair-only wave lost cache state");
}

void check_wave_routes(MPI_Comm comm) {
    yclust::mpi::MpiGrid grid(comm, 2, 1);
    check_wave_dedup<uint32_t>(grid);
    check_wave_dedup<uint64_t>(grid);
    check_wave_cache(grid);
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

template<class IdT>
void check_incremental(const yclust::mpi::MpiGrid& grid, uint64_t budget) {
    using Edge = yclust::OrderedEdge<IdT>;
    yclust::mpi::ParentShards<IdT> parents(grid);
    yclust::mpi::ComponentShards<IdT> cc(grid, parents);
    cc.enable_incremental(budget, 3);
    std::vector<uint32_t> lengths;
    std::vector<Edge> history;
    size_t previous = 0;
    auto reset = [&](std::vector<uint32_t> fresh) {
        lengths = std::move(fresh);
        previous = lengths.size();
        history.clear();
        parents.reset(previous);
        cc.reset();
    };
    auto window = [&](const std::vector<Edge>& edges) {
        cc.connect(grid.rank() ? nullptr : edges.data(), edges.size(),
                   [&](IdT id) { return lengths.at(id); });
        history.insert(history.end(), edges.begin(), edges.end());
    };
    auto finish = [&]() {
        const auto incremental = cc.incremental_rounds(), fallback = cc.fallback_rounds();
        const auto count = cc.flatten_and_count();
        const auto expected = reference(lengths, history);
        size_t roots = 0;
        for (size_t i = 0; i < expected.size(); ++i) roots += expected[i] == i;
        require(count == roots, "incremental component count differs from graph traversal");
        const auto first = parents.begin_id(grid.rank());
        for (size_t i = 0; i < parents.local_size(); ++i)
            require(parents.local_data()[i] == expected[first + i], "stale incremental root label");
        if (!parents.shared()) {
            const bool fits = (previous - roots) <= budget / (2 * sizeof(IdT));
            require(cc.last_changed() == previous - roots && cc.last_incremental() == fits,
                    "wrong incremental CC accounting");
            require(cc.incremental_rounds() == incremental + fits &&
                    cc.fallback_rounds() == fallback + !fits, "unexpected CC flatten path");
        }
        previous = roots;
    };

    reset({42, 42});  // An empty parent shard must participate in the three-rank test.
    window({{1, 0}});
    finish();
    reset({1, 125, 1, 1, 120, 1, 1, 1, 1, 87, 1, 1, 120, 1, 1, 71, 1, 1});
    finish();  // No edges or priorities yet in this pass.
    window({{15, 0}, {15, 6}, {15, 16}, {9, 3}, {9, 10}, {9, 14}, {4, 5}, {4, 7}, {4, 17}});
    finish();
    // Root 15 loses to 9, then 9 receives competing proposals from 12 and 4.
    // The untouched members 0, 6 and 16 must all reach the lower-ID winner 4.
    window({{15, 9}, {9, 15}, {15, 9}});
    std::vector<IdT> probes{0, 6, 16};
    parents.resolve_labels(probes, false, 1);
    require(probes == std::vector<IdT>{9, 9, 9}, "stale labels between CC windows");
    window({{9, 12}, {9, 4}, {12, 9}});
    finish();
    window({{0, 12}, {7, 15}, {9, 9}});  // Redundant edges and a loop.
    finish();
    finish();  // Empty round must not apply the previous changes twice.
    window({{17, 1}});  // Only one rank receives the bridge to a longer root.
    finish();

    // Close a deep chain without any intervening shortcut.
    reset(std::vector<uint32_t>(25, 42));
    for (IdT i = 24; i > 0; --i) window({{i, static_cast<IdT>(i - 1)}});
    finish();

    // The final bridge traverses a chain deeper than the internal shortcut
    // threshold. Intermediate compression must preserve all pending changes.
    reset(std::vector<uint32_t>(25, 42));
    window({{24, 23}});
    finish();
    for (IdT i = 23; i > 1; --i) window({{i, static_cast<IdT>(i - 1)}});
    window({{24, 0}});
    finish();
    if (budget == (1ULL << 20)) {
        // Trigger parallel insertion, multi-hop resolution and local scans
        // with exact-budget 64-bit records. One owner has no changes.
        constexpr IdT n = 32768;
        reset(std::vector<uint32_t>(3 * n, 42));
        std::vector<Edge> bridges(n);
        for (IdT i = 0; i < n; ++i) bridges[i] = {2 * n + i, n + i};
        window(bridges);
        for (IdT i = 0; i < n; ++i) bridges[i] = {n + i, i};
        window(bridges);
        finish();
    }
    reset({});
}

template<class IdT>
void check_edge_prefix(const yclust::mpi::MpiGrid& grid) {
    using Edge = yclust::VerifiedEdgeT<IdT>;
    const auto length = [](IdT id) -> uint32_t {
        switch (id) {
        case 4: case 6: case 65537: return 101;
        case 34: return 65635;
        case 33: return 70100;
        case 65568: return 80100;
        case 32: return UINT32_MAX - 1;
        default: return 100;
        }
    };
    // Use the score as an independent label. The first four pairs have
    // delta zero, the next three delta one, the last four delta >= 65535.
    std::vector<Edge> all{{1,5,1}, {1,65538,2}, {1,131074,3}, {2,3,4},
                          {3,4,5}, {3,6,6}, {3,65537,7},
                          {3,34,8}, {2,33,9}, {1,65568,10}, {1,32,11}};
    if constexpr (sizeof(IdT) == 8) {
        // Both packed ordinal fields collide with scores 2 and 3.
        all.push_back({(1ULL << 32) + 1, (1ULL << 32) + 65538, 12});
    }
    std::vector<Edge> local;
    for (const auto& e : all) {
        // Leave the coordinator empty in the three-rank test.
        if (grid.rank() == grid.size() - 1 - e.id_q15 % std::min(grid.size(), 2))
            local.push_back(e);
    }
    std::reverse(local.begin(), local.end());
    std::vector<typename yclust::mpi::SketchShards<IdT>::Entry> entries;
    for (const auto& edge : local)
        for (IdT id : {edge.u, edge.v})
            entries.push_back({0, id, id, length(id), 0});
    std::vector<yclust::RangeSpan> spans{yclust::RangeSpan::checked(0, entries.size())};
    yclust::mpi::BucketEdgeIndex<IdT> index(entries, spans);
    index.prepare(2);
    std::array<uint64_t, 16> sort_sizes{};
    const auto check_cutoffs = [&](std::vector<int> order) {
        // Score 12 exists only in the wide case.
        if constexpr (sizeof(IdT) == 4)
            order.erase(std::find(order.begin(), order.end(), 12));
        for (size_t wanted = 1; wanted < all.size(); ++wanted) {
            auto edges = local;
            const auto keep = yclust::mpi::partition_inherited_edges(
                grid, index, edges, wanted, sort_sizes, 2);
            require(keep <= edges.size() && edges.size() == local.size(), "invalid local cutoff");
            require(grid.allreduce_sum_u64(keep) == wanted, "global inheritance prefix size");
            std::array<bool, 13> seen{};
            for (size_t i = 0; i < edges.size(); ++i) {
                const auto& e = edges[i];
                require(e.id_q15 && e.id_q15 <= all.size() && !seen[e.id_q15], "corrupted prefix");
                seen[e.id_q15] = true;
                const auto& original = all[e.id_q15 - 1];
                require(e.u == original.u && e.v == original.v, "changed inherited edge");
                const auto end = order.begin() + wanted;
                const bool expected = std::find(order.begin(), end, e.id_q15) != end;
                require((i < keep) == expected, "wrong side of CPU inheritance cutoff");
            }
        }
    };
    // Simulate the CPU's sort-size transitions without allocating 16M edges.
    sort_sizes.fill(16383);
    check_cutoffs({1,2,3,4,12, 5,6,7, 8,9,10,11});
    sort_sizes.fill(16384);
    check_cutoffs({2,3,12,1,4, 7,5,6, 10,11,9,8});
    sort_sizes.fill(0);
    sort_sizes[0] = 16384;
    sort_sizes[1] = 16383;
    sort_sizes[15] = (1ULL << 24) - sort_sizes[0] - sort_sizes[1];
    check_cutoffs({2,3,12,1,4, 5,6,7, 10,11,9,8});
}

template<class IdT>
void check_bucket_commits(const yclust::mpi::MpiGrid& grid) {
    using Edge = yclust::VerifiedEdgeT<IdT>;
    // Sparse input ordinals, including values above 2^32, without a dense
    // length table. Only the coordinator has the active-to-input vector.
    constexpr IdT base = static_cast<IdT>(sizeof(IdT) == 8 ? (1ULL << 33) + 7 : 7);
    constexpr IdT n = yclust::BasinExecutor::window + 3;
    struct Source final : yclust::SequenceSource {
        uint64_t size() const noexcept override { return base + 2*n; }
        uint32_t length(uint64_t id) const override { return id == base + 8 ? 70001 : 70000; }
        void decode(uint64_t, char*) const override { std::abort(); }
    } source;
    const yclust::SeqProvider provider(source, 1, true);
    const yclust::mpi::DistSeqStore unused;
    yclust::mpi::ParentShards<IdT> parents(grid);
    yclust::mpi::ComponentShards<IdT> cc(grid, parents);
    yclust::mpi::BasinShards<IdT> basins(grid);
    parents.reset(n);
    cc.reset();
    const auto real = [](IdT i) -> IdT { return base + 2*i; };
    std::vector<typename yclust::mpi::SketchShards<IdT>::Entry> entries;
    for (IdT i = 0; i < n; ++i)
        entries.push_back({0, i, real(i), source.length(real(i)), 0});
    std::vector<yclust::RangeSpan> spans{yclust::RangeSpan::checked(0, n)};
    yclust::mpi::BucketEdgeIndex<IdT> index(entries, spans);
    const bool root = grid.rank() == 0;
    std::vector<IdT> active;
    if (root)
        for (IdT i = 0; i < n; ++i) active.push_back(real(i));
    std::vector<Edge> edges;
    auto commit = [&](uint64_t remaining) {
        return yclust::mpi::commit_bucket_edges<IdT>(grid, cc, basins, provider, unused,
            root ? &active : nullptr, edges, root ? remaining : 0, 2, index, false);
    };
    require(!commit(1).fallback, "empty distributed window");

    // Two senders together exceed the global window. Other ranks serve
    // parent requests even though they have no local pairs.
    for (IdT i = 1; i < n-1; ++i)
        if (int(i % std::min(grid.size(), 2)) == grid.rank())
            edges.push_back({real(i), real(0), 1100});
    const auto mine = edges.size();
    if (mine) {
        edges.push_back({real(0), edges[0].u, 1200});
        edges.push_back({real(0), real(0), 1300});
    }
    const auto cut = commit(n-3);
    require(cut.fallback && !cut.local_count && !cut.retained, "missing prefix fallback");
    require(!mine || (edges.size() == mine + 2 && edges.front().v == real(0)),
            "fallback changed raw edges");
    require(parents.flatten_and_count() == n, "fallback committed a partial window");

    // Direct commits must use both CC windows even when the budget drops
    // the sole edge to the longest sequence (the winner at pass ID 4).
    using Mode = yclust::mpi::BucketCommitMode;
    auto direct = edges;
    const auto capped = yclust::mpi::commit_bucket_edges<IdT>(
        grid, cc, basins, provider, unused, root ? &active : nullptr, direct,
        root ? n-3 : 0, 2, index, false, Mode::Aligned);
    require(!capped.fallback && capped.retained == n-3 && capped.local_count == mine,
            "distributed cap changed the number of connected edges");
    require(parents.flatten_and_count() == 2, "capped commit omitted a CC edge");
    parents.reset(n);
    cc.reset();

    const auto all = commit(n-2);
    require(!all.fallback && all.local_count == mine && all.retained == n-2,
            "incorrect deduplicated edge counts");
    require(edges.size() == mine && (!mine || (edges.front().u == real(0) &&
            edges.front().id_q15 == 1200)), "incorrect edge direction or identity");
    require(parents.flatten_and_count() == 2, "missing edge after distributed window split");

    edges.clear();
    if (grid.rank() + 1 == grid.size()) edges.push_back({real(1), real(n-1), 503});
    const auto none = commit(0);
    require(!none.fallback && !none.retained && none.local_count == edges.size(),
            "exhausted budget skipped CC or retained extra edges");
    require(parents.flatten_and_count() == 1, "missing final bridge");
    for (size_t i = 0; i < parents.local_size(); ++i)
        require(parents.local_data()[i] == 4, "incorrect connected component priority");

    if (!edges.empty()) edges.front().v = base + 1;
    bool rejected = false;
    try {
        commit(0);
    } catch (const yclust::mpi::CollectiveValidationError&) {
        rejected = true;
    }
    require(grid.allreduce_sum_u64(rejected) == static_cast<uint64_t>(grid.size()),
            "missing active ID was not rejected collectively");

    // Exactly 16384 raw edges but just two unique pairs. The aligned
    // batch uses the packed key. Ungapped edges deduplicate before sorting.
    for (const auto mode : {Mode::Aligned, Mode::Ungapped}) {
        parents.reset(n);
        cc.reset();
        edges.clear();
        if (grid.rank() == grid.size() - 1) {
            edges.assign(16383, Edge{real(1), real(0), 100});
            edges.push_back({real(0), real(32768), 900});
        }
        const auto result = yclust::mpi::commit_bucket_edges<IdT>(
            grid, cc, basins, provider, unused, root ? &active : nullptr, edges,
            root ? 1 : 0, 2, index, false, mode);
        require(!result.fallback && result.retained == 1, "distributed prefix fallback");
        if (!edges.empty()) {
            const auto expected = real(mode == Mode::Aligned ? 32768 : 1);
            require(edges.size() == 2 && edges.front().v == expected, "wrong raw count at cutoff");
        }
        require(parents.flatten_and_count() == n-2, "CC lost the second pair");
    }
}

// The crossing commit happens after the sequence window has retired. An
// exact cutoff must require no remote metadata, even for overflow lengths.
template<class IdT>
void check_bucket_cap_lengths(const yclust::mpi::MpiGrid& grid) {
    using Mode = yclust::mpi::BucketCommitMode;
    using Edge = yclust::VerifiedEdgeT<IdT>;
    struct Uncached final : yclust::SequenceSource {
        uint64_t size() const noexcept override { return 6; }
        uint32_t length(uint64_t) const override { std::abort(); }
        void decode(uint64_t, char*) const override { std::abort(); }
    } source;
    const yclust::SeqProvider provider(source, 1, true);
    const yclust::mpi::DistSeqStore unused;
    const uint32_t lengths[] = {70047, 70092, 70010, 70011, 70000, 100};
    yclust::mpi::ParentShards<IdT> parents(grid);
    yclust::mpi::ComponentShards<IdT> cc(grid, parents);
    cc.enable_local(2, false);
    for (auto mode : {Mode::Ungapped, Mode::Aligned}) {
        yclust::mpi::BasinShards<IdT> basins(grid);
        parents.reset(6, false);
        cc.reset();
        cc.initialize_replica([&](IdT id) { return lengths[id]; }, 2);
        std::vector<typename yclust::mpi::SketchShards<IdT>::Entry> entries;
        std::vector<yclust::RangeSpan> spans;
        std::vector<Edge> edges;
        if (grid.rank() == grid.size() - 1) {
            // The singleton carries an old root in its real field. Two
            // slices share pivots 2 and 4, producing the same pair twice.
            entries.push_back({0, 5, 2, lengths[5], 0});
            for (IdT id : {2, 4, 0, 1, 3})
                entries.push_back({0, id, id, lengths[id], 0});
            spans = {{3, 1, 2, 1}, {4, 2, 2, 1}};
            edges = {{2, 0, 100}, {2, 4, 101}, {4, 1, 102}, {4, 2, 103}, {3, 2, 104}};
        }
        yclust::mpi::BucketEdgeIndex<IdT> index(entries, spans);
        if (!edges.empty()) {
            // Exercise the production raw histogram without allocating 16M
            // rows. Deltas 37, 10, 92, 10, 1 include both pivot directions.
            auto raw = edges;
            raw.resize(16384, Edge{2, 4, 99});
            index.prepare(2);
            const auto bins = yclust::mpi::edge_detail::raw_bins(index, raw, 2);
            require(!bins.back() && bins[1] == 1 && bins[6] == 16381 &&
                    bins[10] == 1 && bins[12] == 1, "incorrect raw length histogram");
            index.release();
        }
        const auto result = yclust::mpi::commit_bucket_edges<IdT>(
            grid, cc, basins, provider, unused, nullptr, edges, grid.rank() ? 0 : 2, 2, index, true, mode);
        require(!result.fallback && result.retained == 2, "missing full-pass inheritance cutoff");
        if (!edges.empty()) {
            require(edges.size() == 4, "duplicate sliced edge survived");
            for (size_t i = 0; i < 2; ++i)
                require(edges[i].id_q15 == 103 || edges[i].id_q15 == 104,
                        "cutoff ignored exact lengths or highest duplicate score");
        }
        cc.finish_wave(nullptr, nullptr);
        require(cc.flatten_and_count() == 2, "inheritance cutoff discarded a CC-only edge");
    }
}

// No shared mapping, even on one host. A whole bucket stays on one
// worker, but siblings of an old component can appear on different ones.
template<class Id>
void check_local_cc(const yclust::mpi::MpiGrid& grid) {
    using Edge = yclust::OrderedEdge<Id>;
    yclust::mpi::ParentShards<Id> parents(grid);
    yclust::mpi::ComponentShards<Id> cc(grid, parents);
    cc.enable_local(2, false);
    for (size_t n : {size_t(513), size_t(2), size_t(37)}) {
        cc.reset();
        parents.reset(n, false);
        std::vector<uint32_t> lengths(n, 55);
        lengths[0] = lengths[n-1] = 300;
        std::vector<Edge> history;
        auto verify = [&] {
            auto labels = reference(lengths, history);
            const auto start = parents.begin_id(grid.rank());
            for (size_t i = 0; i < parents.local_size(); ++i)
                require(parents.local_data()[i] == labels[start+i], "local CC lost a historical member");
            size_t count = 0;
            for (size_t i = 0; i < n; ++i) count += labels[i] == i;
            require(cc.flatten_and_count() == count, "local CC component count");
        };
        const auto length = [&](Id x) { return lengths[x]; };
        auto wave = [&](const std::vector<Edge>& edges, bool snapshot) {
            const auto old = reference(lengths, history);
            std::vector<Edge> mine;
            std::vector<yclust::BucketItemT<Id>> items;
            for (size_t i = 0; i < edges.size(); ++i) {
                if (int(i % grid.size()) != grid.rank()) continue;
                const auto& e = edges[i];
                mine.push_back(e);
                for (Id id : {e.u, e.v}) items.push_back({id, old[id], 0, 0});
            }
            // Ungapped and DP groups use a single epoch.
            const auto mid = mine.begin()+mine.size()/2;
            std::vector<Edge> prefix(mine.begin(), mid), suffix(mid, mine.end());
            cc.connect_local(prefix, length);
            cc.connect_local(suffix, length);
            cc.finish_wave(snapshot ? &items : nullptr, nullptr);
            history.insert(history.end(), edges.begin(), edges.end());
            verify();
        };
        wave({}, true);
        std::vector<Edge> pairs, chain;
        for (Id i = 0; i+1 < n; i+=2) pairs.push_back({i, Id(i+1)});
        for (Id i = 1; i+1 < n/2; i+=2) chain.push_back({i, Id(i+1)});
        wave(pairs, true);
        wave(chain, true);
        wave({{0, Id(n-1)}}, false);
        wave({{0, Id(n-1)}}, true);
        std::mt19937 gen(252);
        for (int t = 0; t < 5; ++t) {
            std::vector<Id> ids(n);
            std::iota(ids.begin(), ids.end(), 0);
            std::shuffle(ids.begin(), ids.end(), gen);
            std::vector<Edge> more;
            for (size_t j = 0; j+1 < n/3; j+=2) more.push_back({ids[j], ids[j+1]});
            wave(more, t%2 == 0);
        }
        // Arbitrarily scattered coordinator windows must also handle an
        // endpoint repeated on several ranks before any prior merge.
        cc.reset();
        parents.reset(n, false);
        history.clear();
        for (Id i = 1; i < n; ++i) history.push_back({0, i});
        cc.connect(grid.rank() ? nullptr : history.data(), history.size(), length);
        verify();
    }
}

}  // namespace

int main(int argc, char** argv) {
    yclust::mpi::MpiSession session(&argc, &argv);
    const bool shared = argc == 2 && std::string_view(argv[1]) == "--auto-shm";
    require(argc == 1 || shared, "usage: test_component_shards [--auto-shm]");
    yclust::mpi::MpiGrid grid(MPI_COMM_WORLD, 0, shared ? 0 : 1);
    omp_set_num_threads(1);
    if (!shared) {
        check_wave_routes(grid.comm());  // Ragged 2D routing on three ranks.
        if (grid.size() > 2) {
            MPI_Comm pair;
            MPI_Comm_split(grid.comm(), grid.rank() < 2 ? 0 : MPI_UNDEFINED, grid.rank(), &pair);
            if (pair != MPI_COMM_NULL) {
                check_wave_routes(pair);  // Two-stream merge and in-place cache exchange.
                MPI_Comm_free(&pair);
            }
        }
    }
    if (!check<uint32_t>(grid, shared) || !check<uint64_t>(grid, shared)) {
        if (!grid.rank()) std::cout << "Shared windows unavailable, skipping shared CC test.\n";
        return 77;
    }
    for (uint64_t budget : {1ULL, 24ULL, 48ULL, 1ULL << 20}) {
        check_incremental<uint32_t>(grid, budget);
        check_incremental<uint64_t>(grid, budget);
    }
    check_local_cc<uint32_t>(grid);
    check_local_cc<uint64_t>(grid);
    check_edge_prefix<uint32_t>(grid);
    check_edge_prefix<uint64_t>(grid);
    check_bucket_commits<uint32_t>(grid);
    check_bucket_commits<uint64_t>(grid);
    check_bucket_cap_lengths<uint32_t>(grid);
    check_bucket_cap_lengths<uint64_t>(grid);
    if (!grid.rank()) std::cout << "Distributed connected components match graph traversal.\n";
}
