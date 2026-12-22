#include "yclust/mpi/parent_shards.hpp"
#include "yclust/mpi/component_shards.hpp"
#include "yclust/mpi/member_shards.hpp"
#include "yclust/mpi/subtree_shards.hpp"

#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <functional>
#include <iostream>
#include <queue>
#include <string_view>
#include <utility>
#include <vector>

namespace {

void require(bool ok, const char* message) {
    if (ok) return;
    std::cerr << "Parent shard test failed: " << message << '\n';
    MPI_Abort(MPI_COMM_WORLD, 1);
    std::abort();
}

template<class IdT>
void check(const yclust::mpi::MpiGrid& grid) {
    constexpr size_t batch = 1u << 20;
    const bool root = grid.rank() == 0;
    const size_t ranks = static_cast<size_t>(grid.size());
    yclust::mpi::ParentShards<IdT> parents(grid);
    auto reset = [&](size_t n) {
        parents.reset(n);
        const size_t local = parents.local_size();
        require(local >= n / ranks && local <= (n + ranks - 1) / ranks, "unbalanced shard");
        require(grid.allreduce_sum_u64(local) == n, "shard sizes do not cover all IDs");
        const auto shared_ranks = grid.allreduce_sum_u64(parents.shared());
        require(shared_ranks == 0 || shared_ranks == ranks, "inconsistent shared mode");
        if (parents.shared()) {
            require(grid.shm_size() == grid.size(), "shared across separate shm groups");
            require(!n || parents.shared_data() != nullptr, "missing shared parent array");
        }
    };
    auto range = [&](size_t start, size_t n, auto expected) {
        std::vector<IdT> values(root ? n : 0);
        parents.read_range(start, root ? values.data() : nullptr, n);
        if (root) {
            for (size_t i = 0; i < n; ++i)
                require(values[i] == expected(start + i), "range differs from expected parents");
        }
        if (parents.shared()) {
            const IdT* data = parents.shared_data();
            for (size_t i = start; i < start + n; ++i)
                require(data[i] == expected(i), "shared global parent differs on a rank");
            grid.barrier();  // Finish all direct reads before rank zero can mutate the array.
        }
    };
    auto read = [&](const std::vector<IdT>& ids, const std::vector<IdT>& expected) {
        std::vector<IdT> values(root ? ids.size() : 0);
        parents.read(root ? ids.data() : nullptr, root ? values.data() : nullptr, ids.size());
        if (root) require(values == expected, "unordered read lost a value or duplicate");
    };
    auto write = [&](const std::vector<IdT>& ids, const std::vector<IdT>& values) {
        require(ids.size() == values.size(), "invalid test batch");
        parents.write(root ? ids.data() : nullptr, root ? values.data() : nullptr, ids.size());
    };
    auto identity = [](size_t i) { return i; };

    // Use the original cuts, including empty first, middle and last shards.
    // A normal reset must forget the input layout before the next pass.
    for (const size_t n : {size_t(1), ranks * 5 + 1, ranks * 7}) {
        std::vector<uint64_t> cuts(ranks + 1);
        for (size_t r = 0; r <= ranks; ++r) cuts[r] = r * n / ranks;
        for (int layout = 0; layout < 3; ++layout) {
            if (layout == 1 && ranks >= 3) cuts[2] = cuts[1];
            if (layout == 2 && ranks >= 2) cuts[ranks-1] = n;
            parents.reset(n, false, cuts);
            for (size_t r = 0; r < ranks; ++r) {
                require(parents.begin_id(r) == cuts[r], "input cut changed");
                for (size_t id = cuts[r]; id < cuts[r+1]; ++id)
                    require(parents.owner_of(id) == int(r), "wrong input owner");
            }
            range(0, n, identity);
            write({IdT(n-1)}, {0});
            read({0, IdT(n-1)}, {0, 0});
        }
    }
    reset(0);
    reset(1);  // More ranks than vertices.
    parents.read(nullptr, nullptr, 0);
    parents.write(nullptr, nullptr, 0);
    parents.read_range(1, nullptr, 0);
    read({0, 0}, {0, 0});
    require(parents.flatten_and_count() == 1, "singleton root count");

    reset(17);
    range(0, 17, identity);
    write({15, 0, 11, 6, 16}, {6, 16, 3, 11, 15});
    read({16, 11, 0, 15, 11, 6, 0, 7}, {15, 3, 16, 6, 3, 11, 16, 7});
    // A later batch can replace an earlier parent before compression.
    write({6}, {4});
    read({15, 6, 6, 11}, {6, 4, 4, 3});
    {
        std::vector<IdT> labels;
        if (root) labels = {16, 11, 0, 7, 16};
        parents.resolve_labels(labels, false, 2, true);
        if (root) require(labels == std::vector<IdT>{4, 3, 4, 7, 4}, "wrong multi-hop reply order");
    }
    require(parents.flatten_and_count() == 12, "forest root count");
    range(1, 16, [](size_t i) -> size_t {
        if (i == 6 || i == 15 || i == 16) return 4;
        return i == 11 ? 3 : i;
    });
    read({0, 16, 15, 0, 11}, {4, 4, 4, 4, 3});
    require(parents.flatten_and_count() == 12, "flattening twice changed root count");
    reset(17);
    range(0, 17, identity);

    // Alternating low and high IDs make a single deep path with both
    // increasing and decreasing parent links crossing shard boundaries.
    constexpr size_t depth = 65537;
    reset(depth);
    auto next = [](size_t i) {
        if (i == depth / 2) return i;
        return i < depth / 2 ? depth - 1 - i : depth - i;
    };
    std::vector<IdT> ids, values;
    if (root)
        std::cout << sizeof(IdT) * 8 << "-bit deep path: "
                  << (parents.shared() ? "direct shared" : "distributed") << '\n';
    if (parents.shared()) {
        range(0, depth, identity);
        // Hand direct writes to collective flattening without an intervening transfer.
        if (root) {
            IdT* data = parents.shared_data();
            for (size_t i = 0; i < depth; ++i) data[i] = static_cast<IdT>(next(i));
        }
    } else {
        if (root) {
            for (size_t i = 0; i < depth; ++i) {
                ids.push_back(static_cast<IdT>(i));
                values.push_back(static_cast<IdT>(next(i)));
            }
        }
        parents.write(root ? ids.data() : nullptr, root ? values.data() : nullptr, depth);
        range(0, depth, next);
    }
    require(parents.flatten_and_count() == 1, "deep path root count");
    range(0, depth, [](size_t) { return depth / 2; });
    reset(depth);
    range(0, depth, identity);

    // Every local shard exceeds one communication batch. The first batch
    // holds all roots. Each later batch points to the preceding batch, with
    // a short tail and shard boundaries misaligned to the batch boundaries.
    const size_t count = ranks * (batch + 33) + 1;
    reset(count);
    for (size_t start = batch; start < count; start += batch) {
        const size_t n = std::min(batch, count - start);
        if (root) {
            ids.resize(n);
            values.resize(n);
            for (size_t i = 0; i < n; ++i) {
                ids[i] = static_cast<IdT>(start + n - 1 - i);
                values[i] = static_cast<IdT>(ids[i] - batch);
            }
        }
        parents.write(root ? ids.data() : nullptr, root ? values.data() : nullptr, n);
    }
    require(parents.flatten_and_count() == batch, "multi-batch root count");
    // Two full senders query the same owner, including repeated IDs and
    // a partial second batch. The idle rank must still serve both waves.
    {
        std::vector<IdT> labels(root ? 0 : batch + 23);
        for (size_t i = 0; i < labels.size(); ++i) labels[i] = (i * 13) % 65521;
        if (!labels.empty()) labels.back() = count - 1;
        const auto input = labels;
        parents.resolve_labels(labels, true, 4, true);
        for (size_t i = 0; i < labels.size(); ++i)
            require(labels[i] == input[i] % batch, "flat replies changed position or value");
    }
    for (size_t start = 0; start < count; start += batch)
        range(start, std::min(batch, count - start), [](size_t i) { return i % batch; });
    if (ranks >= 10) {
        // Nine senders target the same owner. The first round cannot fit
        // all requests, so the reverse exchange must resume mid-batch.
        constexpr size_t width = 1u << 17;
        reset(ranks * width);
        if (root) {
            ids.resize(width);
            values.resize(width);
        }
        for (size_t rank = 1; rank < ranks; ++rank) {
            if (root) {
                for (size_t i = 0; i < width; ++i) {
                    ids[i] = static_cast<IdT>(rank * width + i);
                    values[i] = static_cast<IdT>(i);
                }
            }
            parents.write(root ? ids.data() : nullptr, root ? values.data() : nullptr, width);
        }
        require(parents.flatten_and_count() == width, "overloaded receiver");
        for (size_t rank = 1; rank < ranks; ++rank)
            range(rank * width, width, [](size_t i) { return i % width; });
    }
    reset(0);
    reset(2);
    range(0, 2, identity);
    reset(0);
}

void check_basin_queue(const yclust::mpi::MpiGrid& grid) {
    using Slot = std::pair<uint64_t, int>;
    const int ranks = grid.size();
    // On an empty queue all ranks get a full round before the next starts.
    // Consecutive skips exercise both a wide copy count and a wide load.
    yclust::mpi::BasinQueue wide(ranks);
    constexpr uint64_t copies = (1ULL << 33) + 5;
    constexpr uint32_t length = 19;
    wide.skip(length, copies);
    wide.skip(length, 2);
    for (uint64_t i = copies + 2; i < copies + 2 + 3 * ranks; ++i) {
        const Slot expected{(i / ranks) * length, static_cast<int>(i % ranks)};
        require(wide.next(length) == expected, "wide basin count or load truncated");
    }

    // Compare the compressed skip against a literal LPT enqueue for every
    // job. Mix partial rounds, ties and a large skew from the first basin.
    yclust::mpi::BasinQueue queue(ranks);
    std::priority_queue<Slot, std::vector<Slot>, std::greater<Slot>> heap;
    for (int r = 0; r < ranks; ++r) heap.emplace(0, r);
    auto pop = [&](uint64_t n) {
        const auto slot = heap.top();
        heap.pop();
        heap.emplace(slot.first + n, slot.second);
        return slot;
    };
    constexpr uint64_t large = (1ULL << 34) + 43;
    queue.skip(large, 123);
    for (size_t i = 0; i < 123; ++i) pop(large);
    require(queue.next(large) == pop(large), "wide residue cost truncated");
    require(queue.next(100003) == pop(100003), "first basin differs from LPT");
    for (uint32_t n : {5001u, 1024u, 33u, 17u, 4u, 3u, 2u}) {
        const size_t copies_here = n >= 1024 ? 3 : 8193;
        for (size_t skipped : {size_t{0}, copies_here, copies_here / 7}) {
            queue.skip(n, skipped);
            for (size_t i = 0; i < skipped; ++i) pop(n);
            require(queue.next(n) == pop(n), "mixed basin skip differs from LPT");
        }
    }
    for (int i = 0; i < 3 * ranks; ++i)
        require(queue.next(2) == pop(2), "LPT loads diverged after mixed skips");
}

// Components are in root order. Singletons count towards the active input
// but have no basin, and the member ordinals need not be contiguous.
template<class IdT>
void check_member_mode(const yclust::mpi::MpiGrid& grid,
                       const std::vector<std::vector<IdT>>& components, bool weighted) {
    constexpr int threads = 1;
    const bool root = grid.rank() == 0;
    auto ordinal = [](size_t i) {
        // Different wide IDs deliberately have identical low 32 bits.
        if constexpr (sizeof(IdT) == 8)
            return static_cast<IdT>(((9ULL + i / 4096) << 32) + 7 + (i % 4096) * 1799);
        return static_cast<IdT>(7 + i * 1799);
    };
    // One two-member group exceeds 32 bits, another has zero total
    // cost. Repeated pairs elsewhere tie across parent shards.
    const auto residues = [](size_t i) -> uint32_t {
        if (i == 3 || i == 17) return UINT32_MAX;
        if (i == 16 || i == 10 || i == 13) return 0;
        return 1 + 251 * (i % 11);
    };
    std::vector<IdT> keys, links, active;
    struct Expected { size_t index; uint32_t length; uint64_t cost; };
    std::vector<Expected> expected;
    std::vector<std::vector<IdT>> groups;
    size_t n = 0;
    for (const auto& component : components) {
        if (component.size() > 1) {
            uint64_t cost = 0;
            for (auto i : component) cost += residues(i);
            expected.push_back({groups.size(), static_cast<uint32_t>(component.size()), cost});
            auto& group = groups.emplace_back();
            for (IdT i : component) group.push_back(ordinal(i));
            std::sort(group.begin(), group.end());
            for (size_t j = 1; j < component.size(); ++j) {
                keys.push_back(component[j]);
                // Include a chain but keep the large fixtures shallow.
                links.push_back(component[j > 16 ? 0 : j - 1]);
            }
        }
        n += component.size();
    }
    std::stable_sort(expected.begin(), expected.end(),
                     [](auto a, auto b) { return a.length > b.length; });
    if (!weighted && root)
        for (size_t i = 0; i < n; ++i) active.push_back(ordinal(i));

    yclust::mpi::ParentShards<IdT> parents(grid);
    parents.reset(n);
    parents.write(root ? keys.data() : nullptr, root ? links.data() : nullptr, keys.size());
    require(parents.flatten_and_count() == components.size(), "member forest root count");
    yclust::mpi::MemberShards<IdT> members(grid);
    std::vector<yclust::RangeSpan> spans;
    std::vector<IdT> ids;
    std::vector<uint32_t> lengths;
    if (weighted) {
        for (size_t i = 0; i < parents.local_size(); ++i) {
            const auto id = parents.begin_id(grid.rank()) + i;
            active.push_back(ordinal(id));
            if (!expected.empty()) lengths.push_back(residues(id));
        }
    }
    const auto summary = members.group(parents, (weighted || root) ? &active : nullptr,
                                       threads, weighted, weighted ? &lengths : nullptr);
    const auto owned = std::count_if(components.begin(), components.end(), [&](const auto& c) {
        return c.size() > 1 && parents.owner_of(c.front()) == grid.rank();
    });
    require(members.job_count() == static_cast<size_t>(owned), "wrong local descriptor count");
    require(summary.count == expected.size(), "unexpected number of non-singletons");
    require(summary.members == n - (components.size() - expected.size()), "basin member count");
    const auto above = [&](uint32_t cutoff) {
        return static_cast<uint64_t>(std::count_if(expected.begin(), expected.end(),
            [=](const auto& b) { return b.length > cutoff; }));
    };
    require(summary.gt1k == above(1024) && summary.gt10k == above(10000) &&
            summary.gt100k == above(100000), "incorrect basin tail counts");
    const auto quantile = [&](double q) {
        if (expected.empty()) return uint32_t{0};
        const auto last = expected.size() - 1;
        return expected[last - static_cast<size_t>(q * last)].length;
    };
    require(summary.p50 == quantile(0.50) && summary.p90 == quantile(0.90) &&
            summary.p99 == quantile(0.99), "incorrect basin quantiles");
    for (size_t i = 0; i < 5; ++i)
        require(summary.top[i] == (i < expected.size() ? expected[i].length : 0),
                "incorrect top five basin sizes");
    parents.reset(0);
    members.distribute(spans, ids, threads);

    // A literal greedy scheduler assigns by cost; the local execution
    // order always follows the original size tiers.
    auto order = expected;
    if (weighted)
        std::sort(order.begin(), order.end(), [](const auto& a, const auto& b) {
            return a.cost != b.cost ? a.cost > b.cost : a.index < b.index;
        });
    std::vector<uint64_t> loads(grid.size());
    std::vector<int> owners(groups.size());
    for (const auto& basin : order) {
        auto least = std::min_element(loads.begin(), loads.end());
        owners[basin.index] = static_cast<int>(least - loads.begin());
        *least += weighted ? basin.cost : basin.length;
    }
    std::vector<size_t> offsets(groups.size());
    size_t local_members = 0;
    if (weighted) {
        std::sort(order.begin(), order.end(), [](const auto& a, const auto& b) { return a.index < b.index; });
    }
    for (const auto& basin : order) if (owners[basin.index] == grid.rank()) {
        offsets[basin.index] = local_members;
        local_members += basin.length;
    }
    require(ids.size() == local_members, "incorrect local load");
    size_t local = 0;
    for (const auto& basin : expected) {
        if (owners[basin.index] != grid.rank()) continue;
        const auto offset = offsets[basin.index];
        require(local < spans.size() && spans[local].offset == offset &&
                spans[local].length == basin.length, "local basin differs from LPT plan");
        auto first = ids.begin() + offset;
        std::sort(first, first + basin.length);
        require(std::equal(first, first + basin.length, groups[basin.index].begin()),
                "incorrect sparse basin members or equal-size tie order");
        ++local;
    }
    require(local == spans.size(), "incorrect local basin count");
}

template<class IdT>
void check_members(const yclust::mpi::MpiGrid& grid,
                   const std::vector<std::vector<IdT>>& components) {
    check_member_mode(grid, components, false);
    check_member_mode(grid, components, true);
}

// The first hook of a vertex temporarily stores a target length. Competing
// proposals, follow-up windows and repeated passes must preserve its input.
template<class IdT>
void check_residue_priorities(const yclust::mpi::MpiGrid& grid) {
    yclust::mpi::ParentShards<IdT> parents(grid);
    yclust::mpi::ComponentShards<IdT> cc(grid, parents);
    cc.preserve_lengths(true);
    for (int pass = 0; pass < 2; ++pass) {
        cc.reset();
        parents.reset(9);
        const auto length = [pass](IdT i) -> uint32_t {
            return i == 7 ? 70000 : 50 + 13 * i + pass;
        };
        const yclust::OrderedEdge<IdT> first[] = {{0, 1}, {0, 4}, {0, 3}, {5, 8}, {1, 5}, {1, 3}};
        const yclust::OrderedEdge<IdT> second[] = {{4, 7}, {6, 7}, {8, 6}, {2, 0}};
        cc.connect(first, 6, length);
        cc.connect(second, 4, length);
        require(parents.flatten_and_count() == 1, "preserving priorities changed connectivity");
        require(cc.lengths().size() == parents.local_size(), "priority size mismatch");
        for (size_t i = 0; i < parents.local_size(); ++i) {
            require(parents.local_data()[i] == 7, "preserving priorities changed the CC root");
            require(cc.lengths()[i] == length(parents.begin_id(grid.rank()) + i),
                    "hook overwrote the original residue count");
        }
    }
}

template<class IdT>
void check_member_distribution(const yclust::mpi::MpiGrid& grid) {
    // Loads 5, 4, 4, 3, 2 exercise a second LPT wave on three ranks.
    check_members<IdT>(grid, {{0}, {1, 19, 7, 11}, {3, 17}, {5}, {8, 15, 2, 18},
                              {12, 4, 14, 9, 6}, {16, 10, 13}});
    // Ten ranks leave three empty parent shards and eight empty basin owners.
    check_members<IdT>(grid, {{0}, {2, 6, 1}, {3}, {5, 4}});
    check_members<IdT>(grid, {{0}, {1}, {2}});

    // Equal lengths span many owners, so a local prefix alone cannot
    // determine either destination rank or offset on that rank.
    std::vector<std::vector<IdT>> components;
    IdT next = 0;
    const auto append = [&](size_t width) {
        auto& ids = components.emplace_back(width);
        for (auto& id : ids) id = next++;
    };
    for (size_t i = 0; i < 8193; ++i) {
        if (i % 31 == 0) append(1);
        append(2);
    }
    check_members(grid, components);

    // Mix repeated tiny and sparse large sizes, including the two sides
    // of every strict tail threshold and an equal-size pair in the top 5.
    components.clear();
    next = 0;
    for (size_t width : {10000, 3, 1024, 100001, 10001, 1, 100000, 1025, 10001, 3, 2, 2})
        append(width);
    check_members(grid, components);
}

// Cross the metadata batch boundary with a tree spanning both batches.
// Workers have no previous-pass parent vector and may only request the
// metadata for their own disjoint subset of surviving roots.
template<class IdT>
void check_subtrees(const yclust::mpi::MpiGrid& grid) {
    struct Source final : yclust::SequenceSource {
        uint64_t size() const noexcept override { return (1u << 20) + 17; }
        uint32_t length(uint64_t id) const override {
            return id % 23 == 0 ? 70000u : static_cast<uint32_t>(17 + id % 131);
        }
        void decode(uint64_t, char*) const override { std::abort(); }
    } source;
    const bool root = grid.rank() == 0;
    const yclust::SeqProvider provider(source, 1, !root);
    std::vector<IdT> parent, ids;
    if (root) {
        parent.resize(source.size());
        for (size_t i = 0; i < parent.size(); ++i)
            parent[i] = static_cast<IdT>(i % 11 == 0 ? i : i-1);
    }
    for (size_t i = 0; i < source.size(); i += 11)
        if (static_cast<int>((i / 11 + 1) % grid.size()) == grid.rank()) ids.push_back(i);
    const auto weights = yclust::mpi::build_subtree_shards<IdT>(
        grid, provider, root ? &parent : nullptr, ids, 2);
    require(weights.size() == ids.size(), "subtree result count");
    for (size_t i = 0; i < ids.size(); ++i) {
        const uint64_t end = std::min<uint64_t>(source.size(), ids[i] + 11);
        uint32_t lo = UINT16_MAX, hi = 0;
        for (uint64_t j = ids[i]; j < end; ++j) {
            const uint32_t len = std::min<uint32_t>(UINT16_MAX, source.length(j));
            lo = std::min(lo, len);
            hi = std::max(hi, len);
        }
        const auto& m = weights[i];
        require(m.weight == end-ids[i] && m.min_len == lo && m.max_len == hi, "incorrect subtree metadata");
    }
    ids.clear();
    require(yclust::mpi::build_subtree_shards<IdT>(
        grid, provider, root ? &parent : nullptr, ids, 1).empty(), "empty subtree lookup");
}

}  // namespace

int main(int argc, char** argv) {
    yclust::mpi::MpiSession session(&argc, &argv);
    const bool auto_shm = argc == 2 && std::string_view(argv[1]) == "--auto-shm";
    require(argc == 1 || auto_shm, "usage: test_parent_shards [--auto-shm]");
    // Keep no-argument runs (including the 10-rank hot owner case) distributed.
    yclust::mpi::MpiGrid grid(MPI_COMM_WORLD, 0, auto_shm ? 0 : 1);
    require(auto_shm || grid.shm_size() == 1, "failed to isolate shm groups");
    omp_set_num_threads(1);
    check<uint32_t>(grid);
    check<uint64_t>(grid);
    check_basin_queue(grid);
    check_residue_priorities<uint32_t>(grid);
    check_residue_priorities<uint64_t>(grid);
    check_member_distribution<uint32_t>(grid);
    check_member_distribution<uint64_t>(grid);
    check_subtrees<uint32_t>(grid);
    check_subtrees<uint64_t>(grid);
    if (!grid.rank()) std::cout << "Sharded parents, flattened forests and basin assignments match expectations.\n";
}
