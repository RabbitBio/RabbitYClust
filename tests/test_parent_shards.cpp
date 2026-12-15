#include "yclust/mpi/parent_shards.hpp"
#include "yclust/mpi/member_shards.hpp"
#include "yclust/mpi/subtree_shards.hpp"

#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <string_view>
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

// Components are in root order. Each starts with its root, followed by a
// path of children. Singletons consume logical offsets but have no basin.
template<class IdT>
void check_members(const yclust::mpi::MpiGrid& grid,
                   const std::vector<std::vector<IdT>>& components) {
    constexpr int threads = 1;
    const bool root = grid.rank() == 0;
    auto ordinal = [](size_t i) {
        return static_cast<IdT>((sizeof(IdT) == 8 ? (1ULL << 33) : 0) + 7 + i * (i + 11));
    };
    std::vector<IdT> keys, links, active;
    std::vector<yclust::RangeSpan> expected;
    std::vector<std::vector<IdT>> groups;
    size_t n = 0;
    for (const auto& component : components) {
        if (component.size() > 1) {
            expected.push_back({n, static_cast<uint32_t>(component.size())});
            auto& group = groups.emplace_back();
            for (IdT i : component) group.push_back(ordinal(i));
            std::sort(group.begin(), group.end());
            for (size_t j = 1; j < component.size(); ++j) {
                keys.push_back(component[j]);
                links.push_back(component[j - 1]);
            }
        }
        n += component.size();
    }
    std::stable_sort(expected.begin(), expected.end(),
                     [](auto a, auto b) { return a.length > b.length; });
    if (root)
        for (size_t i = 0; i < n; ++i) active.push_back(ordinal(i));

    yclust::mpi::ParentShards<IdT> parents(grid);
    parents.reset(n);
    parents.write(root ? keys.data() : nullptr, root ? links.data() : nullptr, keys.size());
    require(parents.flatten_and_count() == components.size(), "member forest root count");
    yclust::mpi::MemberShards<IdT> members(grid);
    std::vector<yclust::RangeSpan> output, spans;
    std::vector<IdT> ids;
    members.group(parents, root ? &active : nullptr, root ? &output : nullptr, threads);
    if (root) {
        // The caller performs the CPU's largest-first schedule sort.
        std::sort(output.begin(), output.end(), [](const auto& a, const auto& b) {
            return a.length == b.length ? a.offset < b.offset : a.length > b.length;
        });
        require(output.size() == expected.size(), "unexpected number of non-singletons");
        for (size_t i = 0; i < expected.size(); ++i)
            require(output[i].offset == expected[i].offset && output[i].length == expected[i].length,
                    "global basin order or logical offset");
    }
    parents.reset(0);
    members.distribute(root ? &output : nullptr, spans, ids, threads);

    // The old LPT queue selects the lowest rank among equally loaded ranks.
    // Check its per-rank lengths independently of which equal-size basin won.
    std::vector<size_t> loads(grid.size());
    size_t local = 0;
    for (const auto& basin : expected) {
        auto least = std::min_element(loads.begin(), loads.end());
        if (least - loads.begin() == grid.rank()) {
            require(local < spans.size() && spans[local].offset == *least &&
                    spans[local].length == basin.length, "local basin differs from LPT plan");
            ++local;
        }
        *least += basin.length;
    }
    require(local == spans.size() && ids.size() == loads[grid.rank()], "incorrect local load");
    std::vector<uint64_t> seen(groups.size());
    for (const auto& span : spans) {
        auto first = ids.begin() + span.offset;
        std::vector<IdT> group(first, first + span.length);
        std::sort(group.begin(), group.end());
        auto it = std::find(groups.begin(), groups.end(), group);
        require(it != groups.end(), "incorrect sparse basin members");
        ++seen[it - groups.begin()];
    }
    for (auto count : seen)
        require(grid.allreduce_sum_u64(count) == 1, "missing or duplicated basin");
}

template<class IdT>
void check_member_distribution(const yclust::mpi::MpiGrid& grid) {
    // Loads 5, 4, 4, 3, 2 exercise a second LPT wave on three ranks.
    check_members<IdT>(grid, {{0}, {1, 19, 7, 11}, {3, 17}, {5}, {8, 15, 2, 18},
                              {12, 4, 14, 9, 6}, {16, 10, 13}});
    // Ten ranks leave three empty parent shards and eight empty basin owners.
    check_members<IdT>(grid, {{0}, {2, 6, 1}, {3}, {5, 4}});
    check_members<IdT>(grid, {{0}, {1}, {2}});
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
    check_member_distribution<uint32_t>(grid);
    check_member_distribution<uint64_t>(grid);
    check_subtrees<uint32_t>(grid);
    check_subtrees<uint64_t>(grid);
    if (!grid.rank()) std::cout << "Sharded parents, flattened forests and basin assignments match expectations.\n";
}
