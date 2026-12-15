#include "yclust/mpi/parent_shards.hpp"

#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <iostream>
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
    };
    auto range = [&](size_t start, size_t n, auto expected) {
        std::vector<IdT> values(root ? n : 0);
        parents.read_range(start, root ? values.data() : nullptr, n);
        if (root) {
            for (size_t i = 0; i < n; ++i)
                require(values[i] == expected(start + i), "range differs from expected parents");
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
    if (root) {
        for (size_t i = 0; i < depth; ++i) {
            ids.push_back(static_cast<IdT>(i));
            values.push_back(static_cast<IdT>(next(i)));
        }
    }
    parents.write(root ? ids.data() : nullptr, root ? values.data() : nullptr, depth);
    range(0, depth, next);
    require(parents.flatten_and_count() == 1, "deep path root count");
    range(0, depth, [](size_t) { return depth / 2; });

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

}  // namespace

int main(int argc, char** argv) {
    yclust::mpi::MpiSession session(&argc, &argv);
    yclust::mpi::MpiGrid grid;
    omp_set_num_threads(1);
    check<uint32_t>(grid);
    check<uint64_t>(grid);
    if (!grid.rank()) std::cout << "Sharded direct parents and flattened forests match expectations.\n";
}
