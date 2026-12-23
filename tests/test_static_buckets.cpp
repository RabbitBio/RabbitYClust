#include "yclust/engine/basin_executor.hpp"
#include "yclust/mpi/sketch_shards.hpp"
#include "yclust/mpi/static_buckets.hpp"

#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <vector>

namespace {
using namespace yclust;
using namespace yclust::mpi;

void require(bool ok, const char* message, uint64_t ordinal = 0) {
    if (ok) return;
    std::cerr << "Static bucket test failed at ordinal " << ordinal << ": " << message << '\n';
    MPI_Abort(MPI_COMM_WORLD, 1);
    std::abort();
}

template<class Id>
void exercise(const MpiGrid& grid, StaticBuckets& balance, unsigned waves, bool movable = true) {
    using Entry = typename SketchShards<Id>::Entry;
    const auto row = [](uint64_t i) {
        const Id id = static_cast<Id>((sizeof(Id) == 8 ? 38000000000ULL : 3000000000ULL) + i);
        return Entry{id + 2000000u, id, Id(id + 1000000u), uint32_t(400 + i % 601), uint16_t(i % 347)};
    };
    std::vector<Entry> entries;
    std::vector<RangeSpan> spans;
    std::vector<uint64_t> ordinals;
    // Reference offsets index the synthetic row stream. One oversized bucket
    // precedes a larger bucket with three slices sharing the same eight heads.
    constexpr uint32_t head = 4097;
    std::vector<RangeSpan> expected{{head+8, 2040, 8, head}, {head+2048, 2040, 8, head},
                                    {head+4088, 64, 8, head}, {0, head}};
    uint64_t next = expected[2].offset + expected[2].length;
    if (!grid.rank()) {
        for (uint64_t i = 0; i < next; ++i) entries.push_back(row(i));
        ordinals = {3, 0, 1, 2};
        for (auto id : ordinals) spans.push_back(expected[id]);
    }
    // Rank 0 owns 512 ordinary buckets per wave, ranks 1 and 2 own 32
    // each, and rank 3 starts empty. Keep the bucket sizes nonincreasing.
    for (unsigned i = 0; movable && i < 576 * waves; ++i) {
        const int owner = i < 512 * waves ? 0 : i < 544 * waves ? 1 : 2;
        const uint32_t n = 32 - i / (48 * waves);
        if (owner == grid.rank()) {
            ordinals.push_back(expected.size());
            spans.push_back({entries.size(), n});
            for (uint32_t j = 0; j < n; ++j) entries.push_back(row(next+j));
        }
        expected.push_back({next, n});
        next += n;
    }
    balance.rebalance(entries, spans, ordinals, waves, 2);
    require(spans.size() == ordinals.size(), "span count");
    std::vector<uint64_t> seen(expected.size()), totals(expected.size());
    uint64_t moved = 0, shared = UINT64_MAX;
    for (size_t i = 0; i < spans.size(); ++i) {
        const auto id = ordinals[i];
        require(id < expected.size(), "invalid ordinal", id);
        ++seen[id];
        const auto& s = spans[i];
        const auto& ref = expected[id];
        require(s.length == ref.length && s.head_count == ref.head_count, "bucket shape", id);
        if (id < 4) require(!grid.rank(), "pinned bucket moved", id);
        else if (id < 4 + 512 * waves && grid.rank()) ++moved;
        const auto check = [&](uint64_t offset, uint64_t first, uint32_t count) {
            require(offset <= entries.size() && count <= entries.size()-offset, "invalid offset", id);
            for (uint32_t j = 0; j < count; ++j) {
                const auto& a = entries[offset+j];
                const auto b = row(first+j);
                require(a.key == b.key && a.sub == b.sub && a.real == b.real &&
                        a.length == b.length && a.pos == b.pos, "member order or fields", id);
            }
        };
        if (s.head_count) {
            if (shared == UINT64_MAX) shared = s.head_offset;
            require(shared == s.head_offset, "lost shared head", id);
            // BucketEdgeIndex indexes the shared pivots through the first slice.
            if (!id) require(s.offset == shared + s.head_count, "detached shared head", id);
            check(s.head_offset, ref.head_offset, s.head_count);
        }
        check(s.offset, ref.offset, s.length);
    }
    grid.allreduce_sum_u64_array(seen.data(), totals.data(), totals.size());
    for (size_t i = 0; i < totals.size(); ++i) require(totals[i] == 1, "missing or duplicate span", i);
    require((grid.allreduce_sum_u64(moved) > 0) == movable, "unexpected migration");

    entries.clear();
    spans.clear();
    ordinals.clear();
    balance.rebalance(entries, spans, ordinals, waves, 2);
    require(entries.empty() && spans.empty() && ordinals.empty(), "stale data on empty partition");
}
}  // namespace

int main(int argc, char** argv) {
    yclust::mpi::MpiSession session(&argc, &argv);
    yclust::mpi::MpiGrid grid(MPI_COMM_WORLD, 0, 1);
    require(grid.size() == 4, "requires four ranks");
    yclust::mpi::StaticBuckets balance(grid);
    exercise<uint32_t>(grid, balance, 1);
    exercise<uint64_t>(grid, balance, 4);
    exercise<uint32_t>(grid, balance, 4, false);
}
