#include "yclust/mpi/cascade_shards.hpp"
#include "yclust/mpi/boundary_rehome.hpp"

#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <unistd.h>
#include <vector>

namespace {

using namespace yclust::mpi;

void require(bool ok, const char* message) {
    if (ok) return;
    std::cerr << "Cascade shard test failed: " << message << '\n';
    MPI_Abort(MPI_COMM_WORLD, 1);
    std::abort();
}

void fixture(const MpiGrid& grid, DistSeqStore& input) {
    int pid = getpid();
    MPI_Bcast(&pid, 1, MPI_INT, 0, grid.comm());
    const auto path = std::filesystem::temp_directory_path() /
                      ("yclust-cascade-" + std::to_string(pid) + ".fa");
    if (!grid.rank()) {
        // Four 75-byte ranges. Record 5 occupies the whole third range
        // after its header, leaving rank 2 without a single input record.
        std::ofstream out(path);
        const int lengths[] = {7, 8, 19, 13, 9, 12, 17, 11, 15};
        for (int i = 0; i < 9; ++i)
            out << '>' << i << ' ' << std::string(20 - lengths[i] + (i == 5 ? 75 : 0), 'x') << '\n'
                << std::string(lengths[i], 'A') << '\n';
        out.close();
        require(out.good(), "cannot create input");
    }
    grid.barrier();
    DistIngestOptions opts;
    opts.verbose = opts.publish_shm = false;
    input.open_or_ingest(grid, path, opts);
    require(input.shard_offsets() == std::vector<uint64_t>{0, 3, 6, 6, 9}, "unexpected input cuts");
    grid.barrier();
    if (!grid.rank()) std::filesystem::remove(path);
}

template<class IdT>
void check_writeback(const MpiGrid& grid, const DistSeqStore& input) {
    using Ids = std::vector<IdT>;
    const int rank = grid.rank();
    ParentShards<IdT> parents(grid);
    CascadeShards<IdT> state(grid, input, parents, 2, false, [](CascadeOp, size_t, uint64_t) {});
    auto check = [&](const Ids& all) {
        const auto& cuts = input.shard_offsets();
        require(state.local() == Ids(all.begin() + cuts[rank], all.begin() + cuts[rank+1]),
                "incorrect assignments after batched writeback");
    };

    // The worker with an empty input shard sends several waves to every
    // nonempty owner. Two owners have no assignments of their own to send.
    Ids ids, reps;
    if (rank == 2) {
        ids = {0, 1, 2, 3, 4, 5, 6};
        reps = {8, 0, 1, 2, 3, 4, 5};
    } else if (rank == 3) {
        ids = {7, 8};
        reps = {6, 8};
    }
    state.template collect<3>(ids, reps);
    state.collect({}, {});
    check({8, 0, 1, 2, 3, 4, 5, 6, 8});

    if (rank < 3) state.template collect<3>({static_cast<IdT>(6+rank)}, {0});
    else state.template collect<3>({}, {});
    check({8, 0, 1, 2, 3, 4, 0, 0, 0});

    // Only one caller is unsorted. All ranks must take the same fallback.
    if (!rank) state.collect({4, 3}, {8, 7});
    else if (rank == 3) state.collect({2}, {7});
    else state.collect({}, {});
    check({8, 0, 7, 7, 8, 4, 0, 0, 0});

    for (const auto& bad : {Ids{}, Ids{9}}) {
        bool rejected = false;
        try {
            if (rank == 2) state.collect({1}, bad);
            else if (!rank) state.collect({0}, {0});
            else state.collect({}, {});
        } catch (const CollectiveValidationError&) { rejected = true; }
        require(rejected, "writeback validation did not fail collectively");
        check({8, 0, 7, 7, 8, 4, 0, 0, 0});
    }
}

void check_writeback_plan(const MpiGrid& grid) {
    using namespace cascade_detail;
    // Use counts only. Exercise >32-bit peer and relay loads without
    // allocating the corresponding assignments.
    constexpr uint64_t n = 1ull << 33;
    std::vector<uint64_t> counts(grid.size());
    require(writeback_peak(grid, counts) == 0, "empty writeback");
    if (grid.rank() == 0) counts[2] = n;
    if (grid.rank() == 1) counts[0] = n;
    // Both flows pass through lane zero of the first group on a 2D grid.
    require(writeback_peak(grid, counts) == (grid.num_groups() == 1 ? n : 2*n),
            "first hop load ignored");
    counts.assign(grid.size(), 0);
    if (grid.rank()) counts[0] = n;
    require(writeback_peak(grid, counts) == (grid.size()-1)*n, "receive skew ignored");
    // About 54% of 39B ordinals, balanced across the workers.
    constexpr uint64_t assigned = 21'060'000'000ull;
    require(writeback_waves(assigned/256, 256) == 20 &&
            writeback_waves(assigned/1024, 1024) == 5, "writeback waves did not scale with workers");
}

template<class IdT>
void check_cascade(const MpiGrid& grid, const DistSeqStore& input) {
    using Ids = std::vector<IdT>;
    using Op = CascadeOp;
    const int rank = grid.rank();
    ParentShards<IdT> parents(grid);
    CascadeShards<IdT> state(grid, input, parents, 2, false, [](Op, size_t, uint64_t) {});
    auto command = [&](Op op, size_t n, uint64_t arg, auto invoke) {
        if (!rank) invoke();
        else state.serve(op, n, arg);
    };
    auto advance = [&](const Ids& expected) {
        command(Op::Advance, 0, 1, [&] { state.advance(true); });
        require(state.active_count() == expected.size(), "active count");
        Ids local;
        for (auto id : expected)
            if (id >= input.shard_offsets()[rank] && id < input.shard_offsets()[rank + 1])
                local.push_back(id);
        require(state.active() && *state.active() == local, "input-owner active subset");
        command(Op::Sample, 0, 0, [&] { require(state.sample() == expected, "stable active order"); });
    };
    require(!state.active() && state.active_count() == 9, "initial full pass");
    // The middle owner receives changes despite having no basin assignments.
    if (!rank) state.collect({4, 7}, {3, 6});
    else if (rank == 3) state.collect({0, 1}, {3, 3});
    else state.collect({}, {});
    advance({2, 3, 5, 6, 8});
    command(Op::Translate, 5, 0, [&] {
        Ids ids{8, 2, 6, 8, 3};
        state.translate(ids.data(), ids.size());
        require(ids == Ids{4, 0, 3, 4, 1}, "unstable pass numbering");
    });
    command(Op::Translate, 1, 0, [&] {
        IdT inactive = 4;
        try { state.translate(&inactive, 1); }
        catch (const std::logic_error&) { return; }
        require(false, "inactive ID accepted");
    });
    command(Op::Write, 2, 0, [&] {
        const IdT ids[] = {3, 5}, reps[] = {6, 2};
        state.write(ids, reps, 2);
    });
    advance({2, 6, 8});  // Owner 1 now has no active representatives.
    const auto meta = state.fetch_meta(rank == 1 ? Ids{} : Ids{2, 6, 8});
    require(meta.size() == (rank == 1 ? 0u : 3u), "metadata reply length");
    if (!meta.empty()) {
        require(meta[0].weight == 2 && meta[0].min_len == 12 && meta[0].max_len == 19, "root 2");
        require(meta[1].weight == 6 && meta[1].min_len == 7 && meta[1].max_len == 17, "merged subtree");
        require(meta[2].weight == 1 && meta[2].min_len == 15 && meta[2].max_len == 15, "singleton");
    }

    // CC shards are balanced in pass order, independent of input ownership.
    parents.reset(3);
    const IdT source = 1, target = 0;
    parents.write(rank ? nullptr : &source, rank ? nullptr : &target, 1);
    const Ids active{2, 6, 8};
    const Ids parent_active(active.begin() + parents.begin_id(rank),
                            active.begin() + parents.begin_id(rank + 1));
    state.parent_active(&parent_active);
    yclust::PipelineStats stats;
    command(Op::Emit, 0, 1, [&] {
        require(state.emit_components(stats, true) == 2, "pass-local component count");
        require(stats.non_singleton_basins == 1 && stats.sequences_in_basins == 2 &&
                stats.basin_max == 2 && stats.basin_top5[1] == 0, "last-pass basin sizes");
    });
    command(Op::Read, 5, 0, [&] {
        Ids ids{0, 3, 6, 2, 3}, out(ids.size());
        state.read(ids.data(), out.data(), ids.size());
        require(out == Ids{3, 6, 2, 2, 6}, "direct chain 0 -> 3 -> 6 -> 2");
    });
    command(Op::Flatten, 0, 1, [&] {
        require(state.flatten(true) == 5, "multi-hop count");
    });
    auto multi = state.take_boundary_members();
    std::sort(multi.begin(), multi.end());
    Ids expected;
    for (IdT member : Ids{0, 1, 3, 4, 7}) {
        if (member < input.shard_offsets()[rank] || member >= input.shard_offsets()[rank+1]) continue;
        expected.push_back(member);
        require(state.local()[member-input.shard_offsets()[rank]] == 2, "wrong boundary root");
    }
    require(multi == expected && state.take_boundary_members().empty(), "multi-hop boundary ownership");
    if (!rank) {
        IdT invalid = 9, rep;
        try { state.read(&invalid, &rep, 1); require(false, "invalid lookup accepted"); }
        catch (const std::out_of_range&) {}
    }
    bool rejected = false;
    try {
        command(Op::Write, 1, 0, [&] {
            IdT invalid = 9, valid = 0;
            state.write(&valid, &invalid, 1);
        });
    } catch (const CollectiveValidationError&) { rejected = true; }
    require(rejected, "invalid representative accepted");
    command(Op::Range, 8, 1, [&] {
        Ids out(8);
        state.read_range(1, out.data(), out.size());
        require(out == Ids{2, 2, 2, 2, 2, 2, 2, 8}, "flattened range");
    });
    command(Op::Summary, 0, 0, [&] {
        state.summarize(stats);
        require(stats.total_sequences == 9 && stats.total_clusters == 2 &&
                stats.singleton_clusters == 1 && stats.largest_cluster_size == 8 &&
                stats.basin_max == 2, "final statistics or pass statistics overwritten");
    });
}

template<class IdT>
void check_boundary_rehome(const MpiGrid& grid, const DistSeqStore& input) {
    using Ids = std::vector<IdT>;
    const OrdinalSource source(grid, input, 256, false);
    const yclust::SeqProvider provider(source, 2, true, input.global_residues());
    const auto profile = yclust::SimilarityProfile::from_similarity(0.50f);
    ParentShards<IdT> parents(grid);
    CascadeShards<IdT> state(grid, input, parents, 2, false, [](CascadeOp, size_t, uint64_t) {});

    // Two cross-shard sibling groups, one singleton and an empty input owner.
    // Submit local members in reverse order. The first group exceeds the
    // two-row prefetch window and must still be clustered as a whole.
    Ids expected{0, 1, 0, 1, 4, 4, 0, 1, 0};
    const size_t lo = input.global_id_offset(), hi = lo + input.local_num_sequences();
    Ids ids, reps;
    std::vector<std::pair<IdT, IdT>> drifted, assignments;
    for (size_t i = lo; i < hi; ++i) {
        ids.push_back(i);
        reps.push_back(expected[i]);
        if (expected[i] != i) drifted.emplace_back(expected[i], i);
    }
    state.collect(ids, reps);
    std::reverse(drifted.begin(), drifted.end());
    rehome_boundary(grid, provider, source, state, profile, drifted, 2);

    yclust::LocalGreedyClustererT<IdT> greedy(profile, provider);
    yclust::GreedyClusterWorkspaceT<IdT> workspace;
    for (const auto& group : {Ids{2, 6, 8}, Ids{3, 7}, Ids{5}})
        greedy.cluster_group(group.data(), group.size(), workspace, assignments);
    for (const auto& [member, rep] : assignments) expected[member] = rep;
    require(expected[2] == expected[6] && expected[5] == 5, "expected cross-shard merge and singleton");
    const Ids local(expected.begin() + lo, expected.begin() + hi);
    require(state.local() == local, "boundary rehoming differs from whole-group greedy");
    drifted.clear();
    rehome_boundary(grid, provider, source, state, profile, drifted, 2);
    require(state.local() == local, "empty boundary rehoming changed assignments");
}

template<class IdT>
void check_stats(const MpiGrid& grid, const DistSeqStore& input) {
    // Both senders contribute to every large basin. All counters belong to
    // the first shard. Include threshold ties and duplicated largest sizes.
    const unsigned sizes[] = {1, 2, 3, 4, 5, 5, 8, 16, 256, 1024, 1025, 10000, 10001, 100000, 100001, 100001};
    std::vector<IdT> ids;
    IdT id = 0;
    for (auto n : sizes) {
        if (!grid.rank()) ids.insert(ids.end(), n - n/2, id);
        if (grid.rank() == 3) ids.insert(ids.end(), n/2, id);
        ++id;
    }
    yclust::PipelineStats stats;
    stats.total_sequences = 9;
    summarize_shards(grid, input, ids.data(), ids.size(), stats, 2, true);
    require(stats.total_sequences == 9 && stats.non_singleton_basins == 15 &&
            stats.sequences_in_basins == 322351, "non-singleton population");
    require(stats.basins_gt_1k == 6 && stats.basins_gt_10k == 4 && stats.basins_gt_100k == 2,
            "strict size thresholds");
    const uint32_t top[] = {100001, 100001, 100000, 10001, 10000};
    require(std::equal(top, top+5, stats.basin_top5) && stats.basin_p50 == 256 &&
            stats.basin_p90 == 100000 && stats.basin_p99 == 100001, "order statistics");
    ids.clear();
    if (!grid.rank()) ids.push_back(0);  // Fewer IDs than owners.
    summarize_shards(grid, input, ids.data(), ids.size(), stats, 2, true);
    require(!stats.non_singleton_basins && !stats.sequences_in_basins && !stats.basin_p50 &&
            !stats.basin_max && !stats.basin_top5[4], "stale basin statistics");
}

}  // namespace

int main(int argc, char** argv) {
    using namespace yclust::mpi;
    MpiSession session(&argc, &argv, MPI_THREAD_MULTIPLE);
    MpiGrid grid(MPI_COMM_WORLD, 0, 1);
    require(grid.size() == 4, "expected four ranks");
    DistSeqStore input;
    fixture(grid, input);
    check_writeback_plan(grid);
    check_writeback<uint32_t>(grid, input);
    check_writeback<uint64_t>(grid, input);
    {
        MpiGrid two_dimensional(MPI_COMM_WORLD, 2, 1);
        check_writeback_plan(two_dimensional);
        check_writeback<uint64_t>(two_dimensional, input);
    }
    MPI_Comm subset = MPI_COMM_NULL;
    MPI_Comm_split(grid.comm(), grid.rank() < 3 ? 0 : MPI_UNDEFINED, grid.rank(), &subset);
    if (subset != MPI_COMM_NULL) {
        // The first of two groups has a tail lane at rank 1. A sender in
        // each group targets this group, with the second targeting its tail.
        MpiGrid ragged(subset, 2, 1);
        std::vector<uint64_t> counts(3);
        if (ragged.rank()) counts[ragged.rank()-1] = 7;
        require(cascade_detail::writeback_peak(ragged, counts) == 14, "tail lane ignored");
        MPI_Comm_free(&subset);
    }
    check_cascade<uint32_t>(grid, input);
    check_cascade<uint64_t>(grid, input);
    check_boundary_rehome<uint32_t>(grid, input);
    check_boundary_rehome<uint64_t>(grid, input);
    check_stats<uint32_t>(grid, input);
    check_stats<uint64_t>(grid, input);
    if (!grid.rank()) std::cout << "Distributed cascade state and statistics match.\n";
}
