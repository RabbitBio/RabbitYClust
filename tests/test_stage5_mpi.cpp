#include "yclust/engine/mpi_exchange.hpp"

#include <cstdlib>
#include <iostream>
#include <utility>
#include <vector>

#define YCLUST_REQUIRE(cond)                                                               \
    do {                                                                                   \
        if (!(cond)) {                                                                     \
            std::cerr << "[FAIL] " << __FILE__ << ":" << __LINE__ << ": " #cond << "\n";   \
            MPI_Abort(MPI_COMM_WORLD, 1);                                                  \
        }                                                                                  \
    } while (0)

int main(int argc, char** argv) {
#ifndef YCLUST_HAS_MPI
    std::cout << "[SKIP] Built without YCLUST_ENABLE_MPI\n";
    return 0;
#else
    MPI_Init(&argc, &argv);

    int rank = 0;
    int nranks = 1;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &nranks);

    using namespace yclust;
    MpiPartitionExchange ex(MPI_COMM_WORLD);
    YCLUST_REQUIRE(ex.rank() == rank);
    YCLUST_REQUIRE(ex.num_ranks() == nranks);

    // 1. Test Hierarchical Local Hot-Bucket Pre-Condensation + Cross-Rank Routing:
    // Every rank generates 500 redundant copies of a hot viral k-mer `0xCAFEBABE0001ULL` under the
    // SAME prior_root, plus 1 unique homolog on `0xDEADBEEF1234ULL`.
    std::vector<SketchRouteTuple> tuples;
    const GlobalSeqId my_hot_root = make_global_id(static_cast<uint16_t>(rank), 0);
    for (uint32_t i = 0; i < 500; ++i) {
        tuples.push_back(SketchRouteTuple{
            PackedSketch::pack(0x0000CAFEBABE0001ULL << 16, 42),
            make_global_id(static_cast<uint16_t>(rank), i),
            my_hot_root,
            static_cast<uint16_t>(300 + (i % 10)),
            0});
    }
    tuples.push_back(SketchRouteTuple{
        PackedSketch::pack(0x0000DEADBEEF1234ULL << 16, 15),
        make_global_id(static_cast<uint16_t>(rank), 500),
        make_global_id(static_cast<uint16_t>(rank), 500),
        250,
        0});

    ex.route_round_tuples(/*round_idx=*/0, tuples);

    // 498 of the 500 hot copies MUST have been dropped locally BEFORE MPI_Alltoallv!
    YCLUST_REQUIRE(ex.last_precondensed_dropped() == 498);

    // Across all ranks, total surviving routed tuples must equal `nranks * (2 + 1) = 3 * nranks`!
    const uint64_t total_routed = ex.all_reduce_sum(tuples.size());
    YCLUST_REQUIRE(total_routed == static_cast<uint64_t>(3 * nranks));

    // 2. Test Multi-Hop Distributed Shiloach-Vishkin / Label-Propagation DSU across all shards!
    constexpr uint64_t kLocalN = 100;
    DistributedLabelPropDSU dsu(kLocalN, MPI_COMM_WORLD);
    YCLUST_REQUIRE(dsu.count_components() == kLocalN * static_cast<uint64_t>(nranks));

    // Chain component A across ALL ranks: `(r, 5) -- (r+1, 5)` and `(r, 5) -- (r, 20)`!
    std::vector<std::pair<GlobalSeqId, GlobalSeqId>> edges;
    edges.emplace_back(make_global_id(static_cast<uint16_t>(rank), 5),
                       make_global_id(static_cast<uint16_t>(rank), 20));
    if (rank + 1 < nranks) {
        edges.emplace_back(make_global_id(static_cast<uint16_t>(rank), 5),
                           make_global_id(static_cast<uint16_t>(rank + 1), 5));
    }

    const uint64_t merged1 = dsu.commit_validated_edges(edges.data(), edges.size());
    const uint64_t expected_merged1 = static_cast<uint64_t>(2 * nranks - 1);
    YCLUST_REQUIRE(merged1 == expected_merged1);

    // Every rank's vertex 5 and vertex 20 MUST have converged to exact root `(shard=0, local=5)`!
    const GlobalSeqId expected_chain_root = make_global_id(0, 5);
    YCLUST_REQUIRE(dsu.find_root(make_global_id(static_cast<uint16_t>(rank), 5)) == expected_chain_root);
    YCLUST_REQUIRE(dsu.find_root(make_global_id(static_cast<uint16_t>(rank), 20)) == expected_chain_root);

    // Round 2: merge an already-formed local pair `(rank, 50) -- (rank, 60)` on last rank into `(rank, 20)`!
    std::vector<std::pair<GlobalSeqId, GlobalSeqId>> edges_r2a;
    if (rank == nranks - 1) {
        edges_r2a.emplace_back(make_global_id(static_cast<uint16_t>(rank), 50),
                               make_global_id(static_cast<uint16_t>(rank), 60));
    }
    dsu.commit_validated_edges(edges_r2a.data(), edges_r2a.size());

    std::vector<std::pair<GlobalSeqId, GlobalSeqId>> edges_r2b;
    if (rank == nranks - 1) {
        // Connect `(last_rank, 60)` (whose parent is `(last_rank, 50)`) to `(last_rank, 20)` (whose parent is `(0, 5)`)!
        edges_r2b.emplace_back(make_global_id(static_cast<uint16_t>(rank), 60),
                               make_global_id(static_cast<uint16_t>(rank), 20));
    }
    dsu.commit_validated_edges(edges_r2b.data(), edges_r2b.size());

    if (rank == nranks - 1) {
        YCLUST_REQUIRE(dsu.find_root(make_global_id(static_cast<uint16_t>(rank), 50)) == expected_chain_root);
        YCLUST_REQUIRE(dsu.find_root(make_global_id(static_cast<uint16_t>(rank), 60)) == expected_chain_root);
    }

    if (rank == 0) {
        std::cout << "[PASS] Stage 5 MPI PartitionExchange (hot-bucket pre-condensation) & "
                  << "DistributedLabelPropDSU verified across " << nranks << " MPI ranks!\n";
    }

    MPI_Finalize();
    return 0;
#endif
}
