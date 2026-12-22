#include "aastore/store.hpp"
#include "yclust/align/exact_sw.hpp"
#include "yclust/core/profile.hpp"
#include "yclust/engine/pipeline.hpp"
#include "yclust/mpi/dist_pipeline.hpp"
#include "yclust/mpi/dist_store.hpp"
#include "yclust/mpi/mpi_grid.hpp"
#include "yclust/mpi/memory_plan.hpp"
#include "yclust/mpi/sharded_uf.hpp"
#include "yclust/store/seq_provider.hpp"

#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <map>
#include <numeric>
#include <random>
#include <set>
#include <sstream>
#include <string>
#include <unordered_map>
#include <vector>

#define YCLUST_MPI_REQUIRE(cond)                                                            \
    do {                                                                                    \
        if (!(cond)) {                                                                      \
            std::cerr << "[MPI FAIL rank=" << world_rank_dbg << "] " << __FILE__ << ":"     \
                      << __LINE__ << ": " #cond << "\n";                                    \
            MPI_Abort(MPI_COMM_WORLD, 1);                                                   \
        }                                                                                   \
    } while (0)

namespace {

int world_rank_dbg = 0;

std::string random_protein(size_t len, std::mt19937_64& rng) {
    constexpr const char* kAA = "ACDEFGHIKLMNPQRSTVWY";
    std::string s(len, 'A');
    for (size_t i = 0; i < len; ++i) s[i] = kAA[rng() % 20];
    return s;
}

std::string evolve_homolog(const std::string& ancestor, double mut_prob, std::mt19937_64& rng) {
    constexpr const char* kGroups[] = {"ILVM", "DE", "KR", "FY", "ST", "NQ", "AG"};
    std::string out = ancestor;
    std::uniform_real_distribution<double> u(0.0, 1.0);
    for (size_t i = 0; i < out.size(); ++i) {
        if (u(rng) < mut_prob) {
            bool replaced = false;
            for (const char* g : kGroups) {
                std::string_view gv(g);
                if (gv.find(out[i]) != std::string_view::npos && gv.size() > 1) {
                    char next_c = gv[rng() % gv.size()];
                    if (next_c == out[i]) next_c = gv[(gv.find(out[i]) + 1) % gv.size()];
                    out[i] = next_c;
                    replaced = true;
                    break;
                }
            }
            if (!replaced) {
                constexpr const char* kAA = "ACDEFGHIKLMNPQRSTVWY";
                out[i] = kAA[rng() % 20];
            }
        }
    }
    return out;
}

// Parse TSV `<member>\t<rep>` on Rank 0 and audit 100% of pairs with Exact Smith-Waterman!
void audit_tsv_exact_sw_on_rank0(const std::filesystem::path& tsv_path,
                                 const std::unordered_map<std::string, std::string>& name_to_seq,
                                 float min_sim,
                                 float min_cov,
                                 yclust::CoverageMode cov_mode,
                                 size_t& out_num_clusters,
                                 size_t& out_total_rows) {
    std::ifstream ifs(tsv_path);
    YCLUST_MPI_REQUIRE(static_cast<bool>(ifs));

    std::unordered_map<std::string, std::string> mem_to_rep;
    std::set<std::string> reps;
    std::string m, r;
    while (ifs >> m >> r) {
        YCLUST_MPI_REQUIRE(name_to_seq.count(m) > 0);
        YCLUST_MPI_REQUIRE(name_to_seq.count(r) > 0);
        YCLUST_MPI_REQUIRE(mem_to_rep.emplace(m, r).second);  // No duplicate member rows!
        reps.insert(r);
    }
    out_total_rows = mem_to_rep.size();
    out_num_clusters = reps.size();
    YCLUST_MPI_REQUIRE(out_total_rows == name_to_seq.size());

    // Partition idempotency: every chosen representative MUST map to itself!
    for (const auto& rep_name : reps) {
        YCLUST_MPI_REQUIRE(mem_to_rep[rep_name] == rep_name);
    }

    // Exact full-matrix Gotoh Smith-Waterman purity check on all non-singleton pairs!
    yclust::ScratchArena sw_arena(2ULL << 20);
    for (const auto& [mem_name, rep_name] : mem_to_rep) {
        if (mem_name == rep_name) continue;
        sw_arena.reset();
        const std::string& q = name_to_seq.at(mem_name);
        const std::string& t = name_to_seq.at(rep_name);
        const auto sw = yclust::align::exact_smith_waterman(
            q, t, min_sim - 1e-3f, min_cov - 1e-4f, cov_mode, sw_arena);
        YCLUST_MPI_REQUIRE(sw.passed);
    }
}

void test_ultra_scale_seed_schedule() {
    auto p50 = yclust::SimilarityProfile::from_similarity(0.50f, 0.80f);
    // At 707M, weight stays <= 10; at 100B..1T low-entropy metagenome, weight smoothly scales to 13..14!
    p50.configure_adaptive_schedule(707000000ULL, 3.85, true);
    YCLUST_MPI_REQUIRE(p50.seed_weight >= 8 && p50.seed_weight <= 11);

    auto p1t = yclust::SimilarityProfile::from_similarity(0.50f, 0.80f);
    p1t.configure_adaptive_schedule(1000000000000ULL, 3.20, true);
    YCLUST_MPI_REQUIRE(p1t.seed_weight >= 13 && p1t.seed_weight <= 14);
    YCLUST_MPI_REQUIRE(p1t.seed_span == 16);
    YCLUST_MPI_REQUIRE(p1t.seed_plan.bits_per_slot == 4);
}

void test_flat_known_5bit_pull(int ranks) {
    using yclust::mpi::DistSeqStore;
    using yclust::mpi::PulledPackedSeqBatch;
    // Force one group even for the three- and four-rank tests on a single host.
    yclust::mpi::MpiGrid grid(MPI_COMM_WORLD, /*group_size_hint=*/ranks);
    YCLUST_MPI_REQUIRE(grid.num_groups() == 1);

    // Recreate each owner's prefix independently at the requester. Include a
    // genuine local ID of zero and IDs that cannot be carried in 32 bits.
    constexpr uint64_t high_bit = 1ULL << 40;
    constexpr size_t hot_count = 16387;
    auto append_prefix = [](PulledPackedSeqBatch& batch, int owner, size_t count) {
        std::mt19937_64 rng(12345u + owner);
        if (batch.byte_offsets.empty()) batch.byte_offsets.push_back(0);
        for (size_t i = 0; i < count; ++i) {
            const uint64_t lid = i == 0 ? 0 : high_bit + i;
            const uint32_t len = i == 8 ? 65534u : 1u + static_cast<uint32_t>(i % 97);
            batch.gids.push_back(yclust::make_global_id(owner, lid));
            batch.residue_lengths.push_back(len);
            const size_t pos = batch.packed_bytes.size();
            batch.packed_bytes.resize(pos + DistSeqStore::packed_byte_length(len));
            DistSeqStore::pack_5bit_sequence(random_protein(len, rng), batch.packed_bytes.data() + pos);
            batch.byte_offsets.push_back(batch.packed_bytes.size());
        }
    };
    PulledPackedSeqBatch local;
    append_prefix(local, grid.rank(), hot_count);
    auto lookup = [&](uint64_t lid, uint32_t& len, const uint8_t*& ptr, size_t& bytes) {
        const size_t i = static_cast<size_t>(lid & ~high_bit);
        if (i >= local.size() || yclust::local_of(local.gids[i]) != lid) {
            len = 0;
            ptr = nullptr;
            bytes = 0;
            return;
        }
        len = local.residue_lengths[i];
        ptr = local.packed_ptr(i);
        bytes = local.packed_size(i);
    };
    auto check_pull = [&](const PulledPackedSeqBatch& expected, int threads) {
        YCLUST_MPI_REQUIRE(expected.size() <= (8u << 20) / ranks);
        YCLUST_MPI_REQUIRE(expected.packed_bytes.size() <= (1u << 30) / ranks);
        for (bool nonblocking : {false, true}) {
            PulledPackedSeqBatch actual;
            actual.gids = expected.gids;
            actual.residue_lengths = expected.residue_lengths;
            actual.packed_bytes.assign(16, 0xff);  // A reused buffer, including on an empty requester.
            yclust::mpi::BucketTransferStats stats;
            grid.pull_known_5bit_sequences(actual, lookup, threads, &stats, nonblocking);
            YCLUST_MPI_REQUIRE(actual.gids == expected.gids);
            YCLUST_MPI_REQUIRE(actual.residue_lengths == expected.residue_lengths);
            YCLUST_MPI_REQUIRE(actual.byte_offsets == expected.byte_offsets);
            YCLUST_MPI_REQUIRE(actual.packed_bytes == expected.packed_bytes);
            YCLUST_MPI_REQUIRE(stats.request_s >= 0 && stats.pack_s >= 0 && stats.reply_s >= 0);
            YCLUST_MPI_REQUIRE(stats.wait_s >= 0 && stats.wait_s <= stats.request_s + stats.reply_s + 1e-9);
            if (!nonblocking) YCLUST_MPI_REQUIRE(stats.wait_s == 0);
        }
    };

    PulledPackedSeqBatch empty;
    empty.byte_offsets = {0};
    check_pull(empty, 1);
    if (ranks < 2) return;

    // Rank zero serves overlapping requests without issuing any. The other
    // ranks also pull shorter prefixes from distinct owners, in GID order.
    PulledPackedSeqBatch expected = empty;
    if (grid.rank() != 0) {
        append_prefix(expected, 0, hot_count - grid.rank() % 3);
        for (int owner = 1; owner < ranks; ++owner) {
            if (owner != grid.rank()) append_prefix(expected, owner, 9 + (2 * owner + grid.rank()) % 5);
        }
    }
    check_pull(expected, 2);

    // Two and three residues both occupy two bytes. Only rank 1 supplies an
    // incorrect length, but even ranks with no traffic must see the rejection.
    PulledPackedSeqBatch valid = empty;
    if (grid.rank() == 1) append_prefix(valid, 0, 3);
    for (bool nonblocking : {false, true}) {
        // A zero length fails before request exchange. A mismatched length
        // fails at the owner after request completion and before reply posting.
        for (uint32_t bad_length : {0u, 3u}) {
            auto bad = valid;
            if (grid.rank() == 1) bad.residue_lengths[1] = bad_length;
            bool rejected = false;
            try {
                grid.pull_known_5bit_sequences(bad, lookup, 2, nullptr, nonblocking);
            } catch (const yclust::mpi::CollectiveValidationError&) {
                rejected = true;
            }
            YCLUST_MPI_REQUIRE(rejected);
        }
    }
    // A clean transfer on the same communicator must still complete.
    check_pull(valid, 1);
}

void test_collective_memory_refusal() {
#ifdef __linux__
    using namespace yclust::mpi;
    // Split the node into independent shared groups. Only the last rank
    // asks for an impossible input shard. No payload is actually allocated.
    MpiGrid grid(MPI_COMM_WORLD, 2, 2);
    bool rejected = false;
    try {
        memory_detail::check_input_allocation(grid, grid.rank() == grid.size() - 1 ? 1ULL << 60 : 1);
    } catch (const CollectiveValidationError& e) {
        rejected = std::string(e.what()).find("[MPI memory] insufficient memory") != std::string::npos;
    }
    YCLUST_MPI_REQUIRE(rejected);
    // All ranks must have left the failing collective together.
    memory_detail::check_input_allocation(grid, 0);
#endif
}

void test_2d_grid_and_sharded_sv_uf() {
    // Force ragged 2D grid (`group_size_hint = 2`) so even P = 3 exercises ragged tail-lane Hop 3!
    yclust::mpi::MpiGrid grid(MPI_COMM_WORLD, 2);

    struct TestMsg {
        int src;
        int dst;
        uint64_t payload;
    };
    std::vector<TestMsg> out;
    for (int dst = 0; dst < grid.size(); ++dst) {
        for (int k = 0; k < 17; ++k) {
            out.push_back(TestMsg{
                grid.rank(), dst,
                (static_cast<uint64_t>(grid.rank()) << 32) | (static_cast<uint64_t>(dst) << 16) | k});
        }
    }
    std::vector<TestMsg> recv;
    grid.route_2d_pods(
        out.data(), out.size(),
        [](const TestMsg& m) noexcept { return m.dst; },
        recv);
    YCLUST_MPI_REQUIRE(recv.size() == static_cast<size_t>(grid.size()) * 17u);
    for (const auto& m : recv) {
        YCLUST_MPI_REQUIRE(m.dst == grid.rank());
    }

    // Verify ShardedSVUnionFind against exact sequential connected components on a tricky multi-hop graph!
    namespace fs = std::filesystem;
    const fs::path tmp_fa =
        fs::temp_directory_path() / ("yclust_mpi_uf_np" + std::to_string(grid.size()) + ".fa");
    std::vector<std::string> seqs(120);
    {
        std::mt19937_64 rng(12345);
        for (size_t i = 0; i < seqs.size(); ++i) {
            seqs[i] = random_protein(100 + (i * 7) % 90, rng);
        }
        if (grid.rank() == 0) {
            std::ofstream ofs(tmp_fa);
            for (size_t i = 0; i < seqs.size(); ++i) {
                ofs << ">u_" << i << "\n" << seqs[i] << "\n";
            }
        }
    }
    grid.barrier();

    yclust::mpi::DistSeqStore store;
    store.open_or_ingest(grid, tmp_fa, {2, false, true, false});
    YCLUST_MPI_REQUIRE(store.global_num_sequences() == 120ULL);

    // Also test 2D relay-deduplicated 5-bit pull across all 120 sequences from every rank!
    struct GidIdx {
        uint64_t global_ord;
        yclust::GlobalSeqId gid;
    };
    struct RoutedGidIdx {
        int dst;
        uint32_t pad;
        uint64_t global_ord;
        yclust::GlobalSeqId gid;
    };
    std::vector<GidIdx> my_gids(store.local_num_sequences());
    for (size_t i = 0; i < my_gids.size(); ++i) {
        my_gids[i] = GidIdx{store.global_id_offset() + i, store.local_to_global_id(i)};
    }
    std::vector<GidIdx> all_gids;
    std::vector<RoutedGidIdx> bcast_items;
    for (int r = 0; r < grid.size(); ++r) {
        for (const auto& gi : my_gids) {
            bcast_items.push_back(RoutedGidIdx{r, 0u, gi.global_ord, gi.gid});
        }
    }
    std::vector<RoutedGidIdx> recv_gi;
    grid.route_2d_pods(
        bcast_items.data(), bcast_items.size(),
        [](const RoutedGidIdx& p) noexcept { return p.dst; },
        recv_gi);
    all_gids.resize(recv_gi.size());
    for (size_t i = 0; i < recv_gi.size(); ++i) {
        all_gids[i] = GidIdx{recv_gi[i].global_ord, recv_gi[i].gid};
    }
    std::sort(all_gids.begin(), all_gids.end(),
              [](const GidIdx& a, const GidIdx& b) noexcept { return a.global_ord < b.global_ord; });
    YCLUST_MPI_REQUIRE(all_gids.size() == 120u);

    std::vector<yclust::GlobalSeqId> req_sorted(120);
    for (size_t i = 0; i < 120; ++i) req_sorted[i] = all_gids[i].gid;
    std::sort(req_sorted.begin(), req_sorted.end());

    yclust::mpi::PulledPackedSeqBatch pbatch;
    grid.pull_5bit_sequences(
        req_sorted.data(), req_sorted.size(),
        [&](uint64_t lid, uint32_t& rlen, const uint8_t*& ptr, size_t& bytes) {
            store.packed_slice(lid, rlen, ptr, bytes);
        },
        pbatch);
    yclust::ScratchArena u_arena(65536);
    for (size_t i = 0; i < 120; ++i) {
        u_arena.reset();
        const auto sv = yclust::mpi::DistSeqStore::unpack_into_arena(
            pbatch.packed_ptr(i), pbatch.residue_lengths[i], u_arena);
        // Find global_ord for `req_sorted[i]`
        for (const auto& gi : all_gids) {
            if (gi.gid == req_sorted[i]) {
                YCLUST_MPI_REQUIRE(sv == seqs[gi.global_ord]);
                break;
            }
        }
    }

    // Build deterministic random multi-hop graph edges distributed across ranks
    std::vector<std::pair<size_t, size_t>> raw_edges = {
        {0, 47}, {47, 93}, {93, 12}, {12, 118}, {5, 66}, {66, 31}, {31, 105},
        {2, 19}, {19, 88}, {88, 47}, {70, 71}, {71, 72}, {72, 73}, {73, 74}};
    std::vector<yclust::mpi::DistUfEdge> my_uf_edges;
    for (size_t e = 0; e < raw_edges.size(); ++e) {
        if (static_cast<int>(e % static_cast<size_t>(grid.size())) == grid.rank()) {
            const size_t a = raw_edges[e].first;
            const size_t b = raw_edges[e].second;
            my_uf_edges.push_back(yclust::mpi::DistUfEdge{
                all_gids[a].gid, all_gids[b].gid,
                static_cast<uint32_t>(seqs[a].size()),
                static_cast<uint32_t>(seqs[b].size())});
        }
    }

    yclust::mpi::ShardedSVUnionFind duf;
    duf.init_all(store);
    duf.apply_edges_and_flatten(grid, my_uf_edges, 2);

    // Sequential reference connected components with identical `is_better_canonical_root`
    std::vector<size_t> seq_cc(120);
    std::iota(seq_cc.begin(), seq_cc.end(), 0u);
    auto find_seq = [&](size_t x) {
        while (seq_cc[x] != x) x = seq_cc[x];
        return x;
    };
    for (const auto& [a, b] : raw_edges) {
        size_t ra = find_seq(a);
        size_t rb = find_seq(b);
        if (ra != rb) {
            if (yclust::mpi::is_better_canonical_root(
                    all_gids[ra].gid, static_cast<uint32_t>(seqs[ra].size()),
                    all_gids[rb].gid, static_cast<uint32_t>(seqs[rb].size()))) {
                seq_cc[rb] = ra;
            } else {
                seq_cc[ra] = rb;
            }
        }
    }
    for (size_t i = 0; i < store.local_num_sequences(); ++i) {
        const size_t gord = static_cast<size_t>(store.global_id_offset() + i);
        const yclust::GlobalSeqId expected_root = all_gids[find_seq(gord)].gid;
        YCLUST_MPI_REQUIRE(duf.parent_gid(i) == expected_root);
    }

    grid.barrier();
    if (grid.rank() == 0) fs::remove_all(tmp_fa);
}

void test_end_to_end_modes_cascade_megabasin_shortfrag_and_ckpt(const yclust::mpi::DistPipelineOptions& defaults) {
    yclust::mpi::MpiGrid grid(MPI_COMM_WORLD, 2);
    namespace fs = std::filesystem;
    const fs::path work_dir =
        fs::temp_directory_path() / ("yclust_mpi_e2e_np" + std::to_string(grid.size()));
    if (grid.rank() == 0) {
        fs::remove_all(work_dir);
        fs::create_directories(work_dir);
    }
    grid.barrier();

    const fs::path fa_path = work_dir / "input.fa";
    const fs::path aastore_dir = work_dir / "input.aastore";
    const fs::path dist_db_dir = work_dir / "input.dist_aastore";

    std::unordered_map<std::string, std::string> name_to_seq;
    {
        std::mt19937_64 rng(90210);
        std::vector<std::pair<std::string, std::string>> records;

        // 12 superfamilies x (2 subfamilies x 8 copies = 16) = 192 homologs + 16 singletons = 208 sequences,
        // PLUS 12 short exact/96% contained fragments (for `--cov-mode 1` cross-rank absorption)!
        for (int fam = 0; fam < 12; ++fam) {
            const std::string anc = random_protein(250 + (fam % 4) * 12, rng);
            const std::string sub1 = evolve_homolog(anc, 0.19, rng);
            const std::string sub2 = evolve_homolog(anc, 0.21, rng);
            for (int c = 0; c < 8; ++c) {
                records.emplace_back("fam" + std::to_string(fam) + "_a_" + std::to_string(c),
                                     evolve_homolog(sub1, 0.03, rng));
            }
            for (int c = 0; c < 8; ++c) {
                records.emplace_back("fam" + std::to_string(fam) + "_b_" + std::to_string(c),
                                     evolve_homolog(sub2, 0.03, rng));
            }
            // Add a 95-aa contained fragment from the middle of `sub1`
            records.emplace_back("frag_" + std::to_string(fam),
                                 evolve_homolog(sub1.substr(60, 95), 0.02, rng));
        }
        for (int s = 0; s < 16; ++s) {
            records.emplace_back("sing_" + std::to_string(s), random_protein(210 + s * 4, rng));
        }

        for (const auto& [nm, sq] : records) name_to_seq[nm] = sq;
        if (grid.rank() == 0) {
            {
                std::ofstream ofs(fa_path);
                for (const auto& [nm, sq] : records) {
                    ofs << ">" << nm << " synthetic_desc_" << nm << "\n" << sq << "\n";
                }
            }
            aastore::BuildOptions bopts{};
            bopts.threads = 2;
            bopts.overwrite = true;
            bopts.write_names = true;
            bopts.write_descriptions = true;
            yclust::build_aastore_from_fasta(fa_path, aastore_dir, bopts);
        }
    }
    grid.barrier();

    // Build `.dist_aastore` across MPI ranks
    yclust::mpi::DistSeqStore::build_dist_aastore(
        grid, fa_path, dist_db_dir, true, {2, true, true, false});

    // 1. Test `s = 0.90` SetCover (Mode 0) directly from uncompressed FASTA + POSIX Grid Wave TSV + `--rep-fasta`
    {
        yclust::mpi::DistSeqStore store_fa;
        store_fa.open_or_ingest(grid, fa_path, {2, true, true, false});
        YCLUST_MPI_REQUIRE(store_fa.global_num_sequences() == name_to_seq.size());

        yclust::mpi::DistPipelineOptions dopts = defaults;
        dopts.base.similarity = 0.90f;
        dopts.base.coverage = 0.80f;
        dopts.base.cluster_mode = yclust::ClusterMode::SetCover;
        dopts.base.threads = 2;
        dopts.base.verbose = false;
        dopts.keep_descriptions = true;

        std::vector<yclust::GlobalSeqId> rep90;
        const auto st90 = yclust::mpi::DistClusteringPipeline::run_end_to_end(grid, store_fa, dopts, rep90);
        // Expected: 24 subfamilies + 12 short frags (blocked at cov_mode=0!) + 16 singletons = ~52 clusters
        YCLUST_MPI_REQUIRE(st90.total_clusters >= 48 && st90.total_clusters <= 56);

        const fs::path tsv90 = work_dir / "out90.tsv";
        const fs::path repfa90 = work_dir / "rep90.fa";
        yclust::mpi::DistClusteringPipeline::write_cluster_tsv(
            grid, store_fa, rep90, tsv90, yclust::OutputFormat::YClustMemberRep, 2, false);
        yclust::mpi::DistClusteringPipeline::write_rep_fasta(
            grid, store_fa, rep90, repfa90, 2, true, false);
        grid.barrier();

        if (grid.rank() == 0) {
            size_t ncl = 0, nrows = 0;
            audit_tsv_exact_sw_on_rank0(
                tsv90, name_to_seq, 0.90f, 0.80f, yclust::CoverageMode::Bidirectional, ncl, nrows);
            YCLUST_MPI_REQUIRE(ncl == st90.total_clusters);

            // Check `--rep-fasta` has exact `ncl` headers and preserved descriptions
            std::ifstream ffa(repfa90);
            size_t header_cnt = 0;
            std::string line;
            while (std::getline(ffa, line)) {
                if (!line.empty() && line[0] == '>') {
                    ++header_cnt;
                    YCLUST_MPI_REQUIRE(line.find("synthetic_desc_") != std::string::npos);
                }
            }
            YCLUST_MPI_REQUIRE(header_cnt == ncl);
        }
    }

    // 2. Test `s = 0.50` Multi-Pass Cascade + Forced Mega-Basin Hub-Canopy (`mega_basin_threshold = 12`)
    //    + Checkpoint/Resume from `.dist_aastore`!
    {
        yclust::mpi::DistSeqStore store_dist;
        store_dist.open_or_ingest(grid, dist_db_dir, {2, false, true, false});

        const fs::path ckpt_dir = work_dir / "ckpt50";
        yclust::mpi::DistPipelineOptions dopts = defaults;
        dopts.base.similarity = 0.50f;
        dopts.base.coverage = 0.80f;
        dopts.base.cluster_mode = yclust::ClusterMode::SetCover;
        dopts.base.threads = 2;
        dopts.base.verbose = false;
        dopts.mega_basin_threshold = 12;  // Forces 16-member superfamilies through Hub-Canopy Bcast!
        dopts.checkpoint_dir = ckpt_dir.string();
        dopts.sharded_engine = true;  // Test the checkpoint-capable algorithm explicitly.

        std::vector<yclust::GlobalSeqId> rep50;
        const auto st50 = yclust::mpi::DistClusteringPipeline::run_end_to_end(grid, store_dist, dopts, rep50);
        const fs::path tsv50 = work_dir / "out50.tsv";
        yclust::mpi::DistClusteringPipeline::write_cluster_tsv(
            grid, store_dist, rep50, tsv50, yclust::OutputFormat::YClustMemberRep, 2, false);
        grid.barrier();

        if (grid.rank() == 0) {
            size_t ncl = 0, nrows = 0;
            audit_tsv_exact_sw_on_rank0(
                tsv50, name_to_seq, 0.50f, 0.80f, yclust::CoverageMode::Bidirectional, ncl, nrows);
            // 12 superfamilies collapse from 24 subfamilies -> ~12-16 clusters + 12 frags + 16 singletons = ~40-44
            YCLUST_MPI_REQUIRE(ncl >= 38 && ncl <= 48);
        }

        // Delete `pass_1` checkpoint so `--resume` resumes specifically from `pass_0` (0.92 micro-core)!
        grid.barrier();
        if (grid.rank() == 0) {
            fs::remove_all(ckpt_dir / "pass_1");
        }
        grid.barrier();

        dopts.resume = true;
        std::vector<yclust::GlobalSeqId> rep50_resumed;
        const auto st50_res =
            yclust::mpi::DistClusteringPipeline::run_end_to_end(grid, store_dist, dopts, rep50_resumed);
        YCLUST_MPI_REQUIRE(st50_res.total_clusters == st50.total_clusters);
        YCLUST_MPI_REQUIRE(rep50_resumed == rep50);
    }

    // 3. Test `--cov-mode 1` (`TargetShort`) + `--cluster-mode 2` (`LongestFirst`) from `.aastore` slice:
    //    All 12 short 95-aa fragments MUST be absorbed into their full-length 250-aa parent families!
    {
        yclust::mpi::DistSeqStore store_aa;
        store_aa.open_or_ingest(grid, aastore_dir, {2, false, true, false});

        yclust::mpi::DistPipelineOptions dopts = defaults;
        dopts.base.similarity = 0.90f;
        dopts.base.coverage = 0.80f;
        dopts.base.cov_mode = yclust::CoverageMode::TargetShort;
        dopts.base.cluster_mode = yclust::ClusterMode::LongestFirst;
        dopts.base.threads = 2;
        dopts.base.verbose = false;

        std::vector<yclust::GlobalSeqId> rep_short;
        const auto st_short =
            yclust::mpi::DistClusteringPipeline::run_end_to_end(grid, store_aa, dopts, rep_short);
        const fs::path tsv_short = work_dir / "out_short.tsv";
        yclust::mpi::DistClusteringPipeline::write_cluster_tsv(
            grid, store_aa, rep_short, tsv_short, yclust::OutputFormat::YClustMemberRep, 2, false);
        grid.barrier();

        if (grid.rank() == 0) {
            size_t ncl = 0, nrows = 0;
            audit_tsv_exact_sw_on_rank0(
                tsv_short, name_to_seq, 0.90f, 0.80f, yclust::CoverageMode::TargetShort, ncl, nrows);
            // Notice: the 12 `frag_*` sequences are now absorbed into the 24 subfamilies (~40 clusters instead of ~52)!
            YCLUST_MPI_REQUIRE(st_short.total_clusters <= 43);
        }
    }

    // 4. Test strict Rank-Count (`P`) & Thread-Count (`-t`) byte-for-byte TSV invariance (`P = world` vs `P = 1`)
    //    plus `--mpi-round-sync` mode across both `s = 0.90` and `s = 0.50`!
    for (bool round_sync : {false, true}) {
        for (float sim_test : {0.90f, 0.50f}) {
            yclust::mpi::DistSeqStore store_w;
            store_w.open_or_ingest(grid, fa_path, {2, false, true, false});

            yclust::mpi::DistPipelineOptions dopts = defaults;
            dopts.base.similarity = sim_test;
            dopts.base.coverage = 0.80f;
            dopts.base.cluster_mode = yclust::ClusterMode::SetCover;
            dopts.base.threads = 2;
            dopts.base.verbose = false;
            dopts.round_sync_lsh = round_sync;

            std::vector<yclust::GlobalSeqId> rep_w;
            const auto st_w = yclust::mpi::DistClusteringPipeline::run_end_to_end(grid, store_w, dopts, rep_w);
            const fs::path tsv_w = work_dir / "inv_world.tsv";
            yclust::mpi::DistClusteringPipeline::write_cluster_tsv(
                grid, store_w, rep_w, tsv_w, yclust::OutputFormat::YClustMemberRep, 2, false);
            grid.barrier();

            if (grid.rank() == 0) {
                yclust::mpi::MpiGrid self_grid(MPI_COMM_SELF);
                yclust::mpi::DistSeqStore store_1;
                store_1.open_or_ingest(self_grid, fa_path, {1, false, true, false});

                yclust::mpi::DistPipelineOptions dopts1 = dopts;
                dopts1.base.threads = 1;
                std::vector<yclust::GlobalSeqId> rep_1;
                const auto st_1 =
                    yclust::mpi::DistClusteringPipeline::run_end_to_end(self_grid, store_1, dopts1, rep_1);
                YCLUST_MPI_REQUIRE(st_1.total_clusters == st_w.total_clusters);

                const fs::path tsv_1 = work_dir / "inv_self.tsv";
                yclust::mpi::DistClusteringPipeline::write_cluster_tsv(
                    self_grid, store_1, rep_1, tsv_1, yclust::OutputFormat::YClustMemberRep, 1, false);

                std::ifstream fw(tsv_w, std::ios::binary);
                std::ifstream f1(tsv_1, std::ios::binary);
                const std::string bytes_w((std::istreambuf_iterator<char>(fw)), std::istreambuf_iterator<char>());
                const std::string bytes_1((std::istreambuf_iterator<char>(f1)), std::istreambuf_iterator<char>());
                YCLUST_MPI_REQUIRE(bytes_w == bytes_1);
            }
            grid.barrier();
        }
    }

    // 5. Test Lazy On-Demand Header/Description Loading (`load_names = false, keep_descriptions = false`)
    //    across FASTA, `.aastore`, and `.dist_aastore` (both 1:1 and re-sharded), PLUS 2D-Grid Group-Aggregator
    //    `--sharded-output` (`GridPosixWaveWriter`) byte-for-byte concatenation identity!
    {
        auto read_all_bytes = [](const fs::path& p) -> std::string {
            std::ifstream ifs(p, std::ios::binary);
            return std::string((std::istreambuf_iterator<char>(ifs)), std::istreambuf_iterator<char>());
        };

        auto concat_sharded_manifest = [&](const fs::path& dir_path, int expected_parts) -> std::string {
            const fs::path mf = dir_path / "manifest.txt";
            YCLUST_MPI_REQUIRE(fs::exists(mf));
            std::ifstream mfs(mf);
            std::string line;
            int declared_parts = -1;
            uint64_t declared_bytes = 0;
            std::vector<std::pair<uint64_t, std::string>> parts;
            while (std::getline(mfs, line)) {
                if (line.empty()) continue;
                std::istringstream iss(line);
                std::string tag;
                iss >> tag;
                if (tag == "num_parts") {
                    iss >> declared_parts;
                } else if (tag == "total_bytes") {
                    iss >> declared_bytes;
                } else if (tag == "part") {
                    int idx = -1;
                    uint64_t recs = 0, pbytes = 0;
                    std::string rel;
                    iss >> idx >> recs >> pbytes >> rel;
                    YCLUST_MPI_REQUIRE(idx == static_cast<int>(parts.size()));
                    parts.emplace_back(pbytes, rel);
                }
            }
            YCLUST_MPI_REQUIRE(declared_parts == expected_parts);
            YCLUST_MPI_REQUIRE(static_cast<int>(parts.size()) == expected_parts);

            std::string joined;
            joined.reserve(static_cast<size_t>(declared_bytes));
            for (const auto& [pbytes, rel] : parts) {
                const std::string chunk = read_all_bytes(dir_path / rel);
                YCLUST_MPI_REQUIRE(chunk.size() == static_cast<size_t>(pbytes));
                joined.append(chunk);
            }
            YCLUST_MPI_REQUIRE(joined.size() == static_cast<size_t>(declared_bytes));
            return joined;
        };

        std::string ref_tsv90_bytes;
        std::string ref_repfa90_bytes;
        if (grid.rank() == 0) {
            ref_tsv90_bytes = read_all_bytes(work_dir / "out90.tsv");
            ref_repfa90_bytes = read_all_bytes(work_dir / "rep90.fa");
            YCLUST_MPI_REQUIRE(!ref_tsv90_bytes.empty());
            YCLUST_MPI_REQUIRE(!ref_repfa90_bytes.empty());
        }

        const std::vector<std::pair<std::string, fs::path>> lazy_sources = {
            {"fa", fa_path},
            {"aastore", aastore_dir},
            {"dist", dist_db_dir},
        };
        const int expected_io_groups = grid.shm_ranks_contiguous() ? grid.num_nodes() : grid.size();

        for (const auto& [tag, src_path] : lazy_sources) {
            yclust::mpi::DistSeqStore store_lazy;
            store_lazy.open_or_ingest(grid, src_path, {2, false, false, false});
            if (store_lazy.local_num_sequences() > 0) {
                YCLUST_MPI_REQUIRE(!store_lazy.has_names());
                YCLUST_MPI_REQUIRE(!store_lazy.has_descriptions());
            }

            yclust::mpi::DistPipelineOptions dopts = defaults;
            dopts.base.similarity = 0.90f;
            dopts.base.coverage = 0.80f;
            dopts.base.cluster_mode = yclust::ClusterMode::SetCover;
            dopts.base.threads = 2;
            dopts.base.verbose = false;
            dopts.keep_descriptions = true;

            std::vector<yclust::GlobalSeqId> rep_lazy;
            (void)yclust::mpi::DistClusteringPipeline::run_end_to_end(grid, store_lazy, dopts, rep_lazy);
            if (store_lazy.local_num_sequences() > 0) {
                // Headers MUST remain unloaded throughout LSH & FinalCluster!
                YCLUST_MPI_REQUIRE(!store_lazy.has_names());
                YCLUST_MPI_REQUIRE(!store_lazy.has_descriptions());
            }

            const fs::path lazy_tsv = work_dir / ("lazy_" + tag + ".tsv");
            const fs::path lazy_repfa = work_dir / ("lazy_" + tag + ".fa");
            const fs::path shard_tsv_dir = work_dir / ("shard_tsv_" + tag);
            const fs::path shard_repfa_dir = work_dir / ("shard_repfa_" + tag);

            yclust::mpi::DistClusteringPipeline::write_cluster_tsv(
                grid, store_lazy, rep_lazy, lazy_tsv, yclust::OutputFormat::YClustMemberRep, 2, false);
            if (store_lazy.local_num_sequences() > 0) {
                // `write_cluster_tsv` only loads names, NOT descriptions!
                YCLUST_MPI_REQUIRE(store_lazy.has_names());
                if (tag == "fa" || tag == "aastore") {
                    YCLUST_MPI_REQUIRE(!store_lazy.has_descriptions());
                }
            }

            yclust::mpi::DistClusteringPipeline::write_rep_fasta(
                grid, store_lazy, rep_lazy, lazy_repfa, 2, true, false);
            if (store_lazy.local_num_sequences() > 0) {
                YCLUST_MPI_REQUIRE(store_lazy.has_descriptions());
            }

            // The forced 2D routing grid must not change node-local writers.
            yclust::mpi::DistClusteringPipeline::write_cluster_tsv(
                grid, store_lazy, rep_lazy, shard_tsv_dir, yclust::OutputFormat::YClustMemberRep, 2, true);
            yclust::mpi::DistClusteringPipeline::write_rep_fasta(
                grid, store_lazy, rep_lazy, shard_repfa_dir, 2, true, true);
            grid.barrier();

            if (grid.rank() == 0) {
                YCLUST_MPI_REQUIRE(read_all_bytes(lazy_tsv) == ref_tsv90_bytes);
                YCLUST_MPI_REQUIRE(read_all_bytes(lazy_repfa) == ref_repfa90_bytes);
                YCLUST_MPI_REQUIRE(concat_sharded_manifest(shard_tsv_dir, expected_io_groups) == ref_tsv90_bytes);
                YCLUST_MPI_REQUIRE(concat_sharded_manifest(shard_repfa_dir, expected_io_groups) == ref_repfa90_bytes);
            }
            grid.barrier();
        }

        // Also test re-sharded `.dist_aastore` lazy header/description reload (`P_build = world` -> `P_open = 1`)!
        if (grid.rank() == 0 && grid.size() > 1) {
            yclust::mpi::MpiGrid self_grid(MPI_COMM_SELF);
            yclust::mpi::DistSeqStore store_reshard;
            store_reshard.open_or_ingest(self_grid, dist_db_dir, {1, false, false, false});
            YCLUST_MPI_REQUIRE(!store_reshard.has_names());
            YCLUST_MPI_REQUIRE(!store_reshard.has_descriptions());

            yclust::mpi::DistPipelineOptions dopts = defaults;
            dopts.base.similarity = 0.90f;
            dopts.base.coverage = 0.80f;
            dopts.base.cluster_mode = yclust::ClusterMode::SetCover;
            dopts.base.threads = 1;
            dopts.base.verbose = false;

            std::vector<yclust::GlobalSeqId> rep_rs;
            (void)yclust::mpi::DistClusteringPipeline::run_end_to_end(self_grid, store_reshard, dopts, rep_rs);
            const fs::path rs_tsv = work_dir / "lazy_reshard.tsv";
            const fs::path rs_fa = work_dir / "lazy_reshard.fa";
            yclust::mpi::DistClusteringPipeline::write_cluster_tsv(
                self_grid, store_reshard, rep_rs, rs_tsv, yclust::OutputFormat::YClustMemberRep, 1, false);
            yclust::mpi::DistClusteringPipeline::write_rep_fasta(
                self_grid, store_reshard, rep_rs, rs_fa, 1, true, false);
            YCLUST_MPI_REQUIRE(read_all_bytes(rs_tsv) == ref_tsv90_bytes);
            YCLUST_MPI_REQUIRE(read_all_bytes(rs_fa) == ref_repfa90_bytes);
        }
        grid.barrier();

        // 6. Test <=100-Node Cluster Topology Mode (`group_size_hint = 0` -> 1-hop direct RDMA,
        //    `max_shm_group_size = 2` -> multi-node SMP SHM windows + cross-epoch/cross-pass `RemotePivotCache`
        //    + node-aligned `shm_comm` `--sharded-output`) across BOTH `s = 0.90` and multi-pass `s = 0.50`!
        {
            yclust::mpi::MpiGrid cluster_grid(MPI_COMM_WORLD, /*group_size_hint=*/0, /*max_shm_group_size=*/2);
            YCLUST_MPI_REQUIRE(cluster_grid.num_groups() == 1);
            if (cluster_grid.size() > 2) {
                YCLUST_MPI_REQUIRE(cluster_grid.num_nodes() >= 2);
            }

            yclust::mpi::DistSeqStore store_cl;
            store_cl.open_or_ingest(cluster_grid, fa_path, {2, false, false, false});
            if (cluster_grid.size() > 2) {
                YCLUST_MPI_REQUIRE(!store_cl.all_shards_local_or_shm());
            }

            // 6a. `s = 0.90` + node-aligned `--sharded-output` must match `ref_tsv90_bytes` & `ref_repfa90_bytes`!
            {
                yclust::mpi::DistPipelineOptions dopts = defaults;
                dopts.base.similarity = 0.90f;
                dopts.base.coverage = 0.80f;
                dopts.base.cluster_mode = yclust::ClusterMode::SetCover;
                dopts.base.threads = 2;
                dopts.base.verbose = false;
                dopts.keep_descriptions = true;

                std::vector<yclust::GlobalSeqId> rep_cl90;
                (void)yclust::mpi::DistClusteringPipeline::run_end_to_end(cluster_grid, store_cl, dopts, rep_cl90);

                const fs::path cl_shard_tsv = work_dir / "cl_node_shard_tsv90";
                const fs::path cl_shard_fa = work_dir / "cl_node_shard_fa90";
                yclust::mpi::DistClusteringPipeline::write_cluster_tsv(
                    cluster_grid, store_cl, rep_cl90, cl_shard_tsv, yclust::OutputFormat::YClustMemberRep, 2, true);
                yclust::mpi::DistClusteringPipeline::write_rep_fasta(
                    cluster_grid, store_cl, rep_cl90, cl_shard_fa, 2, true, true);
                cluster_grid.barrier();

                const int exp_node_writers =
                    (cluster_grid.size() > cluster_grid.num_nodes() &&
                     cluster_grid.shm_ranks_contiguous())
                        ? cluster_grid.num_nodes()
                        : cluster_grid.size();
                if (cluster_grid.rank() == 0) {
                    YCLUST_MPI_REQUIRE(concat_sharded_manifest(cl_shard_tsv, exp_node_writers) == ref_tsv90_bytes);
                    YCLUST_MPI_REQUIRE(concat_sharded_manifest(cl_shard_fa, exp_node_writers) == ref_repfa90_bytes);
                }
                cluster_grid.barrier();

                // Force an error only on the manifest writer. All other
                // ranks must leave the writer with the same error.
                const auto blocked = work_dir / "blocked_manifest";
                if (!cluster_grid.rank()) fs::create_directories(blocked / "manifest.txt");
                cluster_grid.barrier();
                bool rejected = false;
                try {
                    yclust::mpi::DistClusteringPipeline::write_cluster_tsv(
                        cluster_grid, store_cl, rep_cl90, blocked, yclust::OutputFormat::YClustMemberRep, 2, true);
                } catch (const yclust::mpi::CollectiveValidationError&) {
                    rejected = true;
                }
                YCLUST_MPI_REQUIRE(rejected);
            }

            // 6b. Multi-pass `s = 0.50` cascade + `BoundaryCheck` with cross-pass `RemotePivotCache`
            //     must match single-rank `P = 1` byte-for-byte!
            {
                yclust::mpi::DistPipelineOptions dopts50 = defaults;
                dopts50.base.similarity = 0.50f;
                dopts50.base.coverage = 0.80f;
                dopts50.base.cluster_mode = yclust::ClusterMode::SetCover;
                dopts50.base.threads = 2;
                dopts50.base.verbose = false;

                std::vector<yclust::GlobalSeqId> rep_cl50;
                (void)yclust::mpi::DistClusteringPipeline::run_end_to_end(cluster_grid, store_cl, dopts50, rep_cl50);
                const fs::path cl_tsv50 = work_dir / "cl_node_out50.tsv";
                yclust::mpi::DistClusteringPipeline::write_cluster_tsv(
                    cluster_grid, store_cl, rep_cl50, cl_tsv50, yclust::OutputFormat::YClustMemberRep, 2, false);
                cluster_grid.barrier();

                if (cluster_grid.rank() == 0) {
                    yclust::mpi::MpiGrid self_grid(MPI_COMM_SELF);
                    yclust::mpi::DistSeqStore store_s1;
                    store_s1.open_or_ingest(self_grid, fa_path, {1, false, false, false});
                    dopts50.base.threads = 1;
                    std::vector<yclust::GlobalSeqId> rep_s1;
                    (void)yclust::mpi::DistClusteringPipeline::run_end_to_end(self_grid, store_s1, dopts50, rep_s1);
                    const fs::path s1_tsv50 = work_dir / "cl_self_out50.tsv";
                    yclust::mpi::DistClusteringPipeline::write_cluster_tsv(
                        self_grid, store_s1, rep_s1, s1_tsv50, yclust::OutputFormat::YClustMemberRep, 1, false);
                    YCLUST_MPI_REQUIRE(read_all_bytes(cl_tsv50) == read_all_bytes(s1_tsv50));
                }
                cluster_grid.barrier();
            }

            // 6c. Deep twilight `s = 0.40` (12-AA profile, `band_width = 48`, dual 12-AA spaced-6-mer
            //     consolidation) must achieve 100% Exact-SW purity AND match single-node & `P = 1` byte-for-byte!
            {
                yclust::mpi::DistPipelineOptions dopts40 = defaults;
                dopts40.base.similarity = 0.40f;
                dopts40.base.coverage = 0.80f;
                dopts40.base.cluster_mode = yclust::ClusterMode::SetCover;
                dopts40.base.threads = 2;
                dopts40.base.verbose = false;

                std::vector<yclust::GlobalSeqId> rep_cl40;
                const auto st40 =
                    yclust::mpi::DistClusteringPipeline::run_end_to_end(cluster_grid, store_cl, dopts40, rep_cl40);
                const fs::path cl_tsv40 = work_dir / "cl_node_out40.tsv";
                yclust::mpi::DistClusteringPipeline::write_cluster_tsv(
                    cluster_grid, store_cl, rep_cl40, cl_tsv40, yclust::OutputFormat::YClustMemberRep, 2, false);
                cluster_grid.barrier();

                if (cluster_grid.rank() == 0) {
                    size_t ncl40 = 0, nrows40 = 0;
                    audit_tsv_exact_sw_on_rank0(
                        cl_tsv40, name_to_seq, 0.40f, 0.80f, yclust::CoverageMode::Bidirectional, ncl40, nrows40);
                    YCLUST_MPI_REQUIRE(ncl40 == st40.total_clusters);

                    // Compare against MPI `P = 1` (`MPI_COMM_SELF`)
                    yclust::mpi::MpiGrid self_grid(MPI_COMM_SELF);
                    yclust::mpi::DistSeqStore store_s1;
                    store_s1.open_or_ingest(self_grid, fa_path, {1, false, false, false});
                    dopts40.base.threads = 1;
                    std::vector<yclust::GlobalSeqId> rep_s1;
                    (void)yclust::mpi::DistClusteringPipeline::run_end_to_end(self_grid, store_s1, dopts40, rep_s1);
                    const fs::path s1_tsv40 = work_dir / "cl_self_out40.tsv";
                    yclust::mpi::DistClusteringPipeline::write_cluster_tsv(
                        self_grid, store_s1, rep_s1, s1_tsv40, yclust::OutputFormat::YClustMemberRep, 1, false);
                    YCLUST_MPI_REQUIRE(read_all_bytes(cl_tsv40) == read_all_bytes(s1_tsv40));

                    // Compare against single-node `ClusteringPipeline::run_end_to_end` on `aastore_dir`
                    yclust::SeqProvider sn_prov(aastore_dir, yclust::SeqProviderOptions{64 * 1024 * 1024, 2, false});
                    yclust::PipelineOptions sn_opts = dopts40.base;
                    sn_opts.threads = 2;
                    std::vector<yclust::LocalSeqId> sn_rep40;
                    const auto sn_st40 = yclust::ClusteringPipeline::run_end_to_end(sn_prov, sn_opts, sn_rep40);
                    const fs::path sn_tsv40 = work_dir / "sn_out40.tsv";
                    yclust::ClusteringPipeline::write_cluster_tsv(
                        sn_prov, sn_rep40, sn_tsv40, yclust::OutputFormat::YClustMemberRep, 2, false);
                    YCLUST_MPI_REQUIRE(sn_st40.total_clusters == st40.total_clusters);

                    auto extract_canonical_partition = [](const fs::path& p) {
                        std::ifstream ifs(p);
                        std::unordered_map<std::string, std::vector<std::string>> cl;
                        std::string m, r;
                        while (ifs >> m >> r) cl[r].push_back(m);
                        std::vector<std::vector<std::string>> parts;
                        parts.reserve(cl.size());
                        for (auto& kv : cl) {
                            std::sort(kv.second.begin(), kv.second.end());
                            parts.push_back(std::move(kv.second));
                        }
                        std::sort(parts.begin(), parts.end());
                        return parts;
                    };
                    YCLUST_MPI_REQUIRE(extract_canonical_partition(cl_tsv40) ==
                                       extract_canonical_partition(sn_tsv40));
                }
                cluster_grid.barrier();
            }
        }
    }

    grid.barrier();
    if (grid.rank() == 0) {
        fs::remove_all(work_dir);
    }
}

}  // namespace

int main(int argc, char* argv[]) {
    yclust::mpi::MpiSession session(&argc, &argv, MPI_THREAD_MULTIPLE);
    world_rank_dbg = session.world_rank();

    test_ultra_scale_seed_schedule();
    test_flat_known_5bit_pull(session.world_size());
    test_collective_memory_refusal();
    test_2d_grid_and_sharded_sv_uf();
    yclust::mpi::DistPipelineOptions options{};
    test_end_to_end_modes_cascade_megabasin_shortfrag_and_ckpt(options);
    options.sharded_engine = true;
    test_end_to_end_modes_cascade_megabasin_shortfrag_and_ckpt(options);

    if (session.world_rank() == 0) {
        std::cout << "[PASS] Stage4 MPI Distributed Tests passed on "
                  << session.world_size() << " ranks!\n";
    }
    return 0;
}
