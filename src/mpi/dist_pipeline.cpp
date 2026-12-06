#include "yclust/mpi/dist_pipeline.hpp"

#ifdef YCLUST_HAS_MPI

#include "ips2ra.hpp"
#include "yclust/align/banded_align.hpp"
#include "yclust/align/diag_filter.hpp"
#include "yclust/align/simd_banded_sw.hpp"
#include "yclust/cluster/edge_validator.hpp"
#include "yclust/cluster/greedy_clusterer.hpp"
#include "yclust/mpi/sharded_uf.hpp"
#include "yclust/sketch/khf_sketcher.hpp"
#include "yclust/sketch/kmer_blacklist.hpp"

#include <omp.h>

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <queue>
#include <stdexcept>
#include <unordered_map>

namespace yclust::mpi {

namespace {

#pragma pack(push, 1)
struct LshRouteTuple {
    uint64_t epoch_key;      // `(uint64_t(round_id) << 48) | hkey48`
    GlobalSeqId seq_gid;
    GlobalSeqId prior_root;
    uint32_t seq_len;
    uint16_t pos16;
    uint16_t pad;
};
static_assert(sizeof(LshRouteTuple) == 32, "LshRouteTuple must be 32 bytes");

struct PivotAlignTask {
    GlobalSeqId member_gid;
    GlobalSeqId pivot_gid;
    int32_t diag;
    uint32_t pivot_len;
};
static_assert(sizeof(PivotAlignTask) == 24, "PivotAlignTask must be 24 bytes");

struct BasinCountMsg {
    GlobalSeqId root_gid;
    uint64_t count;
};

struct BasinWorkerMsg {
    GlobalSeqId root_gid;
    uint32_t worker_rank;
    uint32_t total_count;
};

struct ShippedMemberHdr {
    GlobalSeqId basin_root;
    GlobalSeqId member_gid;
    CentroidSubtreeMeta sub_meta;
    uint32_t residue_len;
    uint32_t packed_bytes;
};
static_assert(sizeof(ShippedMemberHdr) == 32, "ShippedMemberHdr must be 32 bytes");

struct ShippedSeedEdge {
    GlobalSeqId basin_root;
    GlobalSeqId u;
    GlobalSeqId v;
    uint16_t id_q15;
    uint16_t pad1;
    uint32_t dst_worker;
};
static_assert(sizeof(ShippedSeedEdge) == 32, "ShippedSeedEdge must be 32 bytes");

struct RepAssignMsg {
    GlobalSeqId member_gid;
    GlobalSeqId rep_gid;
};

struct SubtreeAggMsg {
    GlobalSeqId rep_gid;
    uint32_t weight;
    uint16_t min_len;
    uint16_t max_len;
};
#pragma pack(pop)

struct EpochRange {
    uint32_t r_begin;
    uint32_t r_end;
};

std::vector<EpochRange> build_superstep_epochs(uint32_t total_rounds) {
    std::vector<EpochRange> out;
    if (total_rounds == 0) return out;
    const uint32_t cuts[5] = {
        0u,
        std::min<uint32_t>(2u, total_rounds),
        std::min<uint32_t>(8u, total_rounds),
        std::min<uint32_t>(24u, total_rounds),
        total_rounds};
    for (int i = 0; i < 4; ++i) {
        if (cuts[i] < cuts[i + 1]) {
            out.push_back(EpochRange{cuts[i], cuts[i + 1]});
        }
    }
    return out;
}

std::string sharded_part_rel_path(int rank, const char* prefix, const char* ext) {
    const int grp = rank / 256;
    char buf[160];
    std::snprintf(buf, sizeof(buf), "group_%04d/%s_%06d%s", grp, prefix, rank, ext);
    return std::string(buf);
}

void write_mpi_io_collective(const MpiGrid& grid,
                             const std::filesystem::path& output_path,
                             const char* local_data,
                             uint64_t local_bytes) {
    if (grid.rank() == 0 && !output_path.parent_path().empty()) {
        std::filesystem::create_directories(output_path.parent_path());
    }
    grid.barrier();

    const uint64_t my_off = grid.exscan_sum_u64(local_bytes);
    const uint64_t total_bytes = grid.allreduce_sum_u64(local_bytes);

    MPI_File fh = MPI_FILE_NULL;
    const int rc = MPI_File_open(
        grid.comm(), output_path.c_str(),
        MPI_MODE_CREATE | MPI_MODE_WRONLY, MPI_INFO_NULL, &fh);
    if (rc != MPI_SUCCESS) {
        throw std::runtime_error("MPI_File_open failed for: " + output_path.string());
    }
    MPI_File_set_size(fh, static_cast<MPI_Offset>(total_bytes));

    // Collective `MPI_File_write_at_all` in <= 512 MiB waves so `int count` never overflows 2 GiB!
    constexpr uint64_t kWaveMax = 1ULL << 29;
    const uint64_t max_local = grid.allreduce_max_u64(local_bytes);
    const uint64_t num_waves = std::max<uint64_t>(1ULL, (max_local + kWaveMax - 1ULL) / kWaveMax);
    static const char kDummy = 0;

    for (uint64_t w = 0; w < num_waves; ++w) {
        const uint64_t w_off = w * kWaveMax;
        const uint64_t rem = (local_bytes > w_off) ? (local_bytes - w_off) : 0ULL;
        const int chunk = static_cast<int>(std::min<uint64_t>(kWaveMax, rem));
        const char* ptr = (chunk > 0 && local_data != nullptr) ? (local_data + w_off) : &kDummy;
        const int wrc = MPI_File_write_at_all(
            fh, static_cast<MPI_Offset>(my_off + w_off), ptr, chunk, MPI_CHAR, MPI_STATUS_IGNORE);
        if (wrc != MPI_SUCCESS) {
            MPI_File_close(&fh);
            throw std::runtime_error("MPI_File_write_at_all failed on: " + output_path.string());
        }
    }
    MPI_File_close(&fh);
}

// Checkpoint helpers (`pass_<k>/group_XXXX/rank_YYYYYY.ckpt` + buddy-rank mirror)
constexpr uint64_t kCkptMagic = 0x59434D5049434B31ULL;

void save_cascade_checkpoint(const MpiGrid& grid,
                             const std::filesystem::path& ckpt_root,
                             size_t pass_idx,
                             const std::vector<GlobalSeqId>& local_rep_of,
                             const std::vector<GlobalSeqId>& pass0_rep_of) {
    if (ckpt_root.empty()) return;
    const std::filesystem::path pass_dir = ckpt_root / ("pass_" + std::to_string(pass_idx));
    const std::filesystem::path my_file =
        pass_dir / sharded_part_rel_path(grid.rank(), "rank", ".ckpt");
    if (!my_file.parent_path().empty()) {
        std::filesystem::create_directories(my_file.parent_path());
    }

    auto write_vec_file = [](const std::filesystem::path& fpath,
                             const std::vector<GlobalSeqId>& r1,
                             const std::vector<GlobalSeqId>& r0) {
        FILE* fp = std::fopen(fpath.c_str(), "wb");
        if (!fp) throw std::runtime_error("Failed writing checkpoint: " + fpath.string());
        const uint64_t magic = kCkptMagic;
        const uint64_t n = r1.size();
        const uint64_t has_r0 = (r0.size() == r1.size()) ? 1ULL : 0ULL;
        std::fwrite(&magic, sizeof(magic), 1, fp);
        std::fwrite(&n, sizeof(n), 1, fp);
        std::fwrite(&has_r0, sizeof(has_r0), 1, fp);
        if (n > 0) std::fwrite(r1.data(), sizeof(GlobalSeqId), n, fp);
        if (has_r0 && n > 0) std::fwrite(r0.data(), sizeof(GlobalSeqId), n, fp);
        std::fclose(fp);
    };
    write_vec_file(my_file, local_rep_of, pass0_rep_of);

    // Buddy-rank mirror inside `col_comm_` (`(my_lane + 1) % my_grp_size`) for node-loss resilience
    if (grid.my_group_size() > 1) {
        const int next_lane = (grid.my_lane() + 1) % grid.my_group_size();
        const int prev_lane = (grid.my_lane() + grid.my_group_size() - 1) % grid.my_group_size();
        uint64_t send_n = local_rep_of.size();
        uint64_t recv_n = 0;
        MPI_Sendrecv(&send_n, 1, MPI_UINT64_T, next_lane, 7101,
                     &recv_n, 1, MPI_UINT64_T, prev_lane, 7101,
                     grid.col_comm(), MPI_STATUS_IGNORE);
        std::vector<GlobalSeqId> buddy_r1(static_cast<size_t>(recv_n));
        if (send_n > 0 || recv_n > 0) {
            static const GlobalSeqId kDummy = 0;
            MPI_Sendrecv(
                local_rep_of.empty() ? &kDummy : local_rep_of.data(),
                static_cast<int>(std::min<uint64_t>(send_n, 1ULL << 27)), MPI_UINT64_T, next_lane, 7102,
                buddy_r1.empty() ? nullptr : buddy_r1.data(),
                static_cast<int>(std::min<uint64_t>(recv_n, 1ULL << 27)), MPI_UINT64_T, prev_lane, 7102,
                grid.col_comm(), MPI_STATUS_IGNORE);
        }
        const int prev_world = grid.coord_to_rank(grid.my_group(), prev_lane);
        const std::filesystem::path buddy_file =
            pass_dir / sharded_part_rel_path(grid.rank(), ("buddy_of_" + std::to_string(prev_world)).c_str(), ".ckpt");
        if (send_n < (1ULL << 27) && recv_n < (1ULL << 27)) {
            write_vec_file(buddy_file, buddy_r1, {});
        }
    }
    grid.barrier();
}

bool try_load_cascade_checkpoint(const MpiGrid& grid,
                                 const std::filesystem::path& ckpt_root,
                                 size_t num_passes,
                                 uint64_t expected_local_n,
                                 size_t& out_completed_pass,
                                 std::vector<GlobalSeqId>& out_local_rep_of,
                                 std::vector<GlobalSeqId>& out_pass0_rep_of) {
    if (ckpt_root.empty() || !std::filesystem::exists(ckpt_root)) return false;

    for (size_t p = num_passes; p-- > 0;) {
        const std::filesystem::path pass_dir = ckpt_root / ("pass_" + std::to_string(p));
        const std::filesystem::path my_file =
            pass_dir / sharded_part_rel_path(grid.rank(), "rank", ".ckpt");
        uint64_t ok_local = 0;
        if (std::filesystem::exists(my_file)) {
            FILE* fp = std::fopen(my_file.c_str(), "rb");
            if (fp) {
                uint64_t magic = 0, n = 0;
                if (std::fread(&magic, sizeof(magic), 1, fp) == 1 &&
                    std::fread(&n, sizeof(n), 1, fp) == 1 &&
                    magic == kCkptMagic && n == expected_local_n) {
                    ok_local = 1;
                }
                std::fclose(fp);
            }
        }
        if (grid.allreduce_sum_u64(ok_local) == static_cast<uint64_t>(grid.size())) {
            FILE* fp = std::fopen(my_file.c_str(), "rb");
            uint64_t magic = 0, n = 0, has_r0 = 0;
            if (std::fread(&magic, sizeof(magic), 1, fp) != 1 ||
                std::fread(&n, sizeof(n), 1, fp) != 1 ||
                std::fread(&has_r0, sizeof(has_r0), 1, fp) != 1) {
                std::fclose(fp);
                throw std::runtime_error("Corrupt checkpoint header: " + my_file.string());
            }
            out_local_rep_of.resize(static_cast<size_t>(n));
            if (n > 0 && std::fread(out_local_rep_of.data(), sizeof(GlobalSeqId), n, fp) != n) {
                std::fclose(fp);
                throw std::runtime_error("Truncated checkpoint payload: " + my_file.string());
            }
            if (has_r0) {
                out_pass0_rep_of.resize(static_cast<size_t>(n));
                if (n > 0 && std::fread(out_pass0_rep_of.data(), sizeof(GlobalSeqId), n, fp) != n) {
                    std::fclose(fp);
                    throw std::runtime_error("Truncated checkpoint pass0 payload: " + my_file.string());
                }
            } else {
                out_pass0_rep_of = out_local_rep_of;
            }
            std::fclose(fp);
            out_completed_pass = p;
            return true;
        }
    }
    return false;
}

// Compute aggregated `CentroidSubtreeMeta` (`weight`, `min_len`, `max_len`) for all active centroids on each shard!
void compute_active_subtree_meta(const MpiGrid& grid,
                                 const DistSeqStore& store,
                                 const std::vector<GlobalSeqId>& current_local_rep_of,
                                 std::vector<CentroidSubtreeMeta>& out_local_meta) {
    const size_t local_n = static_cast<size_t>(store.local_num_sequences());
    out_local_meta.assign(local_n, CentroidSubtreeMeta{0u, 0xFFFFu, 0u});

    std::vector<SubtreeAggMsg> msgs(local_n);
    for (size_t i = 0; i < local_n; ++i) {
        const uint16_t cl = static_cast<uint16_t>(std::min<uint32_t>(65535u, store.length(i)));
        msgs[i] = SubtreeAggMsg{current_local_rep_of[i], 1u, cl, cl};
    }
    std::sort(msgs.begin(), msgs.end(), [](const SubtreeAggMsg& a, const SubtreeAggMsg& b) noexcept {
        return a.rep_gid < b.rep_gid;
    });

    size_t wr = 0;
    size_t i = 0;
    while (i < msgs.size()) {
        SubtreeAggMsg acc = msgs[i];
        size_t j = i + 1;
        while (j < msgs.size() && msgs[j].rep_gid == acc.rep_gid) {
            acc.weight += msgs[j].weight;
            acc.min_len = std::min(acc.min_len, msgs[j].min_len);
            acc.max_len = std::max(acc.max_len, msgs[j].max_len);
            ++j;
        }
        msgs[wr++] = acc;
        i = j;
    }
    msgs.resize(wr);

    std::vector<SubtreeAggMsg> recv_msgs;
    grid.route_2d_pods(
        msgs.data(), msgs.size(),
        [](const SubtreeAggMsg& m) noexcept { return static_cast<int>(shard_of(m.rep_gid)); },
        recv_msgs);

    for (const auto& m : recv_msgs) {
        const size_t lid = static_cast<size_t>(local_of(m.rep_gid));
        auto& dst = out_local_meta[lid];
        dst.weight += m.weight;
        dst.min_len = std::min(dst.min_len, m.min_len);
        dst.max_len = std::max(dst.max_len, m.max_len);
    }
    for (size_t k = 0; k < local_n; ++k) {
        if (out_local_meta[k].weight == 0u) {
            const uint16_t cl = static_cast<uint16_t>(std::min<uint32_t>(65535u, store.length(k)));
            out_local_meta[k] = CentroidSubtreeMeta{1u, cl, cl};
        }
    }
}

// Compose `current_local_rep_of[m] = next_rep_of_active(current_local_rep_of[m])` across shards.
void compose_cascade_assignments(const MpiGrid& grid,
                                 uint16_t my_shard,
                                 const std::vector<GlobalSeqId>& active_next_rep_local,
                                 std::vector<GlobalSeqId>& inout_local_rep_of) {
    std::vector<GlobalSeqId> rem_reps;
    for (GlobalSeqId r : inout_local_rep_of) {
        if (shard_of(r) != my_shard) rem_reps.push_back(r);
    }
    std::sort(rem_reps.begin(), rem_reps.end());
    rem_reps.erase(std::unique(rem_reps.begin(), rem_reps.end()), rem_reps.end());

    struct QueryReq {
        GlobalSeqId gid;
        uint32_t requester;
        uint32_t pad;
    };
    struct QueryResp {
        GlobalSeqId gid;
        GlobalSeqId new_rep;
        uint32_t dst_rank;
        uint32_t pad;
    };
    const uint32_t me = static_cast<uint32_t>(grid.rank());
    std::vector<QueryReq> reqs(rem_reps.size());
    for (size_t i = 0; i < rem_reps.size(); ++i) reqs[i] = QueryReq{rem_reps[i], me, 0u};

    std::vector<QueryReq> in_reqs;
    grid.route_2d_pods(
        reqs.data(), reqs.size(),
        [](const QueryReq& q) noexcept { return static_cast<int>(shard_of(q.gid)); },
        in_reqs);

    std::vector<QueryResp> resps(in_reqs.size());
    for (size_t i = 0; i < in_reqs.size(); ++i) {
        const size_t lid = static_cast<size_t>(local_of(in_reqs[i].gid));
        resps[i] = QueryResp{in_reqs[i].gid, active_next_rep_local[lid], in_reqs[i].requester, 0u};
    }

    std::vector<QueryResp> recv_resps;
    grid.route_2d_pods(
        resps.data(), resps.size(),
        [](const QueryResp& r) noexcept { return static_cast<int>(r.dst_rank); },
        recv_resps);

    std::sort(recv_resps.begin(), recv_resps.end(),
              [](const QueryResp& a, const QueryResp& b) noexcept { return a.gid < b.gid; });

    for (GlobalSeqId& cur_r : inout_local_rep_of) {
        if (shard_of(cur_r) == my_shard) {
            cur_r = active_next_rep_local[static_cast<size_t>(local_of(cur_r))];
        } else {
            const auto it = std::lower_bound(
                recv_resps.begin(), recv_resps.end(), cur_r,
                [](const QueryResp& x, GlobalSeqId val) noexcept { return x.gid < val; });
            if (it != recv_resps.end() && it->gid == cur_r) {
                cur_r = it->new_rep;
            }
        }
    }
}

// Run a single similarity pass (`prof`) over active local sequences (`is_active_local[lid] == 1`),
// writing each active sequence's assigned representative `GlobalSeqId` into `out_pass_rep_local[lid]`.
void run_single_distributed_pass(const MpiGrid& grid,
                                 const DistSeqStore& store,
                                 const SimilarityProfile& prof,
                                 const DistPipelineOptions& opts,
                                 const std::vector<uint8_t>& is_active_local,
                                 const std::vector<uint64_t>& active_local_ids,
                                 uint64_t global_active_n,
                                 const std::vector<CentroidSubtreeMeta>* subtree_meta_local,
                                 std::vector<GlobalSeqId>& out_pass_rep_local,
                                 PipelineStats& io_stats,
                                 bool is_final_target_pass) {
    const int nthreads = static_cast<int>(std::max<size_t>(1, opts.base.threads));
    const uint16_t my_shard = store.my_shard_id();
    const size_t local_n = static_cast<size_t>(store.local_num_sequences());

    out_pass_rep_local.resize(local_n);
    for (size_t i = 0; i < local_n; ++i) {
        out_pass_rep_local[i] = store.local_to_global_id(i);
    }
    if (global_active_n <= 1ULL) {
        if (is_final_target_pass) io_stats.rounds_executed = 0;
        return;
    }

    // ---- Initialize KHFSketcher & Sharded Shiloach-Vishkin Union-Find ----
    KmerBlacklist blacklist;
    if (!opts.base.blacklist_path.empty()) {
        blacklist.load_from_file(opts.base.blacklist_path, prof);
    }
    SketchBuildOptions sk_opts{};
    sk_opts.min_seq_len = opts.base.min_seq_len;
    sk_opts.num_hashes_override = opts.base.max_rounds_override;
    sk_opts.threads = opts.base.threads;
    sk_opts.show_progress = false;
    sk_opts.blacklist = blacklist.empty() ? nullptr : &blacklist;

    KHFSketcher sketcher(prof, sk_opts);
    const uint32_t r_band = std::max<uint32_t>(
        1u, opts.base.hashes_per_band_override > 0 ? opts.base.hashes_per_band_override : prof.hashes_per_band);
    const uint32_t total_rounds = std::max<uint32_t>(1u, sketcher.num_hashes() / r_band);
    const auto epochs = build_superstep_epochs(total_rounds);

    ShardedSVUnionFind uf;
    uf.init_all(store);

    NegativePairCache neg_cache(21);  // 16 MiB direct-mapped memoization cache per rank

    const CoverageMode basin_cov_mode =
        (prof.cluster_mode == ClusterMode::ConnectedComponent)
            ? prof.cov_mode
            : CoverageMode::Bidirectional;
    SimilarityProfile basin_prof = prof;
    basin_prof.cov_mode = basin_cov_mode;

    const bool use_length_key = opts.base.enable_length_pos_keying &&
                                (prof.cov_mode != CoverageMode::TargetShort && prof.coverage >= 0.50f);
    const bool use_rel_pos_key =
        (use_length_key && prof.coverage >= 0.75f && global_active_n >= 250000ULL && r_band == 1u);
    const double half_log_bin = use_length_key ? -std::log(static_cast<double>(prof.coverage)) : 1.0;
    const double full_log_bin = 2.0 * half_log_bin;

    // Cap inherited LSH verified edges per rank at <= 25% of `--memory-limit` (`sizeof(VerifiedEdge64) == 24B`)
    const size_t max_inherited_edges =
        opts.base.enable_lsh_edge_inheritance
            ? std::max<size_t>(65536u, static_cast<size_t>(opts.base.memory_limit_bytes / (4ULL * sizeof(VerifiedEdge64))))
            : 0u;
    std::vector<VerifiedEdge64> inherited_edges;

    uint32_t rounds_done = 0;
    bool early_stopped = false;

    // =========================================================================
    // PHASE 1 & 2: Block-Epoch Superstep Member-Stationary LSH
    // =========================================================================
    for (size_t ep_idx = 0; ep_idx < epochs.size(); ++ep_idx) {
        const uint32_t r_beg = epochs[ep_idx].r_begin;
        const uint32_t r_end = epochs[ep_idx].r_end;
        const uint32_t r_cnt = r_end - r_beg;
        const uint32_t blk_beg = (r_beg * r_band) / 8u;
        const uint32_t blk_end = std::min<uint32_t>(sketcher.num_hashes() / 8u, ((r_end * r_band) + 7u) / 8u);
        const uint32_t num_blks = blk_end - blk_beg;

        // ---- Step A: Compute Block-8 Sketches for Epoch `[r_beg, r_end)` ----
        const auto t_sk0 = std::chrono::steady_clock::now();
        const size_t n_act = active_local_ids.size();
        const size_t lanes_in_ep = static_cast<size_t>(num_blks) * 8u;
        std::vector<PackedSketch> ep_sketches(n_act * lanes_in_ep);

        #pragma omp parallel num_threads(nthreads)
        {
            ScratchArena s_arena(1ULL << 20);
            PackedSketch blk_out[8];
            #pragma omp for schedule(dynamic, 64)
            for (size_t ai = 0; ai < n_act; ++ai) {
                s_arena.reset();
                const uint64_t lid = active_local_ids[ai];
                s_arena.ensure_capacity(static_cast<size_t>(store.length(lid)) + 256u);
                const std::string_view sv = store.decode_local_into_arena(lid, s_arena);
                PackedSketch* dst = ep_sketches.data() + ai * lanes_in_ep;
                for (uint32_t b = 0; b < num_blks; ++b) {
                    sketcher.sketch_sequence_block8(sv, blk_beg + b, blk_out);
                    std::memcpy(dst + static_cast<size_t>(b) * 8u, blk_out, 8u * sizeof(PackedSketch));
                }
            }
        }
        io_stats.sketch_seconds +=
            std::chrono::duration<double>(std::chrono::steady_clock::now() - t_sk0).count();

        // Memory-bounded MSB sub-wave partitioning inside Epoch if tuple volume is large
        const uint64_t max_local_tuples = grid.allreduce_max_u64(static_cast<uint64_t>(n_act) * r_cnt);
        const uint64_t est_tuple_bytes = max_local_tuples * sizeof(LshRouteTuple) * 3ULL;
        uint32_t sub_waves = 1u;
        if (opts.base.radix_bits > 0) {
            sub_waves = 1u << std::min<uint32_t>(6u, opts.base.radix_bits);
        } else if (opts.base.memory_limit_bytes > 0 && est_tuple_bytes > opts.base.memory_limit_bytes) {
            while (sub_waves < 64u && (est_tuple_bytes / sub_waves) > opts.base.memory_limit_bytes) {
                sub_waves <<= 1u;
            }
        }
        const uint32_t sub_wave_mask = sub_waves - 1u;

        std::vector<DistUfEdge> epoch_uf_edges;

        for (uint32_t sw_part = 0; sw_part < sub_waves; ++sw_part) {
            const auto t_sort0 = std::chrono::steady_clock::now();

            // Emit `LshRouteTuple`s for `(round in [r_beg, r_end), ai in [0, n_act))`
            std::vector<std::vector<LshRouteTuple>> th_tuples(static_cast<size_t>(nthreads));
            #pragma omp parallel num_threads(nthreads)
            {
                const int tid = omp_get_thread_num();
                auto& loc = th_tuples[static_cast<size_t>(tid)];
                loc.reserve((n_act * r_cnt) / static_cast<size_t>(nthreads * sub_waves) + 64u);

                #pragma omp for schedule(static)
                for (size_t ai = 0; ai < n_act; ++ai) {
                    const uint64_t lid = active_local_ids[ai];
                    const GlobalSeqId sgid = store.local_to_global_id(lid);
                    const GlobalSeqId proot = uf.parent_gid(lid);
                    const uint32_t slen = std::max<uint32_t>(1u, store.length(lid));
                    const PackedSketch* sk_row = ep_sketches.data() + ai * lanes_in_ep;

                    for (uint32_t rnd = r_beg; rnd < r_end; ++rnd) {
                        const uint32_t c0 = rnd * r_band - blk_beg * 8u;
                        const PackedSketch sk1 = sk_row[c0];
                        if (sk1.empty()) continue;
                        uint64_t hkey = sk1.hash48();
                        if (r_band >= 2u) {
                            const PackedSketch sk2 = sk_row[c0 + 1u];
                            if (sk2.empty()) continue;
                            hkey = simd::murmur3_fmix64(hkey, sk2.hash48()) >> 16;
                        }
                        const uint16_t pos16 = sk1.pos16();
                        if (use_length_key) {
                            const uint32_t phase4 = (rnd + (rnd / 8u)) & 3u;
                            const double round_log_phase = (phase4 & 1u) ? half_log_bin : 0.0;
                            const uint32_t round_pos_phase = ((phase4 >> 1u) & 1u);
                            const uint64_t lbin = static_cast<uint64_t>(
                                (std::log(static_cast<double>(slen)) + round_log_phase) / full_log_bin);
                            uint64_t geo_tag = lbin + 1ULL;
                            if (use_rel_pos_key && pos16 < PackedSketch::kPosOverflow) {
                                const uint32_t qpos =
                                    std::min<uint32_t>(3u, (static_cast<uint32_t>(pos16) * 4u) / slen);
                                const uint32_t pbin = (qpos + round_pos_phase) >> 1u;
                                geo_tag = (geo_tag << 3u) | pbin;
                            }
                            hkey = simd::murmur3_fmix64(hkey, geo_tag * 0x9E3779B97F4A7C15ULL) >> 16;
                        }
                        if (sub_waves > 1u && ((hkey & sub_wave_mask) != sw_part)) continue;

                        const uint64_t ep_key = (static_cast<uint64_t>(rnd) << 48) | hkey;
                        loc.push_back(LshRouteTuple{ep_key, sgid, proot, slen, pos16, 0u});
                    }
                }
            }

            size_t tot_local_tuples = 0;
            for (const auto& v : th_tuples) tot_local_tuples += v.size();
            std::vector<LshRouteTuple> send_tuples;
            send_tuples.reserve(tot_local_tuples);
            for (auto& v : th_tuples) {
                send_tuples.insert(send_tuples.end(), v.begin(), v.end());
                std::vector<LshRouteTuple>().swap(v);
            }

            // Local pre-combine on `(epoch_key, prior_root)` before crossing MPI!
            if (send_tuples.size() >= 2) {
                ips2ra::parallel::sort(
                    send_tuples.begin(), send_tuples.end(),
                    [](const LshRouteTuple& t) noexcept { return t.epoch_key; }, nthreads);
                size_t wr = 0;
                size_t i = 0;
                while (i < send_tuples.size()) {
                    size_t j = i + 1;
                    while (j < send_tuples.size() && send_tuples[j].epoch_key == send_tuples[i].epoch_key) ++j;
                    if (j - i <= 2) {
                        for (size_t k = i; k < j; ++k) send_tuples[wr++] = send_tuples[k];
                    } else {
                        std::sort(send_tuples.begin() + static_cast<ptrdiff_t>(i),
                                  send_tuples.begin() + static_cast<ptrdiff_t>(j),
                                  [](const LshRouteTuple& a, const LshRouteTuple& b) noexcept {
                                      if (a.prior_root != b.prior_root) return a.prior_root < b.prior_root;
                                      return is_better_canonical_root(a.seq_gid, a.seq_len, b.seq_gid, b.seq_len);
                                  });
                        GlobalSeqId cur_r = kInvalidGlobalId;
                        uint32_t cnt_r = 0;
                        for (size_t k = i; k < j; ++k) {
                            if (send_tuples[k].prior_root != cur_r) {
                                cur_r = send_tuples[k].prior_root;
                                cnt_r = 0;
                            }
                            if (cnt_r < 2u) {
                                send_tuples[wr++] = send_tuples[k];
                                ++cnt_r;
                            }
                        }
                    }
                    i = j;
                }
                send_tuples.resize(wr);
            }

            // Route `LshRouteTuple`s across the 2D MPI Grid to referee ranks
            std::vector<LshRouteTuple> ref_tuples;
            const uint64_t world_p = static_cast<uint64_t>(grid.size());
            grid.route_2d_pods(
                send_tuples.data(), send_tuples.size(),
                [world_p](const LshRouteTuple& t) noexcept {
                    return static_cast<int>(mix_seq_id64(t.epoch_key) % world_p);
                },
                ref_tuples, nthreads);
            std::vector<LshRouteTuple>().swap(send_tuples);

            // ---- Step B: Zero-Sequence Referee Bucket Pruning & Multi-Pivot Pair Generation ----
            if (ref_tuples.size() >= 2) {
                ips2ra::parallel::sort(
                    ref_tuples.begin(), ref_tuples.end(),
                    [](const LshRouteTuple& t) noexcept { return t.epoch_key; }, nthreads);
            }

            struct BktSpan {
                size_t off;
                uint32_t len;
            };
            std::vector<BktSpan> bkts;
            {
                size_t i = 0;
                while (i < ref_tuples.size()) {
                    size_t j = i + 1;
                    while (j < ref_tuples.size() && ref_tuples[j].epoch_key == ref_tuples[i].epoch_key) ++j;
                    if (j - i >= 2) {
                        bkts.push_back(BktSpan{i, static_cast<uint32_t>(j - i)});
                    }
                    i = j;
                }
            }

            io_stats.lsh_sort_scan_seconds +=
                std::chrono::duration<double>(std::chrono::steady_clock::now() - t_sort0).count();

            const auto t_flt0 = std::chrono::steady_clock::now();
            uint64_t local_bkts_eval = bkts.size();
            std::vector<std::vector<PivotAlignTask>> th_tasks(static_cast<size_t>(nthreads));

            #pragma omp parallel num_threads(nthreads)
            {
                const int tid = omp_get_thread_num();
                auto& out_t = th_tasks[static_cast<size_t>(tid)];
                std::vector<LshRouteTuple> dedup;
                dedup.reserve(256);

                #pragma omp for schedule(dynamic, 64)
                for (size_t bi = 0; bi < bkts.size(); ++bi) {
                    const LshRouteTuple* items = ref_tuples.data() + bkts[bi].off;
                    const size_t cnt = bkts[bi].len;

                    const GlobalSeqId r0 = items[0].prior_root;
                    bool same_root = true;
                    for (size_t k = 1; k < cnt; ++k) {
                        if (items[k].prior_root != r0) {
                            same_root = false;
                            break;
                        }
                    }
                    if (same_root) continue;

                    dedup.assign(items, items + cnt);
                    std::sort(dedup.begin(), dedup.end(),
                              [](const LshRouteTuple& a, const LshRouteTuple& b) noexcept {
                                  if (a.prior_root != b.prior_root) return a.prior_root < b.prior_root;
                                  return is_better_canonical_root(a.seq_gid, a.seq_len, b.seq_gid, b.seq_len);
                              });

                    size_t m = 0;
                    GlobalSeqId cur_r = kInvalidGlobalId;
                    uint32_t cur_rc = 0;
                    uint32_t distinct_roots = 0;
                    for (size_t k = 0; k < dedup.size(); ++k) {
                        if (dedup[k].prior_root != cur_r) {
                            cur_r = dedup[k].prior_root;
                            cur_rc = 0;
                            ++distinct_roots;
                        }
                        if (cur_rc < 2u) {
                            dedup[m++] = dedup[k];
                            ++cur_rc;
                        }
                    }
                    if (m < 2 || distinct_roots < 2) continue;
                    dedup.resize(m);

                    // Sort deduplicated items strictly by canonical `(seq_len DESC, seq_gid ASC)`
                    std::sort(dedup.begin(), dedup.end(),
                              [](const LshRouteTuple& a, const LshRouteTuple& b) noexcept {
                                  return is_better_canonical_root(a.seq_gid, a.seq_len, b.seq_gid, b.seq_len);
                              });

                    if (!opts.base.enable_edge_validation) {
                        // Direct unvalidated LSH edge mode (`--no-edge-validate`): star-connect to pivot 0
                        const auto& piv = dedup[0];
                        for (size_t j = 1; j < m; ++j) {
                            if (dedup[j].prior_root == piv.prior_root) continue;
                            out_t.push_back(PivotAlignTask{
                                dedup[j].seq_gid, piv.seq_gid, align::kUnknownDiagHint, piv.seq_len});
                        }
                        continue;
                    }

                    // For small buckets (`m <= 16`), evaluate all distinct-root pairs (matches single-node 100%).
                    // For larger buckets (`m > 16`), elect up to 8 distinct-root Pivots (`pivots[0..P_b-1]`) so
                    // even a 100,000-member bucket generates O(m) tasks balanced across member home shards!
                    if (m <= 16u) {
                        for (size_t i = 0; i < m; ++i) {
                            const auto& piv = dedup[i];
                            for (size_t j = i + 1; j < m; ++j) {
                                const auto& mem = dedup[j];
                                if (piv.prior_root == mem.prior_root) continue;
                                if (!pass_length_gate(piv.seq_len, mem.seq_len, basin_prof.coverage, basin_cov_mode)) {
                                    break;
                                }
                                const uint32_t slack =
                                    static_cast<uint32_t>(basin_prof.max_indel_ratio * static_cast<float>(piv.seq_len)) + 4u;
                                if (!pass_geometric_overhang(piv.seq_len, piv.pos16, mem.seq_len, mem.pos16,
                                                             basin_prof.coverage, slack, basin_cov_mode)) {
                                    continue;
                                }
                                const int32_t diag =
                                    (piv.pos16 < PackedSketch::kPosOverflow && mem.pos16 < PackedSketch::kPosOverflow)
                                        ? (static_cast<int32_t>(mem.pos16) - static_cast<int32_t>(piv.pos16))
                                        : align::kUnknownDiagHint;
                                out_t.push_back(PivotAlignTask{mem.seq_gid, piv.seq_gid, diag, piv.seq_len});
                            }
                        }
                    } else {
                        size_t pivot_slots[8];
                        size_t n_piv = 0;
                        for (size_t i = 0; i < m && n_piv < 8u; ++i) {
                            bool dup_root = false;
                            for (size_t p = 0; p < n_piv; ++p) {
                                if (dedup[pivot_slots[p]].prior_root == dedup[i].prior_root) {
                                    dup_root = true;
                                    break;
                                }
                            }
                            if (!dup_root) pivot_slots[n_piv++] = i;
                        }
                        // Also pair consecutive length-sorted neighbors `(j-1, j)` so short-band subclusters
                        // in a multi-length bucket still discover their own local longest pivot!
                        for (size_t p = 0; p < n_piv; ++p) {
                            const size_t pi = pivot_slots[p];
                            const auto& piv = dedup[pi];
                            for (size_t j = pi + 1; j < m; ++j) {
                                const auto& mem = dedup[j];
                                if (piv.prior_root == mem.prior_root) continue;
                                if (!pass_length_gate(piv.seq_len, mem.seq_len, basin_prof.coverage, basin_cov_mode)) {
                                    break;
                                }
                                const uint32_t slack =
                                    static_cast<uint32_t>(basin_prof.max_indel_ratio * static_cast<float>(piv.seq_len)) + 4u;
                                if (!pass_geometric_overhang(piv.seq_len, piv.pos16, mem.seq_len, mem.pos16,
                                                             basin_prof.coverage, slack, basin_cov_mode)) {
                                    continue;
                                }
                                const int32_t diag =
                                    (piv.pos16 < PackedSketch::kPosOverflow && mem.pos16 < PackedSketch::kPosOverflow)
                                        ? (static_cast<int32_t>(mem.pos16) - static_cast<int32_t>(piv.pos16))
                                        : align::kUnknownDiagHint;
                                out_t.push_back(PivotAlignTask{mem.seq_gid, piv.seq_gid, diag, piv.seq_len});
                            }
                        }
                        for (size_t j = 1; j < m; ++j) {
                            const auto& piv = dedup[j - 1];
                            const auto& mem = dedup[j];
                            if (piv.prior_root == mem.prior_root) continue;
                            if (!pass_length_gate(piv.seq_len, mem.seq_len, basin_prof.coverage, basin_cov_mode)) continue;
                            const uint32_t slack =
                                static_cast<uint32_t>(basin_prof.max_indel_ratio * static_cast<float>(piv.seq_len)) + 4u;
                            if (!pass_geometric_overhang(piv.seq_len, piv.pos16, mem.seq_len, mem.pos16,
                                                         basin_prof.coverage, slack, basin_cov_mode)) {
                                continue;
                            }
                            const int32_t diag =
                                (piv.pos16 < PackedSketch::kPosOverflow && mem.pos16 < PackedSketch::kPosOverflow)
                                    ? (static_cast<int32_t>(mem.pos16) - static_cast<int32_t>(piv.pos16))
                                    : align::kUnknownDiagHint;
                            out_t.push_back(PivotAlignTask{mem.seq_gid, piv.seq_gid, diag, piv.seq_len});
                        }
                    }
                }
            }
            std::vector<LshRouteTuple>().swap(ref_tuples);
            io_stats.lsh_buckets_evaluated += grid.allreduce_sum_u64(local_bkts_eval);

            size_t tot_tasks = 0;
            for (const auto& v : th_tasks) tot_tasks += v.size();
            std::vector<PivotAlignTask> out_tasks;
            out_tasks.reserve(tot_tasks);
            for (auto& v : th_tasks) {
                out_tasks.insert(out_tasks.end(), v.begin(), v.end());
                std::vector<PivotAlignTask>().swap(v);
            }

            // Route `PivotAlignTask`s to the **Member Home Shards (`shard_of(member_gid)`)**!
            std::vector<PivotAlignTask> member_tasks;
            grid.route_2d_pods(
                out_tasks.data(), out_tasks.size(),
                [](const PivotAlignTask& t) noexcept { return static_cast<int>(shard_of(t.member_gid)); },
                member_tasks, nthreads);
            std::vector<PivotAlignTask>().swap(out_tasks);

            // ---- Step C: Cross-Round Epoch Pair Deduplication + 2D Relay Pivot Pull + SIMD SW ----
            if (member_tasks.size() >= 2) {
                std::sort(member_tasks.begin(), member_tasks.end(),
                          [](const PivotAlignTask& a, const PivotAlignTask& b) noexcept {
                              if (a.member_gid != b.member_gid) return a.member_gid < b.member_gid;
                              if (a.pivot_gid != b.pivot_gid) return a.pivot_gid < b.pivot_gid;
                              return (a.diag >> 3) < (b.diag >> 3);
                          });
                member_tasks.erase(
                    std::unique(member_tasks.begin(), member_tasks.end(),
                                [](const PivotAlignTask& a, const PivotAlignTask& b) noexcept {
                                    return a.member_gid == b.member_gid &&
                                           a.pivot_gid == b.pivot_gid &&
                                           ((a.diag >> 3) == (b.diag >> 3));
                                }),
                    member_tasks.end());
            }

            if (!opts.base.enable_edge_validation) {
                for (const auto& t : member_tasks) {
                    const uint32_t lm = store.length(local_of(t.member_gid));
                    epoch_uf_edges.push_back(DistUfEdge{t.member_gid, t.pivot_gid, lm, t.pivot_len});
                }
                io_stats.edge_filter_seconds +=
                    std::chrono::duration<double>(std::chrono::steady_clock::now() - t_flt0).count();
                continue;
            }

            // Filter against per-rank `NegativePairCache` BEFORE pulling remote Pivot sequences!
            {
                size_t wr = 0;
                for (const auto& t : member_tasks) {
                    if (t.diag != align::kUnknownDiagHint &&
                        neg_cache.contains(t.member_gid, t.pivot_gid, t.diag)) {
                        continue;
                    }
                    member_tasks[wr++] = t;
                }
                member_tasks.resize(wr);
            }

            // Pull unique `pivot_gid` 5-bit sequences via 2D Relay Deduplication!
            std::vector<GlobalSeqId> unique_pivots(member_tasks.size());
            for (size_t i = 0; i < member_tasks.size(); ++i) unique_pivots[i] = member_tasks[i].pivot_gid;
            std::sort(unique_pivots.begin(), unique_pivots.end());
            unique_pivots.erase(std::unique(unique_pivots.begin(), unique_pivots.end()), unique_pivots.end());

            PulledPackedSeqBatch pivot_batch;
            grid.pull_5bit_sequences(
                unique_pivots.data(),
                unique_pivots.size(),
                [&](uint64_t lid, uint32_t& rlen, const uint8_t*& ptr, size_t& bytes) {
                    store.packed_slice(lid, rlen, ptr, bytes);
                },
                pivot_batch);

            // Decode pulled unique pivots ONCE into a flat ASCII buffer on this rank so OpenMP threads
            // read them lock-free in O(1)!
            uint64_t tot_piv_chars = 0;
            for (uint32_t l : pivot_batch.residue_lengths) tot_piv_chars += l + 1ULL;
            std::vector<char> piv_ascii_buf(static_cast<size_t>(tot_piv_chars) + 64u, '\0');
            std::vector<std::string_view> piv_views(pivot_batch.size());
            {
                uint64_t off = 0;
                for (size_t i = 0; i < pivot_batch.size(); ++i) {
                    const uint32_t rl = pivot_batch.residue_lengths[i];
                    DistSeqStore::unpack_5bit_sequence(
                        pivot_batch.packed_ptr(i), rl, piv_ascii_buf.data() + off);
                    piv_views[i] = std::string_view(piv_ascii_buf.data() + off, rl);
                    off += rl + 1ULL;
                }
            }

            // Map each `member_tasks[k]` to its `piv_slot` via binary search
            std::vector<uint32_t> task_piv_slot(member_tasks.size(), 0u);
            #pragma omp parallel for schedule(static) num_threads(nthreads)
            for (size_t k = 0; k < member_tasks.size(); ++k) {
                const auto it = std::lower_bound(
                    unique_pivots.begin(), unique_pivots.end(), member_tasks[k].pivot_gid);
                task_piv_slot[k] = static_cast<uint32_t>(it - unique_pivots.begin());
            }

            io_stats.edge_filter_seconds +=
                std::chrono::duration<double>(std::chrono::steady_clock::now() - t_flt0).count();

            // Stage 1/2: Anchor diagonal fast-accept / fast-reject + Stage 3 batched AVX-512 Banded SW!
            const auto t_aln0 = std::chrono::steady_clock::now();
            struct SwPending {
                size_t task_idx;
                int32_t diag;
            };
            std::vector<std::vector<DistUfEdge>> th_uf_edges(static_cast<size_t>(nthreads));
            std::vector<std::vector<VerifiedEdge64>> th_ver_edges(static_cast<size_t>(nthreads));
            std::vector<std::vector<SwPending>> th_sw_pend(static_cast<size_t>(nthreads));

            uint64_t diag_acc = 0;
            uint64_t diag_rej = 0;

            #pragma omp parallel num_threads(nthreads) reduction(+:diag_acc, diag_rej)
            {
                const int tid = omp_get_thread_num();
                auto& loc_uf = th_uf_edges[static_cast<size_t>(tid)];
                auto& loc_ve = th_ver_edges[static_cast<size_t>(tid)];
                auto& loc_sw = th_sw_pend[static_cast<size_t>(tid)];
                ScratchArena m_arena(4ULL << 20);

                #pragma omp for schedule(dynamic, 128)
                for (size_t k = 0; k < member_tasks.size(); ++k) {
                    m_arena.reset();
                    const auto& t = member_tasks[k];
                    const uint64_t mlid = local_of(t.member_gid);
                    const std::string_view v_p = piv_views[task_piv_slot[k]];
                    m_arena.ensure_capacity(
                        (static_cast<size_t>(store.length(mlid)) + v_p.size()) * 32u + (2ULL << 20));
                    const std::string_view v_m = store.decode_local_into_arena(mlid, m_arena);

                    int32_t d = t.diag;
                    if (d == align::kUnknownDiagHint) {
                        d = align::estimate_best_diagonal(v_m, v_p, m_arena, basin_prof.alphabet_lut);
                    }
                    const auto de = align::evaluate_anchor_diagonal(v_m, v_p, d, basin_prof);
                    if (de.decision == align::DiagDecision::AcceptUngapped) {
                        ++diag_acc;
                        loc_uf.push_back(DistUfEdge{
                            t.member_gid, t.pivot_gid,
                            static_cast<uint32_t>(v_m.size()), static_cast<uint32_t>(v_p.size())});
                        if (max_inherited_edges > 0) {
                            loc_ve.push_back(VerifiedEdge64{
                                std::min(t.member_gid, t.pivot_gid),
                                std::max(t.member_gid, t.pivot_gid),
                                pack_identity_q15(de.ungapped_identity), 0u});
                        }
                    } else if (de.decision == align::DiagDecision::Reject) {
                        ++diag_rej;
                        neg_cache.insert(t.member_gid, t.pivot_gid, d);
                    } else if (basin_prof.fast_mode) {
                        const auto fs = align::evaluate_fast_single_shift_splice(v_m, v_p, d, basin_prof, m_arena);
                        if (fs.passed) {
                            ++diag_acc;
                            loc_uf.push_back(DistUfEdge{
                                t.member_gid, t.pivot_gid,
                                static_cast<uint32_t>(v_m.size()), static_cast<uint32_t>(v_p.size())});
                            if (max_inherited_edges > 0) {
                                loc_ve.push_back(VerifiedEdge64{
                                    std::min(t.member_gid, t.pivot_gid),
                                    std::max(t.member_gid, t.pivot_gid),
                                    pack_identity_q15(fs.identity), 0u});
                            }
                        } else {
                            ++diag_rej;
                            neg_cache.insert(t.member_gid, t.pivot_gid, d);
                        }
                    } else {
                        loc_sw.push_back(SwPending{k, d});
                    }
                }
            }

            // Flatten `SwPending` and run 32-way AVX-512 `align_banded_batch_views_simd` in 4,096-pair tiles!
            size_t tot_sw = 0;
            for (const auto& v : th_sw_pend) tot_sw += v.size();
            std::vector<SwPending> all_sw;
            all_sw.reserve(tot_sw);
            for (auto& v : th_sw_pend) {
                all_sw.insert(all_sw.end(), v.begin(), v.end());
                std::vector<SwPending>().swap(v);
            }

            uint64_t dp_rej = 0;
            constexpr size_t kSwTile = 4096;
            for (size_t s0 = 0; s0 < all_sw.size(); s0 += kSwTile) {
                const size_t cnt = std::min<size_t>(kSwTile, all_sw.size() - s0);
                uint64_t tile_m_chars = 0;
                for (size_t i = 0; i < cnt; ++i) {
                    tile_m_chars += store.length(local_of(member_tasks[all_sw[s0 + i].task_idx].member_gid)) + 128ULL;
                }
                ScratchArena tile_arena(static_cast<size_t>(tile_m_chars + 65536ULL));
                std::vector<std::string_view> tile_m_views(cnt);
                std::vector<AlignPairTask64> tasks64(cnt);
                std::vector<AlignPairResult> res64(cnt);

                for (size_t i = 0; i < cnt; ++i) {
                    const auto& sp = all_sw[s0 + i];
                    const auto& mt = member_tasks[sp.task_idx];
                    tile_m_views[i] = store.decode_local_into_arena(local_of(mt.member_gid), tile_arena);
                    tasks64[i] = AlignPairTask64{
                        mt.member_gid,
                        mt.pivot_gid,
                        static_cast<int16_t>(std::clamp(sp.diag, -32767, 32767)),
                        basin_prof.band_width};
                }

                align::align_banded_batch_views_simd(
                    tasks64.data(), res64.data(), cnt,
                    [&](size_t i) noexcept {
                        const size_t ti = all_sw[s0 + i].task_idx;
                        return std::pair<std::string_view, std::string_view>{
                            tile_m_views[i], piv_views[task_piv_slot[ti]]};
                    },
                    basin_prof.similarity, basin_prof.coverage, basin_cov_mode,
                    FailSpanMode::None, nthreads);

                for (size_t i = 0; i < cnt; ++i) {
                    const auto& sp = all_sw[s0 + i];
                    const auto& mt = member_tasks[sp.task_idx];
                    if (res64[i].passed) {
                        epoch_uf_edges.push_back(DistUfEdge{
                            mt.member_gid, mt.pivot_gid,
                            static_cast<uint32_t>(tile_m_views[i].size()),
                            static_cast<uint32_t>(piv_views[task_piv_slot[sp.task_idx]].size())});
                        if (inherited_edges.size() < max_inherited_edges) {
                            inherited_edges.push_back(VerifiedEdge64{
                                std::min(mt.member_gid, mt.pivot_gid),
                                std::max(mt.member_gid, mt.pivot_gid),
                                pack_identity_q15(res64[i].identity), 0u});
                        }
                    } else {
                        ++dp_rej;
                        neg_cache.insert(mt.member_gid, mt.pivot_gid, sp.diag);
                    }
                }
            }

            for (auto& v : th_uf_edges) {
                epoch_uf_edges.insert(epoch_uf_edges.end(), v.begin(), v.end());
            }
            if (max_inherited_edges > 0) {
                for (auto& v : th_ver_edges) {
                    if (inherited_edges.size() >= max_inherited_edges) break;
                    const size_t take = std::min<size_t>(v.size(), max_inherited_edges - inherited_edges.size());
                    inherited_edges.insert(inherited_edges.end(), v.begin(), v.begin() + static_cast<ptrdiff_t>(take));
                }
            }

            io_stats.lsh_ungapped_accepted += grid.allreduce_sum_u64(diag_acc);
            io_stats.lsh_diag_rejected += grid.allreduce_sum_u64(diag_rej);
            io_stats.lsh_banded_dp_calls += grid.allreduce_sum_u64(tot_sw);
            io_stats.lsh_banded_dp_rejected += grid.allreduce_sum_u64(dp_rej);
            io_stats.edge_align_seconds +=
                std::chrono::duration<double>(std::chrono::steady_clock::now() - t_aln0).count();
        }

        std::vector<PackedSketch>().swap(ep_sketches);

        // ---- Step D: Sharded Shiloach-Vishkin Union-Find Convergence ----
        const auto t_uf0 = std::chrono::steady_clock::now();
        const uint64_t merged_roots = uf.apply_edges_and_flatten(grid, epoch_uf_edges, nthreads);
        io_stats.grouping_seconds +=
            std::chrono::duration<double>(std::chrono::steady_clock::now() - t_uf0).count();

        rounds_done = r_end;
        const double merge_ratio =
            static_cast<double>(merged_roots) / static_cast<double>(std::max<uint64_t>(1ULL, global_active_n));
        if (ep_idx >= 1 && merge_ratio < static_cast<double>(prof.early_stop_merge_ratio)) {
            early_stopped = true;
            break;
        }
    }

    if (is_final_target_pass) {
        io_stats.rounds_executed = rounds_done;
        io_stats.early_stopped = early_stopped;
        io_stats.inherited_lsh_edges = grid.allreduce_sum_u64(inherited_edges.size());
    }

    // Mode 1 (`ConnectedComponent`) or `--no-final-cluster`: directly emit converged Union-Find roots!
    if (!opts.base.enable_final_clustering || !cluster_mode_runs_final(prof.cluster_mode)) {
        for (uint64_t lid : active_local_ids) {
            out_pass_rep_local[static_cast<size_t>(lid)] = uf.parent_gid(lid);
        }
        return;
    }

    // =========================================================================
    // PHASE 3: Two-Regime Distributed FinalCluster (Mega-Basin Canopy + Normal Basin LPT)
    // =========================================================================
    const auto t_fc0 = std::chrono::steady_clock::now();

    // 1. Distributed Basin Size Census on `shard_of(root_gid)`
    std::vector<BasinCountMsg> local_bcounts;
    local_bcounts.reserve(active_local_ids.size());
    for (uint64_t lid : active_local_ids) {
        local_bcounts.push_back(BasinCountMsg{uf.parent_gid(lid), 1ULL});
    }
    std::sort(local_bcounts.begin(), local_bcounts.end(),
              [](const BasinCountMsg& a, const BasinCountMsg& b) noexcept {
                  return a.root_gid < b.root_gid;
              });
    {
        size_t wr = 0;
        size_t i = 0;
        while (i < local_bcounts.size()) {
            BasinCountMsg acc = local_bcounts[i];
            size_t j = i + 1;
            while (j < local_bcounts.size() && local_bcounts[j].root_gid == acc.root_gid) {
                acc.count += local_bcounts[j].count;
                ++j;
            }
            local_bcounts[wr++] = acc;
            i = j;
        }
        local_bcounts.resize(wr);
    }

    std::vector<BasinCountMsg> recv_bcounts;
    grid.route_2d_pods(
        local_bcounts.data(), local_bcounts.size(),
        [](const BasinCountMsg& m) noexcept { return static_cast<int>(shard_of(m.root_gid)); },
        recv_bcounts, nthreads);

    std::sort(recv_bcounts.begin(), recv_bcounts.end(),
              [](const BasinCountMsg& a, const BasinCountMsg& b) noexcept {
                  return a.root_gid < b.root_gid;
              });

    std::vector<BasinCountMsg> owned_basins;
    {
        size_t i = 0;
        while (i < recv_bcounts.size()) {
            BasinCountMsg acc = recv_bcounts[i];
            size_t j = i + 1;
            while (j < recv_bcounts.size() && recv_bcounts[j].root_gid == acc.root_gid) {
                acc.count += recv_bcounts[j].count;
                ++j;
            }
            owned_basins.push_back(acc);
            i = j;
        }
    }
    std::vector<BasinCountMsg>().swap(recv_bcounts);

    // Record Final-Pass Basin Distribution Stats on Rank 0 / globally
    if (is_final_target_pass) {
        uint64_t loc_ns_basins = 0;
        uint64_t loc_in_basins = 0;
        uint64_t loc_gt1k = 0, loc_gt10k = 0, loc_gt100k = 0;
        uint64_t loc_max_b = 0;
        for (const auto& b : owned_basins) {
            if (b.count >= 2ULL) {
                ++loc_ns_basins;
                loc_in_basins += b.count;
                if (b.count > 1000ULL) ++loc_gt1k;
                if (b.count > 10000ULL) ++loc_gt10k;
                if (b.count > 100000ULL) ++loc_gt100k;
                loc_max_b = std::max(loc_max_b, b.count);
            }
        }
        io_stats.non_singleton_basins = grid.allreduce_sum_u64(loc_ns_basins);
        io_stats.sequences_in_basins = grid.allreduce_sum_u64(loc_in_basins);
        io_stats.basins_gt_1k = grid.allreduce_sum_u64(loc_gt1k);
        io_stats.basins_gt_10k = grid.allreduce_sum_u64(loc_gt10k);
        io_stats.basins_gt_100k = grid.allreduce_sum_u64(loc_gt100k);
        io_stats.basin_max = static_cast<uint32_t>(
            std::min<uint64_t>(UINT32_MAX, grid.allreduce_max_u64(loc_max_b)));
    }

    // ---- Regime 1: Iterative MPI_Bcast Hub-Canopy Stripping for Mega-Basins (`count > mega_basin_threshold`) ----
    const uint64_t mega_thresh = std::max<uint64_t>(16ULL, opts.mega_basin_threshold);
    std::vector<GlobalSeqId> local_mega_roots;
    for (const auto& b : owned_basins) {
        if (b.count > mega_thresh) local_mega_roots.push_back(b.root_gid);
    }

    std::vector<uint8_t> settled_in_mega(local_n, 0u);
    const uint64_t global_mega_cnt = grid.allreduce_sum_u64(local_mega_roots.size());

    if (global_mega_cnt > 0ULL) {
        // Broadcast list of mega-basin `root_gid`s across all ranks
        int my_mc = static_cast<int>(local_mega_roots.size());
        std::vector<int> mcounts(static_cast<size_t>(grid.size()), 0);
        MPI_Allgather(&my_mc, 1, MPI_INT, mcounts.data(), 1, MPI_INT, grid.comm());
        std::vector<int> mdispls(static_cast<size_t>(grid.size()), 0);
        int tot_mc = 0;
        for (int r = 0; r < grid.size(); ++r) {
            mdispls[static_cast<size_t>(r)] = tot_mc;
            tot_mc += mcounts[static_cast<size_t>(r)];
        }
        std::vector<GlobalSeqId> mega_roots(static_cast<size_t>(tot_mc));
        static const GlobalSeqId kDummyG = 0;
        MPI_Allgatherv(
            local_mega_roots.empty() ? &kDummyG : local_mega_roots.data(), my_mc, MPI_UINT64_T,
            mega_roots.data(), mcounts.data(), mdispls.data(), MPI_UINT64_T, grid.comm());
        std::sort(mega_roots.begin(), mega_roots.end());

        auto is_mega_root = [&](GlobalSeqId r) noexcept -> bool {
            return std::binary_search(mega_roots.begin(), mega_roots.end(), r);
        };

        // Run up to 3 iterative Canopy stripping waves across all P ranks in parallel!
        for (int wave = 0; wave < 3; ++wave) {
            // Check how many unassigned mega-basin sequences remain globally
            uint64_t loc_rem_mega = 0;
            std::vector<uint64_t> my_mega_lids;
            for (uint64_t lid : active_local_ids) {
                if (!settled_in_mega[static_cast<size_t>(lid)] && is_mega_root(uf.parent_gid(lid))) {
                    my_mega_lids.push_back(lid);
                    ++loc_rem_mega;
                }
            }
            if (grid.allreduce_sum_u64(loc_rem_mega) <= mega_thresh * mega_roots.size()) break;

            // Sort local unassigned mega-basin members by `(weight DESC, length DESC, gid ASC)` and
            // contribute top `per_rank_cap` Hub candidates to Rank 0 (`<= 2,048` total across all ranks!)
            std::sort(my_mega_lids.begin(), my_mega_lids.end(), [&](uint64_t a, uint64_t b) noexcept {
                const uint32_t wa = subtree_meta_local ? (*subtree_meta_local)[static_cast<size_t>(a)].weight : 1u;
                const uint32_t wb = subtree_meta_local ? (*subtree_meta_local)[static_cast<size_t>(b)].weight : 1u;
                if (wa != wb) return wa > wb;
                return is_better_canonical_root(
                    store.local_to_global_id(a), store.length(a),
                    store.local_to_global_id(b), store.length(b));
            });

            const size_t per_rank_cap =
                std::min<size_t>(my_mega_lids.size(),
                                 std::max<size_t>(4u, 2048u / static_cast<size_t>(std::max(1, grid.size()))));

            std::vector<uint64_t> cand_send_counts(static_cast<size_t>(grid.size()), 0ULL);
            std::vector<uint8_t> cand_send_buf;
            if (per_rank_cap > 0) {
                uint64_t bytes = 0;
                for (size_t k = 0; k < per_rank_cap; ++k) {
                    bytes += sizeof(ShippedMemberHdr) + DistSeqStore::packed_byte_length(store.length(my_mega_lids[k]));
                }
                cand_send_counts[0] = bytes;
                cand_send_buf.resize(static_cast<size_t>(bytes));
                uint64_t pos = 0;
                for (size_t k = 0; k < per_rank_cap; ++k) {
                    const uint64_t lid = my_mega_lids[k];
                    uint32_t rlen = 0;
                    const uint8_t* ptr = nullptr;
                    size_t pb = 0;
                    store.packed_slice(lid, rlen, ptr, pb);
                    const CentroidSubtreeMeta sm =
                        subtree_meta_local
                            ? (*subtree_meta_local)[static_cast<size_t>(lid)]
                            : CentroidSubtreeMeta{1u,
                                                  static_cast<uint16_t>(std::min<uint32_t>(65535u, rlen)),
                                                  static_cast<uint16_t>(std::min<uint32_t>(65535u, rlen))};
                    const ShippedMemberHdr hdr{
                        uf.parent_gid(lid), store.local_to_global_id(lid), sm, rlen, static_cast<uint32_t>(pb)};
                    std::memcpy(cand_send_buf.data() + pos, &hdr, sizeof(hdr));
                    pos += sizeof(hdr);
                    if (pb > 0) {
                        std::memcpy(cand_send_buf.data() + pos, ptr, pb);
                        pos += pb;
                    }
                }
            }

            std::vector<uint8_t> r0_cand_raw;
            grid.route_2d_variable_bytes(cand_send_counts, cand_send_buf.data(), r0_cand_raw);
            std::vector<uint8_t>().swap(cand_send_buf);

            // Rank 0 deduplicates Hub candidates per mega-basin into diverse Canopy Hub seeds and broadcasts!
            std::vector<uint8_t> bcast_hub_buf;
            if (grid.rank() == 0 && !r0_cand_raw.empty()) {
                struct HubCand {
                    ShippedMemberHdr hdr;
                    size_t raw_off;
                };
                std::vector<HubCand> hcands;
                size_t cur = 0;
                while (cur < r0_cand_raw.size()) {
                    ShippedMemberHdr hdr{};
                    std::memcpy(&hdr, r0_cand_raw.data() + cur, sizeof(hdr));
                    cur += sizeof(hdr);
                    hcands.push_back(HubCand{hdr, cur});
                    cur += hdr.packed_bytes;
                }
                std::sort(hcands.begin(), hcands.end(), [](const HubCand& a, const HubCand& b) noexcept {
                    if (a.hdr.basin_root != b.hdr.basin_root) return a.hdr.basin_root < b.hdr.basin_root;
                    return is_better_canonical_root(
                        a.hdr.member_gid, a.hdr.residue_len, b.hdr.member_gid, b.hdr.residue_len);
                });

                SimilarityProfile canopy_prof = prof;
                canopy_prof.cluster_mode = ClusterMode::LongestFirst;
                LocalGreedyClusterer64 canopy_cl(canopy_prof);
                GreedyClusterWorkspace64 cws;
                ScratchArena carena(4ULL << 20);

                size_t i = 0;
                while (i < hcands.size()) {
                    size_t j = i + 1;
                    while (j < hcands.size() && hcands[j].hdr.basin_root == hcands[i].hdr.basin_root) ++j;
                    const size_t cnt = j - i;
                    carena.reset();
                    uint64_t chars = 0;
                    for (size_t k = i; k < j; ++k) chars += hcands[k].hdr.residue_len + 128ULL;
                    carena.ensure_capacity(static_cast<size_t>(chars + cnt * sizeof(std::string_view) + 65536u));
                    std::vector<GlobalSeqId> ids(cnt);
                    std::vector<std::string_view> views(cnt);
                    for (size_t k = 0; k < cnt; ++k) {
                        ids[k] = hcands[i + k].hdr.member_gid;
                        views[k] = DistSeqStore::unpack_into_arena(
                            r0_cand_raw.data() + hcands[i + k].raw_off,
                            hcands[i + k].hdr.residue_len, carena);
                    }
                    std::vector<std::pair<GlobalSeqId, GlobalSeqId>> cassign;
                    canopy_cl.cluster_predecoded(ids.data(), views.data(), cnt, cws, cassign);

                    std::vector<GlobalSeqId> chosen_hubs;
                    for (const auto& [m, r] : cassign) {
                        if (m == r) chosen_hubs.push_back(r);
                    }
                    std::sort(chosen_hubs.begin(), chosen_hubs.end());

                    for (size_t k = i; k < j; ++k) {
                        if (std::binary_search(chosen_hubs.begin(), chosen_hubs.end(), hcands[k].hdr.member_gid)) {
                            const size_t old_sz = bcast_hub_buf.size();
                            const size_t frame_sz = sizeof(ShippedMemberHdr) + hcands[k].hdr.packed_bytes;
                            bcast_hub_buf.resize(old_sz + frame_sz);
                            std::memcpy(bcast_hub_buf.data() + old_sz, &hcands[k].hdr, sizeof(ShippedMemberHdr));
                            if (hcands[k].hdr.packed_bytes > 0) {
                                std::memcpy(bcast_hub_buf.data() + old_sz + sizeof(ShippedMemberHdr),
                                            r0_cand_raw.data() + hcands[k].raw_off,
                                            hcands[k].hdr.packed_bytes);
                            }
                        }
                    }
                    i = j;
                }
            }

            uint64_t bcast_bytes = bcast_hub_buf.size();
            MPI_Bcast(&bcast_bytes, 1, MPI_UINT64_T, 0, grid.comm());
            if (bcast_bytes == 0ULL) break;
            if (grid.rank() != 0) bcast_hub_buf.resize(static_cast<size_t>(bcast_bytes));
            MPI_Bcast(bcast_hub_buf.data(), static_cast<int>(bcast_bytes), MPI_BYTE, 0, grid.comm());

            // Unpack broadcasted Canopy Hubs on every rank and align local mega-basin members in parallel!
            struct DecodedHub {
                GlobalSeqId basin_root;
                GlobalSeqId hub_gid;
                std::string_view view;
            };
            std::vector<DecodedHub> hubs;
            uint64_t tot_hchars = 0;
            {
                size_t cur = 0;
                while (cur < bcast_hub_buf.size()) {
                    ShippedMemberHdr hdr{};
                    std::memcpy(&hdr, bcast_hub_buf.data() + cur, sizeof(hdr));
                    tot_hchars += hdr.residue_len + 128ULL;
                    cur += sizeof(hdr) + hdr.packed_bytes;
                }
            }
            ScratchArena hub_arena(static_cast<size_t>(tot_hchars + 65536ULL));
            {
                size_t cur = 0;
                while (cur < bcast_hub_buf.size()) {
                    ShippedMemberHdr hdr{};
                    std::memcpy(&hdr, bcast_hub_buf.data() + cur, sizeof(hdr));
                    cur += sizeof(hdr);
                    const std::string_view sv = DistSeqStore::unpack_into_arena(
                        bcast_hub_buf.data() + cur, hdr.residue_len, hub_arena);
                    hubs.push_back(DecodedHub{hdr.basin_root, hdr.member_gid, sv});
                    cur += hdr.packed_bytes;
                }
            }

            uint64_t max_hub_len = 0;
            for (const auto& h : hubs) {
                max_hub_len = std::max<uint64_t>(max_hub_len, h.view.size());
            }

            uint64_t newly_settled = 0;
            #pragma omp parallel num_threads(nthreads) reduction(+:newly_settled)
            {
                ScratchArena t_arena(4ULL << 20);
                #pragma omp for schedule(dynamic, 32)
                for (size_t mi = 0; mi < my_mega_lids.size(); ++mi) {
                    const uint64_t lid = my_mega_lids[mi];
                    const GlobalSeqId mgid = store.local_to_global_id(lid);
                    const GlobalSeqId broot = uf.parent_gid(lid);
                    t_arena.reset();
                    t_arena.ensure_capacity(
                        static_cast<size_t>(store.length(lid) + max_hub_len) * 32u + (2ULL << 20));
                    const std::string_view v_m = store.decode_local_into_arena(lid, t_arena);
                    const uint32_t lm = static_cast<uint32_t>(v_m.size());
                    const CentroidSubtreeMeta sm =
                        subtree_meta_local ? (*subtree_meta_local)[static_cast<size_t>(lid)] : CentroidSubtreeMeta{};

                    const auto h_beg = std::lower_bound(
                        hubs.begin(), hubs.end(), broot,
                        [](const DecodedHub& h, GlobalSeqId val) noexcept { return h.basin_root < val; });

                    GlobalSeqId best_hub = kInvalidGlobalId;
                    uint16_t best_q15 = 0;

                    for (auto it = h_beg; it != hubs.end() && it->basin_root == broot; ++it) {
                        if (it->hub_gid == mgid) {
                            best_hub = mgid;
                            best_q15 = 32767u;
                            break;
                        }
                        const uint32_t lh = static_cast<uint32_t>(it->view.size());
                        if (!pass_length_gate(lm, lh, prof.coverage, prof.cov_mode)) continue;
                        if (subtree_meta_local != nullptr && sm.weight > 1u &&
                            (!pass_length_gate(sm.min_len, lh, prof.coverage, prof.cov_mode) ||
                             !pass_length_gate(sm.max_len, lh, prof.coverage, prof.cov_mode))) {
                            continue;
                        }
                        if (prof.cluster_mode == ClusterMode::LongestFirst &&
                            !is_better_canonical_root(it->hub_gid, lh, mgid, lm)) {
                            continue;
                        }

                        const size_t cp = t_arena.checkpoint();
                        const int32_t diag = align::estimate_best_diagonal(v_m, it->view, t_arena, prof.alphabet_lut);
                        const auto de = align::evaluate_anchor_diagonal(v_m, it->view, diag, prof);
                        if (de.decision == align::DiagDecision::AcceptUngapped) {
                            const uint16_t q = pack_identity_q15(de.ungapped_identity);
                            if (best_hub == kInvalidGlobalId ||
                                (prof.cluster_mode == ClusterMode::SetCover && q > best_q15)) {
                                best_hub = it->hub_gid;
                                best_q15 = q;
                                if (prof.cluster_mode == ClusterMode::LongestFirst) break;
                            }
                        } else if (de.decision == align::DiagDecision::NeedBandedDp) {
                            if (prof.fast_mode) {
                                const auto fs = align::evaluate_fast_single_shift_splice(v_m, it->view, diag, prof, t_arena);
                                if (fs.passed) {
                                    const uint16_t q = pack_identity_q15(fs.identity);
                                    if (best_hub == kInvalidGlobalId ||
                                        (prof.cluster_mode == ClusterMode::SetCover && q > best_q15)) {
                                        best_hub = it->hub_gid;
                                        best_q15 = q;
                                        if (prof.cluster_mode == ClusterMode::LongestFirst) break;
                                    }
                                }
                            } else {
                                const auto sw = align::banded_smith_waterman(
                                    v_m, it->view, diag, prof.band_width,
                                    prof.similarity, prof.coverage, prof.cov_mode, t_arena);
                                if (sw.passed) {
                                    const uint16_t q = pack_identity_q15(sw.identity);
                                    if (best_hub == kInvalidGlobalId ||
                                        (prof.cluster_mode == ClusterMode::SetCover && q > best_q15)) {
                                        best_hub = it->hub_gid;
                                        best_q15 = q;
                                        if (prof.cluster_mode == ClusterMode::LongestFirst) break;
                                    }
                                }
                            }
                        }
                        t_arena.rewind(cp);
                    }

                    if (best_hub != kInvalidGlobalId) {
                        out_pass_rep_local[static_cast<size_t>(lid)] = best_hub;
                        settled_in_mega[static_cast<size_t>(lid)] = 1u;
                        ++newly_settled;
                    }
                }
            }

            if (grid.allreduce_sum_u64(newly_settled) * 20ULL < grid.allreduce_sum_u64(loc_rem_mega)) {
                break;  // Residual is sparse/non-hub; graduate remaining items cleanly to Normal Basin LPT!
            }
        }
    }

    // ---- Regime 2: Normal Basin LPT Bin-Packing (`>= 512`) & Hash Routing (`< 512`) ----
    // Recompute remaining unsettled basin sizes on `shard_of(root_gid)`
    local_bcounts.clear();
    for (uint64_t lid : active_local_ids) {
        if (!settled_in_mega[static_cast<size_t>(lid)]) {
            local_bcounts.push_back(BasinCountMsg{uf.parent_gid(lid), 1ULL});
        }
    }
    std::sort(local_bcounts.begin(), local_bcounts.end(),
              [](const BasinCountMsg& a, const BasinCountMsg& b) noexcept {
                  return a.root_gid < b.root_gid;
              });
    {
        size_t wr = 0, i = 0;
        while (i < local_bcounts.size()) {
            BasinCountMsg acc = local_bcounts[i];
            size_t j = i + 1;
            while (j < local_bcounts.size() && local_bcounts[j].root_gid == acc.root_gid) {
                acc.count += local_bcounts[j].count;
                ++j;
            }
            local_bcounts[wr++] = acc;
            i = j;
        }
        local_bcounts.resize(wr);
    }

    std::vector<BasinCountMsg> rem_owned;
    grid.route_2d_pods(
        local_bcounts.data(), local_bcounts.size(),
        [](const BasinCountMsg& m) noexcept { return static_cast<int>(shard_of(m.root_gid)); },
        rem_owned, nthreads);
    std::sort(rem_owned.begin(), rem_owned.end(),
              [](const BasinCountMsg& a, const BasinCountMsg& b) noexcept { return a.root_gid < b.root_gid; });
    {
        size_t wr = 0, i = 0;
        while (i < rem_owned.size()) {
            BasinCountMsg acc = rem_owned[i];
            size_t j = i + 1;
            while (j < rem_owned.size() && rem_owned[j].root_gid == acc.root_gid) {
                acc.count += rem_owned[j].count;
                ++j;
            }
            rem_owned[wr++] = acc;
            i = j;
        }
        rem_owned.resize(wr);
    }

    // LPT schedule basins with `count >= 512` across all `P` ranks via Rank 0 min-heap;
    // basins with `2 <= count < 512` hash deterministically via `mix_seq_id64(root) % P`!
    std::vector<BasinCountMsg> my_large_basins;
    for (const auto& b : rem_owned) {
        if (b.count >= 512ULL) my_large_basins.push_back(b);
    }

    std::unordered_map<GlobalSeqId, uint32_t> owned_lpt_worker;
    if (grid.allreduce_sum_u64(my_large_basins.size()) > 0ULL) {
        std::vector<BasinCountMsg> r0_large;
        grid.route_2d_pods(
            my_large_basins.data(), my_large_basins.size(),
            [](const BasinCountMsg&) noexcept { return 0; },
            r0_large);

        std::vector<BasinWorkerMsg> r0_assigned;
        if (grid.rank() == 0) {
            std::sort(r0_large.begin(), r0_large.end(),
                      [](const BasinCountMsg& a, const BasinCountMsg& b) noexcept {
                          return (a.count != b.count) ? (a.count > b.count) : (a.root_gid < b.root_gid);
                      });
            using LoadRank = std::pair<double, uint32_t>;
            std::priority_queue<LoadRank, std::vector<LoadRank>, std::greater<LoadRank>> pq;
            for (int r = 0; r < grid.size(); ++r) pq.emplace(0.0, static_cast<uint32_t>(r));

            r0_assigned.resize(r0_large.size());
            for (size_t i = 0; i < r0_large.size(); ++i) {
                auto [cur_load, wrk] = pq.top();
                pq.pop();
                const double cost = std::pow(static_cast<double>(r0_large[i].count), 1.25);
                pq.emplace(cur_load + cost, wrk);
                r0_assigned[i] = BasinWorkerMsg{
                    r0_large[i].root_gid, wrk,
                    static_cast<uint32_t>(std::min<uint64_t>(UINT32_MAX, r0_large[i].count))};
            }
        }

        std::vector<BasinWorkerMsg> my_lpt_res;
        grid.route_2d_pods(
            r0_assigned.data(), r0_assigned.size(),
            [](const BasinWorkerMsg& m) noexcept { return static_cast<int>(shard_of(m.root_gid)); },
            my_lpt_res);
        owned_lpt_worker.reserve(my_lpt_res.size() * 2 + 8);
        for (const auto& m : my_lpt_res) owned_lpt_worker[m.root_gid] = m.worker_rank;
    }

    // Query `shard_of(root_gid)` for `(total_count, worker_rank)` of every distinct `root_gid` in `local_bcounts`
    struct RootRouteReq {
        GlobalSeqId root_gid;
        uint32_t req_rank;
        uint32_t pad;
    };
    struct RootRouteResp {
        GlobalSeqId root_gid;
        uint32_t worker_rank;
        uint32_t is_non_singleton;
        uint32_t dst_rank;
        uint32_t pad;
    };
    std::vector<RootRouteReq> rreqs(local_bcounts.size());
    for (size_t i = 0; i < local_bcounts.size(); ++i) {
        rreqs[i] = RootRouteReq{local_bcounts[i].root_gid, static_cast<uint32_t>(grid.rank()), 0u};
    }
    std::vector<RootRouteReq> in_rreqs;
    grid.route_2d_pods(
        rreqs.data(), rreqs.size(),
        [](const RootRouteReq& q) noexcept { return static_cast<int>(shard_of(q.root_gid)); },
        in_rreqs);

    std::vector<RootRouteResp> out_rresps(in_rreqs.size());
    const uint64_t world_p = static_cast<uint64_t>(grid.size());
    for (size_t i = 0; i < in_rreqs.size(); ++i) {
        const GlobalSeqId rg = in_rreqs[i].root_gid;
        const auto it = std::lower_bound(
            rem_owned.begin(), rem_owned.end(), rg,
            [](const BasinCountMsg& b, GlobalSeqId val) noexcept { return b.root_gid < val; });
        const uint64_t bsz = (it != rem_owned.end() && it->root_gid == rg) ? it->count : 1ULL;
        uint32_t wrk = static_cast<uint32_t>(mix_seq_id64(rg) % world_p);
        if (bsz >= 512ULL) {
            const auto wit = owned_lpt_worker.find(rg);
            if (wit != owned_lpt_worker.end()) wrk = wit->second;
        }
        out_rresps[i] = RootRouteResp{rg, wrk, (bsz >= 2ULL) ? 1u : 0u, in_rreqs[i].req_rank, 0u};
    }

    std::vector<RootRouteResp> recv_rresps;
    grid.route_2d_pods(
        out_rresps.data(), out_rresps.size(),
        [](const RootRouteResp& r) noexcept { return static_cast<int>(r.dst_rank); },
        recv_rresps);
    std::sort(recv_rresps.begin(), recv_rresps.end(),
              [](const RootRouteResp& a, const RootRouteResp& b) noexcept { return a.root_gid < b.root_gid; });

    auto lookup_basin_worker = [&](GlobalSeqId rg, uint32_t& out_wrk) noexcept -> bool {
        const auto it = std::lower_bound(
            recv_rresps.begin(), recv_rresps.end(), rg,
            [](const RootRouteResp& r, GlobalSeqId val) noexcept { return r.root_gid < val; });
        if (it != recv_rresps.end() && it->root_gid == rg && it->is_non_singleton != 0u) {
            out_wrk = it->worker_rank;
            return true;
        }
        return false;
    };

    // Ship non-singleton unsettled 5-bit sequences + CentroidSubtreeMeta + Inherited LSH Edges to `worker_rank`!
    std::vector<uint64_t> ship_counts(static_cast<size_t>(grid.size()), 0ULL);
    for (uint64_t lid : active_local_ids) {
        if (settled_in_mega[static_cast<size_t>(lid)]) continue;
        uint32_t wrk = 0;
        if (!lookup_basin_worker(uf.parent_gid(lid), wrk)) continue;  // Singleton -> 0 network bytes!
        ship_counts[wrk] += sizeof(ShippedMemberHdr) + DistSeqStore::packed_byte_length(store.length(lid));
    }

    std::vector<uint64_t> ship_off(static_cast<size_t>(grid.size() + 1), 0ULL);
    for (int r = 0; r < grid.size(); ++r) {
        ship_off[static_cast<size_t>(r + 1)] =
            ship_off[static_cast<size_t>(r)] + ship_counts[static_cast<size_t>(r)];
    }
    std::vector<uint8_t> ship_buf(static_cast<size_t>(ship_off[static_cast<size_t>(grid.size())]));
    {
        std::vector<uint64_t> wr = ship_off;
        for (uint64_t lid : active_local_ids) {
            if (settled_in_mega[static_cast<size_t>(lid)]) continue;
            const GlobalSeqId broot = uf.parent_gid(lid);
            uint32_t wrk = 0;
            if (!lookup_basin_worker(broot, wrk)) continue;

            uint32_t rlen = 0;
            const uint8_t* ptr = nullptr;
            size_t pb = 0;
            store.packed_slice(lid, rlen, ptr, pb);
            const CentroidSubtreeMeta sm =
                subtree_meta_local
                    ? (*subtree_meta_local)[static_cast<size_t>(lid)]
                    : CentroidSubtreeMeta{1u,
                                          static_cast<uint16_t>(std::min<uint32_t>(65535u, rlen)),
                                          static_cast<uint16_t>(std::min<uint32_t>(65535u, rlen))};
            const ShippedMemberHdr hdr{
                broot, store.local_to_global_id(lid), sm, rlen, static_cast<uint32_t>(pb)};
            uint64_t& pos = wr[wrk];
            std::memcpy(ship_buf.data() + pos, &hdr, sizeof(hdr));
            pos += sizeof(hdr);
            if (pb > 0) {
                std::memcpy(ship_buf.data() + pos, ptr, pb);
                pos += pb;
            }
        }
    }

    std::vector<uint8_t> worker_recv_members;
    grid.route_2d_variable_bytes(ship_counts, ship_buf.data(), worker_recv_members);
    std::vector<uint8_t>().swap(ship_buf);

    // Ship inherited `VerifiedEdge64`s (`u` or `v` is guaranteed to be a local member on this rank!)
    std::vector<ShippedSeedEdge> out_seed_edges;
    out_seed_edges.reserve(inherited_edges.size());
    for (const auto& ve : inherited_edges) {
        const GlobalSeqId local_end = (shard_of(ve.u) == my_shard) ? ve.u : ve.v;
        if (shard_of(local_end) != my_shard) continue;
        const uint64_t lid = local_of(local_end);
        if (settled_in_mega[static_cast<size_t>(lid)]) continue;
        const GlobalSeqId broot = uf.parent_gid(lid);
        uint32_t wrk = 0;
        if (!lookup_basin_worker(broot, wrk)) continue;
        out_seed_edges.push_back(ShippedSeedEdge{broot, ve.u, ve.v, ve.id_q15, 0u, wrk});
    }
    std::vector<VerifiedEdge64>().swap(inherited_edges);

    std::vector<ShippedSeedEdge> worker_seed_edges;
    grid.route_2d_pods(
        out_seed_edges.data(), out_seed_edges.size(),
        [](const ShippedSeedEdge& se) noexcept { return static_cast<int>(se.dst_worker); },
        worker_seed_edges, nthreads);
    std::vector<ShippedSeedEdge>().swap(out_seed_edges);

    // Group received basin members and seed edges by `basin_root` on `worker_rank`
    struct RecvMemRef {
        ShippedMemberHdr hdr;
        size_t packed_off;
    };
    std::vector<RecvMemRef> w_mems;
    {
        size_t cur = 0;
        while (cur < worker_recv_members.size()) {
            ShippedMemberHdr hdr{};
            std::memcpy(&hdr, worker_recv_members.data() + cur, sizeof(hdr));
            cur += sizeof(hdr);
            w_mems.push_back(RecvMemRef{hdr, cur});
            cur += hdr.packed_bytes;
        }
    }
    std::sort(w_mems.begin(), w_mems.end(), [](const RecvMemRef& a, const RecvMemRef& b) noexcept {
        if (a.hdr.basin_root != b.hdr.basin_root) return a.hdr.basin_root < b.hdr.basin_root;
        return is_better_canonical_root(
            a.hdr.member_gid, a.hdr.residue_len, b.hdr.member_gid, b.hdr.residue_len);
    });

    std::sort(worker_seed_edges.begin(), worker_seed_edges.end(),
              [](const ShippedSeedEdge& a, const ShippedSeedEdge& b) noexcept {
                  if (a.basin_root != b.basin_root) return a.basin_root < b.basin_root;
                  if (a.u != b.u) return a.u < b.u;
                  return a.v < b.v;
              });

    struct WorkerBasinSpan {
        GlobalSeqId root;
        size_t mem_beg;
        size_t mem_end;
        size_t edge_beg;
        size_t edge_end;
    };
    std::vector<WorkerBasinSpan> w_basins;
    {
        size_t i = 0;
        size_t e_cur = 0;
        while (i < w_mems.size()) {
            const GlobalSeqId r = w_mems[i].hdr.basin_root;
            size_t j = i + 1;
            while (j < w_mems.size() && w_mems[j].hdr.basin_root == r) ++j;
            while (e_cur < worker_seed_edges.size() && worker_seed_edges[e_cur].basin_root < r) ++e_cur;
            const size_t eb = e_cur;
            while (e_cur < worker_seed_edges.size() && worker_seed_edges[e_cur].basin_root == r) ++e_cur;
            w_basins.push_back(WorkerBasinSpan{r, i, j, eb, e_cur});
            i = j;
        }
    }

    // Sort basins descending by member count so giant basins run first with collaborative OpenMP threads,
    // followed by OpenMP dynamic scheduling across medium/small basins!
    std::sort(w_basins.begin(), w_basins.end(),
              [](const WorkerBasinSpan& a, const WorkerBasinSpan& b) noexcept {
                  const size_t sa = a.mem_end - a.mem_beg;
                  const size_t sb = b.mem_end - b.mem_beg;
                  return (sa != sb) ? (sa > sb) : (a.root < b.root);
              });

    std::vector<RepAssignMsg> worker_assign_out;
    uint64_t greedy_dp_local = 0;
    double max_single_b_sec = 0.0;

    auto run_one_worker_basin = [&](const WorkerBasinSpan& wb,
                                    size_t basin_threads,
                                    ScratchArena& b_arena,
                                    GreedyClusterWorkspace64& gws,
                                    std::vector<GlobalSeqId>& ids_buf,
                                    std::vector<std::string_view>& views_buf,
                                    std::vector<GlobalSeqId>& meta_ids_buf,
                                    std::vector<CentroidSubtreeMeta>& meta_vals_buf,
                                    std::vector<VerifiedEdge64>& sedges_buf,
                                    std::vector<std::pair<GlobalSeqId, GlobalSeqId>>& assign_buf,
                                    uint64_t& dp_acc) {
        const size_t cnt = wb.mem_end - wb.mem_beg;
        b_arena.reset();
        uint64_t tot_chars = 0;
        for (size_t k = wb.mem_beg; k < wb.mem_end; ++k) {
            tot_chars += w_mems[k].hdr.residue_len + 128ULL;
        }
        b_arena.ensure_capacity(static_cast<size_t>(tot_chars + 65536ULL));

        ids_buf.resize(cnt);
        views_buf.resize(cnt);
        bool any_weighted = false;
        for (size_t k = 0; k < cnt; ++k) {
            const auto& mr = w_mems[wb.mem_beg + k];
            ids_buf[k] = mr.hdr.member_gid;
            views_buf[k] = DistSeqStore::unpack_into_arena(
                worker_recv_members.data() + mr.packed_off, mr.hdr.residue_len, b_arena);
            if (mr.hdr.sub_meta.weight > 1u) any_weighted = true;
        }

        const CentroidSubtreeMeta* sm_ptr = nullptr;
        const GlobalSeqId* sm_ids_ptr = nullptr;
        size_t sm_cnt = 0;
        if (any_weighted) {
            // Sort `(member_gid, sub_meta)` by `member_gid ASC` for `LocalGreedyClusterer64::get_subtree_meta`
            std::vector<std::pair<GlobalSeqId, CentroidSubtreeMeta>> tmp_m(cnt);
            for (size_t k = 0; k < cnt; ++k) {
                tmp_m[k] = {w_mems[wb.mem_beg + k].hdr.member_gid, w_mems[wb.mem_beg + k].hdr.sub_meta};
            }
            std::sort(tmp_m.begin(), tmp_m.end(),
                      [](const auto& a, const auto& b) noexcept { return a.first < b.first; });
            meta_ids_buf.resize(cnt);
            meta_vals_buf.resize(cnt);
            for (size_t k = 0; k < cnt; ++k) {
                meta_ids_buf[k] = tmp_m[k].first;
                meta_vals_buf[k] = tmp_m[k].second;
            }
            sm_ptr = meta_vals_buf.data();
            sm_ids_ptr = meta_ids_buf.data();
            sm_cnt = cnt;
        }

        sedges_buf.clear();
        for (size_t e = wb.edge_beg; e < wb.edge_end; ++e) {
            sedges_buf.push_back(VerifiedEdge64{
                worker_seed_edges[e].u, worker_seed_edges[e].v, worker_seed_edges[e].id_q15, 0u});
        }

        LocalGreedyClusterer64 cl(
            prof, sm_ptr, opts.base.enable_hub_tier_index, sm_ids_ptr, sm_cnt);
        assign_buf.clear();

        const bool use_graph_sc =
            (prof.cluster_mode == ClusterMode::SetCover &&
             prof.cov_mode != CoverageMode::TargetShort &&
             opts.base.enable_dynamic_graph_set_cover);

        GreedyClusterStats gst{};
        if (use_graph_sc) {
            gst = cl.cluster_predecoded_basin_graph_set_cover(
                ids_buf.data(), views_buf.data(), cnt,
                sedges_buf.empty() ? nullptr : sedges_buf.data(), sedges_buf.size(),
                basin_threads, /*neg_cache=*/nullptr, gws, assign_buf);
        } else {
            gst = cl.cluster_predecoded_parallel(
                ids_buf.data(), views_buf.data(), cnt, basin_threads, gws, assign_buf,
                sedges_buf.empty() ? nullptr : sedges_buf.data(), sedges_buf.size(),
                /*neg_cache=*/nullptr);
        }
        dp_acc += gst.banded_alignments;
    };

    size_t giant_end = 0;
    while (giant_end < w_basins.size() &&
           (w_basins[giant_end].mem_end - w_basins[giant_end].mem_beg) >= 512u) {
        ++giant_end;
    }

    size_t micro_beg = giant_end;
    const bool batch_micro_sc =
        (prof.cluster_mode == ClusterMode::SetCover &&
         prof.cov_mode != CoverageMode::TargetShort);
    if (batch_micro_sc) {
        while (micro_beg < w_basins.size() &&
               (w_basins[micro_beg].mem_end - w_basins[micro_beg].mem_beg) > 16u) {
            ++micro_beg;
        }
    } else {
        micro_beg = w_basins.size();
    }

    // Collaborative multi-threaded execution for large basins (`>= 512`)
    if (giant_end > 0) {
        ScratchArena b_arena(8ULL << 20);
        GreedyClusterWorkspace64 gws;
        std::vector<GlobalSeqId> ids_buf, meta_ids_buf;
        std::vector<std::string_view> views_buf;
        std::vector<CentroidSubtreeMeta> meta_vals_buf;
        std::vector<VerifiedEdge64> sedges_buf;
        std::vector<std::pair<GlobalSeqId, GlobalSeqId>> assign_buf;

        for (size_t bi = 0; bi < giant_end; ++bi) {
            const auto tb0 = std::chrono::steady_clock::now();
            run_one_worker_basin(
                w_basins[bi], opts.base.threads, b_arena, gws,
                ids_buf, views_buf, meta_ids_buf, meta_vals_buf, sedges_buf, assign_buf, greedy_dp_local);
            const double bsec = std::chrono::duration<double>(std::chrono::steady_clock::now() - tb0).count();
            max_single_b_sec = std::max(max_single_b_sec, bsec);
            for (const auto& [m, r] : assign_buf) {
                worker_assign_out.push_back(RepAssignMsg{m, r});
            }
        }
    }

    // Embarrassingly parallel OpenMP dynamic loop across medium basins (`17 .. 511`, or `< 512` in LongestFirst)
    if (giant_end < micro_beg) {
        std::vector<std::vector<RepAssignMsg>> th_assign(static_cast<size_t>(nthreads));
        #pragma omp parallel num_threads(nthreads) reduction(+:greedy_dp_local) reduction(max:max_single_b_sec)
        {
            const int tid = omp_get_thread_num();
            auto& loc_out = th_assign[static_cast<size_t>(tid)];
            ScratchArena b_arena(1ULL << 20);
            GreedyClusterWorkspace64 gws;
            std::vector<GlobalSeqId> ids_buf, meta_ids_buf;
            std::vector<std::string_view> views_buf;
            std::vector<CentroidSubtreeMeta> meta_vals_buf;
            std::vector<VerifiedEdge64> sedges_buf;
            std::vector<std::pair<GlobalSeqId, GlobalSeqId>> assign_buf;

            #pragma omp for schedule(dynamic, 8)
            for (size_t bi = giant_end; bi < micro_beg; ++bi) {
                const auto tb0 = std::chrono::steady_clock::now();
                uint64_t dp_loc = 0;
                run_one_worker_basin(
                    w_basins[bi], 1u, b_arena, gws,
                    ids_buf, views_buf, meta_ids_buf, meta_vals_buf, sedges_buf, assign_buf, dp_loc);
                greedy_dp_local += dp_loc;
                const double bsec = std::chrono::duration<double>(std::chrono::steady_clock::now() - tb0).count();
                if (bsec > max_single_b_sec) max_single_b_sec = bsec;
                for (const auto& [m, r] : assign_buf) {
                    loc_out.push_back(RepAssignMsg{m, r});
                }
            }
        }
        for (auto& v : th_assign) {
            worker_assign_out.insert(worker_assign_out.end(), v.begin(), v.end());
        }
    }

    // Cross-basin 32-way AVX-512 wave batching across micro-basins (`count <= 16` in SetCover mode)!
    if (micro_beg < w_basins.size()) {
        constexpr size_t kMicroBatch = 256;
        const size_t num_mb = (w_basins.size() - micro_beg + kMicroBatch - 1u) / kMicroBatch;
        std::vector<std::vector<RepAssignMsg>> th_assign(static_cast<size_t>(nthreads));

        #pragma omp parallel num_threads(nthreads) reduction(+:greedy_dp_local)
        {
            const int tid = omp_get_thread_num();
            auto& loc_out = th_assign[static_cast<size_t>(tid)];
            ScratchArena mb_arena(4ULL << 20);
            GreedyClusterWorkspace64 gws;
            std::vector<GlobalSeqId> batch_ids;
            std::vector<std::string_view> batch_views;
            std::vector<GlobalSeqId> meta_ids;
            std::vector<CentroidSubtreeMeta> meta_vals;
            std::vector<MicroBasinSetCoverState> states;
            std::vector<uint8_t> is_fast_star;
            std::vector<AlignPairTask64> tasks64;
            std::vector<MicroBasinPendingRef> refs;
            std::vector<AlignPairResult> res64;
            std::vector<VerifiedEdge64> sedges;
            std::vector<std::pair<GlobalSeqId, GlobalSeqId>> assign_buf;

            #pragma omp for schedule(dynamic, 1)
            for (size_t mb = 0; mb < num_mb; ++mb) {
                const size_t b0 = micro_beg + mb * kMicroBatch;
                const size_t b1 = std::min<size_t>(w_basins.size(), b0 + kMicroBatch);
                const size_t nb = b1 - b0;

                size_t tot_seqs = 0;
                uint64_t tot_chars = 0;
                bool any_weighted = false;
                for (size_t k = b0; k < b1; ++k) {
                    tot_seqs += (w_basins[k].mem_end - w_basins[k].mem_beg);
                    for (size_t m = w_basins[k].mem_beg; m < w_basins[k].mem_end; ++m) {
                        tot_chars += w_mems[m].hdr.residue_len + 128ULL;
                        if (w_mems[m].hdr.sub_meta.weight > 1u) any_weighted = true;
                    }
                }
                mb_arena.reset();
                mb_arena.ensure_capacity(static_cast<size_t>(tot_chars + 65536ULL));
                batch_ids.resize(tot_seqs);
                batch_views.resize(tot_seqs);

                size_t cur_off = 0;
                for (size_t k = b0; k < b1; ++k) {
                    for (size_t m = w_basins[k].mem_beg; m < w_basins[k].mem_end; ++m) {
                        batch_ids[cur_off] = w_mems[m].hdr.member_gid;
                        batch_views[cur_off] = DistSeqStore::unpack_into_arena(
                            worker_recv_members.data() + w_mems[m].packed_off,
                            w_mems[m].hdr.residue_len, mb_arena);
                        ++cur_off;
                    }
                }

                const CentroidSubtreeMeta* sm_ptr = nullptr;
                const GlobalSeqId* sm_ids_ptr = nullptr;
                size_t sm_cnt = 0;
                if (any_weighted) {
                    std::vector<std::pair<GlobalSeqId, CentroidSubtreeMeta>> tmp_m;
                    tmp_m.reserve(tot_seqs);
                    for (size_t k = b0; k < b1; ++k) {
                        for (size_t m = w_basins[k].mem_beg; m < w_basins[k].mem_end; ++m) {
                            tmp_m.emplace_back(w_mems[m].hdr.member_gid, w_mems[m].hdr.sub_meta);
                        }
                    }
                    std::sort(tmp_m.begin(), tmp_m.end(),
                              [](const auto& a, const auto& b) noexcept { return a.first < b.first; });
                    meta_ids.resize(tot_seqs);
                    meta_vals.resize(tot_seqs);
                    for (size_t i = 0; i < tot_seqs; ++i) {
                        meta_ids[i] = tmp_m[i].first;
                        meta_vals[i] = tmp_m[i].second;
                    }
                    sm_ptr = meta_vals.data();
                    sm_ids_ptr = meta_ids.data();
                    sm_cnt = tot_seqs;
                }

                LocalGreedyClusterer64 cl(
                    prof, sm_ptr, opts.base.enable_hub_tier_index, sm_ids_ptr, sm_cnt);
                states.assign(nb, MicroBasinSetCoverState{});
                is_fast_star.assign(nb, 0u);
                tasks64.clear();
                refs.clear();

                uint32_t seq_off = 0;
                for (size_t idx = 0; idx < nb; ++idx) {
                    const auto& wb = w_basins[b0 + idx];
                    const size_t cnt = wb.mem_end - wb.mem_beg;
                    sedges.clear();
                    for (size_t e = wb.edge_beg; e < wb.edge_end; ++e) {
                        sedges.push_back(VerifiedEdge64{
                            worker_seed_edges[e].u, worker_seed_edges[e].v, worker_seed_edges[e].id_q15, 0u});
                    }
                    assign_buf.clear();
                    if (cl.try_resolve_star_from_predecoded(
                            batch_ids.data() + seq_off, batch_views.data() + seq_off, cnt,
                            sedges.empty() ? nullptr : sedges.data(), sedges.size(), assign_buf)) {
                        is_fast_star[idx] = 1u;
                        for (const auto& [m, r] : assign_buf) loc_out.push_back(RepAssignMsg{m, r});
                    } else {
                        uint64_t inline_dp = 0;
                        cl.prepare_micro_set_cover(
                            batch_ids.data() + seq_off, batch_views.data() + seq_off, cnt,
                            seq_off, static_cast<uint16_t>(idx), gws, states[idx],
                            tasks64, refs, inline_dp,
                            sedges.empty() ? nullptr : sedges.data(), sedges.size(), nullptr);
                        greedy_dp_local += inline_dp;
                    }
                    seq_off += static_cast<uint32_t>(cnt);
                }

                if (!tasks64.empty()) {
                    greedy_dp_local += tasks64.size();
                    res64.resize(tasks64.size());
                    align::align_banded_batch_views_simd(
                        tasks64.data(), res64.data(), tasks64.size(),
                        [&](size_t k) noexcept {
                            const auto& rf = refs[k];
                            const uint32_t base = states[rf.local_idx].ids_off;
                            return std::pair<std::string_view, std::string_view>{
                                batch_views[base + rf.j_slot], batch_views[base + rf.i_slot]};
                        },
                        prof.similarity, prof.coverage, prof.cov_mode, FailSpanMode::None, 1);
                    for (size_t k = 0; k < tasks64.size(); ++k) {
                        if (res64[k].passed) {
                            const auto& rf = refs[k];
                            auto& st = states[rf.local_idx];
                            const uint16_t q = pack_identity_q15(res64[k].identity);
                            st.adj[rf.i_slot] |= static_cast<uint16_t>(1u << rf.j_slot);
                            st.adj[rf.j_slot] |= static_cast<uint16_t>(1u << rf.i_slot);
                            st.id_mat[rf.i_slot][rf.j_slot] = q;
                            st.id_mat[rf.j_slot][rf.i_slot] = q;
                        }
                    }
                }

                for (size_t idx = 0; idx < nb; ++idx) {
                    if (is_fast_star[idx]) continue;
                    const auto& st = states[idx];
                    assign_buf.clear();
                    cl.finalize_micro_set_cover(
                        batch_ids.data() + st.ids_off, batch_views.data() + st.ids_off, st, assign_buf);
                    for (const auto& [m, r] : assign_buf) loc_out.push_back(RepAssignMsg{m, r});
                }
            }
        }
        for (auto& v : th_assign) {
            worker_assign_out.insert(worker_assign_out.end(), v.begin(), v.end());
        }
    }

    std::vector<uint8_t>().swap(worker_recv_members);
    std::vector<ShippedSeedEdge>().swap(worker_seed_edges);

    // Route `(member_gid -> rep_gid)` assignments back to `shard_of(member_gid)`!
    std::vector<RepAssignMsg> recv_assign;
    grid.route_2d_pods(
        worker_assign_out.data(), worker_assign_out.size(),
        [](const RepAssignMsg& m) noexcept { return static_cast<int>(shard_of(m.member_gid)); },
        recv_assign, nthreads);

    for (const auto& a : recv_assign) {
        const size_t lid = static_cast<size_t>(local_of(a.member_gid));
        if (is_active_local[lid]) {
            out_pass_rep_local[lid] = a.rep_gid;
        }
    }

    const double fc_sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_fc0).count();
    io_stats.intra_basin_greedy_seconds += fc_sec;
    io_stats.final_cluster_seconds += fc_sec;
    io_stats.greedy_banded_dp_calls += grid.allreduce_sum_u64(greedy_dp_local);
    if (is_final_target_pass) {
        io_stats.max_single_basin_seconds = grid.allreduce_max_f64(max_single_b_sec);
    }
}

// Stationary-Member Multi-Hop Cascade BoundaryCheck (`100%` Exact-SW Purity Guarantee!)
void run_distributed_boundary_check(const MpiGrid& grid,
                                    const DistSeqStore& store,
                                    const SimilarityProfile& target_prof,
                                    const DistPipelineOptions& opts,
                                    const std::vector<GlobalSeqId>& pass0_rep_local,
                                    std::vector<GlobalSeqId>& inout_rep_local,
                                    PipelineStats& io_stats) {
    const auto t0 = std::chrono::steady_clock::now();
    const int nthreads = static_cast<int>(std::max<size_t>(1, opts.base.threads));
    const size_t local_n = inout_rep_local.size();

    // Identify multi-hop cascade members on this shard (`final_rep != self && final_rep != pass0_rep`)
    std::vector<uint64_t> multi_hop_lids;
    for (size_t lid = 0; lid < local_n; ++lid) {
        const GlobalSeqId self_gid = store.local_to_global_id(lid);
        const GlobalSeqId fr = inout_rep_local[lid];
        if (fr != self_gid && fr != pass0_rep_local[lid]) {
            multi_hop_lids.push_back(lid);
        }
    }

    const uint64_t global_checked = grid.allreduce_sum_u64(multi_hop_lids.size());
    io_stats.boundary_checked_members = global_checked;
    if (global_checked == 0ULL) return;

    // Pull unique `final_rep` 5-bit sequences via 2D Relay Deduplication!
    std::vector<GlobalSeqId> unique_reps(multi_hop_lids.size());
    for (size_t i = 0; i < multi_hop_lids.size(); ++i) {
        unique_reps[i] = inout_rep_local[static_cast<size_t>(multi_hop_lids[i])];
    }
    std::sort(unique_reps.begin(), unique_reps.end());
    unique_reps.erase(std::unique(unique_reps.begin(), unique_reps.end()), unique_reps.end());

    PulledPackedSeqBatch rep_batch;
    grid.pull_5bit_sequences(
        unique_reps.data(), unique_reps.size(),
        [&](uint64_t lid, uint32_t& rlen, const uint8_t*& ptr, size_t& bytes) {
            store.packed_slice(lid, rlen, ptr, bytes);
        },
        rep_batch);

    uint64_t tot_rchars = 0;
    for (uint32_t l : rep_batch.residue_lengths) tot_rchars += l + 1ULL;
    std::vector<char> rep_ascii(static_cast<size_t>(tot_rchars) + 64u, '\0');
    std::vector<std::string_view> rep_views(rep_batch.size());
    {
        uint64_t off = 0;
        for (size_t i = 0; i < rep_batch.size(); ++i) {
            const uint32_t rl = rep_batch.residue_lengths[i];
            DistSeqStore::unpack_5bit_sequence(rep_batch.packed_ptr(i), rl, rep_ascii.data() + off);
            rep_views[i] = std::string_view(rep_ascii.data() + off, rl);
            off += rl + 1ULL;
        }
    }

    std::vector<std::vector<uint64_t>> th_drifted(static_cast<size_t>(nthreads));
    #pragma omp parallel num_threads(nthreads)
    {
        const int tid = omp_get_thread_num();
        auto& loc_d = th_drifted[static_cast<size_t>(tid)];
        ScratchArena m_arena(4ULL << 20);

        #pragma omp for schedule(dynamic, 64)
        for (size_t i = 0; i < multi_hop_lids.size(); ++i) {
            m_arena.reset();
            const uint64_t lid = multi_hop_lids[i];
            const GlobalSeqId fr = inout_rep_local[static_cast<size_t>(lid)];
            const auto it = std::lower_bound(unique_reps.begin(), unique_reps.end(), fr);
            const std::string_view v_fr = rep_views[static_cast<size_t>(it - unique_reps.begin())];
            m_arena.ensure_capacity(
                (static_cast<size_t>(store.length(lid)) + v_fr.size()) * 32u + (2ULL << 20));
            const std::string_view v_m = store.decode_local_into_arena(lid, m_arena);

            if (!pass_length_gate(
                    static_cast<uint32_t>(v_m.size()), static_cast<uint32_t>(v_fr.size()),
                    target_prof.coverage, target_prof.cov_mode)) {
                loc_d.push_back(lid);
                continue;
            }

            const int32_t diag = align::estimate_best_diagonal(v_m, v_fr, m_arena, target_prof.alphabet_lut);
            const auto de = align::evaluate_anchor_diagonal(v_m, v_fr, diag, target_prof);
            if (de.decision == align::DiagDecision::AcceptUngapped) continue;

            if (target_prof.fast_mode) {
                const auto fs = align::evaluate_fast_single_shift_splice(v_m, v_fr, diag, target_prof, m_arena);
                if (!fs.passed) loc_d.push_back(lid);
                continue;
            }

            const size_t cp = m_arena.checkpoint();
            auto sw = align::banded_smith_waterman(
                v_m, v_fr, diag, target_prof.band_width,
                target_prof.similarity, target_prof.coverage, target_prof.cov_mode, m_arena);
            if (!sw.passed) {
                m_arena.rewind(cp);
                const int32_t wide_d =
                    (static_cast<int32_t>(v_m.size()) - static_cast<int32_t>(v_fr.size())) / 2;
                sw = align::banded_smith_waterman(
                    v_m, v_fr, wide_d, 64u,
                    target_prof.similarity, target_prof.coverage, target_prof.cov_mode, m_arena);
            }
            if (!sw.passed) loc_d.push_back(lid);
        }
    }

    std::vector<uint64_t> drifted_lids;
    for (auto& v : th_drifted) {
        drifted_lids.insert(drifted_lids.end(), v.begin(), v.end());
    }
    const uint64_t global_drifted = grid.allreduce_sum_u64(drifted_lids.size());
    io_stats.boundary_drifted_members = global_drifted;

    if (global_drifted > 0ULL) {
        // Ship drifted sibling groups `(old_fr, member_gid, 5-bit seq)` to `mix_seq_id64(old_fr) % P`
        // so drifted siblings re-cluster cleanly into idempotent sub-clusters!
        std::vector<GlobalSeqId> drifted_old_fr(drifted_lids.size());
        const uint64_t world_p = static_cast<uint64_t>(grid.size());
        std::vector<uint64_t> d_counts(static_cast<size_t>(grid.size()), 0ULL);
        for (size_t i = 0; i < drifted_lids.size(); ++i) {
            const uint64_t lid = drifted_lids[i];
            const GlobalSeqId old_fr = inout_rep_local[static_cast<size_t>(lid)];
            drifted_old_fr[i] = old_fr;
            inout_rep_local[static_cast<size_t>(lid)] = store.local_to_global_id(lid);
            const size_t wrk = static_cast<size_t>(mix_seq_id64(old_fr) % world_p);
            d_counts[wrk] += sizeof(ShippedMemberHdr) + DistSeqStore::packed_byte_length(store.length(lid));
        }

        std::vector<uint64_t> d_off(static_cast<size_t>(grid.size() + 1), 0ULL);
        for (int r = 0; r < grid.size(); ++r) {
            d_off[static_cast<size_t>(r + 1)] = d_off[static_cast<size_t>(r)] + d_counts[static_cast<size_t>(r)];
        }
        std::vector<uint8_t> d_buf(static_cast<size_t>(d_off[static_cast<size_t>(grid.size())]));
        {
            std::vector<uint64_t> wr = d_off;
            for (size_t i = 0; i < drifted_lids.size(); ++i) {
                const uint64_t lid = drifted_lids[i];
                const GlobalSeqId old_fr = drifted_old_fr[i];
                const size_t wrk = static_cast<size_t>(mix_seq_id64(old_fr) % world_p);
                uint32_t rlen = 0;
                const uint8_t* ptr = nullptr;
                size_t pb = 0;
                store.packed_slice(lid, rlen, ptr, pb);
                const ShippedMemberHdr hdr{
                    old_fr, store.local_to_global_id(lid), CentroidSubtreeMeta{}, rlen, static_cast<uint32_t>(pb)};
                uint64_t& pos = wr[wrk];
                std::memcpy(d_buf.data() + pos, &hdr, sizeof(hdr));
                pos += sizeof(hdr);
                if (pb > 0) {
                    std::memcpy(d_buf.data() + pos, ptr, pb);
                    pos += pb;
                }
            }
        }

        std::vector<uint8_t> d_recv;
        grid.route_2d_variable_bytes(d_counts, d_buf.data(), d_recv);
        std::vector<uint8_t>().swap(d_buf);

        struct DriftedRef {
            ShippedMemberHdr hdr;
            size_t off;
        };
        std::vector<DriftedRef> drefs;
        {
            size_t cur = 0;
            while (cur < d_recv.size()) {
                ShippedMemberHdr hdr{};
                std::memcpy(&hdr, d_recv.data() + cur, sizeof(hdr));
                cur += sizeof(hdr);
                drefs.push_back(DriftedRef{hdr, cur});
                cur += hdr.packed_bytes;
            }
        }
        std::sort(drefs.begin(), drefs.end(), [](const DriftedRef& a, const DriftedRef& b) noexcept {
            if (a.hdr.basin_root != b.hdr.basin_root) return a.hdr.basin_root < b.hdr.basin_root;
            return is_better_canonical_root(
                a.hdr.member_gid, a.hdr.residue_len, b.hdr.member_gid, b.hdr.residue_len);
        });

        LocalGreedyClusterer64 dcl(target_prof);
        GreedyClusterWorkspace64 dws;
        ScratchArena darena(1ULL << 20);
        std::vector<RepAssignMsg> d_assign_out;
        {
            size_t i = 0;
            while (i < drefs.size()) {
                size_t j = i + 1;
                while (j < drefs.size() && drefs[j].hdr.basin_root == drefs[i].hdr.basin_root) ++j;
                const size_t cnt = j - i;
                if (cnt >= 2) {
                    darena.reset();
                    uint64_t chars = 0;
                    for (size_t k = i; k < j; ++k) chars += drefs[k].hdr.residue_len + 128ULL;
                    darena.ensure_capacity(static_cast<size_t>(chars + 65536ULL));
                    std::vector<GlobalSeqId> ids(cnt);
                    std::vector<std::string_view> views(cnt);
                    for (size_t k = 0; k < cnt; ++k) {
                        ids[k] = drefs[i + k].hdr.member_gid;
                        views[k] = DistSeqStore::unpack_into_arena(
                            d_recv.data() + drefs[i + k].off, drefs[i + k].hdr.residue_len, darena);
                    }
                    std::vector<std::pair<GlobalSeqId, GlobalSeqId>> grp_a;
                    dcl.cluster_predecoded(ids.data(), views.data(), cnt, dws, grp_a);
                    for (const auto& [m, r] : grp_a) d_assign_out.push_back(RepAssignMsg{m, r});
                }
                i = j;
            }
        }

        std::vector<RepAssignMsg> d_assign_recv;
        grid.route_2d_pods(
            d_assign_out.data(), d_assign_out.size(),
            [](const RepAssignMsg& m) noexcept { return static_cast<int>(shard_of(m.member_gid)); },
            d_assign_recv, nthreads);
        for (const auto& a : d_assign_recv) {
            inout_rep_local[static_cast<size_t>(local_of(a.member_gid))] = a.rep_gid;
        }
    }

    const double bsec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    io_stats.boundary_check_seconds += bsec;
    io_stats.final_cluster_seconds += bsec;
}

// Distributed `--cov-mode 1` (`CoverageMode::TargetShort`) Windowed Containment-Minimizer Short-Fragment Absorption!
void run_distributed_short_frag_absorption(const MpiGrid& grid,
                                           const DistSeqStore& store,
                                           const SimilarityProfile& prof,
                                           const DistPipelineOptions& opts,
                                           std::vector<GlobalSeqId>& inout_rep_local,
                                           PipelineStats& io_stats) {
    if (prof.cov_mode != CoverageMode::TargetShort) return;
    const auto t0 = std::chrono::steady_clock::now();
    const int nthreads = static_cast<int>(std::max<size_t>(1, opts.base.threads));
    const size_t local_n = inout_rep_local.size();
    const uint16_t my_shard = store.my_shard_id();

    // Collect local surviving representatives (`rep_of[lid] == self_gid && len >= min_seq_len`)
    std::vector<uint64_t> local_rep_lids;
    for (size_t lid = 0; lid < local_n; ++lid) {
        if (inout_rep_local[lid] == store.local_to_global_id(lid) &&
            store.length(lid) >= opts.base.min_seq_len) {
            local_rep_lids.push_back(lid);
        }
    }
    if (grid.allreduce_sum_u64(local_rep_lids.size()) < 2ULL) return;

    const bool use_exact_7mer = (prof.similarity >= 0.78f);
    uint8_t lut[256];
    if (use_exact_7mer) {
        std::fill(std::begin(lut), std::end(lut), kInvalidResidue);
        constexpr const char* kAA20 = "ARNDCQEGHILKMFPSTWYV";
        for (uint8_t idx = 0; idx < 20; ++idx) {
            const unsigned char up = static_cast<unsigned char>(kAA20[idx]);
            lut[up] = idx;
            lut[up + ('a' - 'A')] = idx;
        }
    } else {
        std::memcpy(lut, prof.alphabet_lut, 256);
    }
    const uint32_t seed_span = use_exact_7mer ? 7u : 8u;

    #pragma pack(push, 1)
    struct MiniPostMsg {
        uint32_t bucket24;
        GlobalSeqId rep_gid;
        uint32_t rep_len;
        uint16_t pos16;
        uint8_t tag8;
        uint8_t is_query_only;
    };
    struct FragCandMsg {
        GlobalSeqId frag_gid;
        GlobalSeqId parent_gid;
        int32_t diag;
    };
    #pragma pack(pop)

    auto extract_posts = [&](std::string_view seq,
                             GlobalSeqId gid,
                             uint32_t win_w,
                             uint8_t q_only,
                             std::vector<MiniPostMsg>& out) {
        if (seq.size() < seed_span) return;
        struct DeqElem {
            uint64_t h;
            uint32_t b24;
            uint8_t t8;
            uint16_t p16;
            uint32_t ord;
        };
        DeqElem deq[16];
        uint32_t dq_h = 0, dq_t = 0, last_ord = UINT32_MAX;
        DeqElem gmin{UINT64_MAX, 0, 0, 0, 0};
        uint64_t roll = 0;
        uint32_t vrun = 0, ord = 0;
        const uint32_t slen = static_cast<uint32_t>(seq.size());

        for (size_t i = 0; i < seq.size(); ++i) {
            const uint8_t c = lut[static_cast<unsigned char>(seq[i])];
            if (c == kInvalidResidue) {
                vrun = 0;
                roll = 0;
                continue;
            }
            uint64_t rkey = 0;
            if (use_exact_7mer) {
                roll = ((roll << 5) | c) & ((1ULL << 35) - 1ULL);
                if (++vrun < 7u) continue;
                rkey = roll;
            } else {
                roll = ((roll << 4) | c) & 0xFFFFFFFFULL;
                if (++vrun < 8u) continue;
                rkey = (roll & 0xFFULL) | (((roll >> 12) & 0xFULL) << 8) | (((roll >> 20) & 0xFFFULL) << 12);
            }
            const uint64_t h = simd::murmur3_fmix64(rkey, 0xA5B357059E3779B9ULL);
            const uint32_t b24 = static_cast<uint32_t>(h) & 0xFFFFFFu;
            const uint8_t t8 = static_cast<uint8_t>((h >> 24) & 0xFFu);
            const uint16_t p16 = static_cast<uint16_t>(std::min<size_t>(65534u, i + 1u - seed_span));
            const DeqElem cur{h, b24, t8, p16, ord};
            if (h < gmin.h) gmin = cur;

            if (win_w <= 1u) {
                out.push_back(MiniPostMsg{b24, gid, slen, p16, t8, q_only});
            } else {
                while (dq_t > dq_h && deq[(dq_t - 1u) & 15u].h >= h) --dq_t;
                deq[dq_t & 15u] = cur;
                ++dq_t;
                while (dq_t > dq_h && (ord + 1u > win_w) && deq[dq_h & 15u].ord <= ord - win_w) ++dq_h;
                if (ord + 1u >= win_w) {
                    const DeqElem& mn = deq[dq_h & 15u];
                    if (mn.ord != last_ord) {
                        last_ord = mn.ord;
                        out.push_back(MiniPostMsg{mn.b24, gid, slen, mn.p16, mn.t8, q_only});
                    }
                }
            }
            ++ord;
        }
        if (ord > 0 && gmin.h != UINT64_MAX && out.empty()) {
            out.push_back(MiniPostMsg{gmin.b24, gid, slen, gmin.p16, gmin.t8, q_only});
        }
    };

    // Emit index minimizers (`W = 10`) + dense query seeds (`W = 1` for short `< 160 aa` fragments, `W = 4` otherwise)
    std::vector<std::vector<MiniPostMsg>> th_posts(static_cast<size_t>(nthreads));
    #pragma omp parallel num_threads(nthreads)
    {
        const int tid = omp_get_thread_num();
        auto& loc_p = th_posts[static_cast<size_t>(tid)];
        ScratchArena s_arena(1ULL << 20);
        std::vector<MiniPostMsg> tmp;

        #pragma omp for schedule(dynamic, 64)
        for (size_t i = 0; i < local_rep_lids.size(); ++i) {
            s_arena.reset();
            const uint64_t lid = local_rep_lids[i];
            s_arena.ensure_capacity(static_cast<size_t>(store.length(lid)) + 256u);
            const GlobalSeqId gid = store.local_to_global_id(lid);
            const std::string_view sv = store.decode_local_into_arena(lid, s_arena);
            tmp.clear();
            extract_posts(sv, gid, /*win_w=*/10u, /*q_only=*/0u, tmp);
            loc_p.insert(loc_p.end(), tmp.begin(), tmp.end());

            // Dense query probes ensure short fragments hit parent's W=10 minimizers!
            const uint32_t q_w = (sv.size() <= 160u) ? 1u : 4u;
            tmp.clear();
            extract_posts(sv, gid, q_w, /*q_only=*/1u, tmp);
            loc_p.insert(loc_p.end(), tmp.begin(), tmp.end());
        }
    }

    size_t tot_p = 0;
    for (const auto& v : th_posts) tot_p += v.size();
    std::vector<MiniPostMsg> send_posts;
    send_posts.reserve(tot_p);
    for (auto& v : th_posts) {
        send_posts.insert(send_posts.end(), v.begin(), v.end());
        std::vector<MiniPostMsg>().swap(v);
    }

    const uint64_t world_p = static_cast<uint64_t>(grid.size());
    std::vector<MiniPostMsg> ref_posts;
    grid.route_2d_pods(
        send_posts.data(), send_posts.size(),
        [world_p](const MiniPostMsg& m) noexcept { return static_cast<int>(m.bucket24 % world_p); },
        ref_posts, nthreads);
    std::vector<MiniPostMsg>().swap(send_posts);

    if (ref_posts.size() >= 2) {
        ips2ra::parallel::sort(
            ref_posts.begin(), ref_posts.end(),
            [](const MiniPostMsg& m) noexcept {
                return (static_cast<uint64_t>(m.bucket24) << 8) | m.tag8;
            },
            nthreads);
    }

    std::vector<FragCandMsg> out_fcands;
    {
        size_t i = 0;
        while (i < ref_posts.size()) {
            const uint32_t b = ref_posts[i].bucket24;
            const uint8_t t8 = ref_posts[i].tag8;
            size_t j = i + 1;
            while (j < ref_posts.size() && ref_posts[j].bucket24 == b && ref_posts[j].tag8 == t8) ++j;
            const size_t len = j - i;
            if (len >= 2 && len <= 1024) {
                // Separate target index postings (`is_query_only == 0`) from query postings
                std::sort(ref_posts.begin() + static_cast<ptrdiff_t>(i),
                          ref_posts.begin() + static_cast<ptrdiff_t>(j),
                          [](const MiniPostMsg& a, const MiniPostMsg& b_m) noexcept {
                              if (a.is_query_only != b_m.is_query_only) return a.is_query_only < b_m.is_query_only;
                              return is_better_canonical_root(a.rep_gid, a.rep_len, b_m.rep_gid, b_m.rep_len);
                          });
                size_t tgt_end = i;
                while (tgt_end < j && ref_posts[tgt_end].is_query_only == 0u) ++tgt_end;
                const size_t max_tgts = std::min<size_t>(tgt_end - i, 32u);

                for (size_t qi = tgt_end; qi < j; ++qi) {
                    const auto& q = ref_posts[qi];
                    for (size_t ti = 0; ti < max_tgts; ++ti) {
                        const auto& p = ref_posts[i + ti];
                        if (p.rep_gid == q.rep_gid) continue;
                        if (!is_better_canonical_root(p.rep_gid, p.rep_len, q.rep_gid, q.rep_len)) break;
                        const uint32_t slack =
                            static_cast<uint32_t>(prof.max_indel_ratio * static_cast<float>(q.rep_len)) + 8u;
                        if (!pass_geometric_overhang(q.rep_len, q.pos16, p.rep_len, p.pos16,
                                                     prof.coverage, slack, CoverageMode::TargetShort)) {
                            continue;
                        }
                        const int32_t diag = static_cast<int32_t>(q.pos16) - static_cast<int32_t>(p.pos16);
                        out_fcands.push_back(FragCandMsg{q.rep_gid, p.rep_gid, diag});
                    }
                }
            }
            i = j;
        }
    }
    std::vector<MiniPostMsg>().swap(ref_posts);

    std::vector<FragCandMsg> recv_fcands;
    grid.route_2d_pods(
        out_fcands.data(), out_fcands.size(),
        [](const FragCandMsg& c) noexcept { return static_cast<int>(shard_of(c.frag_gid)); },
        recv_fcands, nthreads);
    std::vector<FragCandMsg>().swap(out_fcands);

    // Deduplicate `(frag_gid, parent_gid, diag >> 4)` on home shard `shard_of(frag_gid)`
    std::sort(recv_fcands.begin(), recv_fcands.end(),
              [](const FragCandMsg& a, const FragCandMsg& b) noexcept {
                  if (a.frag_gid != b.frag_gid) return a.frag_gid < b.frag_gid;
                  if (a.parent_gid != b.parent_gid) return a.parent_gid < b.parent_gid;
                  return (a.diag >> 4) < (b.diag >> 4);
              });
    recv_fcands.erase(
        std::unique(recv_fcands.begin(), recv_fcands.end(),
                    [](const FragCandMsg& a, const FragCandMsg& b) noexcept {
                        return a.frag_gid == b.frag_gid &&
                               a.parent_gid == b.parent_gid &&
                               ((a.diag >> 4) == (b.diag >> 4));
                    }),
        recv_fcands.end());

    // Cap at top 16 candidate parents per `frag_gid`
    {
        size_t wr = 0, i = 0;
        while (i < recv_fcands.size()) {
            size_t j = i + 1;
            while (j < recv_fcands.size() && recv_fcands[j].frag_gid == recv_fcands[i].frag_gid) ++j;
            const size_t take = std::min<size_t>(j - i, 16u);
            for (size_t k = 0; k < take; ++k) recv_fcands[wr++] = recv_fcands[i + k];
            i = j;
        }
        recv_fcands.resize(wr);
    }

    std::vector<GlobalSeqId> unique_parents(recv_fcands.size());
    for (size_t i = 0; i < recv_fcands.size(); ++i) unique_parents[i] = recv_fcands[i].parent_gid;
    std::sort(unique_parents.begin(), unique_parents.end());
    unique_parents.erase(std::unique(unique_parents.begin(), unique_parents.end()), unique_parents.end());

    PulledPackedSeqBatch pbatch;
    grid.pull_5bit_sequences(
        unique_parents.data(), unique_parents.size(),
        [&](uint64_t lid, uint32_t& rlen, const uint8_t*& ptr, size_t& bytes) {
            store.packed_slice(lid, rlen, ptr, bytes);
        },
        pbatch);

    uint64_t tot_pchars = 0;
    for (uint32_t l : pbatch.residue_lengths) tot_pchars += l + 1ULL;
    std::vector<char> p_ascii(static_cast<size_t>(tot_pchars) + 64u, '\0');
    std::vector<std::string_view> p_views(pbatch.size());
    {
        uint64_t off = 0;
        for (size_t i = 0; i < pbatch.size(); ++i) {
            const uint32_t rl = pbatch.residue_lengths[i];
            DistSeqStore::unpack_5bit_sequence(pbatch.packed_ptr(i), rl, p_ascii.data() + off);
            p_views[i] = std::string_view(p_ascii.data() + off, rl);
            off += rl + 1ULL;
        }
    }

    // Group `recv_fcands` runs per `frag_gid` and verify exact `TargetShort` containment!
    struct FragSpan {
        size_t beg;
        size_t end;
    };
    std::vector<FragSpan> fspans;
    {
        size_t i = 0;
        while (i < recv_fcands.size()) {
            size_t j = i + 1;
            while (j < recv_fcands.size() && recv_fcands[j].frag_gid == recv_fcands[i].frag_gid) ++j;
            fspans.push_back(FragSpan{i, j});
            i = j;
        }
    }

    uint64_t max_plen = 0;
    for (uint32_t l : pbatch.residue_lengths) max_plen = std::max<uint64_t>(max_plen, l);

    std::vector<GlobalSeqId> absorbed_rep_local = inout_rep_local;
    #pragma omp parallel num_threads(nthreads)
    {
        ScratchArena f_arena(4ULL << 20);
        #pragma omp for schedule(dynamic, 32)
        for (size_t fi = 0; fi < fspans.size(); ++fi) {
            f_arena.reset();
            const GlobalSeqId fgid = recv_fcands[fspans[fi].beg].frag_gid;
            const uint64_t flid = local_of(fgid);
            f_arena.ensure_capacity(
                static_cast<size_t>(store.length(flid) + max_plen) * 32u + (2ULL << 20));
            const std::string_view v_f = store.decode_local_into_arena(flid, f_arena);
            const uint32_t lf = static_cast<uint32_t>(v_f.size());

            GlobalSeqId best_p = kInvalidGlobalId;
            uint16_t best_q15 = 0;
            uint32_t best_plen = 0;

            for (size_t k = fspans[fi].beg; k < fspans[fi].end; ++k) {
                const GlobalSeqId pgid = recv_fcands[k].parent_gid;
                const auto pit = std::lower_bound(unique_parents.begin(), unique_parents.end(), pgid);
                const std::string_view v_p = p_views[static_cast<size_t>(pit - unique_parents.begin())];
                const uint32_t lp = static_cast<uint32_t>(v_p.size());
                if (!is_better_canonical_root(pgid, lp, fgid, lf)) continue;

                const size_t cp = f_arena.checkpoint();
                const int32_t d = recv_fcands[k].diag;
                const auto de = align::evaluate_anchor_diagonal(v_f, v_p, d, prof);
                uint16_t q15 = 0;
                if (de.decision == align::DiagDecision::AcceptUngapped) {
                    q15 = pack_identity_q15(de.ungapped_identity);
                } else if (prof.fast_mode) {
                    const auto fs = align::evaluate_fast_single_shift_splice(v_f, v_p, d, prof, f_arena);
                    if (fs.passed) q15 = pack_identity_q15(fs.identity);
                } else {
                    const auto sw = align::banded_smith_waterman(
                        v_f, v_p, d, prof.band_width,
                        prof.similarity, prof.coverage, CoverageMode::TargetShort, f_arena);
                    if (sw.passed) q15 = pack_identity_q15(sw.identity);
                }
                f_arena.rewind(cp);

                if (q15 > 0) {
                    const bool take =
                        (best_p == kInvalidGlobalId) ||
                        (prof.cluster_mode == ClusterMode::LongestFirst
                             ? is_better_canonical_root(pgid, lp, best_p, best_plen)
                             : (q15 > best_q15 ||
                                (q15 == best_q15 && is_better_canonical_root(pgid, lp, best_p, best_plen))));
                    if (take) {
                        best_p = pgid;
                        best_q15 = q15;
                        best_plen = lp;
                    }
                }
            }

            if (best_p != kInvalidGlobalId) {
                absorbed_rep_local[static_cast<size_t>(flid)] = best_p;
            }
        }
    }

    // Flatten multi-hop fragment chains (`frag -> mid_rep -> top_rep`) via iterative composition
    // and verify multi-hop containment so partition idempotency & SW purity remain 100%!
    for (int hop = 0; hop < 6; ++hop) {
        std::vector<GlobalSeqId> prev = absorbed_rep_local;
        compose_cascade_assignments(grid, my_shard, prev, absorbed_rep_local);
        uint64_t changed = 0;
        for (size_t i = 0; i < local_n; ++i) {
            if (absorbed_rep_local[i] != prev[i]) ++changed;
        }
        if (grid.allreduce_max_u64(changed) == 0ULL) break;
    }

    // Propagate rep absorptions onto all original members (`inout_rep_local`) and boundary-verify!
    std::vector<GlobalSeqId> orig_rep = inout_rep_local;
    compose_cascade_assignments(grid, my_shard, absorbed_rep_local, inout_rep_local);
    run_distributed_boundary_check(grid, store, prof, opts, orig_rep, inout_rep_local, io_stats);
    (void)t0;
}

// Distributed Dual-Alphabet Complementary Seed Representative Consolidation (`s < 0.62`, sparse sets / `--consolidate-reps`):
// Rescues isolated `[0.50, 0.70)` twilight homologs across MPI shards using exact 15-class spaced-6-mer (`11010111`)
// + 12-class BLOSUM62 biochemical spaced-7-mer (`1101011011`), matching single-node `SlideConsolidate`!
void run_distributed_rep_consolidation(const MpiGrid& grid,
                                       const DistSeqStore& store,
                                       const SimilarityProfile& prof,
                                       const DistPipelineOptions& opts,
                                       std::vector<GlobalSeqId>& inout_rep_local,
                                       PipelineStats& io_stats) {
    if (prof.similarity >= 0.80f || prof.cov_mode == CoverageMode::TargetShort) return;
    if (prof.alphabet_size > 16) return;
    const auto t0 = std::chrono::steady_clock::now();
    const int nthreads = static_cast<int>(std::max<size_t>(1, opts.base.threads));
    const size_t local_n = inout_rep_local.size();
    const uint16_t my_shard = store.my_shard_id();

    std::vector<uint64_t> rep_lids;
    for (size_t lid = 0; lid < local_n; ++lid) {
        if (inout_rep_local[lid] == store.local_to_global_id(lid) &&
            store.length(lid) >= opts.base.min_seq_len) {
            rep_lids.push_back(lid);
        }
    }
    if (grid.allreduce_sum_u64(rep_lids.size()) < 2ULL) return;

    std::vector<CentroidSubtreeMeta> sub_meta;
    compute_active_subtree_meta(grid, store, inout_rep_local, sub_meta);

    const uint8_t* lut15 = prof.alphabet_lut;
    uint8_t lut12[256];
    std::fill(std::begin(lut12), std::end(lut12), kInvalidResidue);
    {
        auto set12 = [&](char ch, uint8_t cls) noexcept {
            const auto u = static_cast<unsigned char>(ch);
            lut12[u] = cls;
            lut12[u + ('a' - 'A')] = cls;
        };
        set12('A', 0); set12('C', 1);
        set12('D', 2); set12('E', 2);
        set12('F', 3); set12('Y', 3);
        set12('G', 4); set12('H', 5);
        set12('I', 6); set12('L', 6); set12('V', 6); set12('M', 6);
        set12('K', 7); set12('R', 7);
        set12('N', 8); set12('Q', 8);
        set12('P', 9);
        set12('S', 10); set12('T', 10);
        set12('W', 11);
    }

    #pragma pack(push, 1)
    struct SlideSeedMsg {
        uint32_t tagged_key;  // bit 24: table_id (0=15-AA spaced6, 1=12-AA spaced7), bits 0..23: bucket24
        GlobalSeqId rep_gid;
        uint32_t rep_len;
        uint32_t weight;
        uint16_t pos16;
        uint16_t fp16;
    };
    struct SlideCandHit {
        GlobalSeqId mem_gid;
        GlobalSeqId hub_gid;
        int32_t diag;
    };
    #pragma pack(pop)

    const bool deep_twilight = (prof.similarity < 0.65f);
    std::vector<std::vector<SlideSeedMsg>> th_seeds(static_cast<size_t>(nthreads));

    #pragma omp parallel num_threads(nthreads)
    {
        const int tid = omp_get_thread_num();
        auto& loc_s = th_seeds[static_cast<size_t>(tid)];
        ScratchArena s_arena(1ULL << 20);

        #pragma omp for schedule(dynamic, 64)
        for (size_t i = 0; i < rep_lids.size(); ++i) {
            s_arena.reset();
            const uint64_t lid = rep_lids[i];
            const uint32_t slen = store.length(lid);
            s_arena.ensure_capacity(static_cast<size_t>(slen) + 256u);
            const std::string_view sv = store.decode_local_into_arena(lid, s_arena);
            const GlobalSeqId gid = store.local_to_global_id(lid);
            const uint32_t wt = std::max<uint32_t>(1u, sub_meta[static_cast<size_t>(lid)].weight);

            // Template A: 15-AA spaced-6-mer (`11010111` over span 8)
            const uint32_t smask_a = (slen > 512u) ? 3u : ((slen > 220u) ? 1u : 0u);
            uint64_t w15 = 0;
            uint32_t run15 = 0;
            for (size_t p = 0; p < sv.size(); ++p) {
                const uint8_t c = lut15[static_cast<unsigned char>(sv[p])];
                if (c == kInvalidResidue) { run15 = 0; w15 = 0; continue; }
                w15 = ((w15 << 4) | c) & 0xFFFFFFFFULL;
                if (++run15 >= 8u) {
                    uint32_t cm = 0;
                    for (int s = 0; s < 8; ++s) cm |= (1u << ((w15 >> (s * 4)) & 0xFu));
                    if (__builtin_popcount(cm) < 4) continue;
                    const uint32_t key24 = static_cast<uint32_t>(
                        (w15 & 0xFFFu) | (((w15 >> 16) & 0xFu) << 12) | (((w15 >> 24) & 0xFFu) << 16));
                    const uint32_t sbits = static_cast<uint32_t>((static_cast<uint64_t>(key24) * 0x9E3779B97F4A7C15ULL) >> 61);
                    if ((sbits & smask_a) != 0u) continue;
                    const uint16_t p16 = static_cast<uint16_t>(std::min<size_t>(65534u, p + 1u - 8u));
                    loc_s.push_back(SlideSeedMsg{key24, gid, slen, wt, p16, 0u});
                }
            }

            // Template B: 12-AA biochemical spaced-7-mer (`1101011011` over span 10)
            if (deep_twilight) {
                const uint32_t smask_b = (slen > 512u) ? 3u : ((slen > 220u) ? 1u : 0u);
                uint64_t w12 = 0;
                uint32_t run12 = 0;
                for (size_t p = 0; p < sv.size(); ++p) {
                    const uint8_t c = lut12[static_cast<unsigned char>(sv[p])];
                    if (c == kInvalidResidue) { run12 = 0; w12 = 0; continue; }
                    w12 = ((w12 << 4) | c) & 0xFFFFFFFFFFULL;
                    if (++run12 >= 10u) {
                        const uint32_t raw28 = static_cast<uint32_t>(
                            (w12 & 0xFFu) | (((w12 >> 12) & 0xFFu) << 8) |
                            (((w12 >> 24) & 0xFu) << 16) | (((w12 >> 32) & 0xFFu) << 20));
                        uint32_t cm = 0;
                        int ilvm = 0;
                        for (int s = 0; s < 7; ++s) {
                            const uint32_t nib = (raw28 >> (s * 4)) & 0xFu;
                            cm |= (1u << nib);
                            if (nib == 6u) ++ilvm;
                        }
                        if (__builtin_popcount(cm) < 4 || ilvm > 4) continue;
                        const uint64_t h = simd::murmur3_fmix64(raw28, 0x9E3779B97F4A7C15ULL);
                        if (((h >> 61) & smask_b) != 0ULL) continue;
                        const uint32_t key24 = (1u << 24) | (static_cast<uint32_t>(h) & 0xFFFFFFu);
                        const uint16_t fp16 = static_cast<uint16_t>((h >> 24) & 0xFFFFu);
                        const uint16_t p16 = static_cast<uint16_t>(std::min<size_t>(65534u, p + 1u - 10u));
                        loc_s.push_back(SlideSeedMsg{key24, gid, slen, wt, p16, fp16});
                    }
                }
            }
        }
    }

    size_t tot_s = 0;
    for (const auto& v : th_seeds) tot_s += v.size();
    std::vector<SlideSeedMsg> send_s;
    send_s.reserve(tot_s);
    for (auto& v : th_seeds) {
        send_s.insert(send_s.end(), v.begin(), v.end());
        std::vector<SlideSeedMsg>().swap(v);
    }

    const uint64_t world_p = static_cast<uint64_t>(grid.size());
    std::vector<SlideSeedMsg> ref_s;
    grid.route_2d_pods(
        send_s.data(), send_s.size(),
        [world_p](const SlideSeedMsg& m) noexcept {
            return static_cast<int>(mix_seq_id64(m.tagged_key) % world_p);
        },
        ref_s, nthreads);
    std::vector<SlideSeedMsg>().swap(send_s);

    if (ref_s.size() >= 2) {
        ips2ra::parallel::sort(
            ref_s.begin(), ref_s.end(),
            [](const SlideSeedMsg& m) noexcept {
                return (static_cast<uint64_t>(m.tagged_key) << 16) | m.fp16;
            },
            nthreads);
    }

    std::vector<std::vector<SlideCandHit>> th_hits(static_cast<size_t>(nthreads));
    struct SeedSpan { size_t beg; uint32_t len; };
    std::vector<SeedSpan> sspans;
    {
        size_t i = 0;
        while (i < ref_s.size()) {
            size_t j = i + 1;
            while (j < ref_s.size() &&
                   ref_s[j].tagged_key == ref_s[i].tagged_key &&
                   ref_s[j].fp16 == ref_s[i].fp16) ++j;
            if (j - i >= 2 && j - i <= 256) {
                sspans.push_back(SeedSpan{i, static_cast<uint32_t>(j - i)});
            }
            i = j;
        }
    }

    const bool is_set_cover = (prof.cluster_mode == ClusterMode::SetCover);
    #pragma omp parallel num_threads(nthreads)
    {
        const int tid = omp_get_thread_num();
        auto& loc_h = th_hits[static_cast<size_t>(tid)];
        #pragma omp for schedule(dynamic, 128)
        for (size_t si = 0; si < sspans.size(); ++si) {
            SlideSeedMsg* beg = ref_s.data() + sspans[si].beg;
            const size_t cnt = sspans[si].len;
            std::sort(beg, beg + cnt, [&](const SlideSeedMsg& a, const SlideSeedMsg& b) noexcept {
                if (is_set_cover && a.weight != b.weight) return a.weight > b.weight;
                return is_better_canonical_root(a.rep_gid, a.rep_len, b.rep_gid, b.rep_len);
            });
            const size_t max_hubs = std::min<size_t>(cnt, 8u);
            for (size_t hi = 0; hi < max_hubs; ++hi) {
                const auto& hub = beg[hi];
                for (size_t mi = hi + 1; mi < cnt; ++mi) {
                    const auto& mem = beg[mi];
                    if (hub.rep_gid == mem.rep_gid) continue;
                    if (!pass_length_gate(mem.rep_len, hub.rep_len, prof.coverage, prof.cov_mode)) continue;
                    const uint32_t slack =
                        static_cast<uint32_t>(prof.max_indel_ratio * static_cast<float>(std::max(hub.rep_len, mem.rep_len))) + 8u;
                    if (!pass_geometric_overhang(mem.rep_len, mem.pos16, hub.rep_len, hub.pos16,
                                                 prof.coverage, slack, prof.cov_mode)) {
                        continue;
                    }
                    const int32_t d = static_cast<int32_t>(mem.pos16) - static_cast<int32_t>(hub.pos16);
                    loc_h.push_back(SlideCandHit{mem.rep_gid, hub.rep_gid, d});
                }
            }
        }
    }
    std::vector<SlideSeedMsg>().swap(ref_s);

    size_t tot_h = 0;
    for (const auto& v : th_hits) tot_h += v.size();
    std::vector<SlideCandHit> send_h;
    send_h.reserve(tot_h);
    for (auto& v : th_hits) {
        send_h.insert(send_h.end(), v.begin(), v.end());
        std::vector<SlideCandHit>().swap(v);
    }

    std::vector<SlideCandHit> recv_h;
    grid.route_2d_pods(
        send_h.data(), send_h.size(),
        [](const SlideCandHit& c) noexcept { return static_cast<int>(shard_of(c.mem_gid)); },
        recv_h, nthreads);
    std::vector<SlideCandHit>().swap(send_h);

    if (recv_h.size() >= 2) {
        ips2ra::parallel::sort(
            recv_h.begin(), recv_h.end(),
            [](const SlideCandHit& c) noexcept { return c.mem_gid; }, nthreads);
    }

    // Tally colinear votes per `(mem_gid, hub_gid, diag >> 4)` and keep top 8 candidate hubs per `mem_gid`
    struct VoteCand {
        GlobalSeqId mem_gid;
        GlobalSeqId hub_gid;
        int32_t diag;
        uint16_t votes;
    };
    std::vector<VoteCand> vcands;
    {
        size_t i = 0;
        while (i < recv_h.size()) {
            size_t j = i + 1;
            while (j < recv_h.size() && recv_h[j].mem_gid == recv_h[i].mem_gid) ++j;
            std::sort(recv_h.begin() + static_cast<ptrdiff_t>(i),
                      recv_h.begin() + static_cast<ptrdiff_t>(j),
                      [](const SlideCandHit& a, const SlideCandHit& b) noexcept {
                          if (a.hub_gid != b.hub_gid) return a.hub_gid < b.hub_gid;
                          return (a.diag >> 4) < (b.diag >> 4);
                      });
            std::vector<VoteCand> loc_v;
            size_t k = i;
            while (k < j) {
                size_t e = k + 1;
                while (e < j && recv_h[e].hub_gid == recv_h[k].hub_gid &&
                       ((recv_h[e].diag >> 4) == (recv_h[k].diag >> 4))) ++e;
                const uint16_t cnt = static_cast<uint16_t>(std::min<size_t>(65535u, e - k));
                const uint32_t ml = store.length(local_of(recv_h[k].mem_gid));
                if (cnt >= 2u || ml < 140u) {
                    loc_v.push_back(VoteCand{recv_h[k].mem_gid, recv_h[k].hub_gid, recv_h[k].diag, cnt});
                }
                k = e;
            }
            if (loc_v.size() > 8u) {
                std::partial_sort(loc_v.begin(), loc_v.begin() + 8, loc_v.end(),
                                  [](const VoteCand& a, const VoteCand& b) noexcept {
                                      return (a.votes != b.votes) ? (a.votes > b.votes) : (a.hub_gid < b.hub_gid);
                                  });
                loc_v.resize(8u);
            }
            vcands.insert(vcands.end(), loc_v.begin(), loc_v.end());
            i = j;
        }
    }
    std::vector<SlideCandHit>().swap(recv_h);

    std::vector<GlobalSeqId> unique_hubs(vcands.size());
    for (size_t i = 0; i < vcands.size(); ++i) unique_hubs[i] = vcands[i].hub_gid;
    std::sort(unique_hubs.begin(), unique_hubs.end());
    unique_hubs.erase(std::unique(unique_hubs.begin(), unique_hubs.end()), unique_hubs.end());

    PulledPackedSeqBatch hbatch;
    grid.pull_5bit_sequences(
        unique_hubs.data(), unique_hubs.size(),
        [&](uint64_t lid, uint32_t& rlen, const uint8_t*& ptr, size_t& bytes) {
            store.packed_slice(lid, rlen, ptr, bytes);
        },
        hbatch);

    uint64_t tot_hchars = 0;
    for (uint32_t l : hbatch.residue_lengths) {
        tot_hchars += l + 1ULL;
    }
    std::vector<char> h_ascii(static_cast<size_t>(tot_hchars) + 64u, '\0');
    std::vector<std::string_view> h_views(hbatch.size());
    {
        uint64_t off = 0;
        for (size_t i = 0; i < hbatch.size(); ++i) {
            const uint32_t rl = hbatch.residue_lengths[i];
            DistSeqStore::unpack_5bit_sequence(hbatch.packed_ptr(i), rl, h_ascii.data() + off);
            h_views[i] = std::string_view(h_ascii.data() + off, rl);
            off += rl + 1ULL;
        }
    }

    struct VSpan { size_t beg; size_t end; };
    std::vector<VSpan> vspans;
    {
        size_t i = 0;
        while (i < vcands.size()) {
            size_t j = i + 1;
            while (j < vcands.size() && vcands[j].mem_gid == vcands[i].mem_gid) ++j;
            vspans.push_back(VSpan{i, j});
            i = j;
        }
    }

    // Pre-decode local candidate member views once, screen via `evaluate_anchor_diagonal`, and batch
    // all surviving `NeedBandedDp` pairs through 32-way AVX-512 `align_banded_batch_views_simd`!
    uint64_t tot_mchars = 0;
    for (const auto& vs : vspans) {
        tot_mchars += store.length(local_of(vcands[vs.beg].mem_gid)) + 1ULL;
    }
    std::vector<char> m_ascii(static_cast<size_t>(tot_mchars) + 64u, '\0');
    std::vector<std::string_view> m_views(vspans.size());
    {
        uint64_t off = 0;
        for (size_t vi = 0; vi < vspans.size(); ++vi) {
            const uint64_t mlid = local_of(vcands[vspans[vi].beg].mem_gid);
            uint32_t rl = 0;
            const uint8_t* ptr = nullptr;
            size_t pb = 0;
            store.packed_slice(mlid, rl, ptr, pb);
            DistSeqStore::unpack_5bit_sequence(ptr, rl, m_ascii.data() + off);
            m_views[vi] = std::string_view(m_ascii.data() + off, rl);
            off += rl + 1ULL;
        }
    }

    struct PendSlideTask {
        uint32_t vspan_idx;
        uint32_t hub_slot;
        int16_t diag16;
    };
    std::vector<uint16_t> best_q15_vec(vspans.size(), 0u);
    std::vector<GlobalSeqId> best_hub_vec(vspans.size(), kInvalidGlobalId);
    std::vector<std::vector<PendSlideTask>> th_ptasks(static_cast<size_t>(nthreads));

    #pragma omp parallel num_threads(nthreads)
    {
        const int tid = omp_get_thread_num();
        auto& loc_pt = th_ptasks[static_cast<size_t>(tid)];
        #pragma omp for schedule(dynamic, 64)
        for (size_t vi = 0; vi < vspans.size(); ++vi) {
            const uint64_t mlid = local_of(vcands[vspans[vi].beg].mem_gid);
            const std::string_view v_m = m_views[vi];
            const auto sm = sub_meta[static_cast<size_t>(mlid)];

            for (size_t k = vspans[vi].beg; k < vspans[vi].end; ++k) {
                const GlobalSeqId hgid = vcands[k].hub_gid;
                const auto hit = std::lower_bound(unique_hubs.begin(), unique_hubs.end(), hgid);
                const uint32_t hslot = static_cast<uint32_t>(hit - unique_hubs.begin());
                const std::string_view v_h = h_views[hslot];
                const uint32_t lh = static_cast<uint32_t>(v_h.size());
                if (sm.weight > 1u &&
                    (!pass_length_gate(sm.min_len, lh, prof.coverage, prof.cov_mode) ||
                     !pass_length_gate(sm.max_len, lh, prof.coverage, prof.cov_mode))) {
                    continue;
                }

                const int32_t d = vcands[k].diag;
                const auto de = align::evaluate_anchor_diagonal(v_m, v_h, d, prof);
                if (de.decision == align::DiagDecision::AcceptUngapped) {
                    const uint16_t q15 = pack_identity_q15(de.ungapped_identity);
                    if (q15 > best_q15_vec[vi]) {
                        best_q15_vec[vi] = q15;
                        best_hub_vec[vi] = hgid;
                    }
                } else if (de.decision == align::DiagDecision::NeedBandedDp || vcands[k].votes >= 3u) {
                    loc_pt.push_back(PendSlideTask{
                        static_cast<uint32_t>(vi), hslot,
                        static_cast<int16_t>(std::clamp(d, -32767, 32767))});
                }
            }
        }
    }

    size_t tot_pt = 0;
    for (const auto& v : th_ptasks) tot_pt += v.size();
    std::vector<PendSlideTask> ptasks;
    ptasks.reserve(tot_pt);
    for (auto& v : th_ptasks) {
        ptasks.insert(ptasks.end(), v.begin(), v.end());
        std::vector<PendSlideTask>().swap(v);
    }

    if (!ptasks.empty()) {
        std::vector<AlignPairTask64> sw_tasks(ptasks.size());
        std::vector<AlignPairResult> sw_res(ptasks.size());
        const uint16_t eff_bw = std::max<uint16_t>(48u, prof.band_width);
        #pragma omp parallel for schedule(static) num_threads(nthreads)
        for (size_t i = 0; i < ptasks.size(); ++i) {
            sw_tasks[i] = AlignPairTask64{
                vcands[vspans[ptasks[i].vspan_idx].beg].mem_gid,
                unique_hubs[ptasks[i].hub_slot],
                ptasks[i].diag16,
                eff_bw};
        }
        align::align_banded_batch_views_simd(
            sw_tasks.data(), sw_res.data(), ptasks.size(),
            [&](size_t i) noexcept {
                return std::pair<std::string_view, std::string_view>{
                    m_views[ptasks[i].vspan_idx], h_views[ptasks[i].hub_slot]};
            },
            prof.similarity, prof.coverage, prof.cov_mode, FailSpanMode::None, nthreads);

        for (size_t i = 0; i < ptasks.size(); ++i) {
            if (!sw_res[i].passed) continue;
            const uint32_t vi = ptasks[i].vspan_idx;
            const uint16_t q15 = pack_identity_q15(sw_res[i].identity);
            if (q15 > best_q15_vec[vi]) {
                best_q15_vec[vi] = q15;
                best_hub_vec[vi] = unique_hubs[ptasks[i].hub_slot];
            }
        }
    }

    std::vector<GlobalSeqId> next_rep_local = inout_rep_local;
    for (size_t vi = 0; vi < vspans.size(); ++vi) {
        if (best_hub_vec[vi] != kInvalidGlobalId) {
            const uint64_t mlid = local_of(vcands[vspans[vi].beg].mem_gid);
            next_rep_local[static_cast<size_t>(mlid)] = best_hub_vec[vi];
        }
    }

    // Break any rare equal-weight cycles via `is_better_canonical_root` check on remote targets,
    // flatten 2-hop chains, propagate to members, and run `BoundaryCheck` for 100% Exact-SW purity!
    for (int hop = 0; hop < 4; ++hop) {
        std::vector<GlobalSeqId> prev = next_rep_local;
        compose_cascade_assignments(grid, my_shard, prev, next_rep_local);
        uint64_t changed = 0;
        for (size_t i = 0; i < local_n; ++i) {
            if (next_rep_local[i] != prev[i]) ++changed;
        }
        if (grid.allreduce_max_u64(changed) == 0ULL) break;
    }

    std::vector<GlobalSeqId> orig_rep = inout_rep_local;
    compose_cascade_assignments(grid, my_shard, next_rep_local, inout_rep_local);
    run_distributed_boundary_check(grid, store, prof, opts, orig_rep, inout_rep_local, io_stats);

    const double sc_sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    io_stats.intra_basin_greedy_seconds += sc_sec;
    io_stats.final_cluster_seconds += sc_sec;
}

}  // namespace

PipelineStats DistClusteringPipeline::run_end_to_end(
    const MpiGrid& grid,
    DistSeqStore& store,
    const DistPipelineOptions& opts,
    std::vector<GlobalSeqId>& out_local_rep_of) {
    const auto t_all0 = std::chrono::steady_clock::now();
    PipelineStats stats{};
    stats.total_sequences = store.global_num_sequences();
    stats.used_64bit_ids = true;

    const size_t local_n = static_cast<size_t>(store.local_num_sequences());
    out_local_rep_of.resize(local_n);
    for (size_t i = 0; i < local_n; ++i) {
        out_local_rep_of[i] = store.local_to_global_id(i);
    }
    if (stats.total_sequences == 0ULL) return stats;

    // Build target `SimilarityProfile`
    SimilarityProfile target_prof = SimilarityProfile::from_similarity(
        opts.base.similarity, opts.base.coverage, opts.base.cov_mode, opts.base.cluster_mode);
    target_prof.fast_mode = opts.base.fast_mode;

    // Build Multi-Stage Geometric Cascade Schedule (aligned with single-node continuous `cascade_dense_t`
    // + ultra-scale `global_N >= 2B` Pass-0 `0.97` pre-collapse):
    struct CascadePassSpec {
        float sim;
        float cov;
        uint32_t max_rounds;
    };
    std::vector<CascadePassSpec> cascade;
    const bool allow_cascade =
        opts.base.allow_micro_core_cascade &&
        opts.base.enable_final_clustering &&
        cluster_mode_runs_final(target_prof.cluster_mode);

    if (allow_cascade) {
        if (stats.total_sequences >= 2000000000ULL && target_prof.similarity < 0.95f) {
            cascade.push_back(CascadePassSpec{0.97f, std::max(0.95f, target_prof.coverage), 8u});
        }
        const double cascade_dense_t =
            (stats.total_sequences <= 15000000ULL)
                ? 0.0
                : std::clamp((static_cast<double>(stats.total_sequences) - 15000000.0) / 5000000.0, 0.0, 1.0);
        if (target_prof.similarity < 0.62f && stats.total_sequences >= 200000ULL) {
            const float p1_sim = static_cast<float>(0.95 - 0.03 * cascade_dense_t);
            const float p1_cov = std::max(target_prof.coverage, static_cast<float>(0.97 - 0.05 * cascade_dense_t));
            const uint32_t p1_m = (cascade_dense_t >= 0.5) ? 14u : 16u;
            const float p2_sim = static_cast<float>(0.72 - 0.04 * cascade_dense_t);
            const float p2_cov = std::max(target_prof.coverage, static_cast<float>(0.95 - 0.05 * cascade_dense_t));
            const uint32_t p2_m = (cascade_dense_t >= 0.5) ? 18u : 20u;
            cascade.push_back(CascadePassSpec{p1_sim, p1_cov, p1_m});
            cascade.push_back(CascadePassSpec{p2_sim, p2_cov, p2_m});
        } else if (target_prof.similarity < 0.75f) {
            const float p1_sim = static_cast<float>(0.98 - 0.045 * cascade_dense_t);
            const float p1_cov = std::max(target_prof.coverage, static_cast<float>(0.99 - 0.06 * cascade_dense_t));
            cascade.push_back(CascadePassSpec{p1_sim, p1_cov, 12u});
        }
    }
    cascade.push_back(CascadePassSpec{
        target_prof.similarity, target_prof.coverage, opts.base.max_rounds_override});

    std::vector<GlobalSeqId> pass0_direct_rep = out_local_rep_of;
    size_t start_pass = 0;
    if (opts.resume && !opts.checkpoint_dir.empty()) {
        size_t done_p = 0;
        if (try_load_cascade_checkpoint(
                grid, opts.checkpoint_dir, cascade.size(), local_n,
                done_p, out_local_rep_of, pass0_direct_rep)) {
            start_pass = done_p + 1;
            if (opts.base.verbose && grid.rank() == 0) {
                std::cerr << "[MPI Resume] Restored cascade checkpoint from pass " << done_p
                          << " (" << opts.checkpoint_dir << ")\n";
            }
        }
    }

    for (size_t p = start_pass; p < cascade.size(); ++p) {
        const bool is_final = (p + 1 == cascade.size());
        SimilarityProfile pass_prof = is_final
                                          ? target_prof
                                          : SimilarityProfile::from_similarity(
                                                cascade[p].sim, cascade[p].cov,
                                                (target_prof.cov_mode == CoverageMode::TargetShort)
                                                    ? CoverageMode::Bidirectional
                                                    : target_prof.cov_mode,
                                                target_prof.cluster_mode);
        pass_prof.fast_mode = opts.base.fast_mode && (pass_prof.similarity >= 0.85f || is_final);

        // Identify active surviving sequences (`out_local_rep_of[lid] == self_gid && len >= min_seq_len`)
        std::vector<uint8_t> is_active(local_n, 0u);
        std::vector<uint64_t> active_lids;
        active_lids.reserve(local_n);
        for (size_t lid = 0; lid < local_n; ++lid) {
            if (out_local_rep_of[lid] == store.local_to_global_id(lid) &&
                store.length(lid) >= opts.base.min_seq_len) {
                is_active[lid] = 1u;
                active_lids.push_back(lid);
            }
        }
        const uint64_t global_active = grid.allreduce_sum_u64(active_lids.size());

        // Self-calibrate dataset Renyi collision entropy `H2` & continuous adaptive seed schedule across all ranks!
        const double h2 = store.measure_global_renyi_h2(grid, pass_prof, &active_lids);
        if (opts.base.kmer_weight_override == 0 && opts.base.alphabet_override == 0) {
            pass_prof.configure_adaptive_schedule(
                global_active, h2, opts.base.enable_length_pos_keying);
        } else {
            pass_prof.apply_seed_override(opts.base.kmer_weight_override, opts.base.alphabet_override);
        }
        if (is_final) target_prof = pass_prof;

        if (opts.base.verbose && grid.rank() == 0) {
            std::cerr << "[MPI Pass " << (p + 1) << "/" << cascade.size() << "] s="
                      << std::fixed << std::setprecision(2) << pass_prof.similarity
                      << ", cov=" << pass_prof.coverage
                      << ", active=" << global_active
                      << ", ranks=" << grid.size()
                      << " (" << grid.num_groups() << "x" << grid.min_lanes() << " 2D grid)"
                      << ", seed=" << static_cast<int>(pass_prof.seed_weight)
                      << "-of-" << static_cast<int>(pass_prof.seed_span)
                      << " (" << static_cast<int>(pass_prof.alphabet_size) << "-AA, H2="
                      << std::setprecision(2) << h2 << ")\n";
        }

        std::vector<CentroidSubtreeMeta> sub_meta;
        const std::vector<CentroidSubtreeMeta>* sub_meta_ptr = nullptr;
        if (p > 0) {
            compute_active_subtree_meta(grid, store, out_local_rep_of, sub_meta);
            sub_meta_ptr = &sub_meta;
        }

        DistPipelineOptions pass_opts = opts;
        pass_opts.base.max_rounds_override = cascade[p].max_rounds;

        std::vector<GlobalSeqId> pass_rep_local;
        run_single_distributed_pass(
            grid, store, pass_prof, pass_opts,
            is_active, active_lids, global_active,
            sub_meta_ptr, pass_rep_local, stats, is_final);

        if (p == 0) {
            out_local_rep_of = pass_rep_local;
            pass0_direct_rep = out_local_rep_of;
        } else {
            compose_cascade_assignments(grid, store.my_shard_id(), pass_rep_local, out_local_rep_of);
        }

        if (!opts.checkpoint_dir.empty()) {
            save_cascade_checkpoint(grid, opts.checkpoint_dir, p, out_local_rep_of, pass0_direct_rep);
        }
    }

    // Stationary-Member Multi-Hop Cascade BoundaryCheck when `cascade.size() > 1`
    if (cascade.size() > 1 &&
        opts.base.enable_boundary_check &&
        opts.base.enable_final_clustering &&
        cluster_mode_runs_final(target_prof.cluster_mode)) {
        run_distributed_boundary_check(
            grid, store, target_prof, opts, pass0_direct_rep, out_local_rep_of, stats);
    }

    // Distributed Dual-Alphabet Sliding-Window Representative Consolidation (sparse `< 5M` twilight sets
    // or explicit `--consolidate-reps`), matching single-node `SlideConsolidate`!
    if (opts.base.enable_rep_consolidation ||
        (opts.base.enable_final_clustering &&
         cluster_mode_runs_final(target_prof.cluster_mode) &&
         target_prof.cov_mode != CoverageMode::TargetShort &&
         target_prof.similarity < 0.62f &&
         stats.total_sequences <= 5000000ULL)) {
        run_distributed_rep_consolidation(grid, store, target_prof, opts, out_local_rep_of, stats);
    }

    // Distributed `--cov-mode 1` (`CoverageMode::TargetShort`) short-fragment containment absorption!
    if (target_prof.cov_mode == CoverageMode::TargetShort &&
        opts.base.enable_final_clustering &&
        cluster_mode_runs_final(target_prof.cluster_mode)) {
        run_distributed_short_frag_absorption(grid, store, target_prof, opts, out_local_rep_of, stats);
    }

    // Compute exact global cluster counts (`total_clusters`, `singleton_clusters`, `largest_cluster_size`)
    {
        std::vector<BasinCountMsg> c_msgs(local_n);
        for (size_t i = 0; i < local_n; ++i) {
            c_msgs[i] = BasinCountMsg{out_local_rep_of[i], 1ULL};
        }
        std::sort(c_msgs.begin(), c_msgs.end(),
                  [](const BasinCountMsg& a, const BasinCountMsg& b) noexcept {
                      return a.root_gid < b.root_gid;
                  });
        size_t wr = 0, i = 0;
        while (i < c_msgs.size()) {
            BasinCountMsg acc = c_msgs[i];
            size_t j = i + 1;
            while (j < c_msgs.size() && c_msgs[j].root_gid == acc.root_gid) {
                acc.count += c_msgs[j].count;
                ++j;
            }
            c_msgs[wr++] = acc;
            i = j;
        }
        c_msgs.resize(wr);

        std::vector<BasinCountMsg> owned_cl;
        grid.route_2d_pods(
            c_msgs.data(), c_msgs.size(),
            [](const BasinCountMsg& m) noexcept { return static_cast<int>(shard_of(m.root_gid)); },
            owned_cl);
        std::sort(owned_cl.begin(), owned_cl.end(),
                  [](const BasinCountMsg& a, const BasinCountMsg& b) noexcept {
                      return a.root_gid < b.root_gid;
                  });

        uint64_t loc_clusters = 0;
        uint64_t loc_singletons = 0;
        uint64_t loc_largest = 0;
        i = 0;
        while (i < owned_cl.size()) {
            uint64_t sz = owned_cl[i].count;
            size_t j = i + 1;
            while (j < owned_cl.size() && owned_cl[j].root_gid == owned_cl[i].root_gid) {
                sz += owned_cl[j].count;
                ++j;
            }
            ++loc_clusters;
            if (sz == 1ULL) ++loc_singletons;
            loc_largest = std::max(loc_largest, sz);
            i = j;
        }
        stats.total_clusters = grid.allreduce_sum_u64(loc_clusters);
        stats.singleton_clusters = grid.allreduce_sum_u64(loc_singletons);
        stats.largest_cluster_size = grid.allreduce_max_u64(loc_largest);
    }

    stats.total_seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_all0).count();
    return stats;
}

double DistClusteringPipeline::write_cluster_tsv(
    const MpiGrid& grid,
    DistSeqStore& store,
    const std::vector<GlobalSeqId>& local_rep_of,
    const std::filesystem::path& output_path,
    OutputFormat fmt,
    size_t threads,
    bool sharded_output) {
    const auto t0 = std::chrono::steady_clock::now();
    const int nthreads = static_cast<int>(std::max<size_t>(1, threads));
    store.ensure_local_headers_loaded(threads, false);

    const size_t local_n = local_rep_of.size();
    std::vector<GlobalSeqId> unique_reps = local_rep_of;
    std::sort(unique_reps.begin(), unique_reps.end());
    unique_reps.erase(std::unique(unique_reps.begin(), unique_reps.end()), unique_reps.end());

    std::vector<std::string> rep_names;
    store.pull_names_for_gids(grid, unique_reps.data(), unique_reps.size(), rep_names);

    // Format local TSV lines in deterministic ascending local_id order across OpenMP threads
    std::vector<std::string> th_bufs(static_cast<size_t>(nthreads));
    #pragma omp parallel num_threads(nthreads)
    {
        const int tid = omp_get_thread_num();
        std::string& lb = th_bufs[static_cast<size_t>(tid)];
        const size_t beg = (local_n * static_cast<size_t>(tid)) / static_cast<size_t>(nthreads);
        const size_t end = (local_n * static_cast<size_t>(tid + 1)) / static_cast<size_t>(nthreads);
        lb.reserve((end - beg) * 32u);

        for (size_t i = beg; i < end; ++i) {
            std::string_view m_name = store.local_name(i);
            std::string fallback_m;
            if (m_name.empty()) {
                fallback_m = std::to_string(store.global_id_offset() + i);
                m_name = fallback_m;
            }
            const GlobalSeqId rgid = local_rep_of[i];
            const auto it = std::lower_bound(unique_reps.begin(), unique_reps.end(), rgid);
            std::string_view r_name = rep_names[static_cast<size_t>(it - unique_reps.begin())];
            std::string fallback_r;
            if (r_name.empty()) {
                fallback_r = std::to_string(rgid);
                r_name = fallback_r;
            }

            if (fmt == OutputFormat::MmseqsRepMember) {
                lb.append(r_name);
                lb.push_back('\t');
                lb.append(m_name);
                lb.push_back('\n');
            } else {
                lb.append(m_name);
                lb.push_back('\t');
                lb.append(r_name);
                lb.push_back('\n');
            }
        }
    }

    size_t tot_bytes = 0;
    for (const auto& s : th_bufs) tot_bytes += s.size();
    std::string full_local;
    full_local.reserve(tot_bytes);
    for (auto& s : th_bufs) {
        full_local.append(s);
        std::string().swap(s);
    }

    if (sharded_output) {
        const std::filesystem::path pfile =
            output_path / sharded_part_rel_path(grid.rank(), "part", ".tsv");
        if (!pfile.parent_path().empty()) {
            std::filesystem::create_directories(pfile.parent_path());
        }
        FILE* fp = std::fopen(pfile.c_str(), "wb");
        if (!fp) throw std::runtime_error("Failed creating sharded TSV: " + pfile.string());
        if (!full_local.empty()) {
            std::fwrite(full_local.data(), 1, full_local.size(), fp);
        }
        std::fclose(fp);
        grid.barrier();
    } else {
        write_mpi_io_collective(grid, output_path, full_local.data(), full_local.size());
    }

    return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
}

double DistClusteringPipeline::write_rep_fasta(
    const MpiGrid& grid,
    DistSeqStore& store,
    const std::vector<GlobalSeqId>& local_rep_of,
    const std::filesystem::path& fasta_output_path,
    size_t threads,
    bool keep_descriptions,
    bool sharded_output) {
    const auto t0 = std::chrono::steady_clock::now();
    const int nthreads = static_cast<int>(std::max<size_t>(1, threads));
    store.ensure_local_headers_loaded(threads, keep_descriptions);
    const bool has_descs = keep_descriptions && store.has_descriptions();

    const size_t local_n = local_rep_of.size();
    std::vector<uint64_t> rep_lids;
    for (size_t i = 0; i < local_n; ++i) {
        if (local_rep_of[i] == store.local_to_global_id(i)) {
            rep_lids.push_back(i);
        }
    }

    std::vector<std::string> th_bufs(static_cast<size_t>(nthreads));
    #pragma omp parallel num_threads(nthreads)
    {
        const int tid = omp_get_thread_num();
        std::string& lb = th_bufs[static_cast<size_t>(tid)];
        ScratchArena f_arena(1ULL << 20);
        const size_t beg = (rep_lids.size() * static_cast<size_t>(tid)) / static_cast<size_t>(nthreads);
        const size_t end = (rep_lids.size() * static_cast<size_t>(tid + 1)) / static_cast<size_t>(nthreads);

        for (size_t k = beg; k < end; ++k) {
            f_arena.reset();
            const uint64_t lid = rep_lids[k];
            f_arena.ensure_capacity(static_cast<size_t>(store.length(lid)) + 256u);
            const std::string_view sv = store.decode_local_into_arena(lid, f_arena);
            lb.push_back('>');
            const std::string_view nm = store.local_name(lid);
            if (!nm.empty()) {
                lb.append(nm);
            } else {
                lb.append(std::to_string(store.global_id_offset() + lid));
            }
            if (has_descs) {
                const std::string_view dv = store.local_description(lid);
                if (!dv.empty()) {
                    lb.push_back(' ');
                    lb.append(dv);
                }
            }
            lb.push_back('\n');
            lb.append(sv);
            lb.push_back('\n');
        }
    }

    size_t tot_bytes = 0;
    for (const auto& s : th_bufs) tot_bytes += s.size();
    std::string full_local;
    full_local.reserve(tot_bytes);
    for (auto& s : th_bufs) {
        full_local.append(s);
        std::string().swap(s);
    }

    if (sharded_output) {
        const std::filesystem::path pfile =
            fasta_output_path / sharded_part_rel_path(grid.rank(), "rep_part", ".fasta");
        if (!pfile.parent_path().empty()) {
            std::filesystem::create_directories(pfile.parent_path());
        }
        FILE* fp = std::fopen(pfile.c_str(), "wb");
        if (!fp) throw std::runtime_error("Failed creating sharded rep FASTA: " + pfile.string());
        if (!full_local.empty()) {
            std::fwrite(full_local.data(), 1, full_local.size(), fp);
        }
        std::fclose(fp);
        grid.barrier();
    } else {
        write_mpi_io_collective(grid, fasta_output_path, full_local.data(), full_local.size());
    }

    return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
}

}  // namespace yclust::mpi

#endif  // YCLUST_HAS_MPI

