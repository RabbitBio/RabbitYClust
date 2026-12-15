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

#include <fcntl.h>
#include <omp.h>
#include <unistd.h>

#include <algorithm>
#include <array>
#include <cerrno>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <memory>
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

std::vector<EpochRange> build_superstep_epochs(uint32_t total_rounds, bool round_sync, bool ultra_scale) {
    std::vector<EpochRange> out;
    if (total_rounds == 0) return out;
    if (round_sync) {
        out.reserve(total_rounds);
        for (uint32_t r = 0; r < total_rounds; ++r) {
            out.push_back(EpochRange{r, r + 1u});
        }
        return out;
    }
    if (ultra_scale) {
        // Large-scale cluster schedule (`global_active_n >= 8M`, strictly P-invariant!):
        // Keeps fine 1-round UF root pruning in Rounds 0..1 and 2-round in 2..4 where >80% of early merges happen,
        // then widens to 4..8-round supersteps to cut cluster-wide 2D-grid Alltoallv barrier cycles nearly in half!
        const uint32_t big_cuts[11] = {
            0u,
            std::min<uint32_t>(1u, total_rounds),
            std::min<uint32_t>(2u, total_rounds),
            std::min<uint32_t>(4u, total_rounds),
            std::min<uint32_t>(8u, total_rounds),
            std::min<uint32_t>(12u, total_rounds),
            std::min<uint32_t>(16u, total_rounds),
            std::min<uint32_t>(24u, total_rounds),
            std::min<uint32_t>(32u, total_rounds),
            std::min<uint32_t>(40u, total_rounds),
            total_rounds};
        for (int i = 0; i < 10; ++i) {
            if (big_cuts[i] < big_cuts[i + 1]) {
                out.push_back(EpochRange{big_cuts[i], big_cuts[i + 1]});
            }
        }
        return out;
    }
    const uint32_t cuts[18] = {
        0u,
        std::min<uint32_t>(1u, total_rounds),
        std::min<uint32_t>(2u, total_rounds),
        std::min<uint32_t>(3u, total_rounds),
        std::min<uint32_t>(4u, total_rounds),
        std::min<uint32_t>(6u, total_rounds),
        std::min<uint32_t>(8u, total_rounds),
        std::min<uint32_t>(10u, total_rounds),
        std::min<uint32_t>(12u, total_rounds),
        std::min<uint32_t>(14u, total_rounds),
        std::min<uint32_t>(16u, total_rounds),
        std::min<uint32_t>(18u, total_rounds),
        std::min<uint32_t>(20u, total_rounds),
        std::min<uint32_t>(24u, total_rounds),
        std::min<uint32_t>(28u, total_rounds),
        std::min<uint32_t>(32u, total_rounds),
        std::min<uint32_t>(40u, total_rounds),
        total_rounds};
    for (int i = 0; i < 17; ++i) {
        if (cuts[i] < cuts[i + 1]) {
            out.push_back(EpochRange{cuts[i], cuts[i + 1]});
        }
    }
    return out;
}

// Strictly P-invariant & thread-race-free 4-way per-member negative memoization cache (`16 B/seq`):
// Keyed by 0-based global `pivot_ordinal` (`0 .. global_N - 1`), so two members NEVER evict each other
// regardless of how shards are partitioned across `P = 1, 3, 4, ..., 20,000` MPI ranks!
class PerMemberNegCache {
public:
    explicit PerMemberNegCache(size_t local_n) : slots_(local_n * 4u, 0u) {}
    void clear() noexcept { std::vector<uint32_t>().swap(slots_); }

    bool contains(uint64_t local_member_id, uint64_t pivot_ordinal, int32_t diag) const noexcept {
        const auto [way, tag32] = make_entry(pivot_ordinal, diag);
        return slots_[static_cast<size_t>(local_member_id) * 4u + way] == tag32;
    }

    void insert(uint64_t local_member_id, uint64_t pivot_ordinal, int32_t diag) noexcept {
        const auto [way, tag32] = make_entry(pivot_ordinal, diag);
        slots_[static_cast<size_t>(local_member_id) * 4u + way] = tag32;
    }

private:
    static std::pair<size_t, uint32_t> make_entry(uint64_t pivot_ordinal, int32_t diag) noexcept {
        const uint64_t dbin = static_cast<uint64_t>(static_cast<uint32_t>((diag + 4) >> 3));
        const uint64_t h = simd::murmur3_fmix64(pivot_ordinal + 1ULL, dbin * 0x9E3779B97F4A7C15ULL);
        return {static_cast<size_t>(h & 3ULL), static_cast<uint32_t>(h >> 32) | 1u};
    }

    std::vector<uint32_t> slots_;
};

// Cross-epoch & cross-pass lossless 5-bit remote Pivot memoization cache (`<= 512 MiB` data + `64 MiB` index):
// - Lazily allocated ONLY when cross-node remote pulls actually occur (`0 B` RAM on single-node SHM runs!).
// - Caches up to ~2.1M hot remote Hub Pivots per rank so power-law centers cross inter-node RDMA links ONCE!
class RemotePivotCache {
public:
    explicit RemotePivotCache(size_t max_data_bytes = 512ULL << 20,
                              size_t table_pow2 = 1ULL << 22)
        : max_data_bytes_(max_data_bytes),
          table_pow2_(table_pow2),
          mask_(table_pow2 - 1u),
          max_entries_(table_pow2 / 2u) {}

    bool lookup(GlobalSeqId gid,
                uint32_t& out_residue_len,
                const uint8_t*& out_ptr,
                size_t& out_bytes) const noexcept {
        if (slots_.empty()) return false;
        size_t idx = static_cast<size_t>(mix_seq_id64(gid) & mask_);
        while (true) {
            const Slot& s = slots_[idx];
            if (s.gid == kInvalidGlobalId) return false;
            if (s.gid == gid) {
                const uint32_t rl = static_cast<uint32_t>(s.meta & 0xFFFFFFULL);
                const uint64_t boff = s.meta >> 24u;
                out_residue_len = rl;
                out_ptr = data_.data() + boff;
                out_bytes = DistSeqStore::packed_byte_length(rl);
                return true;
            }
            idx = (idx + 1u) & mask_;
        }
    }

    void insert_batch(const PulledPackedSeqBatch& batch) {
        if (batch.empty() || num_entries_ >= max_entries_ || data_.size() >= max_data_bytes_) {
            return;
        }
        if (slots_.empty()) {
            slots_.assign(table_pow2_, Slot{});
            data_.reserve(std::min<size_t>(max_data_bytes_, 64ULL << 20));
        }
        for (size_t i = 0; i < batch.size(); ++i) {
            if (num_entries_ >= max_entries_) break;
            const uint32_t rl = batch.residue_lengths[i];
            if (rl > 0xFFFFFFu) continue;
            const size_t pb = batch.packed_size(i);
            if (data_.size() + pb > max_data_bytes_) break;

            const GlobalSeqId gid = batch.gids[i];
            size_t idx = static_cast<size_t>(mix_seq_id64(gid) & mask_);
            bool exists = false;
            while (slots_[idx].gid != kInvalidGlobalId) {
                if (slots_[idx].gid == gid) {
                    exists = true;
                    break;
                }
                idx = (idx + 1u) & mask_;
            }
            if (exists) continue;

            const uint64_t boff = data_.size();
            if (pb > 0) {
                data_.insert(data_.end(), batch.packed_ptr(i), batch.packed_ptr(i) + pb);
            }
            slots_[idx] = Slot{gid, (boff << 24u) | static_cast<uint64_t>(rl)};
            ++num_entries_;
        }
    }

private:
    struct Slot {
        GlobalSeqId gid = kInvalidGlobalId;
        uint64_t meta = 0ULL;  // bits [63:24]: byte offset, bits [23:0]: residue length
    };

    size_t max_data_bytes_ = 512ULL << 20;
    size_t table_pow2_ = 1ULL << 22;
    uint64_t mask_ = (1ULL << 22) - 1ULL;
    size_t max_entries_ = 1ULL << 21;
    size_t num_entries_ = 0;
    std::vector<Slot> slots_;
    std::vector<uint8_t> data_;
};

// Collective zero-copy SHM + `RemotePivotCache` + RDMA miss-only 5-bit sequence decoder:
// - When all shards reside on one physical host (`store.all_shards_local_or_shm()`), unpacks directly from
//   `MPI_Win_allocate_shared` with 0 MPI messages and 0 intermediate 5-bit copies!
// - On multi-node clusters (`2 .. 100+` nodes), serves local/same-node SHM shards and `RemotePivotCache` hits
//   locally in parallel, pulling ONLY cache-miss remote `GlobalSeqId`s over the network!
void decode_sorted_unique_gids_to_ascii(const MpiGrid& grid,
                                        const DistSeqStore& store,
                                        const GlobalSeqId* sorted_unique_gids,
                                        size_t count,
                                        int nthreads,
                                        RemotePivotCache* opt_cache,
                                        std::unique_ptr<char[]>& out_ascii_buf,
                                        std::vector<std::string_view>& out_views) {
    const int nt = std::max(1, nthreads);
    if (store.all_shards_local_or_shm()) {
        if (count == 0u) {
            out_ascii_buf.reset();
            out_views.clear();
            return;
        }
        std::vector<uint32_t> rlens(count, 0u);
        std::vector<const uint8_t*> ptrs(count, nullptr);
        #pragma omp parallel for schedule(static) num_threads(nt) if(count >= 8192u && nt > 1)
        for (size_t i = 0; i < count; ++i) {
            uint32_t rl = 0;
            const uint8_t* ptr = nullptr;
            size_t pb = 0;
            store.try_local_or_shm_packed_slice(sorted_unique_gids[i], rl, ptr, pb);
            rlens[i] = rl;
            ptrs[i] = ptr;
        }
        std::vector<uint64_t> char_offs(count + 1u, 0ULL);
        for (size_t i = 0; i < count; ++i) {
            char_offs[i + 1u] = char_offs[i] + rlens[i] + 1ULL;
        }
        out_ascii_buf.reset(new char[static_cast<size_t>(char_offs[count]) + 64u]);
        out_views.resize(count);
        #pragma omp parallel for schedule(static) num_threads(nt) if(count >= 2048u && nt > 1)
        for (size_t i = 0; i < count; ++i) {
            const uint32_t rl = rlens[i];
            char* dst = out_ascii_buf.get() + char_offs[i];
            DistSeqStore::unpack_5bit_sequence(ptrs[i], rl, dst);
            dst[rl] = '\0';
            out_views[i] = std::string_view(dst, rl);
        }
        return;
    }

    std::vector<uint8_t> is_miss(count, 0u);
    std::vector<uint32_t> rlens(count, 0u);
    std::vector<const uint8_t*> ptrs(count, nullptr);
    #pragma omp parallel for schedule(static) num_threads(nt) if(count >= 8192u && nt > 1)
    for (size_t i = 0; i < count; ++i) {
        const GlobalSeqId g = sorted_unique_gids[i];
        uint32_t rl = 0;
        const uint8_t* ptr = nullptr;
        size_t pb = 0;
        if (store.try_local_or_shm_packed_slice(g, rl, ptr, pb)) {
            rlens[i] = rl;
            ptrs[i] = ptr;
        } else if (opt_cache != nullptr && opt_cache->lookup(g, rl, ptr, pb)) {
            rlens[i] = rl;
            ptrs[i] = ptr;
        } else {
            is_miss[i] = 1u;
        }
    }

    std::vector<size_t> miss_indices;
    std::vector<GlobalSeqId> miss_gids;
    for (size_t i = 0; i < count; ++i) {
        if (is_miss[i]) {
            miss_indices.push_back(i);
            miss_gids.push_back(sorted_unique_gids[i]);
        }
    }
    std::vector<uint8_t>().swap(is_miss);

    PulledPackedSeqBatch pulled_misses;
    if (grid.allreduce_max_u64(miss_gids.size()) > 0ULL) {
        grid.pull_5bit_sequences(
            miss_gids.data(),
            miss_gids.size(),
            [&](uint64_t lid, uint32_t& rl, const uint8_t*& ptr, size_t& pb) {
                store.packed_slice(lid, rl, ptr, pb);
            },
            pulled_misses,
            nt);
    }
    std::vector<GlobalSeqId>().swap(miss_gids);

    for (size_t m = 0; m < miss_indices.size(); ++m) {
        const size_t idx = miss_indices[m];
        rlens[idx] = pulled_misses.residue_lengths[m];
        ptrs[idx] = pulled_misses.packed_ptr(m);
    }
    std::vector<size_t>().swap(miss_indices);

    if (count == 0u) {
        out_ascii_buf.reset();
        out_views.clear();
    } else {
        std::vector<uint64_t> char_offs(count + 1u, 0ULL);
        for (size_t i = 0; i < count; ++i) {
            char_offs[i + 1u] = char_offs[i] + rlens[i] + 1ULL;
        }
        out_ascii_buf.reset(new char[static_cast<size_t>(char_offs[count]) + 64u]);
        out_views.resize(count);
        #pragma omp parallel for schedule(static) num_threads(nt) if(count >= 2048u && nt > 1)
        for (size_t i = 0; i < count; ++i) {
            const uint32_t rl = rlens[i];
            char* dst = out_ascii_buf.get() + char_offs[i];
            DistSeqStore::unpack_5bit_sequence(ptrs[i], rl, dst);
            dst[rl] = '\0';
            out_views[i] = std::string_view(dst, rl);
        }
    }

    // Insert newly pulled misses AFTER unpacking so existing `opt_cache` pointers in `ptrs[]` never reallocate mid-read!
    if (opt_cache != nullptr && !pulled_misses.empty()) {
        opt_cache->insert_batch(pulled_misses);
    }
}

std::string sharded_part_rel_path(int rank, const char* prefix, const char* ext) {
    const int grp = rank / 256;
    char buf[160];
    std::snprintf(buf, sizeof(buf), "group_%04d/%s_%06d%s", grp, prefix, rank, ext);
    return std::string(buf);
}

void pwrite_all_fd(int fd, const void* src, size_t len, uint64_t offset, const std::string& path_str) {
    const uint8_t* p = static_cast<const uint8_t*>(src);
    size_t rem = len;
    uint64_t cur = offset;
    while (rem > 0) {
        const ssize_t w = ::pwrite(fd, p, std::min<size_t>(rem, 1ULL << 29), static_cast<off_t>(cur));
        if (w < 0) {
            if (errno == EINTR) continue;
            throw std::runtime_error("POSIX pwrite failed on " + path_str + ": " + std::strerror(errno));
        }
        p += w;
        rem -= static_cast<size_t>(w);
        cur += static_cast<uint64_t>(w);
    }
}

// Zero-MPI-IO 2D-Grid Aggregator POSIX Wave Writer:
// - Eliminates `MPI_File_*` completely (zero Lustre/GPFS extent-lock thrashing, zero `MPI_File_set_size` MDS stalls,
//   zero ROMIO/OMPIO collective-buffering deadlocks at 20,000+ nodes).
// - In `--sharded-output` mode: aggregates each 2D grid group (`col_comm_`, `G <= ~141` leaders at `P = 20,000`)
//   onto its exclusive Group Leader (`io_rank == 0`), matching parallel filesystem OST count with 1-writer-per-file
//   POSIX writes and writing an ordered `manifest.txt` on World Rank 0 so `cat` reproduces exact global row order!
// - In single-file mode: streams RTS/CTS flow-controlled waves to World Rank 0's exclusive POSIX FD (`< 128 MiB` peak buffer).
class GridPosixWaveWriter {
public:
    GridPosixWaveWriter(const MpiGrid& grid,
                        const std::filesystem::path& output_path,
                        uint64_t my_total_bytes,
                        uint64_t my_total_records,
                        bool sharded_output,
                        const char* shard_prefix,
                        const char* shard_ext,
                        const char* manifest_kind)
        : grid_(grid), sharded_(sharded_output) {
        if (!sharded_) {
            io_comm_ = grid.comm();
            owns_comm_ = false;
            io_rank_ = grid.rank();
            io_size_ = grid.size();
            io_group_id_ = 0;
            num_io_groups_ = 1;

            if (grid.rank() == 0) {
                if (!output_path.parent_path().empty()) {
                    std::filesystem::create_directories(output_path.parent_path());
                }
                file_path_str_ = output_path.string();
                fd_ = ::open(file_path_str_.c_str(), O_CREAT | O_TRUNC | O_WRONLY | O_CLOEXEC, 0644);
                if (fd_ < 0) {
                    throw std::runtime_error("Failed to open output file " + file_path_str_ + ": " +
                                             std::strerror(errno));
                }
            }
            grid.barrier();
        } else {
            if (grid.num_groups() > 1) {
                io_comm_ = grid.col_comm();
                owns_comm_ = false;
                io_rank_ = grid.my_lane();
                io_size_ = grid.my_group_size();
                io_group_id_ = grid.my_group();
                num_io_groups_ = grid.num_groups();
            } else if (grid.size() > grid.num_nodes() && grid.num_nodes() > 1 && grid.shm_ranks_contiguous()) {
                // Multi-node 1-hop cluster (`2 .. 100+` physical nodes): aggregate intra-node NUMA ranks over
                // `shm_comm` onto 1 sequential POSIX writer per physical server (0 cross-node network I/O!).
                io_comm_ = grid.shm_comm();
                owns_comm_ = false;
                io_rank_ = grid.shm_rank();
                io_size_ = grid.shm_size();
                io_group_id_ = grid.shm_node_id();
                num_io_groups_ = grid.num_nodes();
            } else {
                const int grp_width = (grid.size() <= 4) ? 1 : std::clamp(grid.size() / 16, 2, 8);
                io_group_id_ = grid.rank() / grp_width;
                num_io_groups_ = (grid.size() + grp_width - 1) / grp_width;
                if (grp_width == 1) {
                    io_comm_ = MPI_COMM_SELF;
                    owns_comm_ = false;
                    io_rank_ = 0;
                    io_size_ = 1;
                } else {
                    MPI_Comm_split(grid.comm(), io_group_id_, grid.rank(), &io_comm_);
                    owns_comm_ = true;
                    MPI_Comm_rank(io_comm_, &io_rank_);
                    MPI_Comm_size(io_comm_, &io_size_);
                }
            }

            if (grid.rank() == 0) {
                std::filesystem::create_directories(output_path);
                const int subdirs = (num_io_groups_ + 255) / 256;
                for (int sd = 0; sd < subdirs; ++sd) {
                    char dbuf[64];
                    std::snprintf(dbuf, sizeof(dbuf), "group_%04d", sd);
                    std::filesystem::create_directories(output_path / dbuf);
                }
            }
            grid.barrier();

            if (io_rank_ == 0) {
                const std::filesystem::path pfile =
                    output_path / sharded_part_rel_path(io_group_id_, shard_prefix, shard_ext);
                file_path_str_ = pfile.string();
                fd_ = ::open(file_path_str_.c_str(), O_CREAT | O_TRUNC | O_WRONLY | O_CLOEXEC, 0644);
                if (fd_ < 0) {
                    throw std::runtime_error("Failed creating sharded output " + file_path_str_ + ": " +
                                             std::strerror(errno));
                }
            }

            // Collect per-aggregator record & byte counts onto World Rank 0 (`<= 2.2 KiB` at 20,000 nodes!)
            std::vector<uint64_t> loc_grp_rec(static_cast<size_t>(num_io_groups_), 0ULL);
            std::vector<uint64_t> loc_grp_bytes(static_cast<size_t>(num_io_groups_), 0ULL);
            loc_grp_rec[static_cast<size_t>(io_group_id_)] = my_total_records;
            loc_grp_bytes[static_cast<size_t>(io_group_id_)] = my_total_bytes;

            std::vector<uint64_t> glob_grp_rec(static_cast<size_t>(num_io_groups_), 0ULL);
            std::vector<uint64_t> glob_grp_bytes(static_cast<size_t>(num_io_groups_), 0ULL);
            grid.allreduce_sum_u64_array(loc_grp_rec.data(), glob_grp_rec.data(), loc_grp_rec.size());
            grid.allreduce_sum_u64_array(loc_grp_bytes.data(), glob_grp_bytes.data(), loc_grp_bytes.size());

            if (grid.rank() == 0) {
                uint64_t tot_r = 0, tot_b = 0;
                for (int g = 0; g < num_io_groups_; ++g) {
                    tot_r += glob_grp_rec[static_cast<size_t>(g)];
                    tot_b += glob_grp_bytes[static_cast<size_t>(g)];
                }
                std::ofstream mfs(output_path / "manifest.txt");
                mfs << "magic YCLUST_SHARDED_OUTPUT_V1\n"
                    << "kind " << manifest_kind << "\n"
                    << "num_parts " << num_io_groups_ << "\n"
                    << "total_records " << tot_r << "\n"
                    << "total_bytes " << tot_b << "\n";
                for (int g = 0; g < num_io_groups_; ++g) {
                    mfs << "part " << g << " " << glob_grp_rec[static_cast<size_t>(g)]
                        << " " << glob_grp_bytes[static_cast<size_t>(g)]
                        << " " << sharded_part_rel_path(g, shard_prefix, shard_ext) << "\n";
                }
            }
        }

        if (io_size_ == 1) {
            peer_cursor_.assign(1u, 0ULL);
        } else {
            std::vector<uint64_t> peer_totals(io_rank_ == 0 ? static_cast<size_t>(io_size_) : 1u, 0ULL);
            MPI_Gather(&my_total_bytes, 1, MPI_UINT64_T,
                       peer_totals.data(), 1, MPI_UINT64_T, 0, io_comm_);
            if (io_rank_ == 0) {
                peer_cursor_.assign(static_cast<size_t>(io_size_), 0ULL);
                uint64_t off = 0;
                for (int r = 0; r < io_size_; ++r) {
                    peer_cursor_[static_cast<size_t>(r)] = off;
                    off += peer_totals[static_cast<size_t>(r)];
                }
            }
        }
    }

    ~GridPosixWaveWriter() {
        if (fd_ >= 0) {
            ::close(fd_);
            fd_ = -1;
        }
        if (owns_comm_ && io_comm_ != MPI_COMM_NULL) {
            int fin = 0;
            MPI_Finalized(&fin);
            if (!fin) MPI_Comm_free(&io_comm_);
        }
    }

    void write_wave(const char* my_data, uint64_t my_bytes) {
        if (io_size_ == 1) {
            if (my_bytes > 0) {
                pwrite_all_fd(fd_, my_data, static_cast<size_t>(my_bytes), peer_cursor_[0], file_path_str_);
                peer_cursor_[0] += my_bytes;
            }
            return;
        }

        std::vector<uint64_t> wave_bytes(io_rank_ == 0 ? static_cast<size_t>(io_size_) : 1u, 0ULL);
        MPI_Gather(&my_bytes, 1, MPI_UINT64_T,
                   wave_bytes.data(), 1, MPI_UINT64_T, 0, io_comm_);

        if (io_rank_ == 0) {
            if (my_bytes > 0) {
                pwrite_all_fd(fd_, my_data, static_cast<size_t>(my_bytes), peer_cursor_[0], file_path_str_);
                peer_cursor_[0] += my_bytes;
            }
            for (int r = 1; r < io_size_; ++r) {
                const uint64_t rb = wave_bytes[static_cast<size_t>(r)];
                if (rb == 0ULL) continue;
                uint8_t ready = 1u;
                MPI_Send(&ready, 1, MPI_BYTE, r, 3098, io_comm_);
                if (recv_scratch_.size() < static_cast<size_t>(rb)) {
                    recv_scratch_.resize(static_cast<size_t>(rb));
                }
                MpiGrid::sendrecv_bytes(
                    io_comm_, MPI_PROC_NULL, nullptr, 0, r, recv_scratch_.data(), rb, 3100);
                pwrite_all_fd(
                    fd_, recv_scratch_.data(), static_cast<size_t>(rb),
                    peer_cursor_[static_cast<size_t>(r)], file_path_str_);
                peer_cursor_[static_cast<size_t>(r)] += rb;
            }
        } else if (my_bytes > 0ULL) {
            uint8_t ready = 0u;
            MPI_Recv(&ready, 1, MPI_BYTE, 0, 3098, io_comm_, MPI_STATUS_IGNORE);
            MpiGrid::sendrecv_bytes(
                io_comm_, 0, my_data, my_bytes, MPI_PROC_NULL, nullptr, 0, 3100);
        }
    }

    void close() {
        std::vector<uint8_t>().swap(recv_scratch_);
        if (fd_ >= 0) {
            const int rc = ::close(fd_);
            fd_ = -1;
            if (rc != 0) {
                throw std::runtime_error("POSIX close failed on " + file_path_str_ + ": " +
                                         std::strerror(errno));
            }
        }
        if (owns_comm_ && io_comm_ != MPI_COMM_NULL) {
            MPI_Comm_free(&io_comm_);
            owns_comm_ = false;
        }
        grid_.barrier();
    }

private:
    const MpiGrid& grid_;
    bool sharded_ = false;
    MPI_Comm io_comm_ = MPI_COMM_NULL;
    bool owns_comm_ = false;
    int io_rank_ = 0;
    int io_size_ = 1;
    int io_group_id_ = 0;
    int num_io_groups_ = 1;
    int fd_ = -1;
    std::string file_path_str_;
    std::vector<uint64_t> peer_cursor_;
    std::vector<uint8_t> recv_scratch_;
};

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
                                 std::vector<CentroidSubtreeMeta>& out_local_meta,
                                 int nthreads = 1) {
    const int nt = std::max(1, nthreads);
    const size_t local_n = static_cast<size_t>(store.local_num_sequences());
    out_local_meta.assign(local_n, CentroidSubtreeMeta{0u, 0xFFFFu, 0u});

    std::vector<SubtreeAggMsg> msgs(local_n);
    #pragma omp parallel for schedule(static) num_threads(nt) if(local_n >= 16384u)
    for (size_t i = 0; i < local_n; ++i) {
        const uint16_t cl = static_cast<uint16_t>(std::min<uint32_t>(65535u, store.length(i)));
        msgs[i] = SubtreeAggMsg{current_local_rep_of[i], 1u, cl, cl};
    }
    if (msgs.size() >= 16384u && nt > 1) {
        ips2ra::parallel::sort(
            msgs.begin(), msgs.end(),
            [](const SubtreeAggMsg& a) noexcept { return a.rep_gid; }, nt);
    } else {
        std::sort(msgs.begin(), msgs.end(), [](const SubtreeAggMsg& a, const SubtreeAggMsg& b) noexcept {
            return a.rep_gid < b.rep_gid;
        });
    }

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
        recv_msgs, nt);
    std::vector<SubtreeAggMsg>().swap(msgs);

    for (const auto& m : recv_msgs) {
        const size_t lid = static_cast<size_t>(local_of(m.rep_gid));
        auto& dst = out_local_meta[lid];
        dst.weight += m.weight;
        dst.min_len = std::min(dst.min_len, m.min_len);
        dst.max_len = std::max(dst.max_len, m.max_len);
    }
    #pragma omp parallel for schedule(static) num_threads(nt) if(local_n >= 16384u)
    for (size_t k = 0; k < local_n; ++k) {
        if (out_local_meta[k].weight == 0u) {
            const uint16_t cl = static_cast<uint16_t>(std::min<uint32_t>(65535u, store.length(k)));
            out_local_meta[k] = CentroidSubtreeMeta{1u, cl, cl};
        }
    }
}

// Compose `current_local_rep_of[m] = next_rep_of_active(current_local_rep_of[m])` across shards.
void compose_cascade_assignments(const MpiGrid& grid,
                                 ShardId my_shard,
                                 const std::vector<GlobalSeqId>& active_next_rep_local,
                                 std::vector<GlobalSeqId>& inout_local_rep_of,
                                 int nthreads = 1) {
    const int nt = std::max(1, nthreads);
    std::vector<GlobalSeqId> rem_reps;
    if (inout_local_rep_of.size() >= 16384u && nt > 1) {
        std::vector<std::vector<GlobalSeqId>> th_rem(static_cast<size_t>(nt));
        #pragma omp parallel num_threads(nt)
        {
            const int tid = omp_get_thread_num();
            auto& loc = th_rem[static_cast<size_t>(tid)];
            #pragma omp for schedule(static)
            for (size_t i = 0; i < inout_local_rep_of.size(); ++i) {
                const GlobalSeqId r = inout_local_rep_of[i];
                if (shard_of(r) != my_shard) loc.push_back(r);
            }
        }
        size_t tot = 0;
        for (const auto& v : th_rem) tot += v.size();
        rem_reps.reserve(tot);
        for (auto& v : th_rem) {
            rem_reps.insert(rem_reps.end(), v.begin(), v.end());
            std::vector<GlobalSeqId>().swap(v);
        }
        if (rem_reps.size() >= 16384u) {
            ips2ra::parallel::sort(
                rem_reps.begin(), rem_reps.end(), [](GlobalSeqId g) noexcept { return g; }, nt);
        } else {
            std::sort(rem_reps.begin(), rem_reps.end());
        }
    } else {
        for (GlobalSeqId r : inout_local_rep_of) {
            if (shard_of(r) != my_shard) rem_reps.push_back(r);
        }
        std::sort(rem_reps.begin(), rem_reps.end());
    }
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
    #pragma omp parallel for schedule(static) num_threads(nt) if(rem_reps.size() >= 16384u)
    for (size_t i = 0; i < rem_reps.size(); ++i) reqs[i] = QueryReq{rem_reps[i], me, 0u};
    std::vector<GlobalSeqId>().swap(rem_reps);

    std::vector<QueryReq> in_reqs;
    grid.route_2d_pods(
        reqs.data(), reqs.size(),
        [](const QueryReq& q) noexcept { return static_cast<int>(shard_of(q.gid)); },
        in_reqs, nt);
    std::vector<QueryReq>().swap(reqs);

    std::vector<QueryResp> resps(in_reqs.size());
    #pragma omp parallel for schedule(static) num_threads(nt) if(in_reqs.size() >= 16384u)
    for (size_t i = 0; i < in_reqs.size(); ++i) {
        const size_t lid = static_cast<size_t>(local_of(in_reqs[i].gid));
        resps[i] = QueryResp{in_reqs[i].gid, active_next_rep_local[lid], in_reqs[i].requester, 0u};
    }
    std::vector<QueryReq>().swap(in_reqs);

    std::vector<QueryResp> recv_resps;
    grid.route_2d_pods(
        resps.data(), resps.size(),
        [](const QueryResp& r) noexcept { return static_cast<int>(r.dst_rank); },
        recv_resps, nt);
    std::vector<QueryResp>().swap(resps);

    if (recv_resps.size() >= 16384u && nt > 1) {
        ips2ra::parallel::sort(
            recv_resps.begin(), recv_resps.end(), [](const QueryResp& a) noexcept { return a.gid; }, nt);
    } else {
        std::sort(recv_resps.begin(), recv_resps.end(),
                  [](const QueryResp& a, const QueryResp& b) noexcept { return a.gid < b.gid; });
    }

    #pragma omp parallel for schedule(static) num_threads(nt) if(inout_local_rep_of.size() >= 16384u)
    for (size_t i = 0; i < inout_local_rep_of.size(); ++i) {
        GlobalSeqId& cur_r = inout_local_rep_of[i];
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
                                 bool is_final_target_pass,
                                 RemotePivotCache* opt_pivot_cache = nullptr) {
    const int nthreads = static_cast<int>(std::max<size_t>(1, opts.base.threads));
    const ShardId my_shard = store.my_shard_id();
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
    const uint32_t avail_cols = sketcher.num_hashes();
    const uint32_t num_blocks8 = avail_cols / 8u;
    const uint32_t r_band = std::max<uint32_t>(
        1u, opts.base.hashes_per_band_override > 0 ? opts.base.hashes_per_band_override : prof.hashes_per_band);
    const uint32_t total_rounds = std::max<uint32_t>(1u, avail_cols / r_band);
    const auto epochs =
        build_superstep_epochs(total_rounds, opts.round_sync_lsh,
                               global_active_n >= 8000000ULL && grid.size() > 512);

    ShardedSVUnionFind uf;
    uf.init_all(store);

    PerMemberNegCache neg_cache(local_n);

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

    // Exact adaptive early-stop thresholds matching single-node `pipeline.cpp:2250-2273`!
    const double stop_t =
        std::clamp((std::log2(std::max(1.0, static_cast<double>(global_active_n))) - 22.0) / 3.6, 0.0, 1.0);
    const double min_r_hi = (prof.similarity >= 0.62f) ? 12.0 : 16.0;
    const uint32_t min_rounds_before_stop =
        !is_final_target_pass
            ? static_cast<uint32_t>(std::lround(16.0 - 10.0 * stop_t))
            : ((prof.similarity >= 0.80f)
                   ? static_cast<uint32_t>(std::lround(20.0 - 12.0 * stop_t))
                   : static_cast<uint32_t>(std::lround(24.0 - (24.0 - min_r_hi) * stop_t)));
    const double base_hi_tau = std::max(1.0e-5, static_cast<double>(prof.early_stop_merge_ratio));
    const double early_stop_tau =
        !is_final_target_pass
            ? (3.0e-4 * std::pow(5.0, stop_t))
            : ((prof.similarity >= 0.80f)
                   ? (base_hi_tau * std::pow(8.0e-4 / base_hi_tau, stop_t))
                   : (3.2e-4 * std::pow(2.5, stop_t)));
    const double dp_yield_tau =
        !is_final_target_pass
            ? 0.012
            : ((prof.similarity >= 0.80f) ? 0.0035 : 0.0075);
    const uint32_t req_stalled_streak = (stop_t >= 0.35) ? 2u : 3u;
    uint32_t stalled_rounds = 0;

    // Cache full pass sketch matrix in local RAM when `max_local_act * avail_cols * 8B <= memory_limit / 4`
    // (`~96 MB/rank` on 1M / 4 ranks, sketches each sequence ONCE and unlocks `interleave_seed_blocks`!).
    // Automatically falls back to 0-resident per-Epoch streaming on low-RAM ultra-scale runs!
    const size_t n_act = active_local_ids.size();
    const uint64_t max_sk_bytes =
        grid.allreduce_max_u64(static_cast<uint64_t>(n_act) * avail_cols * sizeof(PackedSketch));
    const bool cache_full_sketches =
        (opts.base.memory_limit_bytes == 0ULL) || (max_sk_bytes * 4ULL <= opts.base.memory_limit_bytes);
    const bool interleave_seed_blocks =
        cache_full_sketches && (r_band == 1u && num_blocks8 >= 2u && (avail_cols % 8u == 0u));

    std::vector<PackedSketch> resident_sketches;
    if (cache_full_sketches && n_act > 0) {
        const auto t_sk0 = std::chrono::steady_clock::now();
        resident_sketches.resize(n_act * avail_cols);
        #pragma omp parallel num_threads(nthreads)
        {
            ScratchArena s_arena(1ULL << 20);
            #pragma omp for schedule(dynamic, 64)
            for (size_t ai = 0; ai < n_act; ++ai) {
                s_arena.reset();
                const uint64_t lid = active_local_ids[ai];
                s_arena.ensure_capacity(static_cast<size_t>(store.length(lid)) + 256u);
                const std::string_view sv = store.decode_local_into_arena(lid, s_arena);
                sketcher.sketch_sequence(sv, resident_sketches.data() + ai * avail_cols);
            }
        }
        io_stats.sketch_seconds +=
            std::chrono::duration<double>(std::chrono::steady_clock::now() - t_sk0).count();
    }

    // Cap inherited LSH verified edges only when an explicit `--memory-limit` is tight; keep >= 4M floor
    // so medium runs (`1M .. 50M`) never truncate edges differently across different rank counts `P`!
    const size_t max_inherited_edges =
        !opts.base.enable_lsh_edge_inheritance
            ? 0u
            : ((opts.base.memory_limit_bytes == 0ULL)
                   ? SIZE_MAX
                   : std::max<size_t>(1u << 22,
                                      static_cast<size_t>(opts.base.memory_limit_bytes / (4ULL * sizeof(VerifiedEdge64)))));
    std::vector<VerifiedEdge64> inherited_edges;

    uint32_t rounds_done = 0;
    uint64_t cur_components_est = global_active_n;
    bool early_stopped = false;

    // =========================================================================
    // PHASE 1 & 2: Block-Epoch Superstep Member-Stationary LSH
    // =========================================================================
    uint32_t cached_blk_beg = UINT32_MAX;
    uint32_t cached_blk_end = UINT32_MAX;
    size_t cached_lanes_in_ep = 0u;
    std::unique_ptr<PackedSketch[]> cached_ep_sketches;

    for (size_t ep_idx = 0; ep_idx < epochs.size(); ++ep_idx) {
        const uint32_t r_beg = epochs[ep_idx].r_begin;
        const uint32_t r_end = epochs[ep_idx].r_end;
        const uint32_t r_cnt = r_end - r_beg;
        const uint32_t blk_beg = (r_beg * r_band) / 8u;
        const uint32_t blk_end = std::min<uint32_t>(num_blocks8, ((r_end * r_band) + 7u) / 8u);
        const uint32_t num_blks = blk_end - blk_beg;

        // ---- Step A: Compute & Reuse Block-8 Sketches across all Epochs inside `[blk_beg, blk_end)` ----
        if (!cache_full_sketches &&
            !(blk_beg >= cached_blk_beg && blk_end <= cached_blk_end && cached_ep_sketches != nullptr)) {
            const auto t_sk0 = std::chrono::steady_clock::now();
            cached_blk_beg = blk_beg;
            cached_blk_end = blk_end;
            cached_lanes_in_ep = static_cast<size_t>(num_blks) * 8u;
            cached_ep_sketches.reset();
            cached_ep_sketches.reset(new PackedSketch[n_act * cached_lanes_in_ep]);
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
                    PackedSketch* dst = cached_ep_sketches.get() + ai * cached_lanes_in_ep;
                    for (uint32_t b = 0; b < num_blks; ++b) {
                        sketcher.sketch_sequence_block8(sv, blk_beg + b, blk_out);
                        std::memcpy(dst + static_cast<size_t>(b) * 8u, blk_out, 8u * sizeof(PackedSketch));
                    }
                }
            }
            io_stats.sketch_seconds +=
                std::chrono::duration<double>(std::chrono::steady_clock::now() - t_sk0).count();
        }

        // Memory-bounded MSB sub-wave partitioning inside Epoch (accounts for LshRouteTuple + pulled 5-bit & ASCII pivots!)
        const uint64_t max_local_tuples = grid.allreduce_max_u64(static_cast<uint64_t>(n_act) * r_cnt);
        const uint64_t est_tuple_bytes = max_local_tuples * 256ULL;
        uint32_t sub_waves = 1u;
        if (opts.base.radix_bits > 0) {
            sub_waves = 1u << std::min<uint32_t>(6u, opts.base.radix_bits);
        } else if (opts.base.memory_limit_bytes > 0 && est_tuple_bytes > opts.base.memory_limit_bytes) {
            while (sub_waves < 64u && (est_tuple_bytes / sub_waves) > opts.base.memory_limit_bytes) {
                sub_waves <<= 1u;
            }
        }
        const uint32_t sub_wave_mask = sub_waves - 1u;

        const auto t_ep0 = std::chrono::steady_clock::now();
        const uint64_t ep_dp_before = io_stats.lsh_banded_dp_calls;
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
                    const PackedSketch* sk_row = cache_full_sketches
                                                     ? (resident_sketches.data() + ai * avail_cols)
                                                     : (cached_ep_sketches.get() + ai * cached_lanes_in_ep);

                    for (uint32_t rnd = r_beg; rnd < r_end; ++rnd) {
                        const uint32_t col0 =
                            interleave_seed_blocks
                                ? (((rnd % num_blocks8) * 8u) + (rnd / num_blocks8))
                                : (cache_full_sketches ? (rnd * r_band) : (rnd * r_band - cached_blk_beg * 8u));
                        const PackedSketch sk1 = sk_row[col0];
                        if (sk1.empty()) continue;
                        uint64_t hkey = sk1.hash48();
                        if (r_band >= 2u) {
                            const PackedSketch sk2 = sk_row[col0 + 1u];
                            if (sk2.empty()) continue;
                            hkey = simd::murmur3_fmix64(hkey, sk2.hash48()) >> 16;
                        }
                        const uint16_t pos16 = sk1.pos16();
                        if (use_length_key) {
                            const uint32_t phase4 =
                                !cache_full_sketches
                                    ? ((rnd + (rnd / 8u)) & 3u)
                                    : ((interleave_seed_blocks && prof.num_seed_patterns > 1)
                                           ? ((rnd + (rnd / num_blocks8)) & 3u)
                                           : (rnd & 3u));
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
            std::vector<size_t> tup_offs(static_cast<size_t>(nthreads) + 1u, 0u);
            for (int t = 0; t < nthreads; ++t) {
                tup_offs[static_cast<size_t>(t + 1)] =
                    tup_offs[static_cast<size_t>(t)] + th_tuples[static_cast<size_t>(t)].size();
            }
            tot_local_tuples = tup_offs[static_cast<size_t>(nthreads)];
            std::vector<LshRouteTuple> send_tuples(tot_local_tuples);
            #pragma omp parallel for schedule(static) num_threads(nthreads)
            for (int t = 0; t < nthreads; ++t) {
                auto& v = th_tuples[static_cast<size_t>(t)];
                if (!v.empty()) {
                    std::memcpy(send_tuples.data() + tup_offs[static_cast<size_t>(t)],
                                v.data(), v.size() * sizeof(LshRouteTuple));
                }
                std::vector<LshRouteTuple>().swap(v);
            }

            // Parallel local pre-combine on `(epoch_key, prior_root)` before crossing MPI!
            if (send_tuples.size() >= 2) {
                ips2ra::parallel::sort(
                    send_tuples.begin(), send_tuples.end(),
                    [](const LshRouteTuple& t) noexcept { return t.epoch_key; }, nthreads);
                const size_t n_st = send_tuples.size();
                const size_t eff_t = (n_st >= 16384u && nthreads > 1) ? static_cast<size_t>(nthreads) : 1u;
                std::vector<size_t> c_bounds(eff_t + 1u, 0u);
                c_bounds[eff_t] = n_st;
                for (size_t c = 1; c < eff_t; ++c) {
                    size_t b = (n_st * c) / eff_t;
                    while (b > 0 && b < n_st && send_tuples[b].epoch_key == send_tuples[b - 1u].epoch_key) ++b;
                    c_bounds[c] = b;
                }
                for (size_t c = 1; c <= eff_t; ++c) {
                    if (c_bounds[c] < c_bounds[c - 1u]) c_bounds[c] = c_bounds[c - 1u];
                }
                std::vector<size_t> c_lens(eff_t, 0u);
                #pragma omp parallel for schedule(static) num_threads(static_cast<int>(eff_t))
                for (size_t c = 0; c < eff_t; ++c) {
                    size_t wr = c_bounds[c];
                    size_t i = c_bounds[c];
                    const size_t ce = c_bounds[c + 1u];
                    while (i < ce) {
                        size_t j = i + 1u;
                        while (j < ce && send_tuples[j].epoch_key == send_tuples[i].epoch_key) ++j;
                        if (j - i <= 2u) {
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
                    c_lens[c] = wr - c_bounds[c];
                }
                if (eff_t == 1u) {
                    send_tuples.resize(c_lens[0]);
                } else {
                    std::vector<size_t> c_dst(eff_t + 1u, 0u);
                    for (size_t c = 0; c < eff_t; ++c) c_dst[c + 1u] = c_dst[c] + c_lens[c];
                    std::vector<LshRouteTuple> compacted(c_dst[eff_t]);
                    #pragma omp parallel for schedule(static) num_threads(static_cast<int>(eff_t))
                    for (size_t c = 0; c < eff_t; ++c) {
                        if (c_lens[c] > 0) {
                            std::memcpy(compacted.data() + c_dst[c],
                                        send_tuples.data() + c_bounds[c],
                                        c_lens[c] * sizeof(LshRouteTuple));
                        }
                    }
                    send_tuples.swap(compacted);
                }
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
            if (ref_tuples.size() >= 2) {
                const size_t n_rt = ref_tuples.size();
                const size_t eff_t = (n_rt >= 16384u && nthreads > 1) ? static_cast<size_t>(nthreads) : 1u;
                std::vector<size_t> r_bounds(eff_t + 1u, 0u);
                r_bounds[eff_t] = n_rt;
                for (size_t c = 1; c < eff_t; ++c) {
                    size_t b = (n_rt * c) / eff_t;
                    while (b > 0 && b < n_rt && ref_tuples[b].epoch_key == ref_tuples[b - 1u].epoch_key) ++b;
                    r_bounds[c] = b;
                }
                for (size_t c = 1; c <= eff_t; ++c) {
                    if (r_bounds[c] < r_bounds[c - 1u]) r_bounds[c] = r_bounds[c - 1u];
                }
                std::vector<std::vector<BktSpan>> th_bkts(eff_t);
                #pragma omp parallel for schedule(static) num_threads(static_cast<int>(eff_t))
                for (size_t c = 0; c < eff_t; ++c) {
                    auto& lb = th_bkts[c];
                    size_t i = r_bounds[c];
                    const size_t ce = r_bounds[c + 1u];
                    while (i < ce) {
                        size_t j = i + 1u;
                        while (j < ce && ref_tuples[j].epoch_key == ref_tuples[i].epoch_key) ++j;
                        if (j - i >= 2u) {
                            lb.push_back(BktSpan{i, static_cast<uint32_t>(j - i)});
                        }
                        i = j;
                    }
                }
                size_t tot_bkts = 0;
                for (const auto& v : th_bkts) tot_bkts += v.size();
                bkts.reserve(tot_bkts);
                for (auto& v : th_bkts) {
                    bkts.insert(bkts.end(), v.begin(), v.end());
                }
            }

            io_stats.lsh_sort_scan_seconds +=
                std::chrono::duration<double>(std::chrono::steady_clock::now() - t_sort0).count();

            const auto t_flt0 = std::chrono::steady_clock::now();
            const uint64_t local_bkts_eval = bkts.size();
            std::vector<std::vector<PivotAlignTask>> th_tasks(static_cast<size_t>(nthreads));

            auto emit_dedup_bucket_pairs = [&](const LshRouteTuple* dedup_ptr,
                                               size_t m,
                                               std::vector<PivotAlignTask>& out_t) {
                if (!opts.base.enable_edge_validation) {
                    const auto& piv = dedup_ptr[0];
                    for (size_t j = 1; j < m; ++j) {
                        if (dedup_ptr[j].prior_root == piv.prior_root) continue;
                        out_t.push_back(PivotAlignTask{
                            dedup_ptr[j].seq_gid, piv.seq_gid, align::kUnknownDiagHint, piv.seq_len});
                    }
                    return;
                }

                const size_t full_clique_cap = (basin_prof.similarity < 0.65f) ? 64u : 16u;
                if (m <= full_clique_cap) {
                    for (size_t i = 0; i < m; ++i) {
                        const auto& piv = dedup_ptr[i];
                        for (size_t j = i + 1; j < m; ++j) {
                            const auto& mem = dedup_ptr[j];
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
                    size_t pivot_slots[64];
                    size_t n_piv = 0;
                    for (size_t i = 0; i < m && n_piv < 64u; ++i) {
                        bool dup_root = false;
                        for (size_t p = 0; p < n_piv; ++p) {
                            if (dedup_ptr[pivot_slots[p]].prior_root == dedup_ptr[i].prior_root) {
                                dup_root = true;
                                break;
                            }
                        }
                        if (!dup_root) pivot_slots[n_piv++] = i;
                    }
                    for (size_t p = 0; p < n_piv; ++p) {
                        const size_t pi = pivot_slots[p];
                        const auto& piv = dedup_ptr[pi];
                        const size_t max_probes = (p < 4u) ? m : 20u;
                        size_t probes = 0;
                        for (size_t j = pi + 1; j < m; ++j) {
                            const auto& mem = dedup_ptr[j];
                            if (piv.prior_root == mem.prior_root) continue;
                            if (!pass_length_gate(piv.seq_len, mem.seq_len, basin_prof.coverage, basin_cov_mode)) {
                                break;
                            }
                            if (probes >= max_probes) break;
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
                            ++probes;
                        }
                    }
                    for (size_t step = 1; step <= 2; ++step) {
                        for (size_t j = step; j < m; ++j) {
                            const auto& piv = dedup_ptr[j - step];
                            const auto& mem = dedup_ptr[j];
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
            };

            // Collaborative multi-core processing for giant conserved-motif hot buckets (`len >= 8192`)
            // so a single Referee thread never stalls 35+ sibling cores on 100k+ motif collisions!
            constexpr uint32_t kGiantBktThresh = 8192u;
            if (nthreads > 1) {
                std::vector<LshRouteTuple> g_dedup;
                for (size_t bi = 0; bi < bkts.size(); ++bi) {
                    if (bkts[bi].len < kGiantBktThresh) continue;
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

                    g_dedup.assign(items, items + cnt);
                    ips2ra::parallel::sort(
                        g_dedup.begin(), g_dedup.end(),
                        [](const LshRouteTuple& t) noexcept { return t.prior_root; }, nthreads);
                    size_t s = 0;
                    while (s < g_dedup.size()) {
                        size_t e = s + 1u;
                        while (e < g_dedup.size() && g_dedup[e].prior_root == g_dedup[s].prior_root) ++e;
                        if (e - s >= 2u) {
                            std::sort(g_dedup.begin() + static_cast<ptrdiff_t>(s),
                                      g_dedup.begin() + static_cast<ptrdiff_t>(e),
                                      [](const LshRouteTuple& a, const LshRouteTuple& b) noexcept {
                                          return is_better_canonical_root(a.seq_gid, a.seq_len, b.seq_gid, b.seq_len);
                                      });
                        }
                        s = e;
                    }
                    size_t m = 0;
                    GlobalSeqId cur_r = kInvalidGlobalId;
                    uint32_t cur_rc = 0;
                    uint32_t distinct_roots = 0;
                    for (size_t k = 0; k < g_dedup.size(); ++k) {
                        if (g_dedup[k].prior_root != cur_r) {
                            cur_r = g_dedup[k].prior_root;
                            cur_rc = 0;
                            ++distinct_roots;
                        }
                        if (cur_rc < 2u) {
                            g_dedup[m++] = g_dedup[k];
                            ++cur_rc;
                        }
                    }
                    if (m < 2 || distinct_roots < 2) continue;
                    g_dedup.resize(m);

                    if (m >= 8192u) {
                        ips2ra::parallel::sort(
                            g_dedup.begin(), g_dedup.end(),
                            [](const LshRouteTuple& t) noexcept { return ~static_cast<uint64_t>(t.seq_len); },
                            nthreads);
                        size_t ls = 0;
                        while (ls < m) {
                            size_t le = ls + 1u;
                            while (le < m && g_dedup[le].seq_len == g_dedup[ls].seq_len) ++le;
                            if (le - ls >= 2u) {
                                std::sort(g_dedup.begin() + static_cast<ptrdiff_t>(ls),
                                          g_dedup.begin() + static_cast<ptrdiff_t>(le),
                                          [](const LshRouteTuple& a, const LshRouteTuple& b) noexcept {
                                              return a.seq_gid < b.seq_gid;
                                          });
                            }
                            ls = le;
                        }
                    } else {
                        std::sort(g_dedup.begin(), g_dedup.end(),
                                  [](const LshRouteTuple& a, const LshRouteTuple& b) noexcept {
                                      return is_better_canonical_root(a.seq_gid, a.seq_len, b.seq_gid, b.seq_len);
                                  });
                    }
                    emit_dedup_bucket_pairs(g_dedup.data(), m, th_tasks[0]);
                }
            }

            #pragma omp parallel num_threads(nthreads)
            {
                const int tid = omp_get_thread_num();
                auto& out_t = th_tasks[static_cast<size_t>(tid)];
                std::vector<LshRouteTuple> dedup;
                dedup.reserve(256);

                #pragma omp for schedule(dynamic, 16)
                for (size_t bi = 0; bi < bkts.size(); ++bi) {
                    if (nthreads > 1 && bkts[bi].len >= kGiantBktThresh) continue;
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

                    emit_dedup_bucket_pairs(dedup.data(), m, out_t);
                }
            }
            std::vector<LshRouteTuple>().swap(ref_tuples);

            std::vector<size_t> tsk_offs(static_cast<size_t>(nthreads) + 1u, 0u);
            for (int t = 0; t < nthreads; ++t) {
                tsk_offs[static_cast<size_t>(t + 1)] =
                    tsk_offs[static_cast<size_t>(t)] + th_tasks[static_cast<size_t>(t)].size();
            }
            std::vector<PivotAlignTask> out_tasks(tsk_offs[static_cast<size_t>(nthreads)]);
            #pragma omp parallel for schedule(static) num_threads(nthreads)
            for (int t = 0; t < nthreads; ++t) {
                auto& v = th_tasks[static_cast<size_t>(t)];
                if (!v.empty()) {
                    std::memcpy(out_tasks.data() + tsk_offs[static_cast<size_t>(t)],
                                v.data(), v.size() * sizeof(PivotAlignTask));
                }
                std::vector<PivotAlignTask>().swap(v);
            }

            // Route `PivotAlignTask`s to the **Member Home Shards (`shard_of(member_gid)`)**!
            std::vector<PivotAlignTask> member_tasks;
            grid.route_2d_pods(
                out_tasks.data(), out_tasks.size(),
                [](const PivotAlignTask& t) noexcept { return static_cast<int>(shard_of(t.member_gid)); },
                member_tasks, nthreads);
            std::vector<PivotAlignTask>().swap(out_tasks);

            // ---- Step C: Parallel Pair Dedup + NegCache/RootNegCache Filter + 2D Pivot Pull + Single-Unpack SIMD SW ----
            if (!member_tasks.empty()) {
                if (member_tasks.size() >= 2) {
                    ips2ra::parallel::sort(
                        member_tasks.begin(), member_tasks.end(),
                        [](const PivotAlignTask& t) noexcept { return t.member_gid; }, nthreads);
                }
                const size_t n_mt = member_tasks.size();
                const size_t eff_t = (n_mt >= 8192u && nthreads > 1) ? static_cast<size_t>(nthreads) : 1u;
                std::vector<size_t> m_bounds(eff_t + 1u, 0u);
                m_bounds[eff_t] = n_mt;
                for (size_t c = 1; c < eff_t; ++c) {
                    size_t b = (n_mt * c) / eff_t;
                    while (b > 0 && b < n_mt && member_tasks[b].member_gid == member_tasks[b - 1u].member_gid) ++b;
                    m_bounds[c] = b;
                }
                for (size_t c = 1; c <= eff_t; ++c) {
                    if (m_bounds[c] < m_bounds[c - 1u]) m_bounds[c] = m_bounds[c - 1u];
                }
                const bool check_neg = opts.base.enable_edge_validation;
                std::vector<size_t> m_lens(eff_t, 0u);
                #pragma omp parallel for schedule(static) num_threads(static_cast<int>(eff_t))
                for (size_t c = 0; c < eff_t; ++c) {
                    size_t wr = m_bounds[c];
                    size_t i = m_bounds[c];
                    const size_t ce = m_bounds[c + 1u];
                    while (i < ce) {
                        size_t j = i + 1u;
                        while (j < ce && member_tasks[j].member_gid == member_tasks[i].member_gid) ++j;
                        if (j - i >= 2u) {
                            std::sort(member_tasks.begin() + static_cast<ptrdiff_t>(i),
                                      member_tasks.begin() + static_cast<ptrdiff_t>(j),
                                      [](const PivotAlignTask& a, const PivotAlignTask& b) noexcept {
                                          if (a.pivot_gid != b.pivot_gid) return a.pivot_gid < b.pivot_gid;
                                          if ((a.diag >> 3) != (b.diag >> 3)) return (a.diag >> 3) < (b.diag >> 3);
                                          return a.diag < b.diag;
                                      });
                        }
                        const uint64_t mlid = local_of(member_tasks[i].member_gid);
                        for (size_t k = i; k < j; ++k) {
                            if (k > i &&
                                member_tasks[k].pivot_gid == member_tasks[k - 1u].pivot_gid &&
                                ((member_tasks[k].diag >> 3) == (member_tasks[k - 1u].diag >> 3))) {
                                continue;
                            }
                            const auto& t = member_tasks[k];
                            if (check_neg && t.diag != align::kUnknownDiagHint) {
                                if (neg_cache.contains(mlid, store.canonical_ordinal(t.pivot_gid), t.diag)) {
                                    continue;
                                }
                            }
                            member_tasks[wr++] = t;
                        }
                        i = j;
                    }
                    m_lens[c] = wr - m_bounds[c];
                }
                if (eff_t == 1u) {
                    member_tasks.resize(m_lens[0]);
                } else {
                    std::vector<size_t> m_dst(eff_t + 1u, 0u);
                    for (size_t c = 0; c < eff_t; ++c) m_dst[c + 1u] = m_dst[c] + m_lens[c];
                    std::vector<PivotAlignTask> compacted(m_dst[eff_t]);
                    #pragma omp parallel for schedule(static) num_threads(static_cast<int>(eff_t))
                    for (size_t c = 0; c < eff_t; ++c) {
                        if (m_lens[c] > 0) {
                            std::memcpy(compacted.data() + m_dst[c],
                                        member_tasks.data() + m_bounds[c],
                                        m_lens[c] * sizeof(PivotAlignTask));
                        }
                    }
                    member_tasks.swap(compacted);
                }
            }

            if (!opts.base.enable_edge_validation) {
                for (const auto& t : member_tasks) {
                    const uint32_t lm = store.length(local_of(t.member_gid));
                    epoch_uf_edges.push_back(DistUfEdge{t.member_gid, t.pivot_gid, lm, t.pivot_len});
                }
                io_stats.lsh_buckets_evaluated += grid.allreduce_sum_u64(local_bkts_eval);
                io_stats.edge_filter_seconds +=
                    std::chrono::duration<double>(std::chrono::steady_clock::now() - t_flt0).count();
                continue;
            }

            // Direct parallel `(pivot_gid, task_idx)` sort + slot assignment (0 binary searches, 0 serial `std::unique`)!
            std::vector<GlobalSeqId> unique_pivots;
            std::vector<uint32_t> task_piv_slot(member_tasks.size(), 0u);
            if (!member_tasks.empty()) {
                struct PivotTaskRef {
                    GlobalSeqId gid;
                    uint32_t task_idx;
                    uint32_t pad;
                };
                const size_t n_mt = member_tasks.size();
                std::vector<PivotTaskRef> piv_refs(n_mt);
                #pragma omp parallel for schedule(static) num_threads(nthreads) if(n_mt >= 8192u && nthreads > 1)
                for (size_t i = 0; i < n_mt; ++i) {
                    piv_refs[i] = PivotTaskRef{member_tasks[i].pivot_gid, static_cast<uint32_t>(i), 0u};
                }
                if (n_mt >= 16384u && nthreads > 1) {
                    ips2ra::parallel::sort(
                        piv_refs.begin(), piv_refs.end(),
                        [](const PivotTaskRef& r) noexcept { return r.gid; }, nthreads);
                } else if (n_mt >= 2u) {
                    std::sort(piv_refs.begin(), piv_refs.end(),
                              [](const PivotTaskRef& a, const PivotTaskRef& b) noexcept {
                                  return a.gid < b.gid;
                              });
                }

                const size_t eff_u = (n_mt >= 16384u && nthreads > 1) ? static_cast<size_t>(nthreads) : 1u;
                std::vector<size_t> u_bounds(eff_u + 1u, 0u);
                u_bounds[eff_u] = n_mt;
                for (size_t c = 1; c < eff_u; ++c) {
                    size_t b = (n_mt * c) / eff_u;
                    while (b > 0 && b < n_mt && piv_refs[b].gid == piv_refs[b - 1u].gid) ++b;
                    u_bounds[c] = b;
                }
                for (size_t c = 1; c <= eff_u; ++c) {
                    if (u_bounds[c] < u_bounds[c - 1u]) u_bounds[c] = u_bounds[c - 1u];
                }

                std::vector<size_t> u_counts(eff_u, 0u);
                #pragma omp parallel for schedule(static) num_threads(static_cast<int>(eff_u)) if(eff_u > 1u)
                for (size_t c = 0; c < eff_u; ++c) {
                    const size_t cb = u_bounds[c];
                    const size_t ce = u_bounds[c + 1u];
                    size_t cnt = 0;
                    for (size_t i = cb; i < ce; ++i) {
                        if (i == cb || piv_refs[i].gid != piv_refs[i - 1u].gid) ++cnt;
                    }
                    u_counts[c] = cnt;
                }

                std::vector<size_t> u_offs(eff_u + 1u, 0u);
                for (size_t c = 0; c < eff_u; ++c) u_offs[c + 1u] = u_offs[c] + u_counts[c];

                unique_pivots.resize(u_offs[eff_u]);
                #pragma omp parallel for schedule(static) num_threads(static_cast<int>(eff_u)) if(eff_u > 1u)
                for (size_t c = 0; c < eff_u; ++c) {
                    const size_t cb = u_bounds[c];
                    const size_t ce = u_bounds[c + 1u];
                    if (cb >= ce) continue;
                    uint32_t slot = static_cast<uint32_t>(u_offs[c]);
                    unique_pivots[slot] = piv_refs[cb].gid;
                    task_piv_slot[piv_refs[cb].task_idx] = slot;
                    for (size_t i = cb + 1u; i < ce; ++i) {
                        if (piv_refs[i].gid != piv_refs[i - 1u].gid) {
                            ++slot;
                            unique_pivots[slot] = piv_refs[i].gid;
                        }
                        task_piv_slot[piv_refs[i].task_idx] = slot;
                    }
                }
            }

            std::unique_ptr<char[]> piv_ascii_buf;
            std::vector<std::string_view> piv_views;
            decode_sorted_unique_gids_to_ascii(
                grid, store, unique_pivots.data(), unique_pivots.size(),
                nthreads, opt_pivot_cache, piv_ascii_buf, piv_views);
            std::vector<GlobalSeqId>().swap(unique_pivots);

            io_stats.edge_filter_seconds +=
                std::chrono::duration<double>(std::chrono::steady_clock::now() - t_flt0).count();

            // Single-Unpack Tiled Member Evaluation (`kEvalTile = 65536` tasks snapped to `member_gid` runs):
            // Each unique local `mlid` is unpacked ONCE per tile and reused across BOTH `evaluate_anchor_diagonal`
            // AND 32-way AVX-512 `align_banded_batch_views_simd` while hot in L2/L3 cache!
            const auto t_aln0 = std::chrono::steady_clock::now();
            struct SwPending {
                size_t task_idx;
                uint32_t tile_idx;
                int32_t diag;
            };
            struct NegRecord {
                size_t task_idx;
                int32_t diag;
            };
            std::vector<std::vector<DistUfEdge>> th_uf_edges(static_cast<size_t>(nthreads));
            std::vector<std::vector<VerifiedEdge64>> th_ver_edges(static_cast<size_t>(nthreads));
            std::vector<std::vector<SwPending>> th_sw_pend(static_cast<size_t>(nthreads));
            std::vector<std::vector<NegRecord>> th_neg_recs(static_cast<size_t>(nthreads));

            uint64_t diag_acc = 0;
            uint64_t diag_rej = 0;
            uint64_t tot_sw = 0;
            uint64_t dp_rej = 0;

            constexpr size_t kEvalTile = 262144;
            std::vector<uint64_t> u_mlids;
            std::vector<uint64_t> u_char_offs;
            std::vector<uint32_t> task_m_slot;
            std::vector<std::string_view> tile_m_views;
            std::vector<NegRecord> tile_ng;
            std::vector<SwPending> tile_sw;
            std::vector<AlignPairTask64> tasks64;
            std::vector<AlignPairResult> res64;

            for (size_t t0 = 0; t0 < member_tasks.size();) {
                size_t t1 = std::min<size_t>(member_tasks.size(), t0 + kEvalTile);
                while (t1 < member_tasks.size() &&
                       member_tasks[t1].member_gid == member_tasks[t1 - 1u].member_gid) {
                    ++t1;
                }
                const size_t tcnt = t1 - t0;

                u_mlids.clear();
                u_char_offs.assign(1u, 0ULL);
                task_m_slot.resize(tcnt);
                {
                    GlobalSeqId prev_mg = kInvalidGlobalId;
                    uint32_t cur_slot = 0u;
                    for (size_t i = 0; i < tcnt; ++i) {
                        const GlobalSeqId mg = member_tasks[t0 + i].member_gid;
                        if (mg != prev_mg) {
                            prev_mg = mg;
                            cur_slot = static_cast<uint32_t>(u_mlids.size());
                            const uint64_t mlid = local_of(mg);
                            u_mlids.push_back(mlid);
                            u_char_offs.push_back(u_char_offs.back() + store.length(mlid) + 1ULL);
                        }
                        task_m_slot[i] = cur_slot;
                    }
                }

                const size_t n_um = u_mlids.size();
                std::unique_ptr<char[]> tile_m_buf(
                    new char[static_cast<size_t>(u_char_offs[n_um]) + 64u]);
                tile_m_views.resize(n_um);

                #pragma omp parallel for schedule(static) num_threads(nthreads)
                for (size_t u = 0; u < n_um; ++u) {
                    uint32_t rlen = 0;
                    const uint8_t* ptr = nullptr;
                    size_t pb = 0;
                    store.packed_slice(u_mlids[u], rlen, ptr, pb);
                    char* dst = tile_m_buf.get() + u_char_offs[u];
                    DistSeqStore::unpack_5bit_sequence(ptr, rlen, dst);
                    dst[rlen] = '\0';
                    tile_m_views[u] = std::string_view(dst, rlen);
                }

                for (auto& v : th_sw_pend) v.clear();
                for (auto& v : th_neg_recs) v.clear();

                #pragma omp parallel num_threads(nthreads) reduction(+:diag_acc, diag_rej)
                {
                    const int tid = omp_get_thread_num();
                    auto& loc_uf = th_uf_edges[static_cast<size_t>(tid)];
                    auto& loc_ve = th_ver_edges[static_cast<size_t>(tid)];
                    auto& loc_sw = th_sw_pend[static_cast<size_t>(tid)];
                    auto& loc_ng = th_neg_recs[static_cast<size_t>(tid)];
                    ScratchArena aux_arena(0);

                    #pragma omp for schedule(dynamic, 256)
                    for (size_t i = 0; i < tcnt; ++i) {
                        const size_t k = t0 + i;
                        const auto& t = member_tasks[k];
                        const std::string_view v_m = tile_m_views[task_m_slot[i]];
                        const std::string_view v_p = piv_views[task_piv_slot[k]];

                        int32_t d = t.diag;
                        if (d == align::kUnknownDiagHint) {
                            aux_arena.reset();
                            aux_arena.ensure_capacity((v_m.size() + v_p.size()) * 8u + 65536u);
                            d = align::estimate_best_diagonal(v_m, v_p, aux_arena, basin_prof.alphabet_lut);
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
                            loc_ng.push_back(NegRecord{k, d});
                        } else if (basin_prof.fast_mode) {
                            aux_arena.reset();
                            aux_arena.ensure_capacity((v_m.size() + v_p.size()) * 16u + 65536u);
                            const auto fs = align::evaluate_fast_single_shift_splice(
                                v_m, v_p, d, basin_prof, aux_arena);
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
                                loc_ng.push_back(NegRecord{k, d});
                            }
                        } else {
                            loc_sw.push_back(SwPending{k, static_cast<uint32_t>(i), d});
                        }
                    }
                }

                // Deterministic post-OpenMP negative cache insertion sorted by `task_idx`
                {
                    tile_ng.clear();
                    size_t n_ng = 0;
                    for (const auto& v : th_neg_recs) n_ng += v.size();
                    tile_ng.reserve(n_ng);
                    for (const auto& v : th_neg_recs) tile_ng.insert(tile_ng.end(), v.begin(), v.end());
                    std::sort(tile_ng.begin(), tile_ng.end(),
                              [](const NegRecord& a, const NegRecord& b) noexcept {
                                  return a.task_idx < b.task_idx;
                              });
                    for (const auto& nr : tile_ng) {
                        const auto& mt = member_tasks[nr.task_idx];
                        neg_cache.insert(
                            local_of(mt.member_gid), store.canonical_ordinal(mt.pivot_gid), nr.diag);
                    }
                }

                // Run 32-way AVX-512 `align_banded_batch_views_simd` directly on cached `tile_m_views`!
                tile_sw.clear();
                {
                    size_t n_sw = 0;
                    for (const auto& v : th_sw_pend) n_sw += v.size();
                    tile_sw.reserve(n_sw);
                    for (const auto& v : th_sw_pend) tile_sw.insert(tile_sw.end(), v.begin(), v.end());
                }
                if (!tile_sw.empty()) {
                    std::sort(tile_sw.begin(), tile_sw.end(),
                              [](const SwPending& a, const SwPending& b) noexcept {
                                  return a.task_idx < b.task_idx;
                              });
                    const size_t scnt = tile_sw.size();
                    tot_sw += scnt;
                    tasks64.resize(scnt);
                    res64.resize(scnt);

                    #pragma omp parallel for schedule(static) num_threads(nthreads)
                    for (size_t i = 0; i < scnt; ++i) {
                        const auto& sp = tile_sw[i];
                        const auto& mt = member_tasks[sp.task_idx];
                        tasks64[i] = AlignPairTask64{
                            mt.member_gid,
                            mt.pivot_gid,
                            static_cast<int16_t>(std::clamp(sp.diag, -32767, 32767)),
                            basin_prof.band_width};
                    }

                    align::align_banded_batch_views_simd(
                        tasks64.data(), res64.data(), scnt,
                        [&](size_t i) noexcept {
                            const auto& sp = tile_sw[i];
                            return std::pair<std::string_view, std::string_view>{
                                tile_m_views[task_m_slot[sp.tile_idx]],
                                piv_views[task_piv_slot[sp.task_idx]]};
                        },
                        basin_prof.similarity, basin_prof.coverage, basin_cov_mode,
                        FailSpanMode::None, nthreads);

                    for (size_t i = 0; i < scnt; ++i) {
                        const auto& sp = tile_sw[i];
                        const auto& mt = member_tasks[sp.task_idx];
                        const std::string_view v_m = tile_m_views[task_m_slot[sp.tile_idx]];
                        const std::string_view v_p = piv_views[task_piv_slot[sp.task_idx]];
                        if (res64[i].passed) {
                            epoch_uf_edges.push_back(DistUfEdge{
                                mt.member_gid, mt.pivot_gid,
                                static_cast<uint32_t>(v_m.size()),
                                static_cast<uint32_t>(v_p.size())});
                            if (inherited_edges.size() < max_inherited_edges) {
                                inherited_edges.push_back(VerifiedEdge64{
                                    std::min(mt.member_gid, mt.pivot_gid),
                                    std::max(mt.member_gid, mt.pivot_gid),
                                    pack_identity_q15(res64[i].identity), 0u});
                            }
                        } else {
                            ++dp_rej;
                            const uint64_t mlid = local_of(mt.member_gid);
                            neg_cache.insert(mlid, store.canonical_ordinal(mt.pivot_gid), sp.diag);
                        }
                    }
                }

                t0 = t1;
            }

            for (auto& v : th_uf_edges) {
                epoch_uf_edges.insert(epoch_uf_edges.end(), v.begin(), v.end());
            }
            if (max_inherited_edges > 0 && inherited_edges.size() < max_inherited_edges) {
                std::vector<VerifiedEdge64> ep_ve;
                size_t tot_ve = 0;
                for (const auto& v : th_ver_edges) tot_ve += v.size();
                ep_ve.reserve(tot_ve);
                for (auto& v : th_ver_edges) {
                    ep_ve.insert(ep_ve.end(), v.begin(), v.end());
                    std::vector<VerifiedEdge64>().swap(v);
                }
                if (ep_ve.size() >= 16384u) {
                    ips2ra::parallel::sort(
                        ep_ve.begin(), ep_ve.end(),
                        [](const VerifiedEdge64& e) noexcept { return e.u; }, nthreads);
                    size_t s = 0;
                    while (s < ep_ve.size()) {
                        size_t e = s + 1u;
                        while (e < ep_ve.size() && ep_ve[e].u == ep_ve[s].u) ++e;
                        if (e - s >= 2u) {
                            std::sort(ep_ve.begin() + static_cast<ptrdiff_t>(s),
                                      ep_ve.begin() + static_cast<ptrdiff_t>(e),
                                      [](const VerifiedEdge64& a, const VerifiedEdge64& b) noexcept {
                                          return (a.v != b.v) ? (a.v < b.v) : (a.id_q15 > b.id_q15);
                                      });
                        }
                        s = e;
                    }
                } else {
                    std::sort(ep_ve.begin(), ep_ve.end(),
                              [](const VerifiedEdge64& a, const VerifiedEdge64& b) noexcept {
                                  if (a.u != b.u) return a.u < b.u;
                                  if (a.v != b.v) return a.v < b.v;
                                  return a.id_q15 > b.id_q15;
                              });
                }
                ep_ve.erase(
                    std::unique(ep_ve.begin(), ep_ve.end(),
                                [](const VerifiedEdge64& a, const VerifiedEdge64& b) noexcept {
                                    return a.u == b.u && a.v == b.v;
                                }),
                    ep_ve.end());
                const size_t take = std::min<size_t>(ep_ve.size(), max_inherited_edges - inherited_edges.size());
                inherited_edges.insert(inherited_edges.end(), ep_ve.begin(), ep_ve.begin() + static_cast<ptrdiff_t>(take));
            }

            const uint64_t loc_sw_cnts[5] = {local_bkts_eval, diag_acc, diag_rej, tot_sw, dp_rej};
            uint64_t glob_sw_cnts[5] = {0ULL, 0ULL, 0ULL, 0ULL, 0ULL};
            grid.allreduce_sum_u64_array(loc_sw_cnts, glob_sw_cnts, 5);
            io_stats.lsh_buckets_evaluated += glob_sw_cnts[0];
            io_stats.lsh_ungapped_accepted += glob_sw_cnts[1];
            io_stats.lsh_diag_rejected += glob_sw_cnts[2];
            io_stats.lsh_banded_dp_calls += glob_sw_cnts[3];
            io_stats.lsh_banded_dp_rejected += glob_sw_cnts[4];
            io_stats.edge_align_seconds +=
                std::chrono::duration<double>(std::chrono::steady_clock::now() - t_aln0).count();
        }

        // ---- Step D: Sharded Shiloach-Vishkin Union-Find Convergence ----
        const auto t_uf0 = std::chrono::steady_clock::now();
        const uint64_t merged_roots = uf.apply_edges_and_flatten(grid, epoch_uf_edges, nthreads);
        io_stats.grouping_seconds +=
            std::chrono::duration<double>(std::chrono::steady_clock::now() - t_uf0).count();

        rounds_done = r_end;
        cur_components_est =
            (cur_components_est > merged_roots) ? (cur_components_est - merged_roots) : 1ULL;
        const uint64_t ep_dp = io_stats.lsh_banded_dp_calls - ep_dp_before;
        const double per_round_merge_ratio =
            static_cast<double>(merged_roots) /
            static_cast<double>(std::max<uint64_t>(1ULL, cur_components_est * r_cnt));
        const double ep_dp_yield =
            static_cast<double>(merged_roots) / static_cast<double>(std::max<uint64_t>(1ULL, ep_dp));
        const bool low_merge_ep =
            (per_round_merge_ratio <= early_stop_tau) ||
            (global_active_n >= 8000000ULL && ep_dp >= 32768ULL * r_cnt &&
             ep_dp_yield <= dp_yield_tau && per_round_merge_ratio <= 3.5 * early_stop_tau);
        if (low_merge_ep) {
            stalled_rounds += r_cnt;
        } else {
            stalled_rounds = 0;
        }
        if (opts.base.verbose && grid.rank() == 0 && global_active_n >= 5000000ULL) {
            const double ep_sec =
                std::chrono::duration<double>(std::chrono::steady_clock::now() - t_ep0).count();
            std::cerr << "  [MPI LSH Epoch R" << r_beg << "..R" << (r_end - 1u)
                      << "] merged=" << merged_roots
                      << ", banded_dp=" << ep_dp
                      << " (yield=" << std::fixed << std::setprecision(2) << (100.0 * ep_dp_yield)
                      << "%), time=" << std::setprecision(2) << ep_sec << " s\n"
                      << std::flush;
        }
        if (rounds_done >= min_rounds_before_stop && stalled_rounds >= req_stalled_streak) {
            early_stopped = true;
            if (opts.base.verbose && grid.rank() == 0 && global_active_n >= 5000000ULL) {
                std::cerr << "  [MPI EarlyStop] Converged at round " << rounds_done
                          << "/" << total_rounds << "\n"
                          << std::flush;
            }
            break;
        }
    }
    cached_ep_sketches.reset();
    std::vector<PackedSketch>().swap(resident_sketches);
    neg_cache.clear();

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
    std::vector<BasinCountMsg> local_bcounts(active_local_ids.size());
    #pragma omp parallel for schedule(static) num_threads(nthreads) if(active_local_ids.size() >= 16384u)
    for (size_t i = 0; i < active_local_ids.size(); ++i) {
        local_bcounts[i] = BasinCountMsg{uf.parent_gid(active_local_ids[i]), 1ULL};
    }
    if (local_bcounts.size() >= 16384u) {
        ips2ra::parallel::sort(
            local_bcounts.begin(), local_bcounts.end(),
            [](const BasinCountMsg& a) noexcept { return a.root_gid; }, nthreads);
    } else {
        std::sort(local_bcounts.begin(), local_bcounts.end(),
                  [](const BasinCountMsg& a, const BasinCountMsg& b) noexcept {
                      return a.root_gid < b.root_gid;
                  });
    }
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

    if (recv_bcounts.size() >= 16384u) {
        ips2ra::parallel::sort(
            recv_bcounts.begin(), recv_bcounts.end(),
            [](const BasinCountMsg& a) noexcept { return a.root_gid; }, nthreads);
    } else {
        std::sort(recv_bcounts.begin(), recv_bcounts.end(),
                  [](const BasinCountMsg& a, const BasinCountMsg& b) noexcept {
                      return a.root_gid < b.root_gid;
                  });
    }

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

        // Pre-collect local mega-basin sequence IDs ONCE in parallel (`t`-invariant ascending `lid` order!)
        std::vector<uint64_t> my_mega_lids;
        {
            std::vector<std::vector<uint64_t>> th_mp(static_cast<size_t>(nthreads));
            #pragma omp parallel num_threads(nthreads)
            {
                const int tid = omp_get_thread_num();
                auto& loc = th_mp[static_cast<size_t>(tid)];
                #pragma omp for schedule(static)
                for (size_t i = 0; i < active_local_ids.size(); ++i) {
                    const uint64_t lid = active_local_ids[i];
                    if (is_mega_root(uf.parent_gid(lid))) loc.push_back(lid);
                }
            }
            size_t tot = 0;
            for (const auto& v : th_mp) tot += v.size();
            my_mega_lids.reserve(tot);
            for (auto& v : th_mp) {
                my_mega_lids.insert(my_mega_lids.end(), v.begin(), v.end());
                std::vector<uint64_t>().swap(v);
            }
        }

        auto mega_cand_better = [&](uint64_t a, uint64_t b) noexcept -> bool {
            const uint32_t wa = subtree_meta_local ? (*subtree_meta_local)[static_cast<size_t>(a)].weight : 1u;
            const uint32_t wb = subtree_meta_local ? (*subtree_meta_local)[static_cast<size_t>(b)].weight : 1u;
            if (wa != wb) return wa > wb;
            return is_better_canonical_root(
                store.local_to_global_id(a), store.length(a),
                store.local_to_global_id(b), store.length(b));
        };

        // Sort `my_mega_lids` ONCE in parallel into strict canonical `(weight DESC, length DESC, gid ASC)` order!
        // Subsequent waves compact `my_mega_lids` in-place, preserving exact canonical order in O(N_mega) with 0 re-sorts!
        if (my_mega_lids.size() >= 16384u && nthreads > 1) {
            struct MegaSortItem {
                uint64_t inv_wl;
                uint64_t lid;
            };
            std::vector<MegaSortItem> ms(my_mega_lids.size());
            #pragma omp parallel for schedule(static) num_threads(nthreads)
            for (size_t i = 0; i < my_mega_lids.size(); ++i) {
                const uint64_t lid = my_mega_lids[i];
                const uint64_t w = subtree_meta_local ? (*subtree_meta_local)[static_cast<size_t>(lid)].weight : 1u;
                const uint64_t wl = (w << 32) | static_cast<uint64_t>(store.length(lid));
                ms[i] = MegaSortItem{~wl, lid};
            }
            ips2ra::parallel::sort(
                ms.begin(), ms.end(), [](const MegaSortItem& x) noexcept { return x.inv_wl; }, nthreads);
            size_t s = 0;
            while (s < ms.size()) {
                size_t e = s + 1u;
                while (e < ms.size() && ms[e].inv_wl == ms[s].inv_wl) ++e;
                if (e - s >= 2u) {
                    std::sort(ms.begin() + static_cast<ptrdiff_t>(s),
                              ms.begin() + static_cast<ptrdiff_t>(e),
                              [&](const MegaSortItem& a, const MegaSortItem& b) noexcept {
                                  return mega_cand_better(a.lid, b.lid);
                              });
                }
                s = e;
            }
            #pragma omp parallel for schedule(static) num_threads(nthreads)
            for (size_t i = 0; i < ms.size(); ++i) my_mega_lids[i] = ms[i].lid;
        } else {
            std::sort(my_mega_lids.begin(), my_mega_lids.end(), mega_cand_better);
        }

        // Run up to 8 iterative Canopy stripping waves across all P ranks in parallel!
        constexpr int kMaxMegaWaves = 8;
        for (int wave = 0; wave < kMaxMegaWaves; ++wave) {
            const auto t_mw0 = std::chrono::steady_clock::now();
            // Compact `my_mega_lids` to remaining unsettled mega-basin members (preserves canonical order!)
            {
                size_t wr = 0;
                for (uint64_t lid : my_mega_lids) {
                    if (!settled_in_mega[static_cast<size_t>(lid)]) {
                        my_mega_lids[wr++] = lid;
                    }
                }
                my_mega_lids.resize(wr);
            }
            const uint64_t loc_rem_mega = my_mega_lids.size();
            const uint64_t glob_rem_mega = grid.allreduce_sum_u64(loc_rem_mega);
            if (glob_rem_mega <= mega_thresh * mega_roots.size()) break;

            // Scan `my_mega_lids` in strict canonical descending order, deduplicating exact middle-8B clones
            // so 500k identical copies of one giant protein cannot crowd out secondary hubs in the same wave!
            const size_t per_rank_cap =
                std::min<size_t>(my_mega_lids.size(),
                                 std::max<size_t>(4u, 2048u / static_cast<size_t>(std::max(1, grid.size()))));
            std::vector<uint64_t> top_mega_cands;
            top_mega_cands.reserve(per_rank_cap);
            if (per_rank_cap > 0) {
                constexpr size_t kCloneTab = 16384u;
                std::vector<uint64_t> clone_fp(kCloneTab, UINT64_MAX);
                std::vector<uint8_t> clone_cnt(kCloneTab, 0u);
                for (uint64_t lid : my_mega_lids) {
                    if (top_mega_cands.size() >= per_rank_cap) break;
                    uint32_t rlen = 0;
                    const uint8_t* ptr = nullptr;
                    size_t pb = 0;
                    store.packed_slice(lid, rlen, ptr, pb);
                    uint64_t mid_q = 0ULL;
                    if (pb >= 8u) {
                        std::memcpy(&mid_q, ptr + (pb / 2u - 4u), 8u);
                    } else if (pb > 0u) {
                        std::memcpy(&mid_q, ptr, pb);
                    }
                    const uint64_t fp =
                        mix_seq_id64(uf.parent_gid(lid) ^ (static_cast<uint64_t>(rlen) * 0x9E3779B97F4A7C15ULL) ^ mid_q);
                    const size_t sl = static_cast<size_t>(fp & (kCloneTab - 1u));
                    if (clone_fp[sl] == fp && clone_cnt[sl] >= 2u) {
                        continue;
                    }
                    if (clone_fp[sl] != fp) {
                        clone_fp[sl] = fp;
                        clone_cnt[sl] = 1u;
                    } else {
                        ++clone_cnt[sl];
                    }
                    top_mega_cands.push_back(lid);
                }
                // If clone filtering left room (`< per_rank_cap`), top up with remaining canonical items
                if (top_mega_cands.size() < per_rank_cap) {
                    std::vector<uint64_t> chosen_sorted = top_mega_cands;
                    std::sort(chosen_sorted.begin(), chosen_sorted.end());
                    for (uint64_t lid : my_mega_lids) {
                        if (top_mega_cands.size() >= per_rank_cap) break;
                        if (!std::binary_search(chosen_sorted.begin(), chosen_sorted.end(), lid)) {
                            top_mega_cands.push_back(lid);
                        }
                    }
                }
            }

            // Distributed P-way Canopy Hub Deduplication: route each mega-basin's top candidates to
            // `owner_wrk = mix_seq_id64(basin_root) % P` so all cluster nodes deduplicate Canopy Hubs in parallel
            // (eliminating Rank-0 network incast and Rank-0 CPU serialization at 20,000+ nodes)!
            const uint64_t world_p_mega = static_cast<uint64_t>(grid.size());
            std::vector<uint64_t> cand_send_counts(static_cast<size_t>(grid.size()), 0ULL);
            std::vector<uint8_t> cand_send_buf;
            if (!top_mega_cands.empty()) {
                for (uint64_t lid : top_mega_cands) {
                    const size_t dst_w = static_cast<size_t>(mix_seq_id64(uf.parent_gid(lid)) % world_p_mega);
                    cand_send_counts[dst_w] +=
                        sizeof(ShippedMemberHdr) + DistSeqStore::packed_byte_length(store.length(lid));
                }
                std::vector<uint64_t> cand_off(static_cast<size_t>(grid.size() + 1), 0ULL);
                for (int r = 0; r < grid.size(); ++r) {
                    cand_off[static_cast<size_t>(r + 1)] =
                        cand_off[static_cast<size_t>(r)] + cand_send_counts[static_cast<size_t>(r)];
                }
                cand_send_buf.resize(static_cast<size_t>(cand_off[static_cast<size_t>(grid.size())]));
                std::vector<uint64_t> wr = cand_off;
                for (uint64_t lid : top_mega_cands) {
                    const GlobalSeqId broot = uf.parent_gid(lid);
                    const size_t dst_w = static_cast<size_t>(mix_seq_id64(broot) % world_p_mega);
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
                    uint64_t& pos = wr[dst_w];
                    std::memcpy(cand_send_buf.data() + pos, &hdr, sizeof(hdr));
                    pos += sizeof(hdr);
                    if (pb > 0) {
                        std::memcpy(cand_send_buf.data() + pos, ptr, pb);
                        pos += pb;
                    }
                }
            }

            std::vector<uint8_t> my_cand_raw;
            grid.route_2d_variable_bytes(cand_send_counts, cand_send_buf.data(), my_cand_raw, nthreads);
            std::vector<uint8_t>().swap(cand_send_buf);

            std::vector<uint8_t> local_hub_buf;
            if (!my_cand_raw.empty()) {
                struct HubCand {
                    ShippedMemberHdr hdr;
                    size_t raw_off;
                };
                std::vector<HubCand> hcands;
                size_t cur = 0;
                while (cur < my_cand_raw.size()) {
                    ShippedMemberHdr hdr{};
                    std::memcpy(&hdr, my_cand_raw.data() + cur, sizeof(hdr));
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
                            my_cand_raw.data() + hcands[i + k].raw_off,
                            hcands[i + k].hdr.residue_len, carena);
                    }
                    std::vector<std::pair<GlobalSeqId, GlobalSeqId>> cassign;
                    canopy_cl.cluster_predecoded_parallel(
                        ids.data(), views.data(), cnt, opts.base.threads, cws, cassign);

                    std::vector<GlobalSeqId> chosen_hubs;
                    for (const auto& [m, r] : cassign) {
                        if (m == r) chosen_hubs.push_back(r);
                    }
                    std::sort(chosen_hubs.begin(), chosen_hubs.end());

                    size_t emitted_in_basin = 0;
                    const size_t max_bcast_per_basin =
                        std::max<size_t>(16u, 4096u / std::max<size_t>(1u, mega_roots.size()));
                    for (size_t k = i; k < j && emitted_in_basin < max_bcast_per_basin; ++k) {
                        if (std::binary_search(chosen_hubs.begin(), chosen_hubs.end(), hcands[k].hdr.member_gid)) {
                            const size_t old_sz = local_hub_buf.size();
                            const size_t frame_sz = sizeof(ShippedMemberHdr) + hcands[k].hdr.packed_bytes;
                            local_hub_buf.resize(old_sz + frame_sz);
                            std::memcpy(local_hub_buf.data() + old_sz, &hcands[k].hdr, sizeof(ShippedMemberHdr));
                            if (hcands[k].hdr.packed_bytes > 0) {
                                std::memcpy(local_hub_buf.data() + old_sz + sizeof(ShippedMemberHdr),
                                            my_cand_raw.data() + hcands[k].raw_off,
                                            hcands[k].hdr.packed_bytes);
                            }
                            ++emitted_in_basin;
                        }
                    }
                    i = j;
                }
            }
            std::vector<uint8_t>().swap(my_cand_raw);

            // Allgather compact deduplicated Canopy Hub frames (`<= ~1.5 MiB` total globally) across all ranks!
            const int my_hb = static_cast<int>(local_hub_buf.size());
            std::vector<int> hb_counts(static_cast<size_t>(grid.size()), 0);
            MPI_Allgather(&my_hb, 1, MPI_INT, hb_counts.data(), 1, MPI_INT, grid.comm());
            std::vector<int> hb_displs(static_cast<size_t>(grid.size()), 0);
            uint64_t bcast_bytes = 0;
            for (int r = 0; r < grid.size(); ++r) {
                hb_displs[static_cast<size_t>(r)] = static_cast<int>(bcast_bytes);
                bcast_bytes += static_cast<uint64_t>(hb_counts[static_cast<size_t>(r)]);
            }
            if (bcast_bytes == 0ULL) break;
            std::vector<uint8_t> bcast_hub_buf(static_cast<size_t>(bcast_bytes));
            static const uint8_t kDummyHub = 0;
            MPI_Allgatherv(
                local_hub_buf.empty() ? &kDummyHub : local_hub_buf.data(), my_hb, MPI_BYTE,
                bcast_hub_buf.data(), hb_counts.data(), hb_displs.data(), MPI_BYTE, grid.comm());
            std::vector<uint8_t>().swap(local_hub_buf);

            // Unpack broadcasted Canopy Hubs on every rank and restore ascending `basin_root` order (`stable_sort`
            // preserves exact intra-basin canonical hub priority!)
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
            std::vector<uint8_t>().swap(bcast_hub_buf);
            std::stable_sort(hubs.begin(), hubs.end(),
                             [](const DecodedHub& a, const DecodedHub& b) noexcept {
                                 return a.basin_root < b.basin_root;
                             });
            const size_t num_hubs = hubs.size();
            if (num_hubs == 0u) break;

            // Map each mega-basin index `bi` to its contiguous hub slice `[basin_hbeg[bi], basin_hend[bi])`
            // and build sorted `hub_gids` for O(log H) self-hub identification!
            std::vector<uint32_t> basin_hbeg(mega_roots.size(), 0u);
            std::vector<uint32_t> basin_hend(mega_roots.size(), 0u);
            std::vector<GlobalSeqId> sorted_hub_gids(num_hubs);
            {
                size_t hi = 0;
                for (size_t bi = 0; bi < mega_roots.size(); ++bi) {
                    while (hi < num_hubs && hubs[hi].basin_root < mega_roots[bi]) ++hi;
                    basin_hbeg[bi] = static_cast<uint32_t>(hi);
                    while (hi < num_hubs && hubs[hi].basin_root == mega_roots[bi]) ++hi;
                    basin_hend[bi] = static_cast<uint32_t>(hi);
                }
                for (size_t k = 0; k < num_hubs; ++k) sorted_hub_gids[k] = hubs[k].hub_gid;
                std::sort(sorted_hub_gids.begin(), sorted_hub_gids.end());
            }

            // Build L3-resident 15-AA spaced-6-mer (`11010111`) inverted hub index over `hubs` (`~18 MiB`)!
            uint8_t lut15[256];
            std::fill(std::begin(lut15), std::end(lut15), kInvalidResidue);
            {
                auto set15 = [&](char ch, uint8_t cls) noexcept {
                    const auto u = static_cast<unsigned char>(ch);
                    lut15[u] = cls;
                    lut15[u + ('a' - 'A')] = cls;
                };
                set15('A', 0); set15('C', 1);
                set15('D', 2); set15('E', 2);
                set15('F', 3); set15('Y', 3);
                set15('G', 4); set15('H', 5);
                set15('I', 6); set15('V', 6);
                set15('L', 7); set15('M', 7);
                set15('K', 8); set15('R', 8);
                set15('N', 9); set15('Q', 10);
                set15('P', 11); set15('S', 12);
                set15('T', 13); set15('W', 14);
            }
            auto extract_spaced6 = [](uint32_t w) noexcept -> uint32_t {
                return (w & 0xFFFu) | (((w >> 16) & 0xFu) << 12) | (((w >> 24) & 0xFFu) << 16);
            };
            auto valid_seed24 = [](uint32_t raw24) noexcept -> bool {
                const uint32_t m =
                    (1u << (raw24 & 0xFu)) | (1u << ((raw24 >> 4) & 0xFu)) |
                    (1u << ((raw24 >> 8) & 0xFu)) | (1u << ((raw24 >> 12) & 0xFu)) |
                    (1u << ((raw24 >> 16) & 0xFu)) | (1u << ((raw24 >> 20) & 0xFu));
                return __builtin_popcount(m) >= 3;
            };
            auto mix_key24 = [](uint32_t k24) noexcept -> uint32_t {
                uint32_t x = k24 ^ (k24 >> 12);
                x = (x * 0x1B873593u) & 0xFFFFFFu;
                x ^= (x >> 13);
                return x;
            };

            constexpr size_t kCanopyBuckets = 1ULL << 22;
            constexpr uint32_t kCanopyEnd = 0x00FFFFFFu;
            constexpr uint8_t kMaxBktPost = 64;
            struct CanopyHubPosting {
                uint32_t hub_idx;
                uint16_t pos16;
                uint16_t pad;
                uint32_t next_and_fp;
            };
            std::vector<uint64_t> present24(1ULL << 18, 0ULL);
            std::vector<uint32_t> head22(kCanopyBuckets, kCanopyEnd);
            std::vector<CanopyHubPosting> pool;
            {
                struct StagedSeed {
                    uint32_t mixed24;
                    uint32_t hub_idx;
                    uint16_t pos16;
                };
                std::vector<StagedSeed> staged;
                staged.reserve(num_hubs * 240u);
                std::vector<uint8_t> bkt_cnt(kCanopyBuckets, 0u);
                for (size_t hi = 0; hi < num_hubs; ++hi) {
                    const std::string_view seq = hubs[hi].view;
                    if (seq.size() < 8u) continue;
                    uint32_t rw15 = 0, run15 = 0;
                    uint32_t recent_m[4] = {0xFFFFFFFFu, 0xFFFFFFFFu, 0xFFFFFFFFu, 0xFFFFFFFFu};
                    const size_t lim = std::min<size_t>(seq.size(), 65533u + 7u);
                    for (size_t p = 0; p < lim; ++p) {
                        const uint8_t c15 = lut15[static_cast<unsigned char>(seq[p])];
                        if (c15 == kInvalidResidue) { run15 = 0; rw15 = 0; continue; }
                        rw15 = (rw15 << 4) | c15;
                        if (++run15 < 8u) continue;
                        const uint16_t sp = static_cast<uint16_t>(p - 7u);
                        const uint32_t r0 = extract_spaced6(rw15);
                        if (!valid_seed24(r0)) continue;
                        const uint32_t m24 = mix_key24(r0);
                        if (m24 == recent_m[0] || m24 == recent_m[1] ||
                            m24 == recent_m[2] || m24 == recent_m[3]) continue;
                        recent_m[sp & 3u] = m24;
                        const uint32_t b22 = m24 >> 2;
                        if (bkt_cnt[b22] < kMaxBktPost && staged.size() < (kCanopyEnd - 2u)) {
                            ++bkt_cnt[b22];
                            present24[m24 >> 6] |= (1ULL << (m24 & 63u));
                            staged.push_back(StagedSeed{m24, static_cast<uint32_t>(hi), sp});
                        }
                    }
                }
                pool.resize(staged.size());
                for (size_t idx = staged.size(); idx > 0; --idx) {
                    const auto& st = staged[idx - 1u];
                    const uint32_t b22 = st.mixed24 >> 2;
                    const uint32_t fp2 = st.mixed24 & 3u;
                    const uint32_t pidx = static_cast<uint32_t>(staged.size() - idx);
                    pool[pidx] = CanopyHubPosting{st.hub_idx, st.pos16, 0u, (fp2 << 24) | head22[b22]};
                    head22[b22] = pidx;
                }
            }

            uint64_t max_hub_len = 0;
            for (const auto& h : hubs) max_hub_len = std::max<uint64_t>(max_hub_len, h.view.size());

            // Tiled OpenMP + 32-Way AVX-512 `align_banded_batch_views_simd` over `my_mega_lids` (`100%` `-t`-invariant!)
            constexpr size_t kMegaTile = 2048;
            const size_t num_m_tiles = (my_mega_lids.size() + kMegaTile - 1u) / kMegaTile;
            const int32_t diag_tol = static_cast<int32_t>(prof.band_width);
            const uint16_t min_colinear_hits = (prof.similarity >= 0.80f) ? 2u : 1u;
            const uint64_t* present_ptr = present24.data();

            uint64_t newly_settled = 0;
            uint64_t mega_dp_local = 0;
            #pragma omp parallel num_threads(nthreads) reduction(+:newly_settled, mega_dp_local)
            {
                struct HubHitSlot {
                    int16_t d0 = 0, min0 = 0, max0 = 0;
                    uint16_t hits0 = 0, last_q0 = 0;
                    int16_t d1 = 0, min1 = 0, max1 = 0;
                    uint16_t hits1 = 0, last_q1 = 0;
                    uint8_t touched = 0;
                    uint8_t gate_ok = 0;
                };
                struct PendingDp {
                    uint16_t qi;
                    uint32_t hi;
                };
                struct QueryBest {
                    uint32_t hi = UINT32_MAX;
                    uint16_t q15 = 0;
                };

                ScratchArena tile_arena(4ULL << 20);
                ScratchArena aux_arena(256ULL << 10);
                std::vector<std::string_view> m_views;
                m_views.reserve(kMegaTile);
                std::vector<HubHitSlot> hit_slots(num_hubs);
                std::vector<uint32_t> touched_hubs;
                touched_hubs.reserve(256);
                std::vector<PendingDp> dp_items;
                std::vector<AlignPairTask> dp_tasks;
                std::vector<AlignPairResult> dp_res;
                std::vector<QueryBest> q_best(kMegaTile);

                auto consider_match = [&](QueryBest& qb, uint32_t hi, uint16_t q) noexcept {
                    const bool better =
                        (qb.hi == UINT32_MAX) ||
                        (prof.cluster_mode == ClusterMode::LongestFirst
                             ? (hi < qb.hi)
                             : (q > qb.q15 || (q == qb.q15 && hi < qb.hi)));
                    if (better) {
                        qb.hi = hi;
                        qb.q15 = q;
                    }
                };

                auto hub_passes_gates = [&](uint32_t hi,
                                            GlobalSeqId mgid,
                                            uint32_t lm,
                                            const CentroidSubtreeMeta& sm) noexcept -> bool {
                    const uint32_t lh = static_cast<uint32_t>(hubs[hi].view.size());
                    if (!pass_length_gate(lm, lh, prof.coverage, prof.cov_mode)) return false;
                    if (subtree_meta_local != nullptr && sm.weight > 1u &&
                        (!pass_length_gate(sm.min_len, lh, prof.coverage, prof.cov_mode) ||
                         !pass_length_gate(sm.max_len, lh, prof.coverage, prof.cov_mode))) {
                        return false;
                    }
                    if (prof.cluster_mode == ClusterMode::LongestFirst &&
                        !is_better_canonical_root(hubs[hi].hub_gid, lh, mgid, lm)) {
                        return false;
                    }
                    return true;
                };

                #pragma omp for schedule(dynamic, 1)
                for (size_t ti = 0; ti < num_m_tiles; ++ti) {
                    const size_t c0 = ti * kMegaTile;
                    const size_t c1 = std::min<size_t>(my_mega_lids.size(), c0 + kMegaTile);
                    const size_t n_cand = c1 - c0;

                    uint64_t tot_chars = 0;
                    for (size_t k = c0; k < c1; ++k) tot_chars += store.length(my_mega_lids[k]) + 128ULL;
                    tile_arena.reset();
                    tile_arena.ensure_capacity(static_cast<size_t>(tot_chars + 65536ULL));
                    m_views.resize(n_cand);
                    for (size_t qi = 0; qi < n_cand; ++qi) {
                        m_views[qi] = store.decode_local_into_arena(my_mega_lids[c0 + qi], tile_arena);
                    }

                    dp_items.clear();
                    dp_tasks.clear();

                    for (size_t qi = 0; qi < n_cand; ++qi) {
                        q_best[qi] = QueryBest{};
                        const uint64_t lid = my_mega_lids[c0 + qi];
                        const GlobalSeqId mgid = store.local_to_global_id(lid);
                        if (std::binary_search(sorted_hub_gids.begin(), sorted_hub_gids.end(), mgid)) {
                            out_pass_rep_local[static_cast<size_t>(lid)] = mgid;
                            settled_in_mega[static_cast<size_t>(lid)] = 1u;
                            ++newly_settled;
                            continue;
                        }

                        const GlobalSeqId broot = uf.parent_gid(lid);
                        const auto bit = std::lower_bound(mega_roots.begin(), mega_roots.end(), broot);
                        if (bit == mega_roots.end() || *bit != broot) continue;
                        const size_t b_idx = static_cast<size_t>(bit - mega_roots.begin());
                        const uint32_t hb0 = basin_hbeg[b_idx];
                        const uint32_t hb1 = basin_hend[b_idx];
                        if (hb0 >= hb1) continue;

                        const std::string_view v_m = m_views[qi];
                        const uint32_t lm = static_cast<uint32_t>(v_m.size());
                        const CentroidSubtreeMeta sm =
                            subtree_meta_local ? (*subtree_meta_local)[static_cast<size_t>(lid)] : CentroidSubtreeMeta{};

                        if (prof.similarity < 0.65f && (hb1 - hb0) <= 8u && my_mega_lids.size() <= 4096u) {
                            // Tiny twilight hub slice (`<= 8` hubs & `<= 4096` seqs): direct exact evaluation
                            bool any_pending_lf = false;
                            for (uint32_t hi = hb0; hi < hb1; ++hi) {
                                if (!hub_passes_gates(hi, mgid, lm, sm)) continue;
                                aux_arena.reset();
                                aux_arena.ensure_capacity(static_cast<size_t>(lm + max_hub_len) * 16u + 65536u);
                                const int32_t diag =
                                    align::estimate_best_diagonal(v_m, hubs[hi].view, aux_arena, prof.alphabet_lut);
                                const auto de = align::evaluate_anchor_diagonal(v_m, hubs[hi].view, diag, prof);
                                if (de.decision == align::DiagDecision::AcceptUngapped) {
                                    consider_match(q_best[qi], hi, pack_identity_q15(de.ungapped_identity));
                                    if (prof.cluster_mode == ClusterMode::LongestFirst && !any_pending_lf) break;
                                } else if (de.decision == align::DiagDecision::NeedBandedDp) {
                                    if (prof.fast_mode) {
                                        const auto fs = align::evaluate_fast_single_shift_splice(
                                            v_m, hubs[hi].view, diag, prof, aux_arena);
                                        if (fs.passed) {
                                            consider_match(q_best[qi], hi, pack_identity_q15(fs.identity));
                                            if (prof.cluster_mode == ClusterMode::LongestFirst) break;
                                        }
                                    } else {
                                        any_pending_lf = true;
                                        dp_items.push_back(PendingDp{static_cast<uint16_t>(qi), hi});
                                        dp_tasks.push_back(AlignPairTask{
                                            0u, 0u,
                                            static_cast<int16_t>(std::clamp(diag, -32767, 32767)),
                                            prof.band_width});
                                    }
                                }
                            }
                            continue;
                        }

                        if (lm < 8u) continue;
                        uint32_t rw15 = 0, run15 = 0;
                        const size_t lim = std::min<size_t>(v_m.size(), 65533u + 7u);
                        const bool stride2 = (lm > 200u);
                        for (size_t p = 0; p < lim; ++p) {
                            const uint8_t c15 = lut15[static_cast<unsigned char>(v_m[p])];
                            if (c15 == kInvalidResidue) { run15 = 0; rw15 = 0; continue; }
                            rw15 = (rw15 << 4) | c15;
                            if (++run15 < 8u) continue;
                            if (stride2 && ((p & 1u) != 0u)) continue;
                            const uint32_t m24 = mix_key24(extract_spaced6(rw15));
                            if (((present_ptr[m24 >> 6] >> (m24 & 63u)) & 1ULL) == 0ULL) continue;

                            const uint16_t q_pos = static_cast<uint16_t>(p - 7u);
                            const uint32_t b22 = m24 >> 2;
                            const uint32_t fp2 = m24 & 3u;
                            uint32_t pidx = head22[b22];
                            while (pidx != kCanopyEnd) {
                                const CanopyHubPosting hp = pool[pidx];
                                pidx = hp.next_and_fp & kCanopyEnd;
                                if ((hp.next_and_fp >> 24) != fp2) continue;
                                if (hp.hub_idx < hb0 || hp.hub_idx >= hb1) continue;

                                auto& sl = hit_slots[hp.hub_idx];
                                if (!sl.touched) {
                                    sl.touched = 1u;
                                    touched_hubs.push_back(hp.hub_idx);
                                    sl.gate_ok = hub_passes_gates(hp.hub_idx, mgid, lm, sm) ? 1u : 0u;
                                }
                                if (!sl.gate_ok) continue;

                                const int16_t d = static_cast<int16_t>(
                                    std::clamp<int32_t>(static_cast<int32_t>(q_pos) - static_cast<int32_t>(hp.pos16),
                                                        -32767, 32767));
                                if (sl.hits0 == 0) {
                                    sl.d0 = sl.min0 = sl.max0 = d;
                                    sl.hits0 = 1;
                                    sl.last_q0 = q_pos;
                                } else if (std::abs(static_cast<int32_t>(d) - static_cast<int32_t>(sl.d0)) <= diag_tol) {
                                    if (q_pos >= sl.last_q0 + 2u) {
                                        ++sl.hits0;
                                        sl.last_q0 = q_pos;
                                        if (d < sl.min0) sl.min0 = d;
                                        if (d > sl.max0) sl.max0 = d;
                                    }
                                } else if (sl.hits1 == 0) {
                                    sl.d1 = sl.min1 = sl.max1 = d;
                                    sl.hits1 = 1;
                                    sl.last_q1 = q_pos;
                                } else if (std::abs(static_cast<int32_t>(d) - static_cast<int32_t>(sl.d1)) <= diag_tol) {
                                    if (q_pos >= sl.last_q1 + 2u) {
                                        ++sl.hits1;
                                        sl.last_q1 = q_pos;
                                        if (d < sl.min1) sl.min1 = d;
                                        if (d > sl.max1) sl.max1 = d;
                                    }
                                } else if (sl.hits1 == 1) {
                                    sl.d1 = sl.min1 = sl.max1 = d;
                                    sl.last_q1 = q_pos;
                                }
                            }
                        }
                        if (touched_hubs.empty()) continue;

                        struct TopHubCand {
                            uint16_t hits;
                            uint32_t hi;
                            int16_t mid_diag;
                            uint16_t bw;
                        };
                        TopHubCand top8[8];
                        size_t n_top = 0;
                        for (uint32_t hi : touched_hubs) {
                            auto& sl = hit_slots[hi];
                            const bool use0 = (sl.hits0 >= sl.hits1);
                            const uint16_t bh = use0 ? sl.hits0 : sl.hits1;
                            if (bh >= min_colinear_hits) {
                                const int32_t mn = use0 ? sl.min0 : sl.min1;
                                const int32_t mx = use0 ? sl.max0 : sl.max1;
                                const int16_t mid_d = static_cast<int16_t>((mn + mx) / 2);
                                const uint16_t bw = std::max<uint16_t>(
                                    prof.band_width,
                                    static_cast<uint16_t>(std::min<int32_t>(64, (mx - mn) + 16)));
                                const TopHubCand tc{bh, hi, mid_d, bw};
                                size_t ins = n_top;
                                while (ins > 0 &&
                                       (tc.hits > top8[ins - 1u].hits ||
                                        (tc.hits == top8[ins - 1u].hits && tc.hi < top8[ins - 1u].hi))) {
                                    if (ins < 8u) top8[ins] = top8[ins - 1u];
                                    --ins;
                                }
                                if (ins < 8u) {
                                    top8[ins] = tc;
                                    if (n_top < 8u) ++n_top;
                                }
                            }
                            sl = HubHitSlot{};
                        }
                        touched_hubs.clear();

                        for (size_t k = 0; k < n_top; ++k) {
                            const auto& tc = top8[k];
                            const auto de = align::evaluate_anchor_diagonal(v_m, hubs[tc.hi].view, tc.mid_diag, prof);
                            if (de.decision == align::DiagDecision::AcceptUngapped) {
                                consider_match(q_best[qi], tc.hi, pack_identity_q15(de.ungapped_identity));
                            } else if (de.decision == align::DiagDecision::NeedBandedDp || tc.hits >= 4u) {
                                if (prof.fast_mode) {
                                    aux_arena.reset();
                                    aux_arena.ensure_capacity(static_cast<size_t>(lm + max_hub_len) * 16u + 65536u);
                                    const auto fs = align::evaluate_fast_single_shift_splice(
                                        v_m, hubs[tc.hi].view, tc.mid_diag, prof, aux_arena);
                                    if (fs.passed) {
                                        consider_match(q_best[qi], tc.hi, pack_identity_q15(fs.identity));
                                    }
                                } else {
                                    dp_items.push_back(PendingDp{static_cast<uint16_t>(qi), tc.hi});
                                    dp_tasks.push_back(AlignPairTask{0u, 0u, tc.mid_diag, tc.bw});
                                }
                            }
                        }
                    }

                    if (!dp_tasks.empty()) {
                        const size_t n_dp = dp_tasks.size();
                        dp_res.resize(n_dp);
                        align::align_banded_batch_views_simd(
                            dp_tasks.data(), dp_res.data(), n_dp,
                            [&](size_t di) noexcept {
                                const auto& it = dp_items[di];
                                return std::pair<std::string_view, std::string_view>{
                                    m_views[it.qi], hubs[it.hi].view};
                            },
                            prof.similarity, prof.coverage, prof.cov_mode, FailSpanMode::None, 1);
                        mega_dp_local += n_dp;
                        for (size_t di = 0; di < n_dp; ++di) {
                            if (dp_res[di].passed) {
                                consider_match(
                                    q_best[dp_items[di].qi], dp_items[di].hi, pack_identity_q15(dp_res[di].identity));
                            }
                        }
                    }

                    for (size_t qi = 0; qi < n_cand; ++qi) {
                        if (q_best[qi].hi != UINT32_MAX) {
                            const uint64_t lid = my_mega_lids[c0 + qi];
                            out_pass_rep_local[static_cast<size_t>(lid)] = hubs[q_best[qi].hi].hub_gid;
                            settled_in_mega[static_cast<size_t>(lid)] = 1u;
                            ++newly_settled;
                        }
                    }
                }
            }
            io_stats.greedy_banded_dp_calls += grid.allreduce_sum_u64(mega_dp_local);
            const uint64_t glob_settled = grid.allreduce_sum_u64(newly_settled);
            if (opts.base.verbose && grid.rank() == 0 && global_active_n >= 5000000ULL) {
                const double mw_sec =
                    std::chrono::duration<double>(std::chrono::steady_clock::now() - t_mw0).count();
                std::cerr << "  [MPI MegaCanopy Wave " << (wave + 1) << "/" << kMaxMegaWaves << "] hubs=" << num_hubs
                          << ", settled=" << glob_settled << "/" << glob_rem_mega
                          << ", time=" << std::fixed << std::setprecision(2) << mw_sec << " s\n"
                          << std::flush;
            }

            if (glob_settled * 25ULL < glob_rem_mega) {
                break;  // Residual is sparse/non-hub; graduate remaining items cleanly to Normal Basin LPT!
            }
        }
    }

    // ---- Regime 2: Normal Basin LPT Bin-Packing (`>= 512`) & Hash Routing (`< 512`) ----
    // Recompute remaining unsettled basin sizes on `shard_of(root_gid)` in parallel (0 reallocations!)
    local_bcounts.clear();
    {
        const size_t n_act = active_local_ids.size();
        std::vector<size_t> th_cnt(static_cast<size_t>(nthreads) + 1u, 0u);
        #pragma omp parallel num_threads(nthreads)
        {
            const int tid = omp_get_thread_num();
            const size_t beg = (n_act * static_cast<size_t>(tid)) / static_cast<size_t>(nthreads);
            const size_t end = (n_act * static_cast<size_t>(tid + 1)) / static_cast<size_t>(nthreads);
            size_t c = 0;
            for (size_t i = beg; i < end; ++i) {
                if (!settled_in_mega[static_cast<size_t>(active_local_ids[i])]) ++c;
            }
            th_cnt[static_cast<size_t>(tid + 1)] = c;
        }
        for (int t = 0; t < nthreads; ++t) {
            th_cnt[static_cast<size_t>(t + 1)] += th_cnt[static_cast<size_t>(t)];
        }
        local_bcounts.resize(th_cnt[static_cast<size_t>(nthreads)]);
        #pragma omp parallel num_threads(nthreads)
        {
            const int tid = omp_get_thread_num();
            const size_t beg = (n_act * static_cast<size_t>(tid)) / static_cast<size_t>(nthreads);
            const size_t end = (n_act * static_cast<size_t>(tid + 1)) / static_cast<size_t>(nthreads);
            size_t wr = th_cnt[static_cast<size_t>(tid)];
            for (size_t i = beg; i < end; ++i) {
                const uint64_t lid = active_local_ids[i];
                if (!settled_in_mega[static_cast<size_t>(lid)]) {
                    local_bcounts[wr++] = BasinCountMsg{uf.parent_gid(lid), 1ULL};
                }
            }
        }
    }
    if (local_bcounts.size() >= 16384u) {
        ips2ra::parallel::sort(
            local_bcounts.begin(), local_bcounts.end(),
            [](const BasinCountMsg& a) noexcept { return a.root_gid; }, nthreads);
    } else {
        std::sort(local_bcounts.begin(), local_bcounts.end(),
                  [](const BasinCountMsg& a, const BasinCountMsg& b) noexcept {
                      return a.root_gid < b.root_gid;
                  });
    }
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
    if (rem_owned.size() >= 16384u) {
        ips2ra::parallel::sort(
            rem_owned.begin(), rem_owned.end(),
            [](const BasinCountMsg& a) noexcept { return a.root_gid; }, nthreads);
    } else {
        std::sort(rem_owned.begin(), rem_owned.end(),
                  [](const BasinCountMsg& a, const BasinCountMsg& b) noexcept { return a.root_gid < b.root_gid; });
    }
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

    // Bound per-wave 5-bit shipping buffer at <= 4 GiB/rank (`fc_waves` power of 2, `1` on <= 50M!)
    uint64_t loc_ns_rem_seqs = 0;
    for (const auto& b : rem_owned) {
        if (b.count >= 2ULL) loc_ns_rem_seqs += b.count;
    }
    const uint64_t glob_ns_rem_seqs = grid.allreduce_sum_u64(loc_ns_rem_seqs);
    const uint64_t est_ship_per_rank =
        (glob_ns_rem_seqs * 280ULL) / static_cast<uint64_t>(std::max(1, grid.size()));
    constexpr uint64_t kMaxFcWaveBytes = 4ULL << 30;
    uint32_t fc_waves = 1u;
    while (fc_waves < 64u && (est_ship_per_rank / fc_waves) > kMaxFcWaveBytes) {
        fc_waves <<= 1u;
    }
    const uint32_t fc_wave_mask = fc_waves - 1u;
    auto basin_fc_wave = [fc_wave_mask](GlobalSeqId rg) noexcept -> uint32_t {
        return static_cast<uint32_t>((mix_seq_id64(rg) >> 17) & fc_wave_mask);
    };

    // LPT schedule basins with `count >= 512` across all `P` ranks per wave via Rank 0 min-heaps;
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
            using MinHeap = std::priority_queue<LoadRank, std::vector<LoadRank>, std::greater<LoadRank>>;
            std::vector<MinHeap> pqs(fc_waves);
            for (uint32_t w = 0; w < fc_waves; ++w) {
                for (int r = 0; r < grid.size(); ++r) pqs[w].emplace(0.0, static_cast<uint32_t>(r));
            }

            r0_assigned.resize(r0_large.size());
            for (size_t i = 0; i < r0_large.size(); ++i) {
                auto& pq = pqs[basin_fc_wave(r0_large[i].root_gid)];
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
    #pragma omp parallel for schedule(static) num_threads(nthreads) if(local_bcounts.size() >= 16384u)
    for (size_t i = 0; i < local_bcounts.size(); ++i) {
        rreqs[i] = RootRouteReq{local_bcounts[i].root_gid, static_cast<uint32_t>(grid.rank()), 0u};
    }
    std::vector<RootRouteReq> in_rreqs;
    grid.route_2d_pods(
        rreqs.data(), rreqs.size(),
        [](const RootRouteReq& q) noexcept { return static_cast<int>(shard_of(q.root_gid)); },
        in_rreqs, nthreads);
    std::vector<RootRouteReq>().swap(rreqs);

    std::vector<RootRouteResp> out_rresps(in_rreqs.size());
    const uint64_t world_p = static_cast<uint64_t>(grid.size());
    #pragma omp parallel for schedule(static) num_threads(nthreads) if(in_rreqs.size() >= 16384u)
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
    std::vector<RootRouteReq>().swap(in_rreqs);

    std::vector<RootRouteResp> recv_rresps;
    grid.route_2d_pods(
        out_rresps.data(), out_rresps.size(),
        [](const RootRouteResp& r) noexcept { return static_cast<int>(r.dst_rank); },
        recv_rresps, nthreads);
    std::vector<RootRouteResp>().swap(out_rresps);
    if (recv_rresps.size() >= 16384u) {
        ips2ra::parallel::sort(
            recv_rresps.begin(), recv_rresps.end(),
            [](const RootRouteResp& a) noexcept { return a.root_gid; }, nthreads);
    } else {
        std::sort(recv_rresps.begin(), recv_rresps.end(),
                  [](const RootRouteResp& a, const RootRouteResp& b) noexcept { return a.root_gid < b.root_gid; });
    }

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

    std::vector<BasinCountMsg>().swap(local_bcounts);
    std::vector<BasinCountMsg>().swap(rem_owned);

    // Pre-bucket unsettled non-singleton members AND inherited seed edges into `fc_waves` ONCE in parallel!
    // Eliminates `16 * (2 * N_local + |E_inh|)` (`> 14B` on 707M!) repeated cache-missing binary searches
    // and frees `recv_rresps`, `settled_in_mega`, and `inherited_edges` BEFORE Wave 0 starts!
    #pragma pack(push, 1)
    struct WaveShipItem {
        uint64_t lid;
        uint32_t wrk;
    };
    #pragma pack(pop)
    std::vector<std::vector<WaveShipItem>> wave_ship_items(fc_waves);
    std::vector<std::vector<ShippedSeedEdge>> wave_seed_edges(fc_waves);
    {
        std::vector<uint32_t> lid_worker(local_n, UINT32_MAX);
        std::vector<std::vector<std::vector<WaveShipItem>>> th_ws(
            static_cast<size_t>(nthreads), std::vector<std::vector<WaveShipItem>>(fc_waves));
        #pragma omp parallel num_threads(nthreads)
        {
            const int tid = omp_get_thread_num();
            auto& my_ws = th_ws[static_cast<size_t>(tid)];
            #pragma omp for schedule(static)
            for (size_t i = 0; i < active_local_ids.size(); ++i) {
                const uint64_t lid = active_local_ids[i];
                if (settled_in_mega[static_cast<size_t>(lid)]) continue;
                const GlobalSeqId broot = uf.parent_gid(lid);
                uint32_t wrk = 0;
                if (!lookup_basin_worker(broot, wrk)) continue;  // Singleton -> 0 network bytes!
                lid_worker[static_cast<size_t>(lid)] = wrk;
                const uint32_t fw = (fc_waves > 1u) ? basin_fc_wave(broot) : 0u;
                my_ws[fw].push_back(WaveShipItem{lid, wrk});
            }
        }
        std::vector<RootRouteResp>().swap(recv_rresps);
        std::vector<uint8_t>().swap(settled_in_mega);

        for (uint32_t fw = 0; fw < fc_waves; ++fw) {
            size_t tot = 0;
            for (int t = 0; t < nthreads; ++t) tot += th_ws[static_cast<size_t>(t)][fw].size();
            wave_ship_items[fw].resize(tot);
            size_t off = 0;
            for (int t = 0; t < nthreads; ++t) {
                auto& src = th_ws[static_cast<size_t>(t)][fw];
                if (!src.empty()) {
                    std::memcpy(wave_ship_items[fw].data() + off, src.data(), src.size() * sizeof(WaveShipItem));
                    off += src.size();
                }
                std::vector<WaveShipItem>().swap(src);
            }
        }
        std::vector<std::vector<std::vector<WaveShipItem>>>().swap(th_ws);

        if (!inherited_edges.empty()) {
            std::vector<std::vector<std::vector<ShippedSeedEdge>>> th_we(
                static_cast<size_t>(nthreads), std::vector<std::vector<ShippedSeedEdge>>(fc_waves));
            #pragma omp parallel num_threads(nthreads)
            {
                const int tid = omp_get_thread_num();
                auto& my_we = th_we[static_cast<size_t>(tid)];
                #pragma omp for schedule(static)
                for (size_t i = 0; i < inherited_edges.size(); ++i) {
                    const auto& ve = inherited_edges[i];
                    const GlobalSeqId local_end = (shard_of(ve.u) == my_shard) ? ve.u : ve.v;
                    if (shard_of(local_end) != my_shard) continue;
                    const uint64_t lid = local_of(local_end);
                    const uint32_t wrk = lid_worker[static_cast<size_t>(lid)];
                    if (wrk == UINT32_MAX) continue;
                    const GlobalSeqId broot = uf.parent_gid(lid);
                    const uint32_t fw = (fc_waves > 1u) ? basin_fc_wave(broot) : 0u;
                    my_we[fw].push_back(ShippedSeedEdge{broot, ve.u, ve.v, ve.id_q15, 0u, wrk});
                }
            }
            std::vector<VerifiedEdge64>().swap(inherited_edges);
            for (uint32_t fw = 0; fw < fc_waves; ++fw) {
                size_t tot = 0;
                for (int t = 0; t < nthreads; ++t) tot += th_we[static_cast<size_t>(t)][fw].size();
                wave_seed_edges[fw].resize(tot);
                size_t off = 0;
                for (int t = 0; t < nthreads; ++t) {
                    auto& src = th_we[static_cast<size_t>(t)][fw];
                    if (!src.empty()) {
                        std::memcpy(wave_seed_edges[fw].data() + off, src.data(), src.size() * sizeof(ShippedSeedEdge));
                        off += src.size();
                    }
                    std::vector<ShippedSeedEdge>().swap(src);
                }
            }
        }
    }

    uint64_t greedy_dp_local = 0;
    double max_single_b_sec = 0.0;

    // Execute Normal-Basin FinalCluster in `fc_waves` memory-bounded waves (`<= 4 GiB/rank` per wave!)
    for (uint32_t fw = 0; fw < fc_waves; ++fw) {
        const auto t_fw0 = std::chrono::steady_clock::now();

        // Pack pre-bucketed `wave_ship_items[fw]` 5-bit sequences + CentroidSubtreeMeta in parallel across `nthreads`!
        const auto& witems = wave_ship_items[fw];
        const size_t n_wi = witems.size();
        const size_t n_dest = static_cast<size_t>(grid.size());
        std::vector<uint64_t> ship_counts(n_dest, 0ULL);
        std::vector<uint8_t> ship_buf;
        if (n_wi > 0) {
            std::vector<uint64_t> th_bytes(static_cast<size_t>(nthreads) * n_dest, 0ULL);
            #pragma omp parallel num_threads(nthreads)
            {
                const int tid = omp_get_thread_num();
                uint64_t* my_b = th_bytes.data() + static_cast<size_t>(tid) * n_dest;
                const size_t beg = (n_wi * static_cast<size_t>(tid)) / static_cast<size_t>(nthreads);
                const size_t end = (n_wi * static_cast<size_t>(tid + 1)) / static_cast<size_t>(nthreads);
                for (size_t k = beg; k < end; ++k) {
                    my_b[witems[k].wrk] +=
                        sizeof(ShippedMemberHdr) + DistSeqStore::packed_byte_length(store.length(witems[k].lid));
                }
            }
            for (size_t d = 0; d < n_dest; ++d) {
                uint64_t s = 0;
                for (int t = 0; t < nthreads; ++t) s += th_bytes[static_cast<size_t>(t) * n_dest + d];
                ship_counts[d] = s;
            }
            std::vector<uint64_t> ship_off(n_dest + 1u, 0ULL);
            for (size_t d = 0; d < n_dest; ++d) ship_off[d + 1u] = ship_off[d] + ship_counts[d];

            std::vector<uint64_t> th_wr(static_cast<size_t>(nthreads) * n_dest, 0ULL);
            for (size_t d = 0; d < n_dest; ++d) {
                uint64_t cur = ship_off[d];
                for (int t = 0; t < nthreads; ++t) {
                    const uint64_t cnt = th_bytes[static_cast<size_t>(t) * n_dest + d];
                    th_wr[static_cast<size_t>(t) * n_dest + d] = cur;
                    cur += cnt;
                }
            }

            ship_buf.resize(static_cast<size_t>(ship_off[n_dest]));
            #pragma omp parallel num_threads(nthreads)
            {
                const int tid = omp_get_thread_num();
                uint64_t* wr = th_wr.data() + static_cast<size_t>(tid) * n_dest;
                const size_t beg = (n_wi * static_cast<size_t>(tid)) / static_cast<size_t>(nthreads);
                const size_t end = (n_wi * static_cast<size_t>(tid + 1)) / static_cast<size_t>(nthreads);
                for (size_t k = beg; k < end; ++k) {
                    const uint64_t lid = witems[k].lid;
                    const uint32_t wrk = witems[k].wrk;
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
                    uint64_t& pos = wr[wrk];
                    std::memcpy(ship_buf.data() + pos, &hdr, sizeof(hdr));
                    pos += sizeof(hdr);
                    if (pb > 0) {
                        std::memcpy(ship_buf.data() + pos, ptr, pb);
                        pos += pb;
                    }
                }
            }
        }
        std::vector<WaveShipItem>().swap(wave_ship_items[fw]);

        std::vector<uint8_t> worker_recv_members;
        grid.route_2d_variable_bytes(ship_counts, ship_buf.data(), worker_recv_members, nthreads);
        std::vector<uint8_t>().swap(ship_buf);

        std::vector<ShippedSeedEdge> worker_seed_edges;
        grid.route_2d_pods(
            wave_seed_edges[fw].data(), wave_seed_edges[fw].size(),
            [](const ShippedSeedEdge& se) noexcept { return static_cast<int>(se.dst_worker); },
            worker_seed_edges, nthreads);
        std::vector<ShippedSeedEdge>().swap(wave_seed_edges[fw]);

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
        if (w_mems.size() >= 16384u) {
            ips2ra::parallel::sort(
                w_mems.begin(), w_mems.end(),
                [](const RecvMemRef& m) noexcept { return m.hdr.basin_root; }, nthreads);
        } else {
            std::sort(w_mems.begin(), w_mems.end(), [](const RecvMemRef& a, const RecvMemRef& b) noexcept {
                return a.hdr.basin_root < b.hdr.basin_root;
            });
        }

        if (worker_seed_edges.size() >= 16384u) {
            ips2ra::parallel::sort(
                worker_seed_edges.begin(), worker_seed_edges.end(),
                [](const ShippedSeedEdge& e) noexcept { return e.basin_root; }, nthreads);
        } else {
            std::sort(worker_seed_edges.begin(), worker_seed_edges.end(),
                      [](const ShippedSeedEdge& a, const ShippedSeedEdge& b) noexcept {
                          return a.basin_root < b.basin_root;
                      });
        }

        struct WorkerBasinSpan {
            GlobalSeqId root;
            size_t mem_beg;
            size_t mem_end;
            size_t edge_beg;
            size_t edge_end;
        };
        std::vector<WorkerBasinSpan> w_basins;
        w_basins.reserve(w_mems.size() / 2u + 8u);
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

        // Parallel intra-basin canonical member sort + seed-edge deduplication across all `w_basins`!
        #pragma omp parallel for schedule(dynamic, 64) num_threads(nthreads)
        for (size_t bi = 0; bi < w_basins.size(); ++bi) {
            auto& wb = w_basins[bi];
            std::sort(w_mems.begin() + static_cast<ptrdiff_t>(wb.mem_beg),
                      w_mems.begin() + static_cast<ptrdiff_t>(wb.mem_end),
                      [](const RecvMemRef& a, const RecvMemRef& b) noexcept {
                          return is_better_canonical_root(
                              a.hdr.member_gid, a.hdr.residue_len, b.hdr.member_gid, b.hdr.residue_len);
                      });
            if (wb.edge_end - wb.edge_beg >= 2u) {
                auto eb_it = worker_seed_edges.begin() + static_cast<ptrdiff_t>(wb.edge_beg);
                auto ee_it = worker_seed_edges.begin() + static_cast<ptrdiff_t>(wb.edge_end);
                std::sort(eb_it, ee_it, [](const ShippedSeedEdge& a, const ShippedSeedEdge& b) noexcept {
                    if (a.u != b.u) return a.u < b.u;
                    if (a.v != b.v) return a.v < b.v;
                    return a.id_q15 > b.id_q15;
                });
                auto uniq_end = std::unique(
                    eb_it, ee_it, [](const ShippedSeedEdge& a, const ShippedSeedEdge& b) noexcept {
                        return a.u == b.u && a.v == b.v;
                    });
                wb.edge_end = wb.edge_beg + static_cast<size_t>(uniq_end - eb_it);
            }
        }

        // Sort basins descending by member count so giant basins run first with collaborative OpenMP threads,
        // followed by Cross-Basin AVX-512 Wave batching across medium/small basins!
        std::sort(w_basins.begin(), w_basins.end(),
                  [](const WorkerBasinSpan& a, const WorkerBasinSpan& b) noexcept {
                      const size_t sa = a.mem_end - a.mem_beg;
                      const size_t sb = b.mem_end - b.mem_beg;
                      return (sa != sb) ? (sa > sb) : (a.root < b.root);
                  });

        std::vector<RepAssignMsg> worker_assign_out;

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

    const bool use_graph_sc_all =
        (prof.cluster_mode == ClusterMode::SetCover &&
         prof.cov_mode != CoverageMode::TargetShort &&
         opts.base.enable_dynamic_graph_set_cover);
    const size_t giant_cutoff =
        use_graph_sc_all
            ? (prof.fast_mode ? 256u : LocalGreedyClusterer64::kParallelBasinThreshold)
            : LocalGreedyClusterer64::kParallelBasinThreshold;

    size_t giant_end = 0;
    while (giant_end < w_basins.size() &&
           (w_basins[giant_end].mem_end - w_basins[giant_end].mem_beg) >= giant_cutoff) {
        ++giant_end;
    }

    size_t micro_beg = giant_end;
    const bool batch_micro_sc =
        (prof.cluster_mode == ClusterMode::SetCover &&
         prof.cov_mode != CoverageMode::TargetShort);
    if (batch_micro_sc) {
        while (micro_beg < w_basins.size() &&
               (w_basins[micro_beg].mem_end - w_basins[micro_beg].mem_beg) >
                   LocalGreedyClusterer64::kMicroGroupThreshold) {
            ++micro_beg;
        }
    } else {
        micro_beg = w_basins.size();
    }

    // Collaborative multi-threaded execution for giant basins (`>= 16,384`, matching single-node Tier 1)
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

    // Cross-Basin 32-Way AVX-512 Wave Engine across medium/large basins (`17 .. 16,383`) in SetCover mode,
    // or embarrassingly parallel OpenMP loop in LongestFirst / TargetShort mode!
    if (giant_end < micro_beg) {
        const bool use_graph_sc_med = use_graph_sc_all;

        if (use_graph_sc_med) {
            constexpr size_t kMaxMedWave = 2048;
            constexpr uint64_t kTargetWaveSeqs = 327680ULL;
            constexpr uint64_t kHardMaxWaveSeqs = 524288ULL;
            const size_t min_wave_basins = std::max<size_t>(64u, static_cast<size_t>(nthreads) * 2u);
            const size_t min_hard_basins = std::max<size_t>(16u, static_cast<size_t>(nthreads));

            std::vector<GreedyClusterWorkspace64> th_ws(static_cast<size_t>(nthreads));
            std::vector<BasinGraphState64> states(std::min<size_t>(512u, micro_beg - giant_end));
            std::vector<std::vector<AlignPairTask64>> th_tasks(static_cast<size_t>(nthreads));
            std::vector<std::vector<BasinGraphPendingRef>> th_refs(static_cast<size_t>(nthreads));
            std::vector<std::vector<RepAssignMsg>> th_assign(static_cast<size_t>(nthreads));
            std::vector<GlobalSeqId> wave_meta_ids;
            std::vector<CentroidSubtreeMeta> wave_meta_vals;

            for (size_t w0 = giant_end; w0 < micro_beg;) {
                size_t w1 = w0;
                uint64_t wave_seqs = 0;
                bool any_weighted = false;
                while (w1 < micro_beg && (w1 - w0) < kMaxMedWave) {
                    const uint64_t b_cnt = w_basins[w1].mem_end - w_basins[w1].mem_beg;
                    const uint64_t next_s = wave_seqs + b_cnt;
                    const size_t cur_n = w1 - w0;
                    if (cur_n >= min_wave_basins && next_s > kTargetWaveSeqs) break;
                    if (cur_n >= min_hard_basins && next_s > kHardMaxWaveSeqs) break;
                    wave_seqs = next_s;
                    if (!any_weighted) {
                        for (size_t m = w_basins[w1].mem_beg; m < w_basins[w1].mem_end; ++m) {
                            if (w_mems[m].hdr.sub_meta.weight > 1u) {
                                any_weighted = true;
                                break;
                            }
                        }
                    }
                    ++w1;
                }
                const size_t wn = w1 - w0;
                if (states.size() < wn) states.resize(wn);

                const CentroidSubtreeMeta* sm_ptr = nullptr;
                const GlobalSeqId* sm_ids_ptr = nullptr;
                size_t sm_cnt = 0;
                if (any_weighted) {
                    std::vector<std::pair<GlobalSeqId, CentroidSubtreeMeta>> tmp_m;
                    tmp_m.reserve(static_cast<size_t>(wave_seqs));
                    for (size_t bi = w0; bi < w1; ++bi) {
                        for (size_t m = w_basins[bi].mem_beg; m < w_basins[bi].mem_end; ++m) {
                            tmp_m.emplace_back(w_mems[m].hdr.member_gid, w_mems[m].hdr.sub_meta);
                        }
                    }
                    if (tmp_m.size() >= 16384u) {
                        ips2ra::parallel::sort(
                            tmp_m.begin(), tmp_m.end(),
                            [](const auto& p) noexcept { return p.first; }, nthreads);
                    } else {
                        std::sort(tmp_m.begin(), tmp_m.end(),
                                  [](const auto& a, const auto& b) noexcept { return a.first < b.first; });
                    }
                    wave_meta_ids.resize(tmp_m.size());
                    wave_meta_vals.resize(tmp_m.size());
                    #pragma omp parallel for schedule(static) num_threads(nthreads)
                    for (size_t i = 0; i < tmp_m.size(); ++i) {
                        wave_meta_ids[i] = tmp_m[i].first;
                        wave_meta_vals[i] = tmp_m[i].second;
                    }
                    sm_ptr = wave_meta_vals.data();
                    sm_ids_ptr = wave_meta_ids.data();
                    sm_cnt = tmp_m.size();
                }

                LocalGreedyClusterer64 wave_cl(
                    prof, sm_ptr, opts.base.enable_hub_tier_index, sm_ids_ptr, sm_cnt);
                for (auto& v : th_tasks) v.clear();
                for (auto& v : th_refs) v.clear();
                std::vector<double> basin_sec(wn, 0.0);

                // Step A: Parallel graph preparation + 1-center fast star + SIMD ungapped accept
                #pragma omp parallel num_threads(nthreads)
                {
                    const size_t tid = static_cast<size_t>(omp_get_thread_num());
                    ScratchArena b_arena(512ULL << 10);
                    std::vector<GlobalSeqId> ids_buf;
                    std::vector<std::string_view> views_buf;
                    std::vector<VerifiedEdge64> sedges_buf;

                    #pragma omp for schedule(dynamic, 1)
                    for (size_t wi = 0; wi < wn; ++wi) {
                        const auto tb0 = std::chrono::steady_clock::now();
                        const auto& wb = w_basins[w0 + wi];
                        const size_t cnt = wb.mem_end - wb.mem_beg;
                        b_arena.reset();
                        uint64_t tot_chars = 0;
                        for (size_t k = wb.mem_beg; k < wb.mem_end; ++k) {
                            tot_chars += w_mems[k].hdr.residue_len + 128ULL;
                        }
                        b_arena.ensure_capacity(static_cast<size_t>(tot_chars + 65536ULL));
                        ids_buf.resize(cnt);
                        views_buf.resize(cnt);
                        for (size_t k = 0; k < cnt; ++k) {
                            const auto& mr = w_mems[wb.mem_beg + k];
                            ids_buf[k] = mr.hdr.member_gid;
                            views_buf[k] = DistSeqStore::unpack_into_arena(
                                worker_recv_members.data() + mr.packed_off, mr.hdr.residue_len, b_arena);
                        }
                        sedges_buf.clear();
                        for (size_t e = wb.edge_beg; e < wb.edge_end; ++e) {
                            sedges_buf.push_back(VerifiedEdge64{
                                worker_seed_edges[e].u, worker_seed_edges[e].v,
                                worker_seed_edges[e].id_q15, 0u});
                        }

                        wave_cl.prepare_predecoded_basin_graph(
                            ids_buf.data(), views_buf.data(), cnt,
                            sedges_buf.empty() ? nullptr : sedges_buf.data(), sedges_buf.size(),
                            static_cast<uint32_t>(wi), 1u, /*neg_cache=*/nullptr,
                            th_ws[tid], states[wi], th_tasks[tid], th_refs[tid]);
                        basin_sec[wi] =
                            std::chrono::duration<double>(std::chrono::steady_clock::now() - tb0).count();
                    }
                }

                // Step B: Unified Cross-Basin 32-way AVX-512 SIMD Banded SW across all `wn` medium basins!
                size_t wave_dp = 0;
                for (const auto& v : th_tasks) wave_dp += v.size();
                if (wave_dp > 0) {
                    std::vector<AlignPairTask64> wave_tasks;
                    std::vector<BasinGraphPendingRef> wave_refs;
                    wave_tasks.reserve(wave_dp);
                    wave_refs.reserve(wave_dp);
                    for (size_t t = 0; t < static_cast<size_t>(nthreads); ++t) {
                        wave_tasks.insert(wave_tasks.end(), th_tasks[t].begin(), th_tasks[t].end());
                        wave_refs.insert(wave_refs.end(), th_refs[t].begin(), th_refs[t].end());
                    }
                    greedy_dp_local += wave_dp;

                    std::vector<AlignPairResult> wave_res(wave_dp);
                    align::align_banded_batch_views_simd(
                        wave_tasks.data(), wave_res.data(), wave_dp,
                        [&](size_t k) noexcept {
                            const auto& rf = wave_refs[k];
                            const auto& st_b = states[rf.basin_wave_idx];
                            return std::pair<std::string_view, std::string_view>{
                                st_b.views[rf.u_slot], st_b.views[rf.v_slot]};
                        },
                        prof.similarity, prof.coverage, prof.cov_mode, FailSpanMode::None, nthreads);
                    for (size_t k = 0; k < wave_dp; ++k) {
                        if (wave_res[k].passed) {
                            const auto& rf = wave_refs[k];
                            states[rf.basin_wave_idx].slot_edges.push_back(VerifiedEdge{
                                rf.u_slot, rf.v_slot, pack_identity_q15(wave_res[k].identity), 0});
                        }
                    }
                }

                // Step C1: Parallel initial O(|V|+|E|) Dynamic Set-Cover + collect cross-basin residual tasks
                for (auto& v : th_tasks) v.clear();
                for (auto& v : th_refs) v.clear();
                #pragma omp parallel num_threads(nthreads) reduction(+:greedy_dp_local)
                {
                    const size_t tid = static_cast<size_t>(omp_get_thread_num());
                    auto& loc_out = th_assign[tid];
                    std::vector<std::pair<GlobalSeqId, GlobalSeqId>> assign_buf;

                    #pragma omp for schedule(dynamic, 1)
                    for (size_t wi = 0; wi < wn; ++wi) {
                        const auto tb0 = std::chrono::steady_clock::now();
                        assign_buf.clear();
                        const auto gst = wave_cl.begin_basin_set_cover_collect_residual(
                            static_cast<uint32_t>(wi), 1u, th_ws[tid], states[wi],
                            th_tasks[tid], th_refs[tid], assign_buf);
                        greedy_dp_local += gst.banded_alignments;
                        if (!states[wi].needs_residual_pass) {
                            for (const auto& [m, r] : assign_buf) {
                                loc_out.push_back(RepAssignMsg{m, r});
                            }
                        }
                        basin_sec[wi] +=
                            std::chrono::duration<double>(std::chrono::steady_clock::now() - tb0).count();
                    }
                }

                // Step C2 & C3: Unified AVX-512 Residual Consolidation Batch + parallel second-pass Set-Cover
                size_t res_dp = 0;
                for (const auto& v : th_tasks) res_dp += v.size();
                if (res_dp > 0) {
                    std::vector<AlignPairTask64> res_tasks;
                    std::vector<BasinGraphPendingRef> res_refs;
                    res_tasks.reserve(res_dp);
                    res_refs.reserve(res_dp);
                    for (size_t t = 0; t < static_cast<size_t>(nthreads); ++t) {
                        res_tasks.insert(res_tasks.end(), th_tasks[t].begin(), th_tasks[t].end());
                        res_refs.insert(res_refs.end(), th_refs[t].begin(), th_refs[t].end());
                    }
                    greedy_dp_local += res_dp;

                    std::vector<AlignPairResult> res_out(res_dp);
                    align::align_banded_batch_views_simd(
                        res_tasks.data(), res_out.data(), res_dp,
                        [&](size_t k) noexcept {
                            const auto& rf = res_refs[k];
                            const auto& st_b = states[rf.basin_wave_idx];
                            return std::pair<std::string_view, std::string_view>{
                                st_b.views[rf.u_slot], st_b.views[rf.v_slot]};
                        },
                        prof.similarity, prof.coverage, prof.cov_mode, FailSpanMode::None, nthreads);
                    for (size_t k = 0; k < res_dp; ++k) {
                        if (res_out[k].passed) {
                            const auto& rf = res_refs[k];
                            states[rf.basin_wave_idx].slot_edges.push_back(VerifiedEdge{
                                rf.u_slot, rf.v_slot, pack_identity_q15(res_out[k].identity), 0});
                        }
                    }

                    std::vector<uint32_t> pending_wi;
                    for (size_t wi = 0; wi < wn; ++wi) {
                        if (states[wi].needs_residual_pass) pending_wi.push_back(static_cast<uint32_t>(wi));
                    }
                    #pragma omp parallel num_threads(nthreads)
                    {
                        const size_t tid = static_cast<size_t>(omp_get_thread_num());
                        auto& loc_out = th_assign[tid];
                        std::vector<std::pair<GlobalSeqId, GlobalSeqId>> assign_buf;
                        #pragma omp for schedule(dynamic, 1)
                        for (size_t pi = 0; pi < pending_wi.size(); ++pi) {
                            const uint32_t wi = pending_wi[pi];
                            const auto tb0 = std::chrono::steady_clock::now();
                            assign_buf.clear();
                            wave_cl.complete_basin_set_cover_after_residual(1u, states[wi], assign_buf);
                            for (const auto& [m, r] : assign_buf) {
                                loc_out.push_back(RepAssignMsg{m, r});
                            }
                            basin_sec[wi] +=
                                std::chrono::duration<double>(std::chrono::steady_clock::now() - tb0).count();
                        }
                    }
                } else {
                    // Edge case: if `needs_residual_pass` was set with 0 residual tasks
                    for (size_t wi = 0; wi < wn; ++wi) {
                        if (states[wi].needs_residual_pass) {
                            std::vector<std::pair<GlobalSeqId, GlobalSeqId>> assign_buf;
                            wave_cl.complete_basin_set_cover_after_residual(1u, states[wi], assign_buf);
                            for (const auto& [m, r] : assign_buf) {
                                th_assign[0].push_back(RepAssignMsg{m, r});
                            }
                        }
                    }
                }

                for (size_t wi = 0; wi < wn; ++wi) {
                    if (basin_sec[wi] > max_single_b_sec) max_single_b_sec = basin_sec[wi];
                }
                w0 = w1;
            }
            for (auto& v : th_assign) {
                worker_assign_out.insert(worker_assign_out.end(), v.begin(), v.end());
            }
        } else {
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
        std::vector<RepAssignMsg>().swap(worker_assign_out);

        #pragma omp parallel for schedule(static) num_threads(nthreads) if(recv_assign.size() >= 16384u)
        for (size_t i = 0; i < recv_assign.size(); ++i) {
            const auto& a = recv_assign[i];
            const size_t lid = static_cast<size_t>(local_of(a.member_gid));
            if (is_active_local[lid]) {
                out_pass_rep_local[lid] = a.rep_gid;
            }
        }
        if (opts.base.verbose && grid.rank() == 0 && fc_waves > 1u) {
            const double fw_sec =
                std::chrono::duration<double>(std::chrono::steady_clock::now() - t_fw0).count();
            std::cerr << "  [MPI FinalCluster Wave " << (fw + 1u) << "/" << fc_waves
                      << "] basins_on_r0=" << w_basins.size()
                      << ", time=" << std::fixed << std::setprecision(2) << fw_sec << " s\n"
                      << std::flush;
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
                                    PipelineStats& io_stats,
                                    RemotePivotCache* opt_pivot_cache = nullptr) {
    const auto t0 = std::chrono::steady_clock::now();
    const int nthreads = static_cast<int>(std::max<size_t>(1, opts.base.threads));
    const size_t local_n = inout_rep_local.size();

    // Identify multi-hop cascade members on this shard (`final_rep != self && final_rep != pass0_rep`) in parallel
    struct MultiHopPair {
        GlobalSeqId fr;
        uint64_t lid;
    };
    std::vector<MultiHopPair> mh_pairs;
    {
        std::vector<std::vector<MultiHopPair>> th_mh(static_cast<size_t>(nthreads));
        #pragma omp parallel num_threads(nthreads)
        {
            const int tid = omp_get_thread_num();
            auto& loc = th_mh[static_cast<size_t>(tid)];
            #pragma omp for schedule(static)
            for (size_t lid = 0; lid < local_n; ++lid) {
                const GlobalSeqId self_gid = store.local_to_global_id(lid);
                const GlobalSeqId fr = inout_rep_local[lid];
                if (fr != self_gid && fr != pass0_rep_local[lid]) {
                    loc.push_back(MultiHopPair{fr, lid});
                }
            }
        }
        size_t tot = 0;
        for (const auto& v : th_mh) tot += v.size();
        mh_pairs.reserve(tot);
        for (auto& v : th_mh) {
            mh_pairs.insert(mh_pairs.end(), v.begin(), v.end());
            std::vector<MultiHopPair>().swap(v);
        }
    }

    const uint64_t global_checked = grid.allreduce_sum_u64(mh_pairs.size());
    io_stats.boundary_checked_members = global_checked;
    if (global_checked == 0ULL) return;

    // Sort `mh_pairs` by `fr` (`final_rep`) so members sharing a representative coalesce into the SAME
    // memory-bounded macro-wave (`<= 8M` members/rank -> `< 2 GiB/rank` pulled rep RAM even on 707M!)
    if (mh_pairs.size() >= 16384u && nthreads > 1) {
        ips2ra::parallel::sort(
            mh_pairs.begin(), mh_pairs.end(), [](const MultiHopPair& p) noexcept { return p.fr; }, nthreads);
    } else {
        std::sort(mh_pairs.begin(), mh_pairs.end(),
                  [](const MultiHopPair& a, const MultiHopPair& b) noexcept {
                      return (a.fr != b.fr) ? (a.fr < b.fr) : (a.lid < b.lid);
                  });
    }

    constexpr size_t kBvMacroWave = 8ULL << 20;
    const uint64_t max_local_mh = grid.allreduce_max_u64(mh_pairs.size());
    const size_t num_macro_waves =
        static_cast<size_t>(std::max<uint64_t>(1ULL, (max_local_mh + kBvMacroWave - 1ULL) / kBvMacroWave));

    struct BvSwItem {
        uint32_t tile_idx;
        int32_t diag;
    };
    constexpr size_t kBvTile = 65536;
    std::vector<uint64_t> drifted_lids;

    for (size_t mw = 0; mw < num_macro_waves; ++mw) {
        const size_t mw0 = std::min<size_t>(mh_pairs.size(), mw * kBvMacroWave);
        const size_t mw1 = std::min<size_t>(mh_pairs.size(), mw0 + kBvMacroWave);

        std::vector<GlobalSeqId> unique_reps;
        if (mw0 < mw1) {
            unique_reps.reserve((mw1 - mw0) / 2u + 16u);
            for (size_t k = mw0; k < mw1; ++k) {
                if (unique_reps.empty() || mh_pairs[k].fr != unique_reps.back()) {
                    unique_reps.push_back(mh_pairs[k].fr);
                }
            }
        }

        // Collective zero-copy SHM + `RemotePivotCache` + miss-only RDMA pull across all ranks!
        std::unique_ptr<char[]> rep_ascii;
        std::vector<std::string_view> rep_views;
        decode_sorted_unique_gids_to_ascii(
            grid, store, unique_reps.data(), unique_reps.size(),
            nthreads, opt_pivot_cache, rep_ascii, rep_views);

        if (mw0 >= mw1) continue;

        std::vector<uint64_t> m_char_offs;
        std::vector<std::string_view> m_views;
        std::vector<uint32_t> fr_slots;
        std::vector<std::vector<uint64_t>> th_drifted(static_cast<size_t>(nthreads));
        std::vector<std::vector<BvSwItem>> th_sw(static_cast<size_t>(nthreads));

        for (size_t t0_idx = mw0; t0_idx < mw1; t0_idx += kBvTile) {
            const size_t cnt = std::min<size_t>(kBvTile, mw1 - t0_idx);
            m_char_offs.resize(cnt + 1u);
            m_char_offs[0] = 0ULL;
            for (size_t i = 0; i < cnt; ++i) {
                m_char_offs[i + 1u] = m_char_offs[i] + store.length(mh_pairs[t0_idx + i].lid) + 1ULL;
            }
            std::unique_ptr<char[]> m_ascii(
                new char[static_cast<size_t>(m_char_offs[cnt]) + 64u]);
            m_views.resize(cnt);
            fr_slots.resize(cnt);

            #pragma omp parallel for schedule(static) num_threads(nthreads)
            for (size_t i = 0; i < cnt; ++i) {
                const uint64_t lid = mh_pairs[t0_idx + i].lid;
                uint32_t rlen = 0;
                const uint8_t* ptr = nullptr;
                size_t pb = 0;
                store.packed_slice(lid, rlen, ptr, pb);
                char* dst = m_ascii.get() + m_char_offs[i];
                DistSeqStore::unpack_5bit_sequence(ptr, rlen, dst);
                dst[rlen] = '\0';
                m_views[i] = std::string_view(dst, rlen);

                const GlobalSeqId fr = mh_pairs[t0_idx + i].fr;
                const auto it = std::lower_bound(unique_reps.begin(), unique_reps.end(), fr);
                fr_slots[i] = static_cast<uint32_t>(it - unique_reps.begin());
            }

            for (auto& v : th_drifted) v.clear();
            for (auto& v : th_sw) v.clear();

            #pragma omp parallel num_threads(nthreads)
            {
                const int tid = omp_get_thread_num();
                auto& loc_d = th_drifted[static_cast<size_t>(tid)];
                auto& loc_s = th_sw[static_cast<size_t>(tid)];
                ScratchArena aux_arena(128ULL << 10);

                #pragma omp for schedule(dynamic, 128)
                for (size_t i = 0; i < cnt; ++i) {
                    const uint64_t lid = mh_pairs[t0_idx + i].lid;
                    const std::string_view v_m = m_views[i];
                    const std::string_view v_fr = rep_views[fr_slots[i]];

                    if (!pass_length_gate(
                            static_cast<uint32_t>(v_m.size()), static_cast<uint32_t>(v_fr.size()),
                            target_prof.coverage, target_prof.cov_mode)) {
                        loc_d.push_back(lid);
                        continue;
                    }

                    aux_arena.reset();
                    aux_arena.ensure_capacity((v_m.size() + v_fr.size()) * 8u + 65536u);
                    const int32_t diag =
                        align::estimate_best_diagonal(v_m, v_fr, aux_arena, target_prof.alphabet_lut);
                    const auto de = align::evaluate_anchor_diagonal(v_m, v_fr, diag, target_prof);
                    if (de.decision == align::DiagDecision::AcceptUngapped) continue;

                    if (target_prof.fast_mode) {
                        aux_arena.reset();
                        aux_arena.ensure_capacity((v_m.size() + v_fr.size()) * 16u + 65536u);
                        const auto fs =
                            align::evaluate_fast_single_shift_splice(v_m, v_fr, diag, target_prof, aux_arena);
                        if (!fs.passed) loc_d.push_back(lid);
                        continue;
                    }

                    loc_s.push_back(BvSwItem{static_cast<uint32_t>(i), diag});
                }
            }

            for (const auto& v : th_drifted) {
                drifted_lids.insert(drifted_lids.end(), v.begin(), v.end());
            }

            size_t n_sw = 0;
            for (const auto& v : th_sw) n_sw += v.size();
            if (n_sw > 0) {
                std::vector<BvSwItem> sw_items;
                sw_items.reserve(n_sw);
                for (const auto& v : th_sw) sw_items.insert(sw_items.end(), v.begin(), v.end());

                std::vector<AlignPairTask64> tasks64(n_sw);
                std::vector<AlignPairResult> res64(n_sw);
                #pragma omp parallel for schedule(static) num_threads(nthreads)
                for (size_t s = 0; s < n_sw; ++s) {
                    tasks64[s] = AlignPairTask64{
                        0ULL, 0ULL,
                        static_cast<int16_t>(std::clamp(sw_items[s].diag, -32767, 32767)),
                        target_prof.band_width};
                }

                align::align_banded_batch_views_simd(
                    tasks64.data(), res64.data(), n_sw,
                    [&](size_t s) noexcept {
                        const uint32_t ti = sw_items[s].tile_idx;
                        return std::pair<std::string_view, std::string_view>{
                            m_views[ti], rep_views[fr_slots[ti]]};
                    },
                    target_prof.similarity, target_prof.coverage, target_prof.cov_mode,
                    FailSpanMode::None, nthreads);

                std::vector<uint32_t> wide_idx;
                for (size_t s = 0; s < n_sw; ++s) {
                    if (!res64[s].passed) wide_idx.push_back(static_cast<uint32_t>(s));
                }
                if (!wide_idx.empty()) {
                    const size_t n_wide = wide_idx.size();
                    std::vector<AlignPairTask64> wide_tasks(n_wide);
                    std::vector<AlignPairResult> wide_res(n_wide);
                    for (size_t w = 0; w < n_wide; ++w) {
                        const uint32_t ti = sw_items[wide_idx[w]].tile_idx;
                        const int32_t lm = static_cast<int32_t>(m_views[ti].size());
                        const int32_t lfr = static_cast<int32_t>(rep_views[fr_slots[ti]].size());
                        wide_tasks[w] = AlignPairTask64{
                            0ULL, 0ULL,
                            static_cast<int16_t>(std::clamp((lm - lfr) / 2, -32767, 32767)),
                            64u};
                    }
                    align::align_banded_batch_views_simd(
                        wide_tasks.data(), wide_res.data(), n_wide,
                        [&](size_t w) noexcept {
                            const uint32_t ti = sw_items[wide_idx[w]].tile_idx;
                            return std::pair<std::string_view, std::string_view>{
                                m_views[ti], rep_views[fr_slots[ti]]};
                        },
                        target_prof.similarity, target_prof.coverage, target_prof.cov_mode,
                        FailSpanMode::None, nthreads);
                    for (size_t w = 0; w < n_wide; ++w) {
                        if (wide_res[w].passed) res64[wide_idx[w]].passed = true;
                    }
                }

                for (size_t s = 0; s < n_sw; ++s) {
                    if (!res64[s].passed) {
                        drifted_lids.push_back(mh_pairs[t0_idx + sw_items[s].tile_idx].lid);
                    }
                }
            }
        }
    }
    std::vector<MultiHopPair>().swap(mh_pairs);
    if (drifted_lids.size() >= 16384u && nthreads > 1) {
        ips2ra::parallel::sort(
            drifted_lids.begin(), drifted_lids.end(), [](uint64_t x) noexcept { return x; }, nthreads);
    } else {
        std::sort(drifted_lids.begin(), drifted_lids.end());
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

        std::vector<std::pair<size_t, size_t>> d_spans;
        {
            size_t i = 0;
            while (i < drefs.size()) {
                size_t j = i + 1;
                while (j < drefs.size() && drefs[j].hdr.basin_root == drefs[i].hdr.basin_root) ++j;
                if (j - i >= 2) d_spans.emplace_back(i, j);
                i = j;
            }
        }

        std::vector<std::vector<RepAssignMsg>> th_da(static_cast<size_t>(nthreads));
        #pragma omp parallel num_threads(nthreads)
        {
            const int tid = omp_get_thread_num();
            auto& loc_out = th_da[static_cast<size_t>(tid)];
            LocalGreedyClusterer64 dcl(target_prof);
            GreedyClusterWorkspace64 dws;
            ScratchArena darena(1ULL << 20);
            std::vector<GlobalSeqId> ids;
            std::vector<std::string_view> views;
            std::vector<std::pair<GlobalSeqId, GlobalSeqId>> grp_a;

            #pragma omp for schedule(dynamic, 8)
            for (size_t si = 0; si < d_spans.size(); ++si) {
                const auto [i, j] = d_spans[si];
                const size_t cnt = j - i;
                darena.reset();
                uint64_t chars = 0;
                for (size_t k = i; k < j; ++k) chars += drefs[k].hdr.residue_len + 128ULL;
                darena.ensure_capacity(static_cast<size_t>(chars + 65536ULL));
                ids.resize(cnt);
                views.resize(cnt);
                for (size_t k = 0; k < cnt; ++k) {
                    ids[k] = drefs[i + k].hdr.member_gid;
                    views[k] = DistSeqStore::unpack_into_arena(
                        d_recv.data() + drefs[i + k].off, drefs[i + k].hdr.residue_len, darena);
                }
                grp_a.clear();
                dcl.cluster_predecoded_parallel(ids.data(), views.data(), cnt, 1u, dws, grp_a);
                for (const auto& [m, r] : grp_a) loc_out.push_back(RepAssignMsg{m, r});
            }
        }
        std::vector<RepAssignMsg> d_assign_out;
        size_t tot_da = 0;
        for (const auto& v : th_da) tot_da += v.size();
        d_assign_out.reserve(tot_da);
        for (auto& v : th_da) {
            d_assign_out.insert(d_assign_out.end(), v.begin(), v.end());
            std::vector<RepAssignMsg>().swap(v);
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
    if (opts.base.verbose && grid.rank() == 0 && store.global_num_sequences() >= 5000000ULL) {
        std::cerr << "  [MPI BoundaryCheck] checked=" << global_checked
                  << ", drifted=" << global_drifted
                  << ", time=" << std::fixed << std::setprecision(2) << bsec << " s\n"
                  << std::flush;
    }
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
    const ShardId my_shard = store.my_shard_id();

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
        uint32_t parent_len;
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
                              if (a.rep_gid != b_m.rep_gid) {
                                  return is_better_canonical_root(a.rep_gid, a.rep_len, b_m.rep_gid, b_m.rep_len);
                              }
                              return a.pos16 < b_m.pos16;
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
                        out_fcands.push_back(FragCandMsg{q.rep_gid, p.rep_gid, p.rep_len, diag});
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

    // Deduplicate `(frag_gid, parent_gid, diag >> 4)` ordered by canonical `(parent_len DESC, parent_gid ASC)`
    std::sort(recv_fcands.begin(), recv_fcands.end(),
              [](const FragCandMsg& a, const FragCandMsg& b) noexcept {
                  if (a.frag_gid != b.frag_gid) return a.frag_gid < b.frag_gid;
                  if (a.parent_gid != b.parent_gid) {
                      return is_better_canonical_root(a.parent_gid, a.parent_len, b.parent_gid, b.parent_len);
                  }
                  if ((a.diag >> 4) != (b.diag >> 4)) return (a.diag >> 4) < (b.diag >> 4);
                  return a.diag < b.diag;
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

    std::unique_ptr<char[]> p_ascii;
    std::vector<std::string_view> p_views;
    decode_sorted_unique_gids_to_ascii(
        grid, store, unique_parents.data(), unique_parents.size(),
        nthreads, nullptr, p_ascii, p_views);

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
    for (const auto& pv : p_views) max_plen = std::max<uint64_t>(max_plen, pv.size());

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
    const ShardId my_shard = store.my_shard_id();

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
    const bool ultra_twilight = (prof.similarity < 0.48f);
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

            // Template A: 15-AA (or 12-AA when `s < 0.48f`) spaced-6-mer (`11010111` over span 8)
            const uint32_t smask_a = (slen > 512u) ? 3u : ((slen > 220u) ? 1u : 0u);
            uint64_t w15 = 0;
            uint32_t run15 = 0;
            for (size_t p = 0; p < sv.size(); ++p) {
                const uint8_t c = lut15[static_cast<unsigned char>(sv[p])];
                if (c == kInvalidResidue) { run15 = 0; w15 = 0; continue; }
                w15 = ((w15 << 4) | c) & 0xFFFFFFFFULL;
                if (++run15 >= 8u) {
                    uint32_t cm = 0;
                    int ilvm = 0;
                    for (int s = 0; s < 8; ++s) {
                        const uint32_t nib = static_cast<uint32_t>((w15 >> (s * 4)) & 0xFu);
                        cm |= (1u << nib);
                        if (nib == 6u) ++ilvm;
                    }
                    if (ultra_twilight) {
                        if (__builtin_popcount(cm) < 3 || ilvm > 5) continue;
                    } else {
                        if (__builtin_popcount(cm) < 4) continue;
                    }
                    const uint32_t key24 = static_cast<uint32_t>(
                        (w15 & 0xFFFu) | (((w15 >> 16) & 0xFu) << 12) | (((w15 >> 24) & 0xFFu) << 16));
                    const uint32_t sbits = static_cast<uint32_t>((static_cast<uint64_t>(key24) * 0x9E3779B97F4A7C15ULL) >> 61);
                    if ((sbits & smask_a) != 0u) continue;
                    const uint16_t p16 = static_cast<uint16_t>(std::min<size_t>(65534u, p + 1u - 8u));
                    loc_s.push_back(SlideSeedMsg{key24, gid, slen, wt, p16, 0u});
                }
            }

            // Template B:
            // - For `0.48f <= s < 0.65f`: 12-AA biochemical spaced-7-mer (`1101011011` over span 10)
            // - For `s < 0.48f`: complementary 12-AA spaced-6-mer (`110101011` over span 9, direct 24-bit key)
            if (deep_twilight) {
                const uint32_t smask_b = (slen > 512u) ? 3u : ((slen > 220u) ? 1u : 0u);
                uint64_t w12 = 0;
                uint32_t run12 = 0;
                for (size_t p = 0; p < sv.size(); ++p) {
                    const uint8_t c = lut12[static_cast<unsigned char>(sv[p])];
                    if (c == kInvalidResidue) { run12 = 0; w12 = 0; continue; }
                    w12 = ((w12 << 4) | c) & 0xFFFFFFFFFFULL;
                    ++run12;
                    if (ultra_twilight) {
                        if (run12 >= 9u) {
                            const uint32_t raw24 = static_cast<uint32_t>(
                                (w12 & 0xFFu) | (((w12 >> 12) & 0xFu) << 8) |
                                (((w12 >> 20) & 0xFu) << 12) | (((w12 >> 28) & 0xFFu) << 16));
                            uint32_t cm = 0;
                            int ilvm = 0;
                            for (int s = 0; s < 6; ++s) {
                                const uint32_t nib = (raw24 >> (s * 4)) & 0xFu;
                                cm |= (1u << nib);
                                if (nib == 6u) ++ilvm;
                            }
                            if (__builtin_popcount(cm) < 3 || ilvm > 4) continue;
                            const uint32_t sbits = static_cast<uint32_t>(
                                (static_cast<uint64_t>(raw24) * 0x9E3779B97F4A7C15ULL) >> 61);
                            if ((sbits & smask_b) != 0u) continue;
                            const uint16_t p16 = static_cast<uint16_t>(std::min<size_t>(65534u, p + 1u - 9u));
                            loc_s.push_back(SlideSeedMsg{(1u << 24) | raw24, gid, slen, wt, p16, 0u});
                        }
                    } else if (run12 >= 10u) {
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
                if (a.rep_gid != b.rep_gid) {
                    return is_better_canonical_root(a.rep_gid, a.rep_len, b.rep_gid, b.rep_len);
                }
                return a.pos16 < b.pos16;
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
                          if ((a.diag >> 4) != (b.diag >> 4)) return (a.diag >> 4) < (b.diag >> 4);
                          return a.diag < b.diag;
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
                    const int32_t mid_d = (recv_h[k].diag + recv_h[e - 1].diag) / 2;
                    loc_v.push_back(VoteCand{recv_h[k].mem_gid, recv_h[k].hub_gid, mid_d, cnt});
                }
                k = e;
            }
            if (loc_v.size() > 8u) {
                std::partial_sort(loc_v.begin(), loc_v.begin() + 8, loc_v.end(),
                                  [](const VoteCand& a, const VoteCand& b) noexcept {
                                      if (a.votes != b.votes) return a.votes > b.votes;
                                      if (a.hub_gid != b.hub_gid) return a.hub_gid < b.hub_gid;
                                      return a.diag < b.diag;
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

    std::unique_ptr<char[]> h_ascii;
    std::vector<std::string_view> h_views;
    decode_sorted_unique_gids_to_ascii(
        grid, store, unique_hubs.data(), unique_hubs.size(),
        nthreads, nullptr, h_ascii, h_views);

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
                    if (q15 > best_q15_vec[vi] ||
                        (q15 == best_q15_vec[vi] && best_hub_vec[vi] != kInvalidGlobalId &&
                         is_better_canonical_root(
                             hgid, lh, best_hub_vec[vi],
                             static_cast<uint32_t>(
                                 h_views[static_cast<size_t>(
                                             std::lower_bound(unique_hubs.begin(), unique_hubs.end(), best_hub_vec[vi]) -
                                             unique_hubs.begin())]
                                     .size())))) {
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
    std::sort(ptasks.begin(), ptasks.end(),
              [](const PendSlideTask& a, const PendSlideTask& b) noexcept {
                  if (a.vspan_idx != b.vspan_idx) return a.vspan_idx < b.vspan_idx;
                  if (a.hub_slot != b.hub_slot) return a.hub_slot < b.hub_slot;
                  return a.diag16 < b.diag16;
              });

    if (!ptasks.empty()) {
        std::vector<AlignPairTask64> sw_tasks(ptasks.size());
        std::vector<AlignPairResult> sw_res(ptasks.size());
        const uint16_t eff_bw = prof.band_width;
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
            const GlobalSeqId hgid = unique_hubs[ptasks[i].hub_slot];
            if (q15 > best_q15_vec[vi] ||
                (q15 == best_q15_vec[vi] && best_hub_vec[vi] != kInvalidGlobalId &&
                 is_better_canonical_root(
                     hgid, static_cast<uint32_t>(h_views[ptasks[i].hub_slot].size()),
                     best_hub_vec[vi],
                     static_cast<uint32_t>(
                         h_views[static_cast<size_t>(
                                     std::lower_bound(unique_hubs.begin(), unique_hubs.end(), best_hub_vec[vi]) -
                                     unique_hubs.begin())]
                             .size())))) {
                best_q15_vec[vi] = q15;
                best_hub_vec[vi] = hgid;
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

// Distributed L3-Resident Mega-Hub Small-Cluster Re-Homing (`< 1 MB` MPI_Bcast of top 4,096 MegaHubs,
// 0 point-to-point network traffic during OpenMP scan, 100% P-invariant & orphan-free!):
// Matches single-node `rehome_small_clusters_to_mega_hubs` (`pipeline.cpp:4225`)!
void run_distributed_mega_hub_rehome(const MpiGrid& grid,
                                     const DistSeqStore& store,
                                     const SimilarityProfile& prof,
                                     const DistPipelineOptions& opts,
                                     std::vector<GlobalSeqId>& inout_rep_local,
                                     PipelineStats& io_stats) {
    if (prof.cluster_mode != ClusterMode::SetCover ||
        prof.cov_mode == CoverageMode::TargetShort ||
        prof.fast_mode ||
        prof.similarity >= 0.82f) {
        return;
    }
    const uint64_t global_n = store.global_num_sequences();
    if (global_n < 1024ULL || global_n > 200000000ULL) return;
    const bool centroids_only_mode = (global_n > 20000000ULL);

    const auto t0 = std::chrono::steady_clock::now();
    const int nthreads = static_cast<int>(std::max<size_t>(1, opts.base.threads));
    const size_t local_n = inout_rep_local.size();
    const ShardId my_shard = store.my_shard_id();

    constexpr uint32_t kMinHubSz = 16u;
    const uint32_t size_ratio = (prof.similarity >= 0.62f) ? 4u : 6u;
    constexpr size_t kMaxMegaHubs = 4096;
    constexpr uint32_t kMaxSourceClusterSize = 96;

    auto calc_req_hub_sz = [&](uint32_t csz) noexcept -> uint32_t {
        if (csz == 1u) return kMinHubSz;
        return std::max<uint32_t>(24u, csz * size_ratio);
    };

    // 1. Exact distributed cluster size census on `shard_of(rep_gid)`
    std::vector<BasinCountMsg> c_msgs(local_n);
    #pragma omp parallel for schedule(static) num_threads(nthreads) if(local_n >= 16384u)
    for (size_t i = 0; i < local_n; ++i) {
        c_msgs[i] = BasinCountMsg{inout_rep_local[i], 1ULL};
    }
    if (c_msgs.size() >= 16384u) {
        ips2ra::parallel::sort(
            c_msgs.begin(), c_msgs.end(),
            [](const BasinCountMsg& a) noexcept { return a.root_gid; }, nthreads);
    } else {
        std::sort(c_msgs.begin(), c_msgs.end(),
                  [](const BasinCountMsg& a, const BasinCountMsg& b) noexcept {
                      return a.root_gid < b.root_gid;
                  });
    }
    {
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
    }

    std::vector<BasinCountMsg> recv_cl;
    grid.route_2d_pods(
        c_msgs.data(), c_msgs.size(),
        [](const BasinCountMsg& m) noexcept { return static_cast<int>(shard_of(m.root_gid)); },
        recv_cl, nthreads);
    if (recv_cl.size() >= 16384u) {
        ips2ra::parallel::sort(
            recv_cl.begin(), recv_cl.end(),
            [](const BasinCountMsg& a) noexcept { return a.root_gid; }, nthreads);
    } else {
        std::sort(recv_cl.begin(), recv_cl.end(),
                  [](const BasinCountMsg& a, const BasinCountMsg& b) noexcept {
                      return a.root_gid < b.root_gid;
                  });
    }

    struct MegaHubMeta {
        GlobalSeqId rep_gid;
        uint32_t sz;
        uint32_t len;
    };
    std::vector<uint8_t> owned_rep_sz_clamped(local_n, 0u);
    std::vector<MegaHubMeta> local_hubs;
    {
        size_t i = 0;
        while (i < recv_cl.size()) {
            const GlobalSeqId rgid = recv_cl[i].root_gid;
            uint64_t sz = recv_cl[i].count;
            size_t j = i + 1;
            while (j < recv_cl.size() && recv_cl[j].root_gid == rgid) {
                sz += recv_cl[j].count;
                ++j;
            }
            const size_t lid = static_cast<size_t>(local_of(rgid));
            if (lid < local_n && inout_rep_local[lid] == rgid) {
                owned_rep_sz_clamped[lid] = static_cast<uint8_t>(std::min<uint64_t>(255ULL, sz));
                if (sz >= kMinHubSz) {
                    local_hubs.push_back(MegaHubMeta{
                        rgid,
                        static_cast<uint32_t>(std::min<uint64_t>(UINT32_MAX, sz)),
                        store.length(lid)});
                }
            }
            i = j;
        }
    }
    std::vector<BasinCountMsg>().swap(recv_cl);

    if (grid.allreduce_sum_u64(local_hubs.size()) == 0ULL) return;

    // Keep at most `kMaxMegaHubs` per rank, gather on Rank 0, elect global top 4,096 by `(sz DESC, rep_gid ASC)`
    std::sort(local_hubs.begin(), local_hubs.end(),
              [](const MegaHubMeta& a, const MegaHubMeta& b) noexcept {
                  return (a.sz != b.sz) ? (a.sz > b.sz) : (a.rep_gid < b.rep_gid);
              });
    if (local_hubs.size() > kMaxMegaHubs) local_hubs.resize(kMaxMegaHubs);

    std::vector<MegaHubMeta> r0_hubs;
    grid.route_2d_pods(
        local_hubs.data(), local_hubs.size(),
        [](const MegaHubMeta&) noexcept { return 0; },
        r0_hubs);
    std::vector<MegaHubMeta>().swap(local_hubs);

    std::vector<MegaHubMeta> mega_hubs;
    if (grid.rank() == 0) {
        std::sort(r0_hubs.begin(), r0_hubs.end(),
                  [](const MegaHubMeta& a, const MegaHubMeta& b) noexcept {
                      return (a.sz != b.sz) ? (a.sz > b.sz) : (a.rep_gid < b.rep_gid);
                  });
        if (r0_hubs.size() > kMaxMegaHubs) r0_hubs.resize(kMaxMegaHubs);
        mega_hubs.swap(r0_hubs);
    }
    uint32_t num_hubs_u32 = static_cast<uint32_t>(mega_hubs.size());
    MPI_Bcast(&num_hubs_u32, 1, MPI_UINT32_T, 0, grid.comm());
    if (num_hubs_u32 == 0u) return;
    const size_t num_hubs = static_cast<size_t>(num_hubs_u32);
    if (grid.rank() != 0) mega_hubs.resize(num_hubs);
    MPI_Bcast(mega_hubs.data(),
              static_cast<int>(num_hubs * sizeof(MegaHubMeta)), MPI_BYTE, 0, grid.comm());

    std::array<uint16_t, kMaxSourceClusterSize + 1> end_hi_for_csz{};
    for (uint32_t csz = 1; csz <= kMaxSourceClusterSize; ++csz) {
        const uint32_t req_sz = calc_req_hub_sz(csz);
        size_t hi = 0;
        while (hi < num_hubs && mega_hubs[hi].sz >= req_sz) ++hi;
        end_hi_for_csz[csz] = static_cast<uint16_t>(hi);
    }
    if (end_hi_for_csz[1] == 0) return;

    // 2. Gather & MPI_Bcast the `<= 4,096` 5-bit hub sequences (`<= 900 KB` total across the supercomputer!)
    #pragma pack(push, 1)
    struct HubSeqHdr {
        uint16_t hub_idx;
        uint32_t rlen;
        uint32_t packed_bytes;
    };
    #pragma pack(pop)
    std::vector<uint64_t> hsend_cnt(static_cast<size_t>(grid.size()), 0ULL);
    std::vector<uint8_t> hsend_buf;
    {
        uint64_t bytes = 0;
        for (size_t hi = 0; hi < num_hubs; ++hi) {
            if (shard_of(mega_hubs[hi].rep_gid) == my_shard) {
                bytes += sizeof(HubSeqHdr) + DistSeqStore::packed_byte_length(mega_hubs[hi].len);
            }
        }
        hsend_cnt[0] = bytes;
        hsend_buf.resize(static_cast<size_t>(bytes));
        uint64_t pos = 0;
        for (size_t hi = 0; hi < num_hubs; ++hi) {
            if (shard_of(mega_hubs[hi].rep_gid) != my_shard) continue;
            uint32_t rl = 0;
            const uint8_t* ptr = nullptr;
            size_t pb = 0;
            store.packed_slice(local_of(mega_hubs[hi].rep_gid), rl, ptr, pb);
            const HubSeqHdr hdr{static_cast<uint16_t>(hi), rl, static_cast<uint32_t>(pb)};
            std::memcpy(hsend_buf.data() + pos, &hdr, sizeof(hdr));
            pos += sizeof(hdr);
            if (pb > 0) {
                std::memcpy(hsend_buf.data() + pos, ptr, pb);
                pos += pb;
            }
        }
    }
    std::vector<uint8_t> hbcast_buf;
    grid.route_2d_variable_bytes(hsend_cnt, hsend_buf.data(), hbcast_buf);
    std::vector<uint8_t>().swap(hsend_buf);

    uint64_t hbcast_bytes = hbcast_buf.size();
    MPI_Bcast(&hbcast_bytes, 1, MPI_UINT64_T, 0, grid.comm());
    if (hbcast_bytes == 0ULL) return;
    if (grid.rank() != 0) hbcast_buf.resize(static_cast<size_t>(hbcast_bytes));
    MPI_Bcast(hbcast_buf.data(), static_cast<int>(hbcast_bytes), MPI_BYTE, 0, grid.comm());

    uint64_t tot_hchars = 0;
    for (size_t hi = 0; hi < num_hubs; ++hi) tot_hchars += mega_hubs[hi].len + 128ULL;
    ScratchArena hub_arena(static_cast<size_t>(tot_hchars + 65536ULL));
    std::vector<std::string_view> hub_views(num_hubs);
    {
        size_t cur = 0;
        while (cur < hbcast_buf.size()) {
            HubSeqHdr hdr{};
            std::memcpy(&hdr, hbcast_buf.data() + cur, sizeof(hdr));
            cur += sizeof(hdr);
            hub_views[hdr.hub_idx] =
                DistSeqStore::unpack_into_arena(hbcast_buf.data() + cur, hdr.rlen, hub_arena);
            cur += hdr.packed_bytes;
        }
    }
    std::vector<uint8_t>().swap(hbcast_buf);

    // 3. Resolve exact `local_seq_csz[lid]` (`min(255, cluster_size(inout_rep_local[lid]))`) for `global_n <= 20M`
    std::vector<uint8_t> local_seq_csz(local_n, 0u);
    if (centroids_only_mode) {
        for (size_t lid = 0; lid < local_n; ++lid) {
            if (inout_rep_local[lid] == store.local_to_global_id(lid) &&
                owned_rep_sz_clamped[lid] == 1u) {
                local_seq_csz[lid] = 1u;
            }
        }
    } else {
        std::vector<GlobalSeqId> rem_reps;
        for (size_t lid = 0; lid < local_n; ++lid) {
            const GlobalSeqId r = inout_rep_local[lid];
            if (shard_of(r) != my_shard) rem_reps.push_back(r);
        }
        std::sort(rem_reps.begin(), rem_reps.end());
        rem_reps.erase(std::unique(rem_reps.begin(), rem_reps.end()), rem_reps.end());

        struct RepSzReq {
            GlobalSeqId rgid;
            uint32_t req_rank;
            uint32_t pad;
        };
        struct RepSzResp {
            GlobalSeqId rgid;
            uint32_t dst_rank;
            uint8_t csz;
            uint8_t pad[3];
        };
        const uint32_t me = static_cast<uint32_t>(grid.rank());
        std::vector<RepSzReq> sreqs(rem_reps.size());
        for (size_t i = 0; i < rem_reps.size(); ++i) sreqs[i] = RepSzReq{rem_reps[i], me, 0u};
        std::vector<RepSzReq> in_sreqs;
        grid.route_2d_pods(
            sreqs.data(), sreqs.size(),
            [](const RepSzReq& q) noexcept { return static_cast<int>(shard_of(q.rgid)); },
            in_sreqs);

        std::vector<RepSzResp> out_sresps(in_sreqs.size());
        for (size_t i = 0; i < in_sreqs.size(); ++i) {
            const size_t rlid = static_cast<size_t>(local_of(in_sreqs[i].rgid));
            const uint8_t szc = (rlid < local_n) ? owned_rep_sz_clamped[rlid] : 1u;
            out_sresps[i] = RepSzResp{in_sreqs[i].rgid, in_sreqs[i].req_rank, szc, {0, 0, 0}};
        }
        std::vector<RepSzResp> recv_sresps;
        grid.route_2d_pods(
            out_sresps.data(), out_sresps.size(),
            [](const RepSzResp& r) noexcept { return static_cast<int>(r.dst_rank); },
            recv_sresps);
        std::sort(recv_sresps.begin(), recv_sresps.end(),
                  [](const RepSzResp& a, const RepSzResp& b) noexcept { return a.rgid < b.rgid; });

        #pragma omp parallel for schedule(static) num_threads(nthreads)
        for (size_t lid = 0; lid < local_n; ++lid) {
            const GlobalSeqId r = inout_rep_local[lid];
            if (shard_of(r) == my_shard) {
                local_seq_csz[lid] = owned_rep_sz_clamped[static_cast<size_t>(local_of(r))];
            } else {
                const auto it = std::lower_bound(
                    recv_sresps.begin(), recv_sresps.end(), r,
                    [](const RepSzResp& x, GlobalSeqId val) noexcept { return x.rgid < val; });
                local_seq_csz[lid] = (it != recv_sresps.end() && it->rgid == r) ? it->csz : 1u;
            }
        }
    }

    // 4. Build identical L1 length-eligibility table + 18 MiB L3 15-AA spaced-6-mer (`11010111`) index
    constexpr uint32_t kLenCap = 8192;
    std::array<uint32_t, kLenCap> max_hub_sz_at_len{};
    uint32_t max_hub_sz_overflow = 0;
    for (size_t h = 0; h < num_hubs; ++h) {
        const uint32_t hl = mega_hubs[h].len;
        const uint32_t hsz = mega_hubs[h].sz;
        if (hl < 8u) continue;
        uint32_t q_lo = 1u;
        uint32_t q_hi = 1000000u;
        if (prof.cov_mode == CoverageMode::Bidirectional && prof.coverage > 0.0f) {
            q_lo = static_cast<uint32_t>(std::max<int64_t>(
                1, static_cast<int64_t>(std::floor(static_cast<double>(hl) * prof.coverage)) - 1));
            q_hi = static_cast<uint32_t>(std::min<int64_t>(
                1000000, static_cast<int64_t>(std::ceil(static_cast<double>(hl) / prof.coverage)) + 1));
        }
        const uint32_t cap_hi = std::min<uint32_t>(q_hi, kLenCap - 1u);
        for (uint32_t ql = std::min<uint32_t>(q_lo, kLenCap); ql <= cap_hi; ++ql) {
            if (hsz > max_hub_sz_at_len[ql]) max_hub_sz_at_len[ql] = hsz;
        }
        if (q_hi >= kLenCap && hsz > max_hub_sz_overflow) max_hub_sz_overflow = hsz;
    }

    uint8_t lut15[256];
    std::fill(std::begin(lut15), std::end(lut15), kInvalidResidue);
    {
        auto set15 = [&](char ch, uint8_t cls) noexcept {
            const auto u = static_cast<unsigned char>(ch);
            lut15[u] = cls;
            lut15[u + ('a' - 'A')] = cls;
        };
        set15('A', 0); set15('C', 1);
        set15('D', 2); set15('E', 2);
        set15('F', 3); set15('Y', 3);
        set15('G', 4); set15('H', 5);
        set15('I', 6); set15('V', 6);
        set15('L', 7); set15('M', 7);
        set15('K', 8); set15('R', 8);
        set15('N', 9); set15('Q', 10);
        set15('P', 11); set15('S', 12);
        set15('T', 13); set15('W', 14);
    }
    if (prof.similarity < 0.48f) {
        std::memcpy(lut15, prof.alphabet_lut, sizeof(lut15));
    }
    auto extract_spaced6 = [](uint32_t w) noexcept -> uint32_t {
        return (w & 0xFFFu) | (((w >> 16) & 0xFu) << 12) | (((w >> 24) & 0xFFu) << 16);
    };
    auto valid_seed24 = [](uint32_t raw24) noexcept -> bool {
        const uint32_t m =
            (1u << (raw24 & 0xFu)) | (1u << ((raw24 >> 4) & 0xFu)) |
            (1u << ((raw24 >> 8) & 0xFu)) | (1u << ((raw24 >> 12) & 0xFu)) |
            (1u << ((raw24 >> 16) & 0xFu)) | (1u << ((raw24 >> 20) & 0xFu));
        return __builtin_popcount(m) >= 3;
    };
    auto mix_key24 = [](uint32_t k24) noexcept -> uint32_t {
        uint32_t x = k24 ^ (k24 >> 12);
        x = (x * 0x1B873593u) & 0xFFFFFFu;
        x ^= (x >> 13);
        return x;
    };

    constexpr size_t kTableBuckets = 1ULL << 22;
    constexpr uint32_t kEndPosting = 0x00FFFFFFu;
    constexpr uint8_t kMaxBucketPostings = 64;
    struct HubPosting {
        uint16_t hub_idx;
        uint16_t pos16;
        uint32_t next_and_fp;
    };

    std::vector<uint64_t> present24(1ULL << 18, 0ULL);
    std::vector<uint32_t> head22(kTableBuckets, kEndPosting);
    std::vector<HubPosting> pool;
    {
        struct StagedSeed {
            uint32_t mixed24;
            uint16_t hub_idx;
            uint16_t pos16;
        };
        std::vector<StagedSeed> staged;
        staged.reserve(num_hubs * 240u);
        std::vector<uint8_t> bucket_cnt(kTableBuckets, 0u);
        for (size_t hi = 0; hi < num_hubs; ++hi) {
            const std::string_view seq = hub_views[hi];
            if (seq.size() < 8u) continue;
            uint32_t rw15 = 0, run15 = 0;
            uint32_t recent_m[4] = {0xFFFFFFFFu, 0xFFFFFFFFu, 0xFFFFFFFFu, 0xFFFFFFFFu};
            const size_t lim = std::min<size_t>(seq.size(), 65533u + 7u);
            for (size_t p = 0; p < lim; ++p) {
                const uint8_t c15 = lut15[static_cast<unsigned char>(seq[p])];
                if (c15 == kInvalidResidue) { run15 = 0; rw15 = 0; continue; }
                rw15 = (rw15 << 4) | c15;
                if (++run15 < 8u) continue;
                const uint16_t sp = static_cast<uint16_t>(p - 7u);
                const uint32_t r0 = extract_spaced6(rw15);
                if (!valid_seed24(r0)) continue;
                const uint32_t m24 = mix_key24(r0);
                if (m24 == recent_m[0] || m24 == recent_m[1] ||
                    m24 == recent_m[2] || m24 == recent_m[3]) continue;
                recent_m[sp & 3u] = m24;
                const uint32_t b22 = m24 >> 2;
                if (bucket_cnt[b22] < kMaxBucketPostings && staged.size() < (kEndPosting - 2u)) {
                    ++bucket_cnt[b22];
                    present24[m24 >> 6] |= (1ULL << (m24 & 63u));
                    staged.push_back(StagedSeed{m24, static_cast<uint16_t>(hi), sp});
                }
            }
        }
        pool.resize(staged.size());
        for (size_t idx = staged.size(); idx > 0; --idx) {
            const auto& st = staged[idx - 1u];
            const uint32_t b22 = st.mixed24 >> 2;
            const uint32_t fp2 = st.mixed24 & 3u;
            const uint32_t pidx = static_cast<uint32_t>(staged.size() - idx);
            pool[pidx] = HubPosting{st.hub_idx, st.pos16, (fp2 << 24) | head22[b22]};
            head22[b22] = pidx;
        }
    }
    if (grid.allreduce_sum_u64(pool.size()) == 0ULL) return;

    // 5. Embarrassingly parallel OpenMP scan over local shard `[0 .. local_n)` (0 MPI messages!)
    struct RehomeWinner {
        uint64_t lid;
        GlobalSeqId new_rep;
    };
    std::vector<std::vector<RehomeWinner>> th_winners(static_cast<size_t>(nthreads));
    constexpr size_t kScanChunk = 4096;
    const size_t num_chunks = (local_n + kScanChunk - 1u) / kScanChunk;
    const int32_t diag_tol = static_cast<int32_t>(prof.band_width);
    const uint64_t* present_ptr = present24.data();
    uint64_t local_dp = 0;

    #pragma omp parallel num_threads(nthreads) reduction(+:local_dp)
    {
        struct HubHitSlot {
            int16_t d0 = 0, min0 = 0, max0 = 0;
            uint16_t hits0 = 0, last_q0 = 0;
            int16_t d1 = 0, min1 = 0, max1 = 0;
            uint16_t hits1 = 0, last_q1 = 0;
            uint8_t touched = 0;
            uint8_t len_ok = 0;
        };
        struct PendingDpItem {
            uint16_t qi;
            uint16_t hi;
        };
        struct QueryBest {
            double score = -1.0;
            uint16_t hi = UINT16_MAX;
        };

        const int tid = omp_get_thread_num();
        auto& loc_w = th_winners[static_cast<size_t>(tid)];
        ScratchArena scan_arena(2ULL << 20);
        std::vector<uint64_t> cand_lids;
        cand_lids.reserve(kScanChunk);
        std::vector<uint16_t> cand_end_hi;
        cand_end_hi.reserve(kScanChunk);
        std::vector<std::string_view> cand_views;
        cand_views.reserve(kScanChunk);

        std::vector<HubHitSlot> hit_slots(num_hubs);
        std::vector<uint16_t> touched_hubs;
        touched_hubs.reserve(256);
        std::vector<PendingDpItem> dp_items;
        std::vector<AlignPairTask> dp_tasks;
        std::vector<AlignPairResult> dp_res;
        std::vector<QueryBest> q_best(kScanChunk);

        auto probe_bucket = [&](uint32_t m24,
                                uint16_t q_pos,
                                uint32_t lu,
                                GlobalSeqId orig_r,
                                uint16_t end_hi) noexcept {
            const uint32_t b22 = m24 >> 2;
            const uint32_t fp2 = m24 & 3u;
            uint32_t pidx = head22[b22];
            while (pidx != kEndPosting) {
                const HubPosting hp = pool[pidx];
                if (hp.hub_idx >= end_hi) break;
                pidx = hp.next_and_fp & kEndPosting;
                if ((hp.next_and_fp >> 24) != fp2) continue;

                auto& sl = hit_slots[hp.hub_idx];
                if (!sl.touched) {
                    sl.touched = 1;
                    touched_hubs.push_back(hp.hub_idx);
                    const auto& mh = mega_hubs[hp.hub_idx];
                    sl.len_ok = (mh.rep_gid != orig_r &&
                                 pass_length_gate(lu, mh.len, prof.coverage, prof.cov_mode))
                                    ? 1u
                                    : 0u;
                }
                if (!sl.len_ok) continue;

                const int16_t d = static_cast<int16_t>(
                    std::clamp<int32_t>(static_cast<int32_t>(q_pos) - static_cast<int32_t>(hp.pos16),
                                        -32767, 32767));
                if (sl.hits0 == 0) {
                    sl.d0 = sl.min0 = sl.max0 = d;
                    sl.hits0 = 1;
                    sl.last_q0 = q_pos;
                } else if (std::abs(static_cast<int32_t>(d) - static_cast<int32_t>(sl.d0)) <= diag_tol) {
                    if (q_pos >= sl.last_q0 + 2u) {
                        ++sl.hits0;
                        sl.last_q0 = q_pos;
                        if (d < sl.min0) sl.min0 = d;
                        if (d > sl.max0) sl.max0 = d;
                    }
                } else if (sl.hits1 == 0) {
                    sl.d1 = sl.min1 = sl.max1 = d;
                    sl.hits1 = 1;
                    sl.last_q1 = q_pos;
                } else if (std::abs(static_cast<int32_t>(d) - static_cast<int32_t>(sl.d1)) <= diag_tol) {
                    if (q_pos >= sl.last_q1 + 2u) {
                        ++sl.hits1;
                        sl.last_q1 = q_pos;
                        if (d < sl.min1) sl.min1 = d;
                        if (d > sl.max1) sl.max1 = d;
                    }
                } else if (sl.hits1 == 1) {
                    sl.d1 = sl.min1 = sl.max1 = d;
                    sl.last_q1 = q_pos;
                }
            }
        };

        #pragma omp for schedule(dynamic, 1)
        for (size_t ci = 0; ci < num_chunks; ++ci) {
            const size_t c0 = ci * kScanChunk;
            const size_t c1 = std::min<size_t>(local_n, c0 + kScanChunk);

            cand_lids.clear();
            cand_end_hi.clear();
            uint64_t tot_chars = 0;
            for (size_t u = c0; u < c1; ++u) {
                const uint8_t csz = local_seq_csz[u];
                if (csz == 0u || csz > kMaxSourceClusterSize) continue;
                const uint16_t end_hi = end_hi_for_csz[csz];
                if (end_hi == 0u) continue;
                const uint32_t lu = store.length(u);
                if (lu < 11u) continue;
                const uint32_t avail_sz = (lu < kLenCap) ? max_hub_sz_at_len[lu] : max_hub_sz_overflow;
                if (avail_sz < calc_req_hub_sz(csz)) continue;
                cand_lids.push_back(u);
                cand_end_hi.push_back(end_hi);
                tot_chars += lu + 128ULL;
            }
            const size_t n_cand = cand_lids.size();
            if (n_cand == 0) continue;

            scan_arena.reset();
            scan_arena.ensure_capacity(static_cast<size_t>(tot_chars + 65536ULL));
            cand_views.resize(n_cand);
            for (size_t qi = 0; qi < n_cand; ++qi) {
                cand_views[qi] = store.decode_local_into_arena(cand_lids[qi], scan_arena);
            }

            dp_items.clear();
            dp_tasks.clear();

            for (size_t qi = 0; qi < n_cand; ++qi) {
                q_best[qi] = QueryBest{};
                const std::string_view seq_u = cand_views[qi];
                const uint32_t lu = static_cast<uint32_t>(seq_u.size());
                if (lu < 8u) continue;

                const GlobalSeqId orig_r = inout_rep_local[static_cast<size_t>(cand_lids[qi])];
                const uint16_t end_hi = cand_end_hi[qi];
                uint32_t rw15 = 0, run15 = 0;
                const size_t lim = std::min<size_t>(seq_u.size(), 65533u + 7u);
                const bool stride2 = (lu > 200u);

                for (size_t p = 0; p < lim; ++p) {
                    const uint8_t c15 = lut15[static_cast<unsigned char>(seq_u[p])];
                    if (c15 == kInvalidResidue) { run15 = 0; rw15 = 0; continue; }
                    rw15 = (rw15 << 4) | c15;
                    if (++run15 < 8u) continue;
                    if (stride2 && ((p & 1u) != 0u)) continue;
                    const uint32_t m24 = mix_key24(extract_spaced6(rw15));
                    if (((present_ptr[m24 >> 6] >> (m24 & 63u)) & 1ULL) == 0ULL) continue;
                    probe_bucket(m24, static_cast<uint16_t>(p - 7u), lu, orig_r, end_hi);
                }
                if (touched_hubs.empty()) continue;

                struct TopCand {
                    uint16_t hits;
                    uint16_t hi;
                    int16_t mid_diag;
                    uint16_t bw;
                };
                TopCand top4[4];
                size_t n_top = 0;
                for (uint16_t hi : touched_hubs) {
                    auto& sl = hit_slots[hi];
                    const bool use0 = (sl.hits0 >= sl.hits1);
                    const uint16_t bh = use0 ? sl.hits0 : sl.hits1;
                    if (bh >= 2u) {
                        const int32_t mn = use0 ? sl.min0 : sl.min1;
                        const int32_t mx = use0 ? sl.max0 : sl.max1;
                        const int16_t mid_d = static_cast<int16_t>((mn + mx) / 2);
                        const uint16_t bw = std::max<uint16_t>(
                            prof.band_width,
                            static_cast<uint16_t>(std::min<int32_t>(64, (mx - mn) + 16)));
                        const TopCand tc{bh, hi, mid_d, bw};
                        size_t ins = n_top;
                        while (ins > 0 &&
                               (tc.hits > top4[ins - 1u].hits ||
                                (tc.hits == top4[ins - 1u].hits && tc.hi < top4[ins - 1u].hi))) {
                            if (ins < 4u) top4[ins] = top4[ins - 1u];
                            --ins;
                        }
                        if (ins < 4u) {
                            top4[ins] = tc;
                            if (n_top < 4u) ++n_top;
                        }
                    }
                    sl = HubHitSlot{};
                }
                touched_hubs.clear();

                for (size_t ti = 0; ti < n_top; ++ti) {
                    const auto& tc = top4[ti];
                    const auto de = align::evaluate_anchor_diagonal(seq_u, hub_views[tc.hi], tc.mid_diag, prof);
                    if (de.decision == align::DiagDecision::Reject) continue;
                    dp_items.push_back(PendingDpItem{static_cast<uint16_t>(qi), tc.hi});
                    dp_tasks.push_back(AlignPairTask{0u, 0u, tc.mid_diag, tc.bw});
                }
            }

            if (!dp_tasks.empty()) {
                const size_t n_dp = dp_tasks.size();
                dp_res.resize(n_dp);
                align::align_banded_batch_views_simd(
                    dp_tasks.data(), dp_res.data(), n_dp,
                    [&](size_t di) noexcept {
                        const auto& it = dp_items[di];
                        return std::pair<std::string_view, std::string_view>{
                            cand_views[it.qi], hub_views[it.hi]};
                    },
                    prof.similarity, prof.coverage, prof.cov_mode, FailSpanMode::None, 1);
                local_dp += n_dp;

                std::vector<size_t> retry_idx;
                std::vector<AlignPairTask> retry_tasks;
                for (size_t di = 0; di < n_dp; ++di) {
                    if (!dp_res[di].passed && dp_tasks[di].band_width < 64u) {
                        retry_idx.push_back(di);
                        retry_tasks.push_back(AlignPairTask{0u, 0u, dp_tasks[di].diag_hint, 64u});
                    }
                }
                if (!retry_tasks.empty()) {
                    std::vector<AlignPairResult> retry_res(retry_tasks.size());
                    align::align_banded_batch_views_simd(
                        retry_tasks.data(), retry_res.data(), retry_tasks.size(),
                        [&](size_t ri) noexcept {
                            const auto& it = dp_items[retry_idx[ri]];
                            return std::pair<std::string_view, std::string_view>{
                                cand_views[it.qi], hub_views[it.hi]};
                        },
                        prof.similarity, prof.coverage, prof.cov_mode, FailSpanMode::None, 1);
                    local_dp += retry_tasks.size();
                    for (size_t ri = 0; ri < retry_tasks.size(); ++ri) {
                        if (retry_res[ri].passed) dp_res[retry_idx[ri]] = retry_res[ri];
                    }
                }

                for (size_t di = 0; di < n_dp; ++di) {
                    if (!dp_res[di].passed) continue;
                    const uint16_t qi = dp_items[di].qi;
                    const uint16_t hi = dp_items[di].hi;
                    const double margin = std::max(0.0, static_cast<double>(dp_res[di].identity - prof.similarity));
                    const double sc = static_cast<double>(mega_hubs[hi].sz) * (0.55 + 1.5 * margin);
                    auto& qb = q_best[qi];
                    if (sc > qb.score || (sc == qb.score && hi < qb.hi)) {
                        qb.score = sc;
                        qb.hi = hi;
                    }
                }

                for (size_t qi = 0; qi < n_cand; ++qi) {
                    if (q_best[qi].hi != UINT16_MAX) {
                        loc_w.push_back(RehomeWinner{
                            cand_lids[qi], mega_hubs[q_best[qi].hi].rep_gid});
                    }
                }
            }
        }
    }

    size_t tot_w = 0;
    for (const auto& v : th_winners) tot_w += v.size();
    std::vector<RehomeWinner> local_winners;
    local_winners.reserve(tot_w);
    for (auto& v : th_winners) {
        local_winners.insert(local_winners.end(), v.begin(), v.end());
        std::vector<RehomeWinner>().swap(v);
    }
    std::sort(local_winners.begin(), local_winners.end(),
              [](const RehomeWinner& a, const RehomeWinner& b) noexcept { return a.lid < b.lid; });

    io_stats.greedy_banded_dp_calls += grid.allreduce_sum_u64(local_dp);
    if (grid.allreduce_sum_u64(local_winners.size()) == 0ULL) return;

    // 6. Distributed Orphan-Free 2-Pass Commit (100% 1-hop partition idempotency!)
    std::vector<BasinCountMsg> moved_out_msgs;
    std::vector<RehomeWinner> pending_multi_reps;
    uint64_t local_committed = 0;

    for (const auto& w : local_winners) {
        const GlobalSeqId sgid = store.local_to_global_id(w.lid);
        const GlobalSeqId orig_r = inout_rep_local[static_cast<size_t>(w.lid)];
        if (orig_r == w.new_rep) continue;
        if (orig_r != sgid) {
            moved_out_msgs.push_back(BasinCountMsg{orig_r, 1ULL});
            inout_rep_local[static_cast<size_t>(w.lid)] = w.new_rep;
            ++local_committed;
        } else if (centroids_only_mode || owned_rep_sz_clamped[static_cast<size_t>(w.lid)] == 1u) {
            inout_rep_local[static_cast<size_t>(w.lid)] = w.new_rep;
            ++local_committed;
        } else if (owned_rep_sz_clamped[static_cast<size_t>(w.lid)] < kMinHubSz) {
            // `csz < kMinHubSz (16)` guarantees `r` is NOT an indexed MegaHub (`has_incoming == 0`)
            // and `w.new_rep` (`sz >= 16`) remains a root representative!
            pending_multi_reps.push_back(w);
        }
    }

    std::sort(moved_out_msgs.begin(), moved_out_msgs.end(),
              [](const BasinCountMsg& a, const BasinCountMsg& b) noexcept {
                  return a.root_gid < b.root_gid;
              });
    {
        size_t wr = 0, i = 0;
        while (i < moved_out_msgs.size()) {
            BasinCountMsg acc = moved_out_msgs[i];
            size_t j = i + 1;
            while (j < moved_out_msgs.size() && moved_out_msgs[j].root_gid == acc.root_gid) {
                acc.count += moved_out_msgs[j].count;
                ++j;
            }
            moved_out_msgs[wr++] = acc;
            i = j;
        }
        moved_out_msgs.resize(wr);
    }

    std::vector<BasinCountMsg> recv_moved;
    grid.route_2d_pods(
        moved_out_msgs.data(), moved_out_msgs.size(),
        [](const BasinCountMsg& m) noexcept { return static_cast<int>(shard_of(m.root_gid)); },
        recv_moved);
    std::sort(recv_moved.begin(), recv_moved.end(),
              [](const BasinCountMsg& a, const BasinCountMsg& b) noexcept {
                  return a.root_gid < b.root_gid;
              });

    std::unordered_map<GlobalSeqId, uint64_t> moved_out_map;
    {
        size_t i = 0;
        while (i < recv_moved.size()) {
            uint64_t cnt = recv_moved[i].count;
            size_t j = i + 1;
            while (j < recv_moved.size() && recv_moved[j].root_gid == recv_moved[i].root_gid) {
                cnt += recv_moved[j].count;
                ++j;
            }
            moved_out_map[recv_moved[i].root_gid] = cnt;
            i = j;
        }
    }

    for (const auto& w : pending_multi_reps) {
        const uint8_t csz = owned_rep_sz_clamped[static_cast<size_t>(w.lid)];
        const GlobalSeqId rgid = store.local_to_global_id(w.lid);
        const auto it = moved_out_map.find(rgid);
        const uint64_t moved_cnt = (it != moved_out_map.end()) ? it->second : 0ULL;
        if (moved_cnt == static_cast<uint64_t>(csz) - 1ULL) {
            inout_rep_local[static_cast<size_t>(w.lid)] = w.new_rep;
            ++local_committed;
        }
    }

    const uint64_t global_committed = grid.allreduce_sum_u64(local_committed);
    const double mh_sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    io_stats.intra_basin_greedy_seconds += mh_sec;
    io_stats.final_cluster_seconds += mh_sec;
    if (opts.base.verbose && grid.rank() == 0) {
        std::cerr << "  [MPI MegaHubRehome] Indexed " << num_hubs
                  << " mega-hubs; re-homed " << global_committed
                  << " small-cluster homologs in " << std::fixed << std::setprecision(3)
                  << mh_sec << " s\n";
    }
}

}  // namespace

PipelineStats DistClusteringPipeline::run_sharded(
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
        if (target_prof.similarity < 0.48f && stats.total_sequences >= 200000ULL) {
            // 4-stage geometric cascade (`0.92 -> 0.72 -> 0.54 -> target_sim`) matching single-node `s < 0.48f`
            const float p1_sim = 0.92f;
            const float p1_cov = std::max(target_prof.coverage, 0.92f);
            const uint32_t p1_m = (cascade_dense_t >= 0.5) ? 14u : 16u;
            const float p2_sim = 0.72f;
            const float p2_cov = std::max(target_prof.coverage, 0.90f);
            const uint32_t p2_m = (cascade_dense_t >= 0.5) ? 18u : 20u;
            const float p3_sim = 0.54f;
            const float p3_cov = std::max(target_prof.coverage, 0.88f);
            const uint32_t p3_m = 24u;
            cascade.push_back(CascadePassSpec{p1_sim, p1_cov, p1_m});
            cascade.push_back(CascadePassSpec{p2_sim, p2_cov, p2_m});
            cascade.push_back(CascadePassSpec{p3_sim, p3_cov, p3_m});
        } else if (target_prof.similarity < 0.62f && stats.total_sequences >= 200000ULL) {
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

    RemotePivotCache remote_pivot_cache;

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
        // On Pass 0 (`p == 0`), pass `nullptr` so strided 4,096-seq sampling matches single-node bit-for-bit!
        const double h2 = store.measure_global_renyi_h2(grid, pass_prof, (p == 0) ? nullptr : &active_lids);
        if (!is_final || (opts.base.kmer_weight_override == 0 && opts.base.alphabet_override == 0)) {
            pass_prof.configure_adaptive_schedule(
                (p == 0) ? stats.total_sequences : global_active,
                h2, opts.base.enable_length_pos_keying);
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
                      << std::setprecision(2) << h2 << ")\n"
                      << std::flush;
        }

        const int pass_nt = static_cast<int>(std::max<size_t>(1, opts.base.threads));
        std::vector<CentroidSubtreeMeta> sub_meta;
        const std::vector<CentroidSubtreeMeta>* sub_meta_ptr = nullptr;
        if (p > 0) {
            compute_active_subtree_meta(grid, store, out_local_rep_of, sub_meta, pass_nt);
            sub_meta_ptr = &sub_meta;
        }

        DistPipelineOptions pass_opts = opts;
        pass_opts.base.max_rounds_override = cascade[p].max_rounds;

        std::vector<GlobalSeqId> pass_rep_local;
        run_single_distributed_pass(
            grid, store, pass_prof, pass_opts,
            is_active, active_lids, global_active,
            sub_meta_ptr, pass_rep_local, stats, is_final, &remote_pivot_cache);

        if (p == 0) {
            out_local_rep_of = pass_rep_local;
            pass0_direct_rep = out_local_rep_of;
        } else {
            compose_cascade_assignments(grid, store.my_shard_id(), pass_rep_local, out_local_rep_of, pass_nt);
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
            grid, store, target_prof, opts, pass0_direct_rep, out_local_rep_of, stats, &remote_pivot_cache);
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

    // Distributed Mega-Hub Small-Cluster Re-Homing (`< 1 MB` MPI_Bcast of top 4,096 hubs, 0-comm scan)!
    if (opts.base.enable_final_clustering &&
        cluster_mode_runs_final(target_prof.cluster_mode)) {
        run_distributed_mega_hub_rehome(grid, store, target_prof, opts, out_local_rep_of, stats);
    }

    // Distributed `--cov-mode 1` (`CoverageMode::TargetShort`) short-fragment containment absorption!
    if (target_prof.cov_mode == CoverageMode::TargetShort &&
        opts.base.enable_final_clustering &&
        cluster_mode_runs_final(target_prof.cluster_mode)) {
        run_distributed_short_frag_absorption(grid, store, target_prof, opts, out_local_rep_of, stats);
    }

    // Compute exact global cluster counts (`total_clusters`, `singleton_clusters`, `largest_cluster_size`)
    {
        const int nthreads = static_cast<int>(std::max<size_t>(1, opts.base.threads));
        std::vector<BasinCountMsg> c_msgs(local_n);
        #pragma omp parallel for schedule(static) num_threads(nthreads) if(local_n >= 16384u)
        for (size_t i = 0; i < local_n; ++i) {
            c_msgs[i] = BasinCountMsg{out_local_rep_of[i], 1ULL};
        }
        if (c_msgs.size() >= 16384u) {
            ips2ra::parallel::sort(
                c_msgs.begin(), c_msgs.end(),
                [](const BasinCountMsg& a) noexcept { return a.root_gid; }, nthreads);
        } else {
            std::sort(c_msgs.begin(), c_msgs.end(),
                      [](const BasinCountMsg& a, const BasinCountMsg& b) noexcept {
                          return a.root_gid < b.root_gid;
                      });
        }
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
            owned_cl, nthreads);
        std::vector<BasinCountMsg>().swap(c_msgs);
        if (owned_cl.size() >= 16384u) {
            ips2ra::parallel::sort(
                owned_cl.begin(), owned_cl.end(),
                [](const BasinCountMsg& a) noexcept { return a.root_gid; }, nthreads);
        } else {
            std::sort(owned_cl.begin(), owned_cl.end(),
                      [](const BasinCountMsg& a, const BasinCountMsg& b) noexcept {
                          return a.root_gid < b.root_gid;
                      });
        }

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
    if (unique_reps.size() >= 16384u && nthreads > 1) {
        ips2ra::parallel::sort(
            unique_reps.begin(), unique_reps.end(), [](GlobalSeqId x) noexcept { return x; }, nthreads);
    } else {
        std::sort(unique_reps.begin(), unique_reps.end());
    }
    unique_reps.erase(std::unique(unique_reps.begin(), unique_reps.end()), unique_reps.end());

    PulledPackedSeqBatch rep_nb;
    store.pull_names_batch_for_gids(grid, unique_reps.data(), unique_reps.size(), rep_nb, nthreads);

    auto rep_name_view = [&](GlobalSeqId rgid) noexcept -> std::string_view {
        const auto it = std::lower_bound(unique_reps.begin(), unique_reps.end(), rgid);
        const size_t slot = static_cast<size_t>(it - unique_reps.begin());
        return std::string_view(
            reinterpret_cast<const char*>(rep_nb.packed_ptr(slot)), rep_nb.packed_size(slot));
    };

    uint64_t my_total_bytes = 0;
    #pragma omp parallel for schedule(static) num_threads(nthreads) reduction(+:my_total_bytes)
    for (size_t i = 0; i < local_n; ++i) {
        const std::string_view m_name = store.local_name(i);
        const size_t m_len = !m_name.empty() ? m_name.size() : std::to_string(store.global_id_offset() + i).size();
        const std::string_view r_name = rep_name_view(local_rep_of[i]);
        const size_t r_len = !r_name.empty() ? r_name.size() : std::to_string(store.canonical_ordinal(local_rep_of[i])).size();
        my_total_bytes += m_len + r_len + 2ULL;
    }

    // Stream <= 4M-row waves (`~110 MiB` formatted text per rank) through Zero-MPI-IO `GridPosixWaveWriter`!
    constexpr size_t kRowWave = 4ULL << 20;
    const uint64_t max_local_n = grid.allreduce_max_u64(local_n);
    const size_t num_row_waves =
        static_cast<size_t>(std::max<uint64_t>(1ULL, (max_local_n + kRowWave - 1ULL) / kRowWave));

    GridPosixWaveWriter writer(
        grid, output_path, my_total_bytes, local_n, sharded_output, "part", ".tsv", "cluster_tsv");

    std::vector<std::string> th_bufs(static_cast<size_t>(nthreads));
    std::string wave_buf;
    for (size_t w = 0; w < num_row_waves; ++w) {
        const size_t w0 = std::min<size_t>(local_n, w * kRowWave);
        const size_t w1 = std::min<size_t>(local_n, w0 + kRowWave);
        wave_buf.clear();
        if (w0 < w1) {
            const size_t wn = w1 - w0;
            #pragma omp parallel for schedule(static) num_threads(nthreads)
            for (int tid = 0; tid < nthreads; ++tid) {
                std::string& lb = th_bufs[static_cast<size_t>(tid)];
                lb.clear();
                const size_t beg = w0 + (wn * static_cast<size_t>(tid)) / static_cast<size_t>(nthreads);
                const size_t end = w0 + (wn * static_cast<size_t>(tid + 1)) / static_cast<size_t>(nthreads);
                const size_t est_b = (end - beg) * 32u + 4096u;
                if (lb.capacity() < est_b) lb.reserve(est_b);
                for (size_t i = beg; i < end; ++i) {
                    std::string_view m_name = store.local_name(i);
                    std::string fallback_m;
                    if (m_name.empty()) {
                        fallback_m = std::to_string(store.global_id_offset() + i);
                        m_name = fallback_m;
                    }
                    std::string_view r_name = rep_name_view(local_rep_of[i]);
                    std::string fallback_r;
                    if (r_name.empty()) {
                        fallback_r = std::to_string(store.canonical_ordinal(local_rep_of[i]));
                        r_name = fallback_r;
                    }
                    if (fmt == OutputFormat::MmseqsRepMember) {
                        lb.append(r_name); lb.push_back('\t'); lb.append(m_name); lb.push_back('\n');
                    } else {
                        lb.append(m_name); lb.push_back('\t'); lb.append(r_name); lb.push_back('\n');
                    }
                }
            }
            size_t tot_wb = 0;
            for (const auto& s : th_bufs) tot_wb += s.size();
            if (wave_buf.capacity() < tot_wb) wave_buf.reserve(tot_wb);
            for (const auto& s : th_bufs) wave_buf.append(s);
        }
        writer.write_wave(wave_buf.data(), wave_buf.size());
    }
    writer.close();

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
    {
        std::vector<std::vector<uint64_t>> th_r(static_cast<size_t>(nthreads));
        #pragma omp parallel num_threads(nthreads)
        {
            const int tid = omp_get_thread_num();
            auto& loc = th_r[static_cast<size_t>(tid)];
            #pragma omp for schedule(static)
            for (size_t i = 0; i < local_n; ++i) {
                if (local_rep_of[i] == store.local_to_global_id(i)) {
                    loc.push_back(i);
                }
            }
        }
        size_t tot_r = 0;
        for (const auto& v : th_r) tot_r += v.size();
        rep_lids.reserve(tot_r);
        for (const auto& v : th_r) rep_lids.insert(rep_lids.end(), v.begin(), v.end());
    }

    const size_t num_local_reps = rep_lids.size();
    uint64_t my_total_bytes = 0;
    #pragma omp parallel for schedule(static) num_threads(nthreads) reduction(+:my_total_bytes)
    for (size_t k = 0; k < num_local_reps; ++k) {
        const uint64_t lid = rep_lids[k];
        const std::string_view nm = store.local_name(lid);
        const size_t nm_len = !nm.empty() ? nm.size() : std::to_string(store.global_id_offset() + lid).size();
        size_t d_extra = 0;
        if (has_descs) {
            const std::string_view dv = store.local_description(lid);
            if (!dv.empty()) d_extra = 1u + dv.size();
        }
        // '>' + name + [' ' + desc] + '\n' + seq + '\n'
        my_total_bytes += 1ULL + nm_len + d_extra + 1ULL + store.length(lid) + 1ULL;
    }

    // Stream <= 512K-rep waves (`~180 MiB` peak buffer vs 62 GiB full-buffer on 707M!) through Zero-MPI-IO writer!
    constexpr size_t kRepWave = 512ULL << 10;
    const uint64_t max_local_reps = grid.allreduce_max_u64(num_local_reps);
    const size_t num_rep_waves =
        static_cast<size_t>(std::max<uint64_t>(1ULL, (max_local_reps + kRepWave - 1ULL) / kRepWave));

    GridPosixWaveWriter writer(
        grid, fasta_output_path, my_total_bytes, num_local_reps,
        sharded_output, "rep_part", ".fasta", "rep_fasta");

    std::vector<std::string> th_bufs(static_cast<size_t>(nthreads));
    std::string wave_buf;
    for (size_t w = 0; w < num_rep_waves; ++w) {
        const size_t w0 = std::min<size_t>(num_local_reps, w * kRepWave);
        const size_t w1 = std::min<size_t>(num_local_reps, w0 + kRepWave);
        wave_buf.clear();
        if (w0 < w1) {
            const size_t wn = w1 - w0;
            #pragma omp parallel for schedule(static) num_threads(nthreads)
            for (int tid = 0; tid < nthreads; ++tid) {
                std::string& lb = th_bufs[static_cast<size_t>(tid)];
                lb.clear();
                ScratchArena f_arena(1ULL << 20);
                const size_t beg = w0 + (wn * static_cast<size_t>(tid)) / static_cast<size_t>(nthreads);
                const size_t end = w0 + (wn * static_cast<size_t>(tid + 1)) / static_cast<size_t>(nthreads);
                size_t est_b = 4096u;
                for (size_t k = beg; k < end; ++k) est_b += store.length(rep_lids[k]) + 48u;
                if (lb.capacity() < est_b) lb.reserve(est_b);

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
            size_t tot_wb = 0;
            for (const auto& s : th_bufs) tot_wb += s.size();
            if (wave_buf.capacity() < tot_wb) wave_buf.reserve(tot_wb);
            for (const auto& s : th_bufs) wave_buf.append(s);
        }
        writer.write_wave(wave_buf.data(), wave_buf.size());
    }
    writer.close();

    return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
}

}  // namespace yclust::mpi

#endif  // YCLUST_HAS_MPI

