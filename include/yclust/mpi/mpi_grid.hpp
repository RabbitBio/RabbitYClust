#pragma once

#ifdef YCLUST_HAS_MPI

#include "yclust/core/arena.hpp"
#include "yclust/core/types.hpp"
#include "yclust/mpi/pipeline_metrics.hpp"

#include <mpi.h>
#include <omp.h>

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <functional>
#include <stdexcept>
#include <string_view>
#include <type_traits>
#include <utility>
#include <vector>

namespace yclust::mpi {

// Signal only after every participant has taken the same error branch.
// The canonical command loop can then receive the coordinator's stop command.
struct CollectiveValidationError : std::logic_error {
    using std::logic_error::logic_error;
};

// RMA cache misses may originate from an OpenMP reader. Other jobs keep FUNNELED.
class MpiSession {
public:
    MpiSession(int* argc, char*** argv, int required = MPI_THREAD_FUNNELED);
    ~MpiSession();

    MpiSession(const MpiSession&) = delete;
    MpiSession& operator=(const MpiSession&) = delete;

    int world_rank() const noexcept { return rank_; }
    int world_size() const noexcept { return size_; }
    int thread_level() const noexcept { return provided_; }

private:
    bool owns_init_ = false;
    int provided_ = MPI_THREAD_SINGLE;
    int rank_ = 0;
    int size_ = 1;
};

struct GridCoord {
    int grp = 0;
    int lane = 0;
};

// Accumulated per rank on the MPI thread. A transfer may run concurrently
// with computation. wait_s is a subset of request_s + reply_s, not exposed
// pipeline latency.
struct BucketTransferStats {
    double request_s = 0;  // Descriptor checks, counts and request exchange.
    double pack_s = 0;     // Owner lookup, packing, reply allocation and checks.
    double reply_s = 0;    // Direct exchange into the final buffer, no unpack.
    double wait_s = 0;     // Time inside MPI_Wait for the two Ialltoallv calls.
};

// Packed variable-length 5-bit sequence response returned by `MpiGrid::pull_5bit_sequences`.
struct PulledPackedSeqBatch {
    std::vector<GlobalSeqId> gids;          // Sorted unique GlobalSeqIds matching caller's request order
    std::vector<uint32_t> residue_lengths;  // Exact amino-acid lengths (`0 .. 2^32-1`)
    std::vector<uint64_t> byte_offsets;     // Size `gids.size() + 1` into `packed_bytes`
    std::vector<uint8_t> packed_bytes;      // Concatenated 5-bit packed slices (`ceil(5*len/8)` bytes each)

    size_t size() const noexcept { return gids.size(); }
    bool empty() const noexcept { return gids.empty(); }

    const uint8_t* packed_ptr(size_t idx) const noexcept {
        return packed_bytes.data() + byte_offsets[idx];
    }
    size_t packed_size(size_t idx) const noexcept {
        return static_cast<size_t>(byte_offsets[idx + 1] - byte_offsets[idx]);
    }
};

// Topology-aware 2D Grid Collective Layer (`G` groups x `Q` or `Q+1` lanes, degree <= ceil(sqrt(P)) + 1):
// - Eliminates flat `MPI_Alltoallv(MPI_COMM_WORLD)` O(P^2) queue-pair explosion at P = 20,000 nodes.
// - Handles arbitrary / prime rank counts `P` cleanly with ragged tail-lane handoff.
// - Automatically chunks large transfers (> 1 GiB) so 32-bit `int` MPI count/displ overflow NEVER occurs.
// - Provides 2D relay-deduplicated 5-bit sequence pulls so hot mega-hub pivots cross inter-group links ONCE per group.
class MpiGrid {
public:
    explicit MpiGrid(MPI_Comm comm = MPI_COMM_WORLD,
                     int group_size_hint = 0,
                     int max_shm_group_size = 0);
    ~MpiGrid();

    MpiGrid(const MpiGrid&) = delete;
    MpiGrid& operator=(const MpiGrid&) = delete;

    MPI_Comm comm() const noexcept { return base_comm_; }
    MPI_Comm col_comm() const noexcept { return col_comm_; }
    MPI_Comm row_comm() const noexcept { return row_comm_; }
    MPI_Comm shm_comm() const noexcept { return shm_comm_; }
    PipelineMetrics& metrics() const noexcept { return metrics_; }

    int rank() const noexcept { return rank_; }
    int size() const noexcept { return size_; }
    int num_groups() const noexcept { return num_groups_; }
    int min_lanes() const noexcept { return min_lanes_; }
    int my_group() const noexcept { return my_grp_; }
    int my_lane() const noexcept { return my_lane_; }
    int my_group_size() const noexcept { return my_grp_size_; }

    int shm_rank() const noexcept { return shm_rank_; }
    int shm_size() const noexcept { return shm_size_; }
    int host_size() const noexcept { return host_size_; }
    int num_nodes() const noexcept { return num_nodes_; }
    int shm_node_id() const noexcept { return shm_node_id_; }
    bool shm_ranks_contiguous() const noexcept { return shm_ranks_contiguous_; }
    int shm_to_world_rank(int sr) const noexcept { return shm_to_world_[static_cast<size_t>(sr)]; }
    int world_to_shm_rank(int wr) const noexcept {
        return (wr >= 0 && wr < size_) ? world_to_shm_[static_cast<size_t>(wr)] : -1;
    }
    bool is_same_shm_node(int wr) const noexcept { return world_to_shm_rank(wr) >= 0; }

    GridCoord rank_to_coord(int world_rank) const noexcept {
        const int split = rem_groups_ * (min_lanes_ + 1);
        if (world_rank < split) {
            const int w = min_lanes_ + 1;
            return GridCoord{world_rank / w, world_rank % w};
        }
        const int rem = world_rank - split;
        return GridCoord{rem_groups_ + (rem / min_lanes_), rem % min_lanes_};
    }

    int coord_to_rank(int grp, int lane) const noexcept {
        if (grp < rem_groups_) {
            return grp * (min_lanes_ + 1) + lane;
        }
        return rem_groups_ * (min_lanes_ + 1) + (grp - rem_groups_) * min_lanes_ + lane;
    }

    void barrier() const;

    uint64_t allreduce_sum_u64(uint64_t val) const;
    uint64_t allreduce_max_u64(uint64_t val) const;
    double allreduce_max_f64(double val) const;
    void allreduce_sum_u64_array(const uint64_t* send_vals, uint64_t* recv_vals, size_t count) const;
    uint64_t exscan_sum_u64(uint64_t val) const;

    // 64-bit safe chunked point-to-point byte transfer over `comm` (`<= 512 MiB` slices per MPI tag).
    static void sendrecv_bytes(MPI_Comm comm,
                               int send_peer,
                               const void* send_ptr,
                               uint64_t send_bytes,
                               int recv_peer,
                               void* recv_ptr,
                               uint64_t recv_bytes,
                               int base_tag = 3100);

    // 2 GiB-safe byte exchange over a bounded sub-communicator (`col_comm_` or `row_comm_`).
    static void exchange_comm_bytes(MPI_Comm sub_comm,
                                    const std::vector<uint64_t>& send_counts,
                                    const uint8_t* send_buf,
                                    std::vector<uint64_t>& out_recv_counts,
                                    std::vector<uint8_t>& out_recv_buf,
                                    PipelineMetrics* metrics = nullptr);

    // Route variable-length pre-bucketed payloads `send_buf` (`send_counts[dst_rank]` bytes for `dst_rank in 0..P-1`)
    // across all `P` ranks using strictly 2D sub-communicators (`col_comm_` -> `row_comm_` -> tail handoff).
    // Output `out_recv_buf` contains all bytes destined for `this->rank()`.
    void route_2d_variable_bytes(const std::vector<uint64_t>& send_counts_per_rank,
                                 const uint8_t* send_buf,
                                 std::vector<uint8_t>& out_recv_buf,
                                 int omp_threads = 1) const;

    // Route fixed-size trivially-copyable structs `items` across all `P` ranks via 2D grid routing.
    // `dst_fn(const T&)` returns destination rank in `[0, size())`.
    template <typename T, typename DstFn>
    void route_2d_pods(const T* items,
                       size_t count,
                       DstFn&& dst_fn,
                       std::vector<T>& out_received,
                       int omp_threads = 1) const {
        static_assert(std::is_trivially_copyable_v<T>, "route_2d_pods requires trivially copyable T");
        if (size_ <= 1) {
            out_received.assign(items, items + count);
            return;
        }
        // Group by `dst_rank` in deterministic static thread slices (exact same order as serial `0..count-1`!),
        // and release `grouped` BEFORE resizing `out_received` to cut multi-GiB peak memory by 33%!
        const int nt = (omp_threads > 1 && count >= 65536u) ? omp_threads : 1;
        const size_t p_sz = static_cast<size_t>(size_);
        std::vector<uint64_t> rank_counts(p_sz, 0);
        std::vector<T> grouped(count);

        if (nt == 1) {
            for (size_t i = 0; i < count; ++i) {
                const int d = static_cast<int>(dst_fn(items[i]));
                ++rank_counts[static_cast<size_t>(d)];
            }
            std::vector<uint64_t> wr(p_sz, 0);
            uint64_t acc = 0;
            for (size_t r = 0; r < p_sz; ++r) {
                wr[r] = acc;
                acc += rank_counts[r];
            }
            for (size_t i = 0; i < count; ++i) {
                const int d = static_cast<int>(dst_fn(items[i]));
                grouped[static_cast<size_t>(wr[static_cast<size_t>(d)]++)] = items[i];
            }
        } else {
            std::vector<uint64_t> th_cnt(static_cast<size_t>(nt) * p_sz, 0);
            #pragma omp parallel for schedule(static) num_threads(nt)
            for (int tid = 0; tid < nt; ++tid) {
                const size_t beg = (count * static_cast<size_t>(tid)) / static_cast<size_t>(nt);
                const size_t end = (count * static_cast<size_t>(tid + 1)) / static_cast<size_t>(nt);
                uint64_t* lc = th_cnt.data() + static_cast<size_t>(tid) * p_sz;
                for (size_t i = beg; i < end; ++i) {
                    const int d = static_cast<int>(dst_fn(items[i]));
                    ++lc[static_cast<size_t>(d)];
                }
            }
            std::vector<uint64_t> th_off(static_cast<size_t>(nt) * p_sz, 0);
            uint64_t acc = 0;
            for (size_t r = 0; r < p_sz; ++r) {
                uint64_t rc = 0;
                for (int t = 0; t < nt; ++t) {
                    th_off[static_cast<size_t>(t) * p_sz + r] = acc + rc;
                    rc += th_cnt[static_cast<size_t>(t) * p_sz + r];
                }
                rank_counts[r] = rc;
                acc += rc;
            }
            #pragma omp parallel for schedule(static) num_threads(nt)
            for (int tid = 0; tid < nt; ++tid) {
                const size_t beg = (count * static_cast<size_t>(tid)) / static_cast<size_t>(nt);
                const size_t end = (count * static_cast<size_t>(tid + 1)) / static_cast<size_t>(nt);
                uint64_t* wr = th_off.data() + static_cast<size_t>(tid) * p_sz;
                for (size_t i = beg; i < end; ++i) {
                    const int d = static_cast<int>(dst_fn(items[i]));
                    grouped[static_cast<size_t>(wr[static_cast<size_t>(d)]++)] = items[i];
                }
            }
        }

        std::vector<uint64_t> byte_counts(p_sz, 0);
        for (size_t r = 0; r < p_sz; ++r) {
            byte_counts[r] = rank_counts[r] * sizeof(T);
        }

        std::vector<uint8_t> raw_recv;
        route_2d_variable_bytes(
            byte_counts,
            reinterpret_cast<const uint8_t*>(grouped.data()),
            raw_recv,
            omp_threads);
        std::vector<T>().swap(grouped);

        const size_t recv_n = raw_recv.size() / sizeof(T);
        out_received.resize(recv_n);
        if (recv_n > 0) {
            std::memcpy(out_received.data(), raw_recv.data(), recv_n * sizeof(T));
        }
    }

    // Pull 5-bit packed sequences for a sorted & unique list of `req_gids` (`GlobalSeqId`s).
    // - Local sequences (`shard_of(gid) == rank()`) are fetched directly via `local_lookup_fn` with 0 MPI bytes!
    // - Remote sequences are deduplicated inside each `col_comm_` relay lane so hot pivots traverse `row_comm_` ONCE!
    // `local_lookup_fn(uint64_t local_id, uint32_t& out_res_len, const uint8_t*& out_ptr, size_t& out_bytes)`
    using LocalPackedLookupFn =
        std::function<void(uint64_t, uint32_t&, const uint8_t*&, size_t&)>;

    void pull_5bit_sequences(const GlobalSeqId* sorted_unique_req_gids,
                             size_t req_count,
                             const LocalPackedLookupFn& local_lookup_fn,
                             PulledPackedSeqBatch& out_batch,
                             int omp_threads = 1) const;

    // Single-group collective, including ranks with no requests. Supply sorted,
    // unique remote gids and exact residue_lengths in [1, 65534]. Each rank may
    // request up to (8 Mi records)/size() and (1 GiB packed bytes)/size().
    // Owners must provide a thread-safe lookup that rejects invalid local IDs.
    // The reply lands directly in batch.packed_bytes in the input order.
    // All ranks must choose the same transport. With nonblocking enabled,
    // the MPI thread progresses both exchanges while workers use the other
    // window. All requests complete before this method returns.
    void pull_known_5bit_sequences(PulledPackedSeqBatch& batch,
                                   const LocalPackedLookupFn& local_lookup_fn,
                                   int omp_threads = 1,
                                   BucketTransferStats* stats = nullptr,
                                   bool nonblocking = false,
                                   int concurrent_rank_threads = 0) const;

private:
    int relay_lane_for_coord(GridCoord dst) const noexcept {
        return (dst.lane < min_lanes_) ? dst.lane : (dst.grp % min_lanes_);
    }

    MPI_Comm base_comm_ = MPI_COMM_NULL;
    MPI_Comm col_comm_ = MPI_COMM_NULL;
    MPI_Comm row_comm_ = MPI_COMM_NULL;
    MPI_Comm shm_comm_ = MPI_COMM_NULL;

    int rank_ = 0;
    int size_ = 1;
    int num_groups_ = 1;
    int min_lanes_ = 1;
    int rem_groups_ = 0;
    int my_grp_ = 0;
    int my_lane_ = 0;
    int my_grp_size_ = 1;

    int shm_rank_ = 0;
    int shm_size_ = 1, host_size_ = 1;
    int num_nodes_ = 1;
    int shm_node_id_ = 0;
    bool shm_ranks_contiguous_ = true;
    std::vector<int> shm_to_world_;
    std::vector<int> world_to_shm_;
    mutable PipelineMetrics metrics_;
    mutable ScratchArena known_reply_scratch_{0};
};

}  // namespace yclust::mpi

#endif  // YCLUST_HAS_MPI
