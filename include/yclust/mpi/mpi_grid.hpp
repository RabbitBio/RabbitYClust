#pragma once

#ifdef YCLUST_HAS_MPI

#include "yclust/core/arena.hpp"
#include "yclust/core/types.hpp"

#include <mpi.h>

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

// RAII MPI lifecycle helper: initializes MPI_THREAD_FUNNELED only if MPI is not yet initialized.
class MpiSession {
public:
    MpiSession(int* argc, char*** argv);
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

// Packed variable-length 5-bit sequence response returned by `MpiGrid::pull_5bit_sequences`.
struct PulledPackedSeqBatch {
    std::vector<GlobalSeqId> gids;          // Sorted unique GlobalSeqIds matching caller's request order
    std::vector<uint32_t> residue_lengths;  // Exact amino-acid lengths (`0 .. 2^32-1`)
    std::vector<uint64_t> byte_offsets;     // Size `gids.size() + 1` into `packed_bytes`
    std::vector<uint8_t> packed_bytes;      // Concatenated 5-bit packed slices (`ceil(5*len/8)` bytes each)

    size_t size() const noexcept { return gids.size(); }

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
    explicit MpiGrid(MPI_Comm comm = MPI_COMM_WORLD, int group_size_hint = 0);
    ~MpiGrid();

    MpiGrid(const MpiGrid&) = delete;
    MpiGrid& operator=(const MpiGrid&) = delete;

    MPI_Comm comm() const noexcept { return base_comm_; }
    MPI_Comm col_comm() const noexcept { return col_comm_; }
    MPI_Comm row_comm() const noexcept { return row_comm_; }

    int rank() const noexcept { return rank_; }
    int size() const noexcept { return size_; }
    int num_groups() const noexcept { return num_groups_; }
    int min_lanes() const noexcept { return min_lanes_; }
    int my_group() const noexcept { return my_grp_; }
    int my_lane() const noexcept { return my_lane_; }
    int my_group_size() const noexcept { return my_grp_size_; }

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

    // 2 GiB-safe byte exchange over a bounded sub-communicator (`col_comm_` or `row_comm_`).
    static void exchange_comm_bytes(MPI_Comm sub_comm,
                                    const std::vector<uint64_t>& send_counts,
                                    const uint8_t* send_buf,
                                    std::vector<uint64_t>& out_recv_counts,
                                    std::vector<uint8_t>& out_recv_buf);

    // Route variable-length pre-bucketed payloads `send_buf` (`send_counts[dst_rank]` bytes for `dst_rank in 0..P-1`)
    // across all `P` ranks using strictly 2D sub-communicators (`col_comm_` -> `row_comm_` -> tail handoff).
    // Output `out_recv_buf` contains all bytes destined for `this->rank()`.
    void route_2d_variable_bytes(const std::vector<uint64_t>& send_counts_per_rank,
                                 const uint8_t* send_buf,
                                 std::vector<uint8_t>& out_recv_buf) const;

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
        // Pack `(uint32_t dst_rank)` envelope is avoided by grouping by `dst_rank` first; inside the 2D router
        // each contiguous destination run carries a compact 12-byte `(dst_rank, byte_len)` frame header so
        // arbitrary fixed or variable records share ONE battle-tested 2D chunked transport!
        std::vector<uint64_t> rank_counts(static_cast<size_t>(size_), 0);
        for (size_t i = 0; i < count; ++i) {
            const int d = static_cast<int>(dst_fn(items[i]));
            ++rank_counts[static_cast<size_t>(d)];
        }
        std::vector<uint64_t> rank_offs(static_cast<size_t>(size_ + 1), 0);
        for (int r = 0; r < size_; ++r) {
            rank_offs[static_cast<size_t>(r + 1)] =
                rank_offs[static_cast<size_t>(r)] + rank_counts[static_cast<size_t>(r)];
        }

        std::vector<T> grouped(count);
        {
            std::vector<uint64_t> wr = rank_offs;
            for (size_t i = 0; i < count; ++i) {
                const int d = static_cast<int>(dst_fn(items[i]));
                grouped[static_cast<size_t>(wr[static_cast<size_t>(d)]++)] = items[i];
            }
        }
        (void)omp_threads;

        std::vector<uint64_t> byte_counts(static_cast<size_t>(size_), 0);
        for (int r = 0; r < size_; ++r) {
            byte_counts[static_cast<size_t>(r)] = rank_counts[static_cast<size_t>(r)] * sizeof(T);
        }

        std::vector<uint8_t> raw_recv;
        route_2d_variable_bytes(
            byte_counts,
            reinterpret_cast<const uint8_t*>(grouped.data()),
            raw_recv);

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
                             PulledPackedSeqBatch& out_batch) const;

private:
    int relay_lane_for_coord(GridCoord dst) const noexcept {
        return (dst.lane < min_lanes_) ? dst.lane : (dst.grp % min_lanes_);
    }

    MPI_Comm base_comm_ = MPI_COMM_NULL;
    MPI_Comm col_comm_ = MPI_COMM_NULL;
    MPI_Comm row_comm_ = MPI_COMM_NULL;

    int rank_ = 0;
    int size_ = 1;
    int num_groups_ = 1;
    int min_lanes_ = 1;
    int rem_groups_ = 0;
    int my_grp_ = 0;
    int my_lane_ = 0;
    int my_grp_size_ = 1;
};

}  // namespace yclust::mpi

#endif  // YCLUST_HAS_MPI
