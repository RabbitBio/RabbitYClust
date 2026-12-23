#include "yclust/mpi/mpi_grid.hpp"

#ifdef YCLUST_HAS_MPI

#include "ips2ra.hpp"
#include "yclust/mpi/bucket_pipeline.hpp"

#include <cmath>
#include <cstdio>
#include <iomanip>
#include <iostream>
#include <memory>
#include <new>
#include <numeric>
#include <sstream>
#include <sys/resource.h>

namespace yclust::mpi {

namespace {

constexpr uint64_t kMaxSingleAlltoallBytes = 1ULL << 30;  // 1 GiB safe ceiling (< INT32_MAX = 2 GiB)
constexpr size_t   kP2PChunkBytes          = 1ULL << 29;  // 512 MiB slice for multi-GiB point-to-point fallback

#pragma pack(push, 1)
struct RoutedFrameHeader {
    uint32_t dst_rank;
    uint64_t payload_bytes;
};

struct PackedSeqFrameHeader {
    GlobalSeqId gid;
    uint32_t residue_len;
    uint32_t packed_bytes;
};

struct PullOwnerReq {
    GlobalSeqId gid;
    uint32_t relay_world_rank;
    uint32_t pad;
};
#pragma pack(pop)

static_assert(sizeof(RoutedFrameHeader) == 12, "RoutedFrameHeader must be 12 bytes");
static_assert(sizeof(PackedSeqFrameHeader) == 16, "PackedSeqFrameHeader must be 16 bytes");
static_assert(sizeof(PullOwnerReq) == 16, "PullOwnerReq must be 16 bytes");

// Use this for a single communication call. Multi-call timing scopes below
// count the posted sends, receives, waits and reductions separately.
PipelineMetrics::MpiCall grid_call(PipelineMetrics* metrics, int control_ranks = 0) noexcept {
    if (metrics) metrics->add_grid_calls(1);
    return PipelineMetrics::MpiCall(metrics, control_ranks);
}

void sendrecv_large_bytes(MPI_Comm comm,
                          PipelineMetrics& metrics,
                          int send_peer,
                          const uint8_t* send_ptr,
                          uint64_t send_bytes,
                          int recv_peer,
                          uint8_t* recv_ptr,
                          uint64_t recv_bytes) {
    uint64_t s_off = 0;
    uint64_t r_off = 0;
    int tag = 3100;
    while (s_off < send_bytes || r_off < recv_bytes) {
        MPI_Request reqs[2];
        int nreq = 0;
        if (r_off < recv_bytes && recv_peer != MPI_PROC_NULL) {
            const int chunk = static_cast<int>(std::min<uint64_t>(kP2PChunkBytes, recv_bytes - r_off));
            MPI_Irecv(recv_ptr + r_off, chunk, MPI_BYTE, recv_peer, tag, comm, &reqs[nreq++]);
            r_off += static_cast<uint64_t>(chunk);
        }
        if (s_off < send_bytes && send_peer != MPI_PROC_NULL) {
            const int chunk = static_cast<int>(std::min<uint64_t>(kP2PChunkBytes, send_bytes - s_off));
            MPI_Isend(send_ptr + s_off, chunk, MPI_BYTE, send_peer, tag, comm, &reqs[nreq++]);
            metrics.add_route_message(chunk);
            s_off += static_cast<uint64_t>(chunk);
        }
        if (nreq > 0) {
            MPI_Waitall(nreq, reqs, MPI_STATUSES_IGNORE);
            metrics.add_grid_calls(nreq + 1);
        }
        ++tag;
    }
}

}  // namespace

void MpiGrid::sendrecv_bytes(MPI_Comm comm,
                             int send_peer,
                             const void* send_ptr,
                             uint64_t send_bytes,
                             int recv_peer,
                             void* recv_ptr,
                             uint64_t recv_bytes,
                             int base_tag) {
    const uint8_t* sp = static_cast<const uint8_t*>(send_ptr);
    uint8_t* rp = static_cast<uint8_t*>(recv_ptr);
    uint64_t s_off = 0;
    uint64_t r_off = 0;
    int tag = base_tag;
    while (s_off < send_bytes || r_off < recv_bytes) {
        MPI_Request reqs[2];
        int nreq = 0;
        if (r_off < recv_bytes && recv_peer != MPI_PROC_NULL) {
            const int chunk = static_cast<int>(std::min<uint64_t>(kP2PChunkBytes, recv_bytes - r_off));
            MPI_Irecv(rp + r_off, chunk, MPI_BYTE, recv_peer, tag, comm, &reqs[nreq++]);
            r_off += static_cast<uint64_t>(chunk);
        }
        if (s_off < send_bytes && send_peer != MPI_PROC_NULL) {
            const int chunk = static_cast<int>(std::min<uint64_t>(kP2PChunkBytes, send_bytes - s_off));
            MPI_Isend(sp + s_off, chunk, MPI_BYTE, send_peer, tag, comm, &reqs[nreq++]);
            s_off += static_cast<uint64_t>(chunk);
        }
        if (nreq > 0) {
            MPI_Waitall(nreq, reqs, MPI_STATUSES_IGNORE);
        }
        ++tag;
    }
}

MpiSession::MpiSession(int* argc, char*** argv, int required) {
    int initialized = 0;
    MPI_Initialized(&initialized);
    if (!initialized) {
        MPI_Init_thread(argc, argv, required, &provided_);
        owns_init_ = true;
    } else {
        MPI_Query_thread(&provided_);
        owns_init_ = false;
    }
    MPI_Comm_rank(MPI_COMM_WORLD, &rank_);
    MPI_Comm_size(MPI_COMM_WORLD, &size_);
    if (static_cast<uint32_t>(size_) > kMaxGlobalShards) {
        throw std::runtime_error(
            "RabbitYClust GlobalSeqId 22-bit shard header supports up to " +
            std::to_string(kMaxGlobalShards) + " MPI ranks (requested " +
            std::to_string(size_) + ")");
    }
}

MpiSession::~MpiSession() {
    if (owns_init_) {
        int finalized = 0;
        MPI_Finalized(&finalized);
        if (!finalized) {
            MPI_Finalize();
        }
    }
}

MpiGrid::MpiGrid(MPI_Comm comm, int group_size_hint, int max_shm_group_size) {
    MPI_Comm_dup(comm, &base_comm_);
    MPI_Comm_rank(base_comm_, &rank_);
    MPI_Comm_size(base_comm_, &size_);

    if (size_ <= 1) {
        num_groups_ = 1;
        min_lanes_ = 1;
        rem_groups_ = 0;
        my_grp_ = 0;
        my_lane_ = 0;
        my_grp_size_ = 1;
        shm_rank_ = 0;
        shm_size_ = 1;
        num_nodes_ = 1;
        shm_node_id_ = 0;
        shm_ranks_contiguous_ = true;
        shm_to_world_.assign(1u, 0);
        world_to_shm_.assign(1u, 0);
        MPI_Comm_dup(base_comm_, &col_comm_);
        MPI_Comm_dup(base_comm_, &row_comm_);
        MPI_Comm_dup(base_comm_, &shm_comm_);
        return;
    }

    // Build hardware SMP shared-memory communicator (`MPI_COMM_TYPE_SHARED`) for intra-node zero-copy SHM windows
    // and node-local output aggregation across 1..100+ multi-NUMA compute nodes.
    {
        MPI_Comm raw_shm = MPI_COMM_NULL;
        MPI_Comm_split_type(base_comm_, MPI_COMM_TYPE_SHARED, rank_, MPI_INFO_NULL, &raw_shm);
        int raw_rank = 0, raw_size = 1;
        MPI_Comm_rank(raw_shm, &raw_rank);
        MPI_Comm_size(raw_shm, &raw_size);
        host_size_ = raw_size;
        if (max_shm_group_size > 0 && raw_size > max_shm_group_size) {
            MPI_Comm_split(raw_shm, raw_rank / max_shm_group_size, raw_rank, &shm_comm_);
            MPI_Comm_free(&raw_shm);
        } else {
            shm_comm_ = raw_shm;
        }
        MPI_Comm_rank(shm_comm_, &shm_rank_);
        MPI_Comm_size(shm_comm_, &shm_size_);

        shm_to_world_.assign(static_cast<size_t>(shm_size_), 0);
        MPI_Allgather(&rank_, 1, MPI_INT, shm_to_world_.data(), 1, MPI_INT, shm_comm_);
        world_to_shm_.assign(static_cast<size_t>(size_), -1);
        for (int sr = 0; sr < shm_size_; ++sr) {
            world_to_shm_[static_cast<size_t>(shm_to_world_[static_cast<size_t>(sr)])] = sr;
        }

        const int is_leader = (shm_rank_ == 0) ? 1 : 0;
        MPI_Allreduce(&is_leader, &num_nodes_, 1, MPI_INT, MPI_SUM, base_comm_);
        int prefix_nodes = 0;
        MPI_Exscan(&is_leader, &prefix_nodes, 1, MPI_INT, MPI_SUM, base_comm_);
        if (rank_ == 0) prefix_nodes = 0;
        shm_node_id_ = prefix_nodes;
        MPI_Bcast(&shm_node_id_, 1, MPI_INT, 0, shm_comm_);

        const int loc_contig =
            (shm_to_world_.back() - shm_to_world_.front() + 1 == shm_size_) ? 1 : 0;
        int glob_contig = 0;
        MPI_Allreduce(&loc_contig, &glob_contig, 1, MPI_INT, MPI_MIN, base_comm_);
        shm_ranks_contiguous_ = (glob_contig == 1);
    }

    if (group_size_hint > 0) {
        const int target_g = static_cast<int>(
            std::lround(static_cast<double>(size_) / static_cast<double>(group_size_hint)));
        num_groups_ = std::clamp(target_g, 1, size_);
    } else if (size_ <= 512) {
        // Across `<= 100` multi-NUMA compute nodes (`P <= 512` MPI ranks), a single flat group (`1 x P`)
        // achieves 1-hop zero-framing direct RDMA `MPI_Alltoallv` without 2x relay bandwidth amplification;
        // above 512 ranks, switch automatically to 2D `sqrt(P) x sqrt(P)`.
        num_groups_ = 1;
    } else {
        num_groups_ = std::max(1, static_cast<int>(std::floor(std::sqrt(static_cast<double>(size_)))));
    }

    min_lanes_ = size_ / num_groups_;
    rem_groups_ = size_ % num_groups_;

    const GridCoord me = rank_to_coord(rank_);
    my_grp_ = me.grp;
    my_lane_ = me.lane;
    my_grp_size_ = (my_grp_ < rem_groups_) ? (min_lanes_ + 1) : min_lanes_;

    MPI_Comm_split(base_comm_, my_grp_, my_lane_, &col_comm_);
    if (my_lane_ < min_lanes_) {
        MPI_Comm_split(base_comm_, my_lane_, my_grp_, &row_comm_);
    } else {
        MPI_Comm_split(base_comm_, MPI_UNDEFINED, 0, &row_comm_);
    }
}

MpiGrid::~MpiGrid() {
    int finalized = 0;
    MPI_Finalized(&finalized);
    if (!finalized) {
        if (shm_comm_ != MPI_COMM_NULL) MPI_Comm_free(&shm_comm_);
        if (row_comm_ != MPI_COMM_NULL) MPI_Comm_free(&row_comm_);
        if (col_comm_ != MPI_COMM_NULL) MPI_Comm_free(&col_comm_);
        if (base_comm_ != MPI_COMM_NULL) MPI_Comm_free(&base_comm_);
    }
}

void PipelineMetrics::report(MPI_Comm comm) try {
    if (active_) switch_to(nullptr);
    struct rusage usage{};
    if (getrusage(RUSAGE_SELF, &usage) == 0) {
        local_.rss_kib = static_cast<uint64_t>(usage.ru_maxrss);
#ifdef __APPLE__
        local_.rss_kib /= 1024;
#endif
    }

    // One fixed-size record per rank. Include ranks with no local work in
    // both timing and load distributions, even for very skewed partitions.
    static_assert(std::is_trivially_copyable_v<Snapshot>);
    int rank, size;
    MPI_Comm_rank(comm, &rank);
    MPI_Comm_size(comm, &size);
    std::vector<Snapshot> all(rank == 0 ? size : 0);
    MPI_Gather(&local_, sizeof(Snapshot), MPI_BYTE, all.data(), sizeof(Snapshot), MPI_BYTE, 0, comm);
    if (rank || !print_) return;
    if (profiling_) {
        // Emit one complete stage vector per rank, including idle stages.
        // RSS is a process high-water mark at report time, shared by all rows.
        for (int r = 0; r < size; ++r) {
            std::ostringstream rows;
            rows << std::fixed << std::setprecision(9);
            for (size_t i = 0; i < all[r].stages.size(); ++i) {
                const auto& sample = all[r].stages[i];
                rows << "[MPI traffic] rank=" << r << " stage=" << stage_name(static_cast<MetricStage>(i))
                     << " work=" << sample.work << " elapsed_s=" << sample.elapsed << " mpi_s=" << sample.mpi
                     << " sent_bytes=" << sample.sent << " recv_bytes=" << sample.received
                     << " grid_mpi_calls=" << sample.grid_calls
                     << " route_sent_bytes=" << sample.route_sent << " route_recv_bytes=" << sample.route_received
                     << " route_messages=" << sample.route_messages
                     << " max_route_message_bytes=" << sample.max_route_message
                     << " peak_rss_kib=" << all[r].rss_kib << '\n';
            }
            std::cerr << rows.str();
        }
    }
    std::ostringstream out;
    out << "[MPI metrics] peak_rss_kib_by_rank=";
    for (int r = 0; r < size; ++r) out << (r ? "," : "") << all[r].rss_kib;
    out << "\n[MPI metrics] bytes count instrumented inter-rank payloads including relay hops."
           " MPI seconds include transfer and blocking in timed calls. Stage times exclude nested stages.\n"
        << std::fixed << std::setprecision(6);
    std::vector<double> times(size);
    constexpr const char* details[] = {
        "Index", "Exchange", "Sort", "Runs", "Labels", "Prune", "Spans", "Collect", "Fetch"
    };
    static_assert(sizeof(details) / sizeof(*details) == static_cast<size_t>(MetricDetail::Count));
    for (size_t i = 0; i < local_.details.size(); ++i) {
        for (int r = 0; r < size; ++r) times[r] = all[r].details[i];
        std::sort(times.begin(), times.end());
        if (times.back() == 0) continue;
        out << "[MPI buckets] step=" << details[i] << " max_s=" << times.back()
            << " median_s=" << (times[(size-1)/2] + times[size/2]) * 0.5
            << " min_s=" << times.front() << '\n';
    }
    for (size_t i = 0; i < local_.stages.size(); ++i) {
        uint64_t work = 0, sent = 0, received = 0;
        Sample peak{};
        for (int r = 0; r < size; ++r) {
            const auto& sample = all[r].stages[i];
            work += sample.work;
            sent += sample.sent;
            received += sample.received;
            peak.work = std::max(peak.work, sample.work);
            peak.max_batch = std::max(peak.max_batch, sample.max_batch);
            peak.sent = std::max(peak.sent, sample.sent);
            peak.received = std::max(peak.received, sample.received);
            peak.mpi = std::max(peak.mpi, sample.mpi);
            times[r] = sample.elapsed;
        }
        std::sort(times.begin(), times.end());
        if (!work && !sent && !received && !times.back()) continue;
        const auto& root = local_.stages[i];
        out << "[MPI metrics] stage=" << stage_name(static_cast<MetricStage>(i))
            << " work=" << work << " max_work=" << peak.work
            << " max_batch_work=" << peak.max_batch
            << " work_max_mean=" << (work ? double(peak.work)*size/work : 0.0)
            << " max_s=" << times.back()
            << " median_s=" << (times[(size-1)/2] + times[size/2]) * 0.5
            << " max_mpi_s=" << peak.mpi
            << " sent_bytes=" << sent << " recv_bytes=" << received
            << " max_sent_bytes=" << peak.sent << " max_recv_bytes=" << peak.received
            << " rank0_work=" << root.work << " rank0_sent_bytes=" << root.sent
            << " rank0_recv_bytes=" << root.received << '\n';
    }
    std::cerr << out.str();
} catch (const std::bad_alloc&) {
    // Peers may already have entered the report or the next collective.
    std::fprintf(stderr, "[MPI] Cannot allocate pipeline metrics report\n");
    MPI_Abort(comm, 1);
    throw;
}

void MpiGrid::barrier() const {
    const auto clock = grid_call(&metrics_);
    MPI_Barrier(base_comm_);
}

uint64_t MpiGrid::allreduce_sum_u64(uint64_t val) const {
    uint64_t out = 0;
    const auto clock = grid_call(&metrics_, size_);
    MPI_Allreduce(&val, &out, 1, MPI_UINT64_T, MPI_SUM, base_comm_);
    return out;
}

uint64_t MpiGrid::allreduce_max_u64(uint64_t val) const {
    uint64_t out = 0;
    const auto clock = grid_call(&metrics_, size_);
    MPI_Allreduce(&val, &out, 1, MPI_UINT64_T, MPI_MAX, base_comm_);
    return out;
}

double MpiGrid::allreduce_max_f64(double val) const {
    double out = 0.0;
    const auto clock = grid_call(&metrics_, size_);
    MPI_Allreduce(&val, &out, 1, MPI_DOUBLE, MPI_MAX, base_comm_);
    return out;
}

void MpiGrid::allreduce_sum_u64_array(const uint64_t* send_vals,
                                      uint64_t* recv_vals,
                                      size_t count) const {
    if (count == 0) return;
    const auto clock = grid_call(&metrics_, count <= 16 ? size_ : 0);
    MPI_Allreduce(send_vals, recv_vals, static_cast<int>(count), MPI_UINT64_T, MPI_SUM, base_comm_);
}

uint64_t MpiGrid::exscan_sum_u64(uint64_t val) const {
    if (size_ <= 1) return 0ULL;
    uint64_t prefix = 0ULL;
    const auto clock = grid_call(&metrics_);
    MPI_Exscan(&val, &prefix, 1, MPI_UINT64_T, MPI_SUM, base_comm_);
    return (rank_ == 0) ? 0ULL : prefix;
}

void MpiGrid::exchange_comm_bytes(MPI_Comm sub_comm,
                                  const std::vector<uint64_t>& send_counts,
                                  const uint8_t* send_buf,
                                  std::vector<uint64_t>& out_recv_counts,
                                  std::vector<uint8_t>& out_recv_buf,
                                  PipelineMetrics* metrics) {
    int csize = 1;
    int crank = 0;
    MPI_Comm_size(sub_comm, &csize);
    MPI_Comm_rank(sub_comm, &crank);

    out_recv_counts.assign(static_cast<size_t>(csize), 0ULL);
    {
        const auto clock = grid_call(metrics, csize);
        MPI_Alltoall(send_counts.data(), 1, MPI_UINT64_T,
                     out_recv_counts.data(), 1, MPI_UINT64_T, sub_comm);
    }

    uint64_t total_send = 0;
    uint64_t total_recv = 0;
    for (int i = 0; i < csize; ++i) {
        total_send += send_counts[static_cast<size_t>(i)];
        total_recv += out_recv_counts[static_cast<size_t>(i)];
    }
    const uint64_t local_max = std::max(total_send, total_recv);
    uint64_t global_max = 0;
    // Count remote payload once per hop, including relay headers. Do this
    // before the chunking decision so the >1 GiB path has identical semantics.
    if (metrics)
        metrics->add_route_bytes(total_send - send_counts[crank], total_recv - out_recv_counts[crank]);
    {
        const auto clock = grid_call(metrics, csize);
        MPI_Allreduce(&local_max, &global_max, 1, MPI_UINT64_T, MPI_MAX, sub_comm);
    }

    out_recv_buf.resize(static_cast<size_t>(total_recv));
    if (global_max == 0) return;

    if (global_max <= kMaxSingleAlltoallBytes) {
        std::vector<int> sc(static_cast<size_t>(csize));
        std::vector<int> sd(static_cast<size_t>(csize));
        std::vector<int> rc(static_cast<size_t>(csize));
        std::vector<int> rd(static_cast<size_t>(csize));
        int s_acc = 0;
        int r_acc = 0;
        for (int i = 0; i < csize; ++i) {
            if (metrics && i != crank) metrics->add_route_message(send_counts[static_cast<size_t>(i)]);
            sc[static_cast<size_t>(i)] = static_cast<int>(send_counts[static_cast<size_t>(i)]);
            sd[static_cast<size_t>(i)] = s_acc;
            s_acc += sc[static_cast<size_t>(i)];

            rc[static_cast<size_t>(i)] = static_cast<int>(out_recv_counts[static_cast<size_t>(i)]);
            rd[static_cast<size_t>(i)] = r_acc;
            r_acc += rc[static_cast<size_t>(i)];
        }
        static const uint8_t kDummy = 0;
        const auto clock = grid_call(metrics);
        MPI_Alltoallv(
            send_buf ? send_buf : &kDummy, sc.data(), sd.data(), MPI_BYTE,
            out_recv_buf.empty() ? nullptr : out_recv_buf.data(), rc.data(), rd.data(), MPI_BYTE,
            sub_comm);
        return;
    }

    // Large (> 1 GiB) 64-bit safe chunked non-blocking exchange over bounded sub_comm (size <= ~160)
    std::vector<uint64_t> s_disp(static_cast<size_t>(csize), 0);
    std::vector<uint64_t> r_disp(static_cast<size_t>(csize), 0);
    for (int i = 1; i < csize; ++i) {
        s_disp[static_cast<size_t>(i)] =
            s_disp[static_cast<size_t>(i - 1)] + send_counts[static_cast<size_t>(i - 1)];
        r_disp[static_cast<size_t>(i)] =
            r_disp[static_cast<size_t>(i - 1)] + out_recv_counts[static_cast<size_t>(i - 1)];
    }

    // Copy self-traffic directly without touching NIC
    if (send_counts[static_cast<size_t>(crank)] > 0) {
        std::memcpy(out_recv_buf.data() + r_disp[static_cast<size_t>(crank)],
                    send_buf + s_disp[static_cast<size_t>(crank)],
                    static_cast<size_t>(send_counts[static_cast<size_t>(crank)]));
    }

    std::vector<uint64_t> s_rem = send_counts;
    std::vector<uint64_t> r_rem = out_recv_counts;
    s_rem[static_cast<size_t>(crank)] = 0;
    r_rem[static_cast<size_t>(crank)] = 0;

    std::vector<MPI_Request> reqs;
    reqs.reserve(static_cast<size_t>(csize) * 2);
    int wave_tag = 4200;
    while (true) {
        const PipelineMetrics::MpiCall clock(metrics);
        reqs.clear();
        for (int p = 0; p < csize; ++p) {
            const size_t sp = static_cast<size_t>(p);
            if (r_rem[sp] > 0) {
                const int chunk = static_cast<int>(std::min<uint64_t>(kP2PChunkBytes, r_rem[sp]));
                MPI_Request req;
                MPI_Irecv(out_recv_buf.data() + r_disp[sp], chunk, MPI_BYTE, p, wave_tag, sub_comm, &req);
                reqs.push_back(req);
                r_disp[sp] += static_cast<uint64_t>(chunk);
                r_rem[sp] -= static_cast<uint64_t>(chunk);
            }
            if (s_rem[sp] > 0) {
                const int chunk = static_cast<int>(std::min<uint64_t>(kP2PChunkBytes, s_rem[sp]));
                MPI_Request req;
                MPI_Isend(send_buf + s_disp[sp], chunk, MPI_BYTE, p, wave_tag, sub_comm, &req);
                if (metrics) metrics->add_route_message(chunk);
                reqs.push_back(req);
                s_disp[sp] += static_cast<uint64_t>(chunk);
                s_rem[sp] -= static_cast<uint64_t>(chunk);
            }
        }
        uint64_t any_left_local = reqs.empty() ? 0ULL : 1ULL;
        if (!reqs.empty()) {
            MPI_Waitall(static_cast<int>(reqs.size()), reqs.data(), MPI_STATUSES_IGNORE);
            any_left_local = 0ULL;
            for (int p = 0; p < csize; ++p) {
                if (s_rem[static_cast<size_t>(p)] > 0 || r_rem[static_cast<size_t>(p)] > 0) {
                    any_left_local = 1ULL;
                    break;
                }
            }
        }
        uint64_t any_left_global = 0ULL;
        MPI_Allreduce(&any_left_local, &any_left_global, 1, MPI_UINT64_T, MPI_MAX, sub_comm);
        // One post per request, an optional Waitall and one Allreduce.
        if (metrics) metrics->add_grid_calls(reqs.size() + (reqs.empty() ? 1 : 2));
        if (any_left_global == 0ULL) break;
        ++wave_tag;
    }
}

void MpiGrid::route_2d_variable_bytes(const std::vector<uint64_t>& send_counts_per_rank,
                                      const uint8_t* send_buf,
                                      std::vector<uint8_t>& out_recv_buf,
                                      int omp_threads) const {
    const int nt = std::max(1, omp_threads);
    if (static_cast<int>(send_counts_per_rank.size()) != size_) {
        throw std::invalid_argument("route_2d_variable_bytes: send_counts_per_rank size mismatch");
    }
    if (size_ <= 1) {
        const size_t n = static_cast<size_t>(send_counts_per_rank[0]);
        out_recv_buf.resize(n);
        if (n > 0 && send_buf != nullptr) {
            std::memcpy(out_recv_buf.data(), send_buf, n);
        }
        return;
    }

    // Zero-framing 1-hop direct shortcut when the grid is a single flat group (`num_groups_ == 1`):
    // `col_comm_` rank `0 .. size_-1` == world rank `0 .. size_-1`, avoiding 4 intermediate buffer copies!
    if (num_groups_ == 1 && rem_groups_ == 0) {
        std::vector<uint64_t> recv_counts;
        exchange_comm_bytes(col_comm_, send_counts_per_rank, send_buf, recv_counts, out_recv_buf, &metrics_);
        return;
    }

    // Prefix offsets into caller's contiguous `send_buf`
    std::vector<uint64_t> src_rank_off(static_cast<size_t>(size_ + 1), 0);
    for (int r = 0; r < size_; ++r) {
        src_rank_off[static_cast<size_t>(r + 1)] =
            src_rank_off[static_cast<size_t>(r)] + send_counts_per_rank[static_cast<size_t>(r)];
    }

    // ---- Hop 1: Intra-group `col_comm_` exchange to `inter_lane` ----
    // Precompute exact write offset for every destination rank `r` so large multi-MiB copies parallelize across `nt`!
    std::vector<uint64_t> col_send_counts(static_cast<size_t>(my_grp_size_), 0);
    std::vector<int> dst_col_lane(static_cast<size_t>(size_), -1);
    for (int r = 0; r < size_; ++r) {
        const uint64_t b = send_counts_per_rank[static_cast<size_t>(r)];
        if (b == 0) continue;
        const GridCoord dc = rank_to_coord(r);
        const int target_col_lane = (dc.grp == my_grp_) ? dc.lane : relay_lane_for_coord(dc);
        dst_col_lane[static_cast<size_t>(r)] = target_col_lane;
        col_send_counts[static_cast<size_t>(target_col_lane)] += sizeof(RoutedFrameHeader) + b;
    }

    std::vector<uint64_t> col_send_off(static_cast<size_t>(my_grp_size_ + 1), 0);
    for (int l = 0; l < my_grp_size_; ++l) {
        col_send_off[static_cast<size_t>(l + 1)] =
            col_send_off[static_cast<size_t>(l)] + col_send_counts[static_cast<size_t>(l)];
    }

    const uint64_t tot_hop1_bytes = col_send_off[static_cast<size_t>(my_grp_size_)];
    std::vector<uint8_t> col_send_buf(static_cast<size_t>(tot_hop1_bytes));
    if (tot_hop1_bytes > 0) {
        std::vector<uint64_t> rank_frame_pos(static_cast<size_t>(size_), 0ULL);
        std::vector<uint64_t> wr = col_send_off;
        for (int r = 0; r < size_; ++r) {
            const int tl = dst_col_lane[static_cast<size_t>(r)];
            if (tl < 0) continue;
            rank_frame_pos[static_cast<size_t>(r)] = wr[static_cast<size_t>(tl)];
            wr[static_cast<size_t>(tl)] += sizeof(RoutedFrameHeader) + send_counts_per_rank[static_cast<size_t>(r)];
        }
        #pragma omp parallel for schedule(dynamic, 16) num_threads(nt) if(tot_hop1_bytes >= (4ULL << 20) && nt > 1 && size_ >= 4)
        for (int r = 0; r < size_; ++r) {
            if (dst_col_lane[static_cast<size_t>(r)] < 0) continue;
            const uint64_t b = send_counts_per_rank[static_cast<size_t>(r)];
            const uint64_t pos = rank_frame_pos[static_cast<size_t>(r)];
            const RoutedFrameHeader hdr{static_cast<uint32_t>(r), b};
            std::memcpy(col_send_buf.data() + pos, &hdr, sizeof(hdr));
            std::memcpy(col_send_buf.data() + pos + sizeof(hdr),
                        send_buf + src_rank_off[static_cast<size_t>(r)],
                        static_cast<size_t>(b));
        }
    }

    std::vector<uint64_t> col_recv_counts;
    std::vector<uint8_t> hop1_recv;
    exchange_comm_bytes(col_comm_, col_send_counts, col_send_buf.data(), col_recv_counts, hop1_recv, &metrics_);
    std::vector<uint8_t>().swap(col_send_buf);

    // Separate frames already at `rank_` (intra-group direct hits) vs frames needing `row_comm_` Hop 2
    uint64_t local_final_bytes = 0;
    std::vector<uint64_t> row_send_counts(static_cast<size_t>(num_groups_), 0);
    {
        size_t cur = 0;
        while (cur < hop1_recv.size()) {
            RoutedFrameHeader hdr{};
            std::memcpy(&hdr, hop1_recv.data() + cur, sizeof(hdr));
            cur += sizeof(hdr);
            if (static_cast<int>(hdr.dst_rank) == rank_) {
                local_final_bytes += hdr.payload_bytes;
            } else {
                const GridCoord dc = rank_to_coord(static_cast<int>(hdr.dst_rank));
                row_send_counts[static_cast<size_t>(dc.grp)] += sizeof(RoutedFrameHeader) + hdr.payload_bytes;
            }
            cur += static_cast<size_t>(hdr.payload_bytes);
        }
    }

    // ---- Hop 2: Inter-group `row_comm_` exchange (active on lanes `0 .. min_lanes_ - 1`) ----
    std::vector<uint8_t> hop2_recv;
    if (row_comm_ != MPI_COMM_NULL) {
        std::vector<uint64_t> row_send_off(static_cast<size_t>(num_groups_ + 1), 0);
        for (int g = 0; g < num_groups_; ++g) {
            row_send_off[static_cast<size_t>(g + 1)] =
                row_send_off[static_cast<size_t>(g)] + row_send_counts[static_cast<size_t>(g)];
        }
        std::vector<uint8_t> row_send_buf(static_cast<size_t>(row_send_off[static_cast<size_t>(num_groups_)]));
        {
            std::vector<uint64_t> wr = row_send_off;
            size_t cur = 0;
            while (cur < hop1_recv.size()) {
                RoutedFrameHeader hdr{};
                std::memcpy(&hdr, hop1_recv.data() + cur, sizeof(hdr));
                const size_t frame_len = sizeof(hdr) + static_cast<size_t>(hdr.payload_bytes);
                if (static_cast<int>(hdr.dst_rank) != rank_) {
                    const GridCoord dc = rank_to_coord(static_cast<int>(hdr.dst_rank));
                    uint64_t& pos = wr[static_cast<size_t>(dc.grp)];
                    std::memcpy(row_send_buf.data() + pos, hop1_recv.data() + cur, frame_len);
                    pos += frame_len;
                }
                cur += frame_len;
            }
        }
        std::vector<uint64_t> row_recv_counts;
        exchange_comm_bytes(row_comm_, row_send_counts, row_send_buf.data(), row_recv_counts, hop2_recv, &metrics_);
    }

    // ---- Hop 3: Ragged tail-lane handoff (ONLY active inside groups `my_grp_ < rem_groups_`) ----
    // Inside group `g < rem_groups_`, lane `via_lane = g % min_lanes_` holds any inter-group frames
    // destined for tail lane `min_lanes_` (`coord_to_rank(g, min_lanes_)`).
    std::vector<uint8_t> tail_recv_payload;
    if (my_grp_ < rem_groups_) {
        const int via_lane = my_grp_ % min_lanes_;
        const int tail_lane = min_lanes_;
        if (my_lane_ == via_lane) {
            uint64_t tail_bytes = 0;
            size_t cur = 0;
            while (cur < hop2_recv.size()) {
                RoutedFrameHeader hdr{};
                std::memcpy(&hdr, hop2_recv.data() + cur, sizeof(hdr));
                cur += sizeof(hdr);
                if (static_cast<int>(hdr.dst_rank) == rank_) {
                    local_final_bytes += hdr.payload_bytes;
                } else {
                    tail_bytes += hdr.payload_bytes;
                }
                cur += static_cast<size_t>(hdr.payload_bytes);
            }
            std::vector<uint8_t> tail_send_payload(static_cast<size_t>(tail_bytes));
            uint64_t t_wr = 0;
            cur = 0;
            while (cur < hop2_recv.size()) {
                RoutedFrameHeader hdr{};
                std::memcpy(&hdr, hop2_recv.data() + cur, sizeof(hdr));
                cur += sizeof(hdr);
                if (static_cast<int>(hdr.dst_rank) != rank_) {
                    std::memcpy(tail_send_payload.data() + t_wr,
                                hop2_recv.data() + cur,
                                static_cast<size_t>(hdr.payload_bytes));
                    t_wr += hdr.payload_bytes;
                }
                cur += static_cast<size_t>(hdr.payload_bytes);
            }
            metrics_.add_route_bytes(tail_bytes, 0);
            const auto clock = grid_call(&metrics_);
            MPI_Send(&tail_bytes, 1, MPI_UINT64_T, tail_lane, 3099, col_comm_);
            if (tail_bytes > 0) {
                sendrecv_large_bytes(col_comm_, metrics_,
                                     tail_lane, tail_send_payload.data(), tail_bytes,
                                     MPI_PROC_NULL, nullptr, 0);
            }
        } else if (my_lane_ == tail_lane) {
            uint64_t tail_bytes = 0;
            {
                const auto clock = grid_call(&metrics_);
                MPI_Recv(&tail_bytes, 1, MPI_UINT64_T, via_lane, 3099, col_comm_, MPI_STATUS_IGNORE);
            }
            metrics_.add_route_bytes(0, tail_bytes);
            tail_recv_payload.resize(static_cast<size_t>(tail_bytes));
            if (tail_bytes > 0) {
                const auto clock = metrics_.mpi();
                sendrecv_large_bytes(col_comm_, metrics_,
                                     MPI_PROC_NULL, nullptr, 0,
                                     via_lane, tail_recv_payload.data(), tail_bytes);
            }
            local_final_bytes += tail_bytes;
        } else {
            size_t cur = 0;
            while (cur < hop2_recv.size()) {
                RoutedFrameHeader hdr{};
                std::memcpy(&hdr, hop2_recv.data() + cur, sizeof(hdr));
                cur += sizeof(hdr);
                if (static_cast<int>(hdr.dst_rank) == rank_) {
                    local_final_bytes += hdr.payload_bytes;
                }
                cur += static_cast<size_t>(hdr.payload_bytes);
            }
        }
    } else {
        size_t cur = 0;
        while (cur < hop2_recv.size()) {
            RoutedFrameHeader hdr{};
            std::memcpy(&hdr, hop2_recv.data() + cur, sizeof(hdr));
            cur += sizeof(hdr);
            if (static_cast<int>(hdr.dst_rank) == rank_) {
                local_final_bytes += hdr.payload_bytes;
            }
            cur += static_cast<size_t>(hdr.payload_bytes);
        }
    }

    // Assemble final received payload bytes for `rank_`
    out_recv_buf.resize(static_cast<size_t>(local_final_bytes));
    uint64_t out_wr = 0;
    auto append_matching_frames = [&](const std::vector<uint8_t>& buf) {
        size_t cur = 0;
        while (cur < buf.size()) {
            RoutedFrameHeader hdr{};
            std::memcpy(&hdr, buf.data() + cur, sizeof(hdr));
            cur += sizeof(hdr);
            if (static_cast<int>(hdr.dst_rank) == rank_ && hdr.payload_bytes > 0) {
                std::memcpy(out_recv_buf.data() + out_wr,
                            buf.data() + cur,
                            static_cast<size_t>(hdr.payload_bytes));
                out_wr += hdr.payload_bytes;
            }
            cur += static_cast<size_t>(hdr.payload_bytes);
        }
    };
    append_matching_frames(hop1_recv);
    append_matching_frames(hop2_recv);
    if (!tail_recv_payload.empty()) {
        std::memcpy(out_recv_buf.data() + out_wr, tail_recv_payload.data(), tail_recv_payload.size());
        out_wr += tail_recv_payload.size();
    }
}

void MpiGrid::pull_known_5bit_sequences(PulledPackedSeqBatch& batch,
                                        const LocalPackedLookupFn& local_lookup_fn,
                                        int omp_threads,
                                        BucketTransferStats* stats,
                                        bool nonblocking, int concurrent_rank_threads) const {
    double start = stats ? MPI_Wtime() : 0;
    const auto mark = [&](double BucketTransferStats::*field) {
        if (!stats) return;
        const double now = MPI_Wtime();
        stats->*field += now - start;
        start = now;
    };
    // Keep the MPI request and all count/displacement arrays alive through
    // completion. Only the FUNNELED thread enters MPI, including MPI_Wtime.
    const auto exchange = [&](MPI_Datatype type, const void* src,
                              const std::vector<int>& sends, const std::vector<int>& sd,
                              void* dst, const std::vector<int>& recvs, const std::vector<int>& rd) {
        const auto clock = grid_call(&metrics_);
        if (!nonblocking) {
            MPI_Alltoallv(src, sends.data(), sd.data(), type, dst, recvs.data(), rd.data(), type, base_comm_);
            return;
        }
        MPI_Request req = MPI_REQUEST_NULL;
        MPI_Ialltoallv(src, sends.data(), sd.data(), type, dst, recvs.data(), rd.data(), type, base_comm_, &req);
        metrics_.add_grid_calls(1);
        // The main thread is dedicated to progress during this transfer.
        // Do not rely on a background progress engine or MPI_THREAD_MULTIPLE.
        const double posted = stats ? MPI_Wtime() : 0;
        MPI_Wait(&req, MPI_STATUS_IGNORE);
        if (stats) stats->wait_s += MPI_Wtime() - posted;
    };
    // The destination rank already identifies the shard. Keep the exact length
    // in the high 16 bits so the owner can check it even when two lengths round
    // to the same packed size. No per-record response header is needed.
    static_assert(kGlobalLocalBits <= 48u);
    constexpr size_t kMaxRecords = 8u << 20;
    constexpr auto packed_size = [](uint32_t len) { return (5u * len + 7u) >> 3; };
    const size_t peers = static_cast<size_t>(size_);
    const size_t n = batch.size();
    const size_t max_records = kMaxRecords / peers;
    const uint64_t max_bytes = kMaxSingleAlltoallBytes / peers;
    std::vector<int> req_send, req_recv, req_sd, req_rd;
    std::vector<int> reply_send, reply_recv, reply_sd, reply_rd;
    std::unique_ptr<uint64_t[]> requests, incoming;

    // Synchronize local failures (including allocation failures) before the
    // next collective. An idle requester can still own other ranks' sequences.
    bool invalid = num_groups_ != 1 || n > max_records || batch.residue_lengths.size() != n;
    try {
        if (!invalid) {
            req_send.assign(peers, 0);
            req_recv.resize(peers);
            requests.reset(new uint64_t[n + 1]);
            batch.byte_offsets.resize(n + 1);
            batch.byte_offsets[0] = 0;
            uint64_t bytes = 0;
            for (size_t i = 0; i < n; ++i) {
                const GlobalSeqId gid = batch.gids[i];
                const size_t owner = shard_of(gid);
                const uint32_t len = batch.residue_lengths[i];
                if (gid == kInvalidGlobalId || owner >= peers || owner == static_cast<size_t>(rank_) ||
                    (i && batch.gids[i - 1] >= gid) || !len || len >= kLengthOverflowSentinel) {
                    invalid = true;
                    break;
                }
                ++req_send[owner];
                requests[i] = (static_cast<uint64_t>(len) << 48) | local_of(gid);
                bytes += packed_size(len);
                batch.byte_offsets[i + 1] = bytes;
            }
            invalid |= bytes > max_bytes;
        }
    } catch (...) {
        invalid = true;
    }
    const uint64_t status = allreduce_max_u64(invalid ? 2u : (n ? 1u : 0u));
    if (status == 2) throw CollectiveValidationError("Invalid known-length sequence pull request or allocation failure");
    if (status == 0) {
        batch.packed_bytes.clear();
        mark(&BucketTransferStats::request_s);
        return;
    }
    {
        const auto clock = grid_call(&metrics_);
        MPI_Alltoall(req_send.data(), 1, MPI_INT, req_recv.data(), 1, MPI_INT, base_comm_);
    }

    // Sorted GIDs give one contiguous range per owner. The reverse exchange
    // can use the same ranges converted into byte offsets at each endpoint.
    size_t m = 0;
    try {
        req_sd.resize(peers);
        req_rd.resize(peers);
        reply_send.resize(peers);
        reply_recv.resize(peers);
        reply_sd.resize(peers);
        reply_rd.resize(peers);
        size_t begin = 0;
        for (size_t p = 0; p < peers; ++p) {
            if (req_recv[p] < 0 || static_cast<size_t>(req_recv[p]) > max_records) {
                invalid = true;
                break;
            }
            req_sd[p] = static_cast<int>(begin);
            req_rd[p] = static_cast<int>(m);
            m += static_cast<size_t>(req_recv[p]);  // <= peers * max_records
            const size_t end = begin + static_cast<size_t>(req_send[p]);
            reply_rd[p] = static_cast<int>(batch.byte_offsets[begin]);
            reply_recv[p] = static_cast<int>(batch.byte_offsets[end] - batch.byte_offsets[begin]);
            begin = end;
        }
        incoming.reset(new uint64_t[m + 1]);
    } catch (...) {
        invalid = true;
    }
    if (allreduce_max_u64(invalid))
        throw CollectiveValidationError("Invalid known-length sequence pull count or allocation failure");
    metrics_.add_route_bytes(n * sizeof(uint64_t), m * sizeof(uint64_t));
    for (int count : req_send) metrics_.add_route_message(count * sizeof(uint64_t));
    exchange(MPI_UINT64_T, requests.get(), req_send, req_sd, incoming.get(), req_recv, req_rd);
    requests.reset();
    mark(&BucketTransferStats::request_s);

    uint64_t send_bytes = 0;
    uint8_t* reply = nullptr;
    std::unique_ptr<uint8_t[]> large_reply;
    try {
        // One 32-bit offset per request, bounded by the aggregate 1 GiB cap.
        std::unique_ptr<uint32_t[]> offsets(new uint32_t[m + 1]);
        offsets[0] = 0;
        for (size_t p = 0; p < peers; ++p) {
            const size_t begin = static_cast<size_t>(req_rd[p]);
            const size_t end = begin + static_cast<size_t>(req_recv[p]);
            const uint64_t start = send_bytes;
            for (size_t i = begin; i < end; ++i) {
                send_bytes += packed_size(static_cast<uint32_t>(incoming[i] >> 48));
                offsets[i + 1] = static_cast<uint32_t>(send_bytes);
            }
            if (send_bytes - start > max_bytes) {
                invalid = true;
                break;
            }
            reply_sd[p] = static_cast<int>(start);
            reply_send[p] = static_cast<int>(send_bytes - start);
        }
        if (!invalid) {
            // Reuse ordinary send buffers without zero-filling. A skewed batch
            // should not leave a GiB allocated for the rest of the pipeline.
            constexpr size_t kRetainBytes = 256u << 20;
            if (send_bytes <= kRetainBytes) {
                known_reply_scratch_.reset();
                reply = known_reply_scratch_.allocate<uint8_t>(send_bytes);
            } else {
                known_reply_scratch_ = ScratchArena(0);
                large_reply.reset(new uint8_t[send_bytes]);
                reply = large_reply.get();
            }
            int mismatch = 0;
            const int nt = std::max(1, omp_threads);
            #pragma omp parallel num_threads(nt) if(m >= 16384u && nt > 1) reduction(|:mismatch)
            {
                const int helper = omp_get_thread_num();
                BucketProgressPlace place(helper ? concurrent_rank_threads : 0, helper);
                #pragma omp for schedule(static)
                for (size_t i = 0; i < m; ++i) {
                    uint32_t len = 0;
                    const uint8_t* src = nullptr;
                    size_t bytes = 0;
                    try {
                        local_lookup_fn(local_of(incoming[i]), len, src, bytes);
                    } catch (...) {
                        mismatch = 1;
                        continue;
                    }
                    if (!src || len != (incoming[i] >> 48) || bytes != offsets[i + 1] - offsets[i]) {
                        mismatch = 1;
                        continue;
                    }
                    std::memcpy(reply + offsets[i], src, bytes);
                }
            }
            invalid = mismatch != 0;
        }
        incoming.reset();
        const size_t bytes = static_cast<size_t>(batch.byte_offsets.back());
        if (bytes > batch.packed_bytes.capacity()) batch.packed_bytes.clear();
        if (!invalid) batch.packed_bytes.resize(bytes);
    } catch (...) {
        invalid = true;
    }
    if (allreduce_max_u64(invalid))
        throw CollectiveValidationError("Known-length sequence pull lookup, length, byte count or allocation failure");
    metrics_.add_route_bytes(send_bytes, batch.packed_bytes.size());
    for (int count : reply_send) metrics_.add_route_message(count);
    mark(&BucketTransferStats::pack_s);
    uint8_t dummy_send = 0, dummy_recv = 0;
    exchange(MPI_BYTE, reply ? reply : &dummy_send, reply_send, reply_sd,
             batch.packed_bytes.empty() ? &dummy_recv : batch.packed_bytes.data(), reply_recv, reply_rd);
    mark(&BucketTransferStats::reply_s);
}

void MpiGrid::pull_5bit_sequences(const GlobalSeqId* sorted_unique_req_gids,
                                  size_t req_count,
                                  const LocalPackedLookupFn& local_lookup_fn,
                                  PulledPackedSeqBatch& out_batch,
                                  int omp_threads) const {
    const int nt = std::max(1, omp_threads);
    out_batch.gids.assign(sorted_unique_req_gids, sorted_unique_req_gids + req_count);
    out_batch.residue_lengths.assign(req_count, 0u);
    out_batch.byte_offsets.assign(req_count + 1, 0ULL);
    out_batch.packed_bytes.clear();

    if (size_ <= 1) {
        uint64_t total_b = 0;
        for (size_t i = 0; i < req_count; ++i) {
            uint32_t rlen = 0;
            const uint8_t* ptr = nullptr;
            size_t b = 0;
            local_lookup_fn(local_of(sorted_unique_req_gids[i]), rlen, ptr, b);
            out_batch.residue_lengths[i] = rlen;
            out_batch.byte_offsets[i] = total_b;
            total_b += b;
        }
        out_batch.byte_offsets[req_count] = total_b;
        out_batch.packed_bytes.resize(static_cast<size_t>(total_b));
        #pragma omp parallel for schedule(static) num_threads(nt) if(req_count >= 16384u && nt > 1)
        for (size_t i = 0; i < req_count; ++i) {
            uint32_t rlen = 0;
            const uint8_t* ptr = nullptr;
            size_t b = 0;
            local_lookup_fn(local_of(sorted_unique_req_gids[i]), rlen, ptr, b);
            if (b > 0) {
                std::memcpy(out_batch.packed_bytes.data() + out_batch.byte_offsets[i], ptr, b);
            }
        }
        return;
    }

    // Zero-sort 1-hop direct pull when `num_groups_ == 1 && rem_groups_ == 0` (`sorted_unique_req_gids`
    // is ALREADY partitioned contiguously by `shard_of(gid)` = destination rank in `col_comm_`!):
    if (num_groups_ == 1 && rem_groups_ == 0) {
        std::vector<size_t> shard_beg(static_cast<size_t>(size_ + 1), 0u);
        {
            size_t cur = 0;
            for (int r = 0; r < size_; ++r) {
                shard_beg[static_cast<size_t>(r)] = cur;
                while (cur < req_count && static_cast<int>(shard_of(sorted_unique_req_gids[cur])) == r) {
                    ++cur;
                }
            }
            shard_beg[static_cast<size_t>(size_)] = req_count;
        }

        std::vector<uint64_t> req_send_bytes(static_cast<size_t>(size_), 0ULL);
        for (int r = 0; r < size_; ++r) {
            if (r == rank_) continue;
            req_send_bytes[static_cast<size_t>(r)] =
                (shard_beg[static_cast<size_t>(r + 1)] - shard_beg[static_cast<size_t>(r)]) * sizeof(GlobalSeqId);
        }
        uint64_t tot_req_send = 0;
        for (uint64_t c : req_send_bytes) tot_req_send += c;
        std::vector<uint8_t> req_send_buf(static_cast<size_t>(tot_req_send));
        {
            uint64_t pos = 0;
            for (int r = 0; r < size_; ++r) {
                const uint64_t cb = req_send_bytes[static_cast<size_t>(r)];
                if (cb == 0) continue;
                std::memcpy(req_send_buf.data() + pos,
                            sorted_unique_req_gids + shard_beg[static_cast<size_t>(r)],
                            static_cast<size_t>(cb));
                pos += cb;
            }
        }

        std::vector<uint64_t> req_recv_bytes;
        std::vector<uint8_t> req_recv_buf;
        exchange_comm_bytes(col_comm_, req_send_bytes, req_send_buf.data(), req_recv_bytes, req_recv_buf, &metrics_);
        std::vector<uint8_t>().swap(req_send_buf);

        #pragma pack(push, 1)
        struct DirectRespHdr {
            uint32_t residue_len;
            uint32_t packed_bytes;
        };
        #pragma pack(pop)

        const size_t tot_in_reqs = req_recv_buf.size() / sizeof(GlobalSeqId);
        std::vector<uint64_t> in_item_off(tot_in_reqs + 1u, 0ULL);
        std::vector<uint64_t> resp_send_bytes(static_cast<size_t>(size_), 0ULL);
        if (tot_in_reqs > 0) {
            std::vector<uint32_t> in_item_bytes(tot_in_reqs, 0u);
            #pragma omp parallel for schedule(static) num_threads(nt) if(tot_in_reqs >= 16384u && nt > 1)
            for (size_t idx = 0; idx < tot_in_reqs; ++idx) {
                GlobalSeqId g = 0;
                std::memcpy(&g, req_recv_buf.data() + idx * sizeof(GlobalSeqId), sizeof(GlobalSeqId));
                uint32_t rl = 0;
                const uint8_t* ptr = nullptr;
                size_t pb = 0;
                local_lookup_fn(local_of(g), rl, ptr, pb);
                in_item_bytes[idx] = static_cast<uint32_t>(sizeof(DirectRespHdr) + pb);
            }
            for (size_t idx = 0; idx < tot_in_reqs; ++idx) {
                in_item_off[idx + 1u] = in_item_off[idx] + in_item_bytes[idx];
            }
            size_t cur_i = 0;
            for (int r = 0; r < size_; ++r) {
                const size_t n_r = static_cast<size_t>(req_recv_bytes[static_cast<size_t>(r)]) / sizeof(GlobalSeqId);
                resp_send_bytes[static_cast<size_t>(r)] = in_item_off[cur_i + n_r] - in_item_off[cur_i];
                cur_i += n_r;
            }
        }

        const uint64_t tot_resp_send = in_item_off[tot_in_reqs];
        std::vector<uint8_t> resp_send_buf(static_cast<size_t>(tot_resp_send));
        if (tot_in_reqs > 0) {
            #pragma omp parallel for schedule(static) num_threads(nt) if(tot_in_reqs >= 16384u && nt > 1)
            for (size_t idx = 0; idx < tot_in_reqs; ++idx) {
                GlobalSeqId g = 0;
                std::memcpy(&g, req_recv_buf.data() + idx * sizeof(GlobalSeqId), sizeof(GlobalSeqId));
                uint32_t rl = 0;
                const uint8_t* ptr = nullptr;
                size_t pb = 0;
                local_lookup_fn(local_of(g), rl, ptr, pb);
                const DirectRespHdr dh{rl, static_cast<uint32_t>(pb)};
                const uint64_t wr_pos = in_item_off[idx];
                std::memcpy(resp_send_buf.data() + wr_pos, &dh, sizeof(dh));
                if (pb > 0) {
                    std::memcpy(resp_send_buf.data() + wr_pos + sizeof(dh), ptr, pb);
                }
            }
        }
        std::vector<uint64_t>().swap(in_item_off);
        std::vector<uint8_t>().swap(req_recv_buf);

        std::vector<uint64_t> resp_recv_bytes;
        std::vector<uint8_t> resp_recv_buf;
        exchange_comm_bytes(col_comm_, resp_send_bytes, resp_send_buf.data(), resp_recv_bytes, resp_recv_buf, &metrics_);
        std::vector<uint8_t>().swap(resp_send_buf);

        std::vector<size_t> rem_payload_offs(req_count, 0u);
        uint64_t total_out = 0;
        size_t rbuf_cur = 0;
        for (int r = 0; r < size_; ++r) {
            const size_t i0 = shard_beg[static_cast<size_t>(r)];
            const size_t i1 = shard_beg[static_cast<size_t>(r + 1)];
            if (r == rank_) {
                for (size_t i = i0; i < i1; ++i) {
                    uint32_t rl = 0;
                    const uint8_t* ptr = nullptr;
                    size_t pb = 0;
                    local_lookup_fn(local_of(sorted_unique_req_gids[i]), rl, ptr, pb);
                    out_batch.residue_lengths[i] = rl;
                    out_batch.byte_offsets[i] = total_out;
                    total_out += pb;
                }
            } else {
                for (size_t i = i0; i < i1; ++i) {
                    DirectRespHdr dh{};
                    std::memcpy(&dh, resp_recv_buf.data() + rbuf_cur, sizeof(dh));
                    rbuf_cur += sizeof(dh);
                    out_batch.residue_lengths[i] = dh.residue_len;
                    out_batch.byte_offsets[i] = total_out;
                    rem_payload_offs[i] = rbuf_cur;
                    total_out += dh.packed_bytes;
                    rbuf_cur += dh.packed_bytes;
                }
            }
        }
        out_batch.byte_offsets[req_count] = total_out;
        out_batch.packed_bytes.resize(static_cast<size_t>(total_out));

        for (int r = 0; r < size_; ++r) {
            const size_t i0 = shard_beg[static_cast<size_t>(r)];
            const size_t i1 = shard_beg[static_cast<size_t>(r + 1)];
            if (r == rank_) {
                #pragma omp parallel for schedule(static) num_threads(nt) if((i1 - i0) >= 16384u && nt > 1)
                for (size_t i = i0; i < i1; ++i) {
                    uint32_t rl = 0;
                    const uint8_t* ptr = nullptr;
                    size_t pb = 0;
                    local_lookup_fn(local_of(sorted_unique_req_gids[i]), rl, ptr, pb);
                    if (pb > 0) {
                        std::memcpy(out_batch.packed_bytes.data() + out_batch.byte_offsets[i], ptr, pb);
                    }
                }
            } else {
                #pragma omp parallel for schedule(static) num_threads(nt) if((i1 - i0) >= 16384u && nt > 1)
                for (size_t i = i0; i < i1; ++i) {
                    const size_t pb = static_cast<size_t>(out_batch.byte_offsets[i + 1] - out_batch.byte_offsets[i]);
                    if (pb > 0) {
                        std::memcpy(out_batch.packed_bytes.data() + out_batch.byte_offsets[i],
                                    resp_recv_buf.data() + rem_payload_offs[i], pb);
                    }
                }
            }
        }
        return;
    }

    // ---- Stage 1: Partition remote `req_gids` to intra-group `col_comm_` relay lanes `0 .. min_lanes_-1` ----
    std::vector<uint64_t> s1_send_counts(static_cast<size_t>(my_grp_size_), 0);
    for (size_t i = 0; i < req_count; ++i) {
        const GlobalSeqId gid = sorted_unique_req_gids[i];
        if (static_cast<int>(shard_of(gid)) == rank_) continue;  // 0-byte local fast path!
        const int rl = static_cast<int>(mix_seq_id64(gid) % static_cast<uint64_t>(min_lanes_));
        s1_send_counts[static_cast<size_t>(rl)] += sizeof(GlobalSeqId);
    }

    std::vector<uint64_t> s1_send_off(static_cast<size_t>(my_grp_size_ + 1), 0);
    for (int l = 0; l < my_grp_size_; ++l) {
        s1_send_off[static_cast<size_t>(l + 1)] =
            s1_send_off[static_cast<size_t>(l)] + s1_send_counts[static_cast<size_t>(l)];
    }
    std::vector<uint8_t> s1_send_buf(static_cast<size_t>(s1_send_off[static_cast<size_t>(my_grp_size_)]));
    {
        std::vector<uint64_t> wr = s1_send_off;
        for (size_t i = 0; i < req_count; ++i) {
            const GlobalSeqId gid = sorted_unique_req_gids[i];
            if (static_cast<int>(shard_of(gid)) == rank_) continue;
            const int rl = static_cast<int>(mix_seq_id64(gid) % static_cast<uint64_t>(min_lanes_));
            uint64_t& pos = wr[static_cast<size_t>(rl)];
            std::memcpy(s1_send_buf.data() + pos, &gid, sizeof(GlobalSeqId));
            pos += sizeof(GlobalSeqId);
        }
    }

    std::vector<uint64_t> s1_recv_counts;
    std::vector<uint8_t> s1_recv_buf;
    exchange_comm_bytes(col_comm_, s1_send_counts, s1_send_buf.data(), s1_recv_counts, s1_recv_buf, &metrics_);
    std::vector<uint8_t>().swap(s1_send_buf);

    // Relay lane deduplicates identical `GlobalSeqId`s across all `my_grp_size_` ranks in its group!
    struct RelaySub {
        GlobalSeqId gid;
        uint32_t req_col_lane;
    };
    const size_t total_subs = s1_recv_buf.size() / sizeof(GlobalSeqId);
    std::vector<RelaySub> subs(total_subs);
    {
        size_t idx = 0;
        size_t byte_cur = 0;
        for (int l = 0; l < my_grp_size_; ++l) {
            const size_t cnt = static_cast<size_t>(s1_recv_counts[static_cast<size_t>(l)]) / sizeof(GlobalSeqId);
            for (size_t k = 0; k < cnt; ++k) {
                GlobalSeqId gid = 0;
                std::memcpy(&gid, s1_recv_buf.data() + byte_cur, sizeof(GlobalSeqId));
                byte_cur += sizeof(GlobalSeqId);
                subs[idx++] = RelaySub{gid, static_cast<uint32_t>(l)};
            }
        }
    }
    std::vector<uint8_t>().swap(s1_recv_buf);

    if (subs.size() >= 16384u && nt > 1) {
        ips2ra::parallel::sort(
            subs.begin(), subs.end(),
            [](const RelaySub& a) noexcept { return a.gid; }, nt);
    } else {
        std::sort(subs.begin(), subs.end(), [](const RelaySub& a, const RelaySub& b) noexcept {
            return (a.gid != b.gid) ? (a.gid < b.gid) : (a.req_col_lane < b.req_col_lane);
        });
    }

    std::vector<PullOwnerReq> unique_owner_reqs;
    std::vector<size_t> unique_sub_runs;  // CSR offsets into `subs`
    unique_owner_reqs.reserve(subs.size());
    unique_sub_runs.reserve(subs.size() + 1);
    {
        size_t i = 0;
        while (i < subs.size()) {
            unique_sub_runs.push_back(i);
            const GlobalSeqId g = subs[i].gid;
            unique_owner_reqs.push_back(PullOwnerReq{g, static_cast<uint32_t>(rank_), 0u});
            size_t j = i + 1;
            while (j < subs.size() && subs[j].gid == g) ++j;
            i = j;
        }
        unique_sub_runs.push_back(subs.size());
    }

    // ---- Stage 2: 2D Grid Request -> Owner Lookup -> 2D Grid Packed 5-bit Response ----
    std::vector<PullOwnerReq> incoming_owner_reqs;
    route_2d_pods(
        unique_owner_reqs.data(),
        unique_owner_reqs.size(),
        [](const PullOwnerReq& req) noexcept { return static_cast<int>(shard_of(req.gid)); },
        incoming_owner_reqs,
        nt);

    // Owner ranks package 5-bit slices addressed back to `req.relay_world_rank`
    if (incoming_owner_reqs.size() >= 16384u && nt > 1) {
        ips2ra::parallel::sort(
            incoming_owner_reqs.begin(), incoming_owner_reqs.end(),
            [](const PullOwnerReq& a) noexcept { return a.relay_world_rank; }, nt);
    } else {
        std::sort(incoming_owner_reqs.begin(), incoming_owner_reqs.end(),
                  [](const PullOwnerReq& a, const PullOwnerReq& b) noexcept {
                      return (a.relay_world_rank != b.relay_world_rank)
                                 ? (a.relay_world_rank < b.relay_world_rank)
                                 : (a.gid < b.gid);
                  });
    }

    const size_t n_own = incoming_owner_reqs.size();
    std::vector<uint64_t> own_item_off(n_own + 1u, 0ULL);
    std::vector<uint64_t> owner_resp_counts(static_cast<size_t>(size_), 0ULL);
    if (n_own > 0) {
        std::vector<uint32_t> own_item_sz(n_own, 0u);
        #pragma omp parallel for schedule(static) num_threads(nt) if(n_own >= 16384u && nt > 1)
        for (size_t k = 0; k < n_own; ++k) {
            uint32_t rlen = 0;
            const uint8_t* ptr = nullptr;
            size_t b = 0;
            local_lookup_fn(local_of(incoming_owner_reqs[k].gid), rlen, ptr, b);
            own_item_sz[k] = static_cast<uint32_t>(sizeof(PackedSeqFrameHeader) + b);
        }
        for (size_t k = 0; k < n_own; ++k) {
            own_item_off[k + 1u] = own_item_off[k] + own_item_sz[k];
            owner_resp_counts[incoming_owner_reqs[k].relay_world_rank] += own_item_sz[k];
        }
    }

    const uint64_t total_owner_resp_bytes = own_item_off[n_own];
    std::vector<uint8_t> owner_resp_buf(static_cast<size_t>(total_owner_resp_bytes));
    if (n_own > 0) {
        #pragma omp parallel for schedule(static) num_threads(nt) if(n_own >= 16384u && nt > 1)
        for (size_t k = 0; k < n_own; ++k) {
            const auto& req = incoming_owner_reqs[k];
            uint32_t rlen = 0;
            const uint8_t* ptr = nullptr;
            size_t b = 0;
            local_lookup_fn(local_of(req.gid), rlen, ptr, b);
            const PackedSeqFrameHeader fhdr{req.gid, rlen, static_cast<uint32_t>(b)};
            const uint64_t pos = own_item_off[k];
            std::memcpy(owner_resp_buf.data() + pos, &fhdr, sizeof(fhdr));
            if (b > 0) {
                std::memcpy(owner_resp_buf.data() + pos + sizeof(fhdr), ptr, b);
            }
        }
    }
    std::vector<uint64_t>().swap(own_item_off);
    std::vector<PullOwnerReq>().swap(incoming_owner_reqs);

    std::vector<uint8_t> relay_resp_raw;
    route_2d_variable_bytes(owner_resp_counts, owner_resp_buf.data(), relay_resp_raw, nt);
    std::vector<uint8_t>().swap(owner_resp_buf);

    // Index received frames on the relay lane by `gid` so we fan them out inside `col_comm_`
    struct FrameRef {
        GlobalSeqId gid;
        size_t frame_offset;
        size_t frame_total_bytes;
    };
    std::vector<FrameRef> relay_frames;
    relay_frames.reserve(unique_owner_reqs.size());
    {
        size_t cur = 0;
        while (cur < relay_resp_raw.size()) {
            PackedSeqFrameHeader fhdr{};
            std::memcpy(&fhdr, relay_resp_raw.data() + cur, sizeof(fhdr));
            const size_t flen = sizeof(fhdr) + fhdr.packed_bytes;
            relay_frames.push_back(FrameRef{fhdr.gid, cur, flen});
            cur += flen;
        }
    }
    if (relay_frames.size() >= 16384u && nt > 1) {
        ips2ra::parallel::sort(
            relay_frames.begin(), relay_frames.end(),
            [](const FrameRef& a) noexcept { return a.gid; }, nt);
    } else {
        std::sort(relay_frames.begin(), relay_frames.end(),
                  [](const FrameRef& a, const FrameRef& b) noexcept { return a.gid < b.gid; });
    }

    // ---- Stage 3: Intra-group `col_comm_` Fan-Out from Relay Lane to Requesting Lanes ----
    std::vector<uint64_t> s3_send_counts(static_cast<size_t>(my_grp_size_), 0);
    for (size_t u = 0; u < unique_owner_reqs.size(); ++u) {
        const GlobalSeqId g = unique_owner_reqs[u].gid;
        const auto it = std::lower_bound(
            relay_frames.begin(), relay_frames.end(), g,
            [](const FrameRef& f, GlobalSeqId val) noexcept { return f.gid < val; });
        if (it == relay_frames.end() || it->gid != g) continue;
        for (size_t si = unique_sub_runs[u]; si < unique_sub_runs[u + 1]; ++si) {
            s3_send_counts[subs[si].req_col_lane] += it->frame_total_bytes;
        }
    }

    std::vector<uint64_t> s3_send_off(static_cast<size_t>(my_grp_size_ + 1), 0);
    for (int l = 0; l < my_grp_size_; ++l) {
        s3_send_off[static_cast<size_t>(l + 1)] =
            s3_send_off[static_cast<size_t>(l)] + s3_send_counts[static_cast<size_t>(l)];
    }
    std::vector<uint8_t> s3_send_buf(static_cast<size_t>(s3_send_off[static_cast<size_t>(my_grp_size_)]));
    {
        std::vector<uint64_t> wr = s3_send_off;
        for (size_t u = 0; u < unique_owner_reqs.size(); ++u) {
            const GlobalSeqId g = unique_owner_reqs[u].gid;
            const auto it = std::lower_bound(
                relay_frames.begin(), relay_frames.end(), g,
                [](const FrameRef& f, GlobalSeqId val) noexcept { return f.gid < val; });
            if (it == relay_frames.end() || it->gid != g) continue;
            for (size_t si = unique_sub_runs[u]; si < unique_sub_runs[u + 1]; ++si) {
                uint64_t& pos = wr[subs[si].req_col_lane];
                std::memcpy(s3_send_buf.data() + pos,
                            relay_resp_raw.data() + it->frame_offset,
                            it->frame_total_bytes);
                pos += it->frame_total_bytes;
            }
        }
    }
    std::vector<uint8_t>().swap(relay_resp_raw);

    std::vector<uint64_t> s3_recv_counts;
    std::vector<uint8_t> s3_recv_buf;
    exchange_comm_bytes(col_comm_, s3_send_counts, s3_send_buf.data(), s3_recv_counts, s3_recv_buf, &metrics_);
    std::vector<uint8_t>().swap(s3_send_buf);

    // Index remotely pulled frames by `gid` and merge with 0-byte local hits into `out_batch`!
    struct PulledView {
        GlobalSeqId gid;
        uint32_t residue_len;
        uint32_t byte_len;
        size_t payload_offset;
    };
    std::vector<PulledView> pulled_views;
    pulled_views.reserve(req_count);
    {
        size_t cur = 0;
        while (cur < s3_recv_buf.size()) {
            PackedSeqFrameHeader fhdr{};
            std::memcpy(&fhdr, s3_recv_buf.data() + cur, sizeof(fhdr));
            cur += sizeof(fhdr);
            pulled_views.push_back(PulledView{fhdr.gid, fhdr.residue_len, fhdr.packed_bytes, cur});
            cur += fhdr.packed_bytes;
        }
    }
    if (pulled_views.size() >= 16384u && nt > 1) {
        ips2ra::parallel::sort(
            pulled_views.begin(), pulled_views.end(),
            [](const PulledView& a) noexcept { return a.gid; }, nt);
    } else {
        std::sort(pulled_views.begin(), pulled_views.end(),
                  [](const PulledView& a, const PulledView& b) noexcept { return a.gid < b.gid; });
    }

    std::vector<size_t> req_pv_idx(req_count, SIZE_MAX);
    uint64_t total_out_bytes = 0;
    size_t pv_cursor = 0;
    for (size_t i = 0; i < req_count; ++i) {
        const GlobalSeqId gid = sorted_unique_req_gids[i];
        out_batch.byte_offsets[i] = total_out_bytes;
        if (static_cast<int>(shard_of(gid)) == rank_) {
            uint32_t rlen = 0;
            const uint8_t* ptr = nullptr;
            size_t b = 0;
            local_lookup_fn(local_of(gid), rlen, ptr, b);
            out_batch.residue_lengths[i] = rlen;
            total_out_bytes += b;
        } else {
            while (pv_cursor < pulled_views.size() && pulled_views[pv_cursor].gid < gid) ++pv_cursor;
            if (pv_cursor < pulled_views.size() && pulled_views[pv_cursor].gid == gid) {
                req_pv_idx[i] = pv_cursor;
                out_batch.residue_lengths[i] = pulled_views[pv_cursor].residue_len;
                total_out_bytes += pulled_views[pv_cursor].byte_len;
            }
        }
    }
    out_batch.byte_offsets[req_count] = total_out_bytes;
    out_batch.packed_bytes.resize(static_cast<size_t>(total_out_bytes));

    #pragma omp parallel for schedule(static) num_threads(nt) if(req_count >= 16384u && nt > 1)
    for (size_t i = 0; i < req_count; ++i) {
        const GlobalSeqId gid = sorted_unique_req_gids[i];
        const uint64_t dst_off = out_batch.byte_offsets[i];
        if (static_cast<int>(shard_of(gid)) == rank_) {
            uint32_t rlen = 0;
            const uint8_t* ptr = nullptr;
            size_t b = 0;
            local_lookup_fn(local_of(gid), rlen, ptr, b);
            if (b > 0) std::memcpy(out_batch.packed_bytes.data() + dst_off, ptr, b);
        } else {
            const size_t pvi = req_pv_idx[i];
            if (pvi != SIZE_MAX) {
                const uint32_t b = pulled_views[pvi].byte_len;
                if (b > 0) {
                    std::memcpy(out_batch.packed_bytes.data() + dst_off,
                                s3_recv_buf.data() + pulled_views[pvi].payload_offset,
                                b);
                }
            }
        }
    }
}

}  // namespace yclust::mpi

#endif  // YCLUST_HAS_MPI
