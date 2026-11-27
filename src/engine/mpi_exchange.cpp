#include "yclust/engine/mpi_exchange.hpp"

#ifdef YCLUST_HAS_MPI

#include "yclust/core/simd.hpp"

#include <algorithm>
#include <cstring>
#include <numeric>
#include <stdexcept>

namespace yclust {

namespace {

// Byte-level `MPI_Alltoallv` wrapper for fixed-size POD structs `T`.
template <typename T>
std::vector<T> mpi_alltoallv_pod(const std::vector<std::vector<T>>& send_bins,
                                 MPI_Comm comm) {
    int num_ranks = 1;
    MPI_Comm_size(comm, &num_ranks);

    std::vector<int> send_counts_bytes(static_cast<size_t>(num_ranks), 0);
    std::vector<int> send_displs_bytes(static_cast<size_t>(num_ranks), 0);
    size_t total_send = 0;

    for (int r = 0; r < num_ranks; ++r) {
        const size_t cnt = send_bins[static_cast<size_t>(r)].size();
        const size_t bytes = cnt * sizeof(T);
        if (bytes > static_cast<size_t>(INT32_MAX)) {
            throw std::runtime_error("MPI_Alltoallv single-rank payload exceeds 2 GiB chunk limit");
        }
        send_counts_bytes[static_cast<size_t>(r)] = static_cast<int>(bytes);
        send_displs_bytes[static_cast<size_t>(r)] = static_cast<int>(total_send * sizeof(T));
        total_send += cnt;
    }

    std::vector<int> recv_counts_bytes(static_cast<size_t>(num_ranks), 0);
    MPI_Alltoall(send_counts_bytes.data(), 1, MPI_INT,
                 recv_counts_bytes.data(), 1, MPI_INT, comm);

    std::vector<int> recv_displs_bytes(static_cast<size_t>(num_ranks), 0);
    size_t total_recv_bytes = 0;
    for (int r = 0; r < num_ranks; ++r) {
        recv_displs_bytes[static_cast<size_t>(r)] = static_cast<int>(total_recv_bytes);
        total_recv_bytes += static_cast<size_t>(recv_counts_bytes[static_cast<size_t>(r)]);
    }

    std::vector<T> send_flat;
    send_flat.reserve(total_send);
    for (int r = 0; r < num_ranks; ++r) {
        const auto& b = send_bins[static_cast<size_t>(r)];
        send_flat.insert(send_flat.end(), b.begin(), b.end());
    }

    std::vector<T> recv_flat(total_recv_bytes / sizeof(T));
    MPI_Alltoallv(
        send_flat.empty() ? nullptr : reinterpret_cast<const char*>(send_flat.data()),
        send_counts_bytes.data(),
        send_displs_bytes.data(),
        MPI_BYTE,
        recv_flat.empty() ? nullptr : reinterpret_cast<char*>(recv_flat.data()),
        recv_counts_bytes.data(),
        recv_displs_bytes.data(),
        MPI_BYTE,
        comm);

    return recv_flat;
}

}  // namespace

MpiPartitionExchange::MpiPartitionExchange(MPI_Comm comm) : comm_(comm) {
    MPI_Comm_rank(comm_, &rank_);
    MPI_Comm_size(comm_, &num_ranks_);
}

void MpiPartitionExchange::route_round_tuples(uint32_t round_idx,
                                              std::vector<SketchRouteTuple>& local_in_out) {
    const size_t orig_n = local_in_out.size();

    // 1. Hierarchical Local Hot-Bucket Pre-Condensation:
    // Sort local tuples by `(hash48, prior_root, descending seq_len)` and keep at most
    // `kMaxLocalRepsPerPriorRoot` longest representatives per local `(hash48, prior_root)`!
    std::sort(local_in_out.begin(), local_in_out.end(),
              [](const SketchRouteTuple& a, const SketchRouteTuple& b) noexcept {
                  const uint64_t ha = a.sketch.hash48();
                  const uint64_t hb = b.sketch.hash48();
                  if (ha != hb) return ha < hb;
                  if (a.prior_root != b.prior_root) return a.prior_root < b.prior_root;
                  if (a.seq_len != b.seq_len) return a.seq_len > b.seq_len;
                  return a.seq_id < b.seq_id;
              });

    size_t wr = 0;
    uint64_t cur_h = UINT64_MAX;
    GlobalSeqId cur_root = UINT64_MAX;
    size_t cur_cnt = 0;

    for (size_t i = 0; i < orig_n; ++i) {
        const auto& t = local_in_out[i];
        if (t.sketch.empty()) continue;
        const uint64_t h = t.sketch.hash48();
        if (h != cur_h || t.prior_root != cur_root) {
            cur_h = h;
            cur_root = t.prior_root;
            cur_cnt = 0;
        }
        if (cur_cnt < kMaxLocalRepsPerPriorRoot) {
            local_in_out[wr++] = t;
            ++cur_cnt;
        }
    }
    local_in_out.resize(wr);
    last_dropped_ = orig_n - wr;

    if (num_ranks_ <= 1) return;

    // 2. Hash-route condensed tuples evenly across MPI ranks via round-salted Murmur3 finalizer
    std::vector<std::vector<SketchRouteTuple>> send_bins(static_cast<size_t>(num_ranks_));
    const uint64_t salt = 0x9E3779B97F4A7C15ULL * static_cast<uint64_t>(round_idx + 1u);
    for (const auto& t : local_in_out) {
        const uint64_t h = simd::murmur3_fmix64(t.sketch.hash48(), salt);
        const size_t dst = static_cast<size_t>(h % static_cast<uint64_t>(num_ranks_));
        send_bins[dst].push_back(t);
    }

    local_in_out = mpi_alltoallv_pod(send_bins, comm_);

    // Sort received tuples by `hash48` so local bucket extraction on destination rank is sequential!
    std::sort(local_in_out.begin(), local_in_out.end(),
              [](const SketchRouteTuple& a, const SketchRouteTuple& b) noexcept {
                  const uint64_t ha = a.sketch.hash48();
                  const uint64_t hb = b.sketch.hash48();
                  return (ha != hb) ? (ha < hb) : (a.seq_id < b.seq_id);
              });
}

uint64_t MpiPartitionExchange::all_reduce_sum(uint64_t local_value) {
    uint64_t global_sum = 0;
    MPI_Allreduce(&local_value, &global_sum, 1, MPI_UINT64_T, MPI_SUM, comm_);
    return global_sum;
}

DistributedLabelPropDSU::DistributedLabelPropDSU(uint64_t local_num_sequences, MPI_Comm comm)
    : comm_(comm), local_n_(local_num_sequences) {
    MPI_Comm_rank(comm_, &rank_);
    MPI_Comm_size(comm_, &num_ranks_);

    parent_.resize(static_cast<size_t>(local_n_));
    const uint16_t my_shard = static_cast<uint16_t>(rank_);
    for (uint64_t i = 0; i < local_n_; ++i) {
        parent_[static_cast<size_t>(i)] = make_global_id(my_shard, i);
    }

    MPI_Allreduce(&local_n_, &cached_global_components_, 1, MPI_UINT64_T, MPI_SUM, comm_);
}

GlobalSeqId DistributedLabelPropDSU::find_root(GlobalSeqId id) const noexcept {
    if (static_cast<int>(shard_of(id)) != rank_) return id;
    const uint64_t loc = local_of(id);
    if (loc >= local_n_) return id;
    return parent_[static_cast<size_t>(loc)];
}

bool DistributedLabelPropDSU::same_component(GlobalSeqId a, GlobalSeqId b) const noexcept {
    return find_root(a) == find_root(b);
}

uint64_t DistributedLabelPropDSU::commit_validated_edges(
    const std::pair<GlobalSeqId, GlobalSeqId>* edges,
    size_t edge_count) {
    struct HookMsg {
        GlobalSeqId target_vertex;
        GlobalSeqId candidate_label;
    };
    struct QueryMsg {
        GlobalSeqId queried_vertex;
        GlobalSeqId requester_vertex;
        int32_t requester_rank;
        int32_t pad;
    };
    struct ReplyMsg {
        GlobalSeqId requester_vertex;
        GlobalSeqId resolved_label;
    };

    const uint64_t prev_comp = cached_global_components_;

    // Build initial undirected adjacency list on vertices touched in this round by exchanging
    // endpoints to their home ranks `shard_of(u)` and `shard_of(v)`!
    std::vector<std::vector<HookMsg>> adj_send(static_cast<size_t>(num_ranks_));
    for (size_t i = 0; i < edge_count; ++i) {
        const GlobalSeqId u = edges[i].first;
        const GlobalSeqId v = edges[i].second;
        if (u == v) continue;
        const int su = static_cast<int>(shard_of(u));
        const int sv = static_cast<int>(shard_of(v));
        if (su >= 0 && su < num_ranks_) adj_send[static_cast<size_t>(su)].push_back(HookMsg{u, v});
        if (sv >= 0 && sv < num_ranks_) adj_send[static_cast<size_t>(sv)].push_back(HookMsg{v, u});
    }
    const std::vector<HookMsg> local_inc_edges = mpi_alltoallv_pod(adj_send, comm_);

    // Iterative Distributed Label Propagation + Pointer Jumping until global fixed point!
    // Propagates minimum `GlobalSeqId` across both new round edges AND prior component trees `parent_`.
    for (int iter = 0; iter < 32; ++iter) {
        uint64_t local_changes = 0;

        // Step A: Query remote `parent_[v]` for every incident neighbor `v` AND every current `p = parent_[x]`!
        std::vector<std::vector<QueryMsg>> q_send(static_cast<size_t>(num_ranks_));
        for (const auto& e : local_inc_edges) {
            const int dst = static_cast<int>(shard_of(e.candidate_label));
            q_send[static_cast<size_t>(dst)].push_back(QueryMsg{e.candidate_label, e.target_vertex, rank_, 0});
        }
        // Also pointer-jump any local vertex `x` whose current `parent_[x]` lives on any rank (Shortcut step!)
        const uint16_t my_shard = static_cast<uint16_t>(rank_);
        for (uint64_t loc = 0; loc < local_n_; ++loc) {
            const GlobalSeqId self_id = make_global_id(my_shard, loc);
            const GlobalSeqId cur_p = parent_[static_cast<size_t>(loc)];
            if (cur_p != self_id) {
                const int dst = static_cast<int>(shard_of(cur_p));
                q_send[static_cast<size_t>(dst)].push_back(QueryMsg{cur_p, self_id, rank_, 0});
                // Also notify `cur_p` of `self_id`'s label in case `self_id` learned a smaller label!
                q_send[static_cast<size_t>(dst)].push_back(QueryMsg{self_id, cur_p, dst, 1});
            }
        }

        // Handle direct parent lookups + reverse tree propagation (`pad == 1` carries `queried_vertex` as candidate label!)
        const std::vector<QueryMsg> q_recv = mpi_alltoallv_pod(q_send, comm_);
        std::vector<std::vector<ReplyMsg>> r_send(static_cast<size_t>(num_ranks_));

        for (const auto& q : q_recv) {
            if (q.pad == 1) {
                // Reverse hook onto our local root `q.requester_vertex` with label `q.queried_vertex`!
                const uint64_t r_loc = local_of(q.requester_vertex);
                if (r_loc < local_n_ && q.queried_vertex < parent_[static_cast<size_t>(r_loc)]) {
                    parent_[static_cast<size_t>(r_loc)] = q.queried_vertex;
                    ++local_changes;
                }
            } else {
                const uint64_t v_loc = local_of(q.queried_vertex);
                const GlobalSeqId resolved = (v_loc < local_n_) ? parent_[static_cast<size_t>(v_loc)] : q.queried_vertex;
                r_send[static_cast<size_t>(q.requester_rank)].push_back(ReplyMsg{q.requester_vertex, resolved});
            }
        }

        const std::vector<ReplyMsg> r_recv = mpi_alltoallv_pod(r_send, comm_);
        for (const auto& rep : r_recv) {
            const uint64_t u_loc = local_of(rep.requester_vertex);
            if (u_loc < local_n_ && rep.resolved_label < parent_[static_cast<size_t>(u_loc)]) {
                // Also propagate down to our previous parent so the whole old component merges!
                const GlobalSeqId old_p = parent_[static_cast<size_t>(u_loc)];
                parent_[static_cast<size_t>(u_loc)] = rep.resolved_label;
                ++local_changes;
                if (static_cast<int>(shard_of(old_p)) == rank_) {
                    const uint64_t op_loc = local_of(old_p);
                    if (op_loc < local_n_ && rep.resolved_label < parent_[static_cast<size_t>(op_loc)]) {
                        parent_[static_cast<size_t>(op_loc)] = rep.resolved_label;
                    }
                }
            }
        }

        // Propagate any remote root hooks (`old_p` on remote shards): if `u` hooked to a smaller label,
        // push `parent_[u]` to `old_p` in the next iteration via `local_inc_edges` + tree edges!
        uint64_t global_changes = 0;
        MPI_Allreduce(&local_changes, &global_changes, 1, MPI_UINT64_T, MPI_SUM, comm_);
        if (global_changes == 0) break;
    }

    cached_global_components_ = count_components();
    return (prev_comp >= cached_global_components_) ? (prev_comp - cached_global_components_) : 0;
}

uint64_t DistributedLabelPropDSU::count_components() const {
    uint64_t local_roots = 0;
    const uint16_t my_shard = static_cast<uint16_t>(rank_);
    for (uint64_t i = 0; i < local_n_; ++i) {
        if (parent_[static_cast<size_t>(i)] == make_global_id(my_shard, i)) {
            ++local_roots;
        }
    }
    uint64_t global_roots = 0;
    MPI_Allreduce(&local_roots, &global_roots, 1, MPI_UINT64_T, MPI_SUM, comm_);
    return global_roots;
}

}  // namespace yclust

#endif  // YCLUST_HAS_MPI
