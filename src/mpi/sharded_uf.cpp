#include "yclust/mpi/sharded_uf.hpp"

#ifdef YCLUST_HAS_MPI

#include "ips2ra.hpp"

#include <omp.h>

#include <algorithm>
#include <cstring>

namespace yclust::mpi {

namespace {

struct ParentQueryReq {
    GlobalSeqId gid;
    uint32_t requester_rank;
    uint32_t pad;
};

struct ParentQueryResp {
    GlobalSeqId gid;
    GlobalSeqId parent_gid;
    uint32_t parent_len;
    uint32_t pad;
};

struct HookMsg {
    GlobalSeqId loser_gid;
    GlobalSeqId winner_gid;
    uint32_t winner_len;
    uint32_t loser_len;
};

}  // namespace

void ShardedSVUnionFind::init_all(const DistSeqStore& store) {
    shard_id_ = store.my_shard_id();
    const size_t n = static_cast<size_t>(store.local_num_sequences());
    parent_gid_.resize(n);
    parent_len_.resize(n);
    #pragma omp parallel for schedule(static) if(n >= 16384u)
    for (size_t i = 0; i < n; ++i) {
        parent_gid_[i] = make_global_id(shard_id_, i);
        parent_len_[i] = store.length(i);
    }
}

void ShardedSVUnionFind::resolve_current_parents(const MpiGrid& grid,
                                                 std::vector<DistUfEdge>& inout_edges,
                                                 int omp_threads) const {
    const int nt = std::max(1, omp_threads);
    // Collect all remote endpoints in `inout_edges`
    std::vector<GlobalSeqId> remote_gids;
    if (inout_edges.size() >= 16384u && nt > 1) {
        std::vector<std::vector<GlobalSeqId>> th_rem(static_cast<size_t>(nt));
        #pragma omp parallel num_threads(nt)
        {
            const int tid = omp_get_thread_num();
            auto& loc = th_rem[static_cast<size_t>(tid)];
            #pragma omp for schedule(static)
            for (size_t i = 0; i < inout_edges.size(); ++i) {
                const auto& e = inout_edges[i];
                if (shard_of(e.u) != shard_id_) loc.push_back(e.u);
                if (shard_of(e.v) != shard_id_) loc.push_back(e.v);
            }
        }
        size_t tot = 0;
        for (const auto& v : th_rem) tot += v.size();
        remote_gids.reserve(tot);
        for (auto& v : th_rem) {
            remote_gids.insert(remote_gids.end(), v.begin(), v.end());
            std::vector<GlobalSeqId>().swap(v);
        }
        if (remote_gids.size() >= 16384u) {
            ips2ra::parallel::sort(
                remote_gids.begin(), remote_gids.end(),
                [](GlobalSeqId g) noexcept { return g; }, nt);
        } else {
            std::sort(remote_gids.begin(), remote_gids.end());
        }
    } else {
        remote_gids.reserve(inout_edges.size());
        for (const auto& e : inout_edges) {
            if (shard_of(e.u) != shard_id_) remote_gids.push_back(e.u);
            if (shard_of(e.v) != shard_id_) remote_gids.push_back(e.v);
        }
        std::sort(remote_gids.begin(), remote_gids.end());
    }
    remote_gids.erase(std::unique(remote_gids.begin(), remote_gids.end()), remote_gids.end());

    std::vector<ParentQueryReq> reqs(remote_gids.size());
    const uint32_t me = static_cast<uint32_t>(grid.rank());
    #pragma omp parallel for schedule(static) num_threads(nt) if(remote_gids.size() >= 16384u)
    for (size_t i = 0; i < remote_gids.size(); ++i) {
        reqs[i] = ParentQueryReq{remote_gids[i], me, 0u};
    }

    std::vector<ParentQueryReq> in_reqs;
    grid.route_2d_pods(
        reqs.data(), reqs.size(),
        [](const ParentQueryReq& r) noexcept { return static_cast<int>(shard_of(r.gid)); },
        in_reqs, nt);
    std::vector<ParentQueryReq>().swap(reqs);

    struct TaggedResp {
        ParentQueryResp body;
        uint32_t dst_rank;
        uint32_t pad;
    };
    std::vector<TaggedResp> tagged(in_reqs.size());
    #pragma omp parallel for schedule(static) num_threads(nt) if(in_reqs.size() >= 16384u)
    for (size_t i = 0; i < in_reqs.size(); ++i) {
        const uint64_t lid = local_of(in_reqs[i].gid);
        tagged[i] = TaggedResp{
            ParentQueryResp{
                in_reqs[i].gid,
                parent_gid_[static_cast<size_t>(lid)],
                parent_len_[static_cast<size_t>(lid)],
                0u},
            in_reqs[i].requester_rank,
            0u};
    }
    std::vector<ParentQueryReq>().swap(in_reqs);

    std::vector<TaggedResp> recv_tagged;
    grid.route_2d_pods(
        tagged.data(), tagged.size(),
        [](const TaggedResp& tr) noexcept { return static_cast<int>(tr.dst_rank); },
        recv_tagged, nt);
    std::vector<TaggedResp>().swap(tagged);

    if (recv_tagged.size() >= 16384u) {
        ips2ra::parallel::sort(
            recv_tagged.begin(), recv_tagged.end(),
            [](const TaggedResp& r) noexcept { return r.body.gid; }, nt);
    } else {
        std::sort(recv_tagged.begin(), recv_tagged.end(),
                  [](const TaggedResp& a, const TaggedResp& b) noexcept {
                      return a.body.gid < b.body.gid;
                  });
    }

    auto lookup_p = [&](GlobalSeqId g, GlobalSeqId& out_p, uint32_t& out_l) noexcept {
        if (shard_of(g) == shard_id_) {
            const size_t lid = static_cast<size_t>(local_of(g));
            out_p = parent_gid_[lid];
            out_l = parent_len_[lid];
            return;
        }
        const auto it = std::lower_bound(
            recv_tagged.begin(), recv_tagged.end(), g,
            [](const TaggedResp& r, GlobalSeqId val) noexcept { return r.body.gid < val; });
        if (it != recv_tagged.end() && it->body.gid == g) {
            out_p = it->body.parent_gid;
            out_l = it->body.parent_len;
        } else {
            out_p = g;
            out_l = 0;
        }
    };

    #pragma omp parallel for schedule(static) num_threads(nt) if(inout_edges.size() >= 16384u)
    for (size_t i = 0; i < inout_edges.size(); ++i) {
        GlobalSeqId pu = 0, pv = 0;
        uint32_t lu = 0, lv = 0;
        lookup_p(inout_edges[i].u, pu, lu);
        lookup_p(inout_edges[i].v, pv, lv);
        inout_edges[i] = DistUfEdge{pu, pv, lu, lv};
    }
    size_t wr = 0;
    for (size_t i = 0; i < inout_edges.size(); ++i) {
        if (inout_edges[i].u != inout_edges[i].v) {
            inout_edges[wr++] = inout_edges[i];
        }
    }
    inout_edges.resize(wr);
}

void ShardedSVUnionFind::flatten_pointer_jumping(const MpiGrid& grid, int omp_threads) {
    const int nt = std::max(1, omp_threads);
    const size_t n = parent_gid_.size();

    auto compress_local_chains = [&]() noexcept {
        #pragma omp parallel for schedule(static) num_threads(nt)
        for (size_t i = 0; i < n; ++i) {
            GlobalSeqId p = parent_gid_[i];
            uint32_t pl = parent_len_[i];
            while (shard_of(p) == shard_id_) {
                const size_t plid = static_cast<size_t>(local_of(p));
                const GlobalSeqId gp = parent_gid_[plid];
                if (gp == p) break;
                p = gp;
                pl = parent_len_[plid];
            }
            parent_gid_[i] = p;
            parent_len_[i] = pl;
        }
    };

    compress_local_chains();
    if (grid.size() <= 1) return;

    const uint32_t me = static_cast<uint32_t>(grid.rank());
    while (true) {
        std::vector<GlobalSeqId> rem_parents;
        if (n >= 16384u && nt > 1) {
            std::vector<std::vector<GlobalSeqId>> th_rem(static_cast<size_t>(nt));
            #pragma omp parallel num_threads(nt)
            {
                const int tid = omp_get_thread_num();
                auto& loc = th_rem[static_cast<size_t>(tid)];
                #pragma omp for schedule(static)
                for (size_t i = 0; i < n; ++i) {
                    const GlobalSeqId p = parent_gid_[i];
                    if (shard_of(p) != shard_id_) loc.push_back(p);
                }
            }
            size_t tot = 0;
            for (const auto& v : th_rem) tot += v.size();
            rem_parents.resize(tot);
            size_t off = 0;
            for (auto& v : th_rem) {
                if (!v.empty()) {
                    std::memcpy(rem_parents.data() + off, v.data(), v.size() * sizeof(GlobalSeqId));
                    off += v.size();
                }
                std::vector<GlobalSeqId>().swap(v);
            }
            if (rem_parents.size() >= 16384u) {
                ips2ra::parallel::sort(
                    rem_parents.begin(), rem_parents.end(),
                    [](GlobalSeqId g) noexcept { return g; }, nt);
            } else {
                std::sort(rem_parents.begin(), rem_parents.end());
            }
        } else {
            for (size_t i = 0; i < n; ++i) {
                const GlobalSeqId p = parent_gid_[i];
                if (shard_of(p) != shard_id_) rem_parents.push_back(p);
            }
            std::sort(rem_parents.begin(), rem_parents.end());
        }
        rem_parents.erase(std::unique(rem_parents.begin(), rem_parents.end()), rem_parents.end());

        std::vector<ParentQueryReq> reqs(rem_parents.size());
        #pragma omp parallel for schedule(static) num_threads(nt) if(rem_parents.size() >= 16384u)
        for (size_t i = 0; i < rem_parents.size(); ++i) {
            reqs[i] = ParentQueryReq{rem_parents[i], me, 0u};
        }
        std::vector<GlobalSeqId>().swap(rem_parents);

        std::vector<ParentQueryReq> in_reqs;
        grid.route_2d_pods(
            reqs.data(), reqs.size(),
            [](const ParentQueryReq& r) noexcept { return static_cast<int>(shard_of(r.gid)); },
            in_reqs, nt);
        std::vector<ParentQueryReq>().swap(reqs);

        struct TaggedResp {
            ParentQueryResp body;
            uint32_t dst_rank;
            uint32_t pad;
        };
        std::vector<TaggedResp> out_resps(in_reqs.size());
        #pragma omp parallel for schedule(static) num_threads(nt) if(in_reqs.size() >= 16384u)
        for (size_t i = 0; i < in_reqs.size(); ++i) {
            const size_t lid = static_cast<size_t>(local_of(in_reqs[i].gid));
            out_resps[i] = TaggedResp{
                ParentQueryResp{in_reqs[i].gid, parent_gid_[lid], parent_len_[lid], 0u},
                in_reqs[i].requester_rank,
                0u};
        }
        std::vector<ParentQueryReq>().swap(in_reqs);

        std::vector<TaggedResp> recv_resps;
        grid.route_2d_pods(
            out_resps.data(), out_resps.size(),
            [](const TaggedResp& tr) noexcept { return static_cast<int>(tr.dst_rank); },
            recv_resps, nt);
        std::vector<TaggedResp>().swap(out_resps);

        if (recv_resps.size() >= 16384u) {
            ips2ra::parallel::sort(
                recv_resps.begin(), recv_resps.end(),
                [](const TaggedResp& r) noexcept { return r.body.gid; }, nt);
        } else {
            std::sort(recv_resps.begin(), recv_resps.end(),
                      [](const TaggedResp& a, const TaggedResp& b) noexcept {
                          return a.body.gid < b.body.gid;
                      });
        }

        uint64_t changed_local = 0;
        #pragma omp parallel for schedule(static) num_threads(nt) reduction(+:changed_local)
        for (size_t i = 0; i < n; ++i) {
            const GlobalSeqId p = parent_gid_[i];
            if (shard_of(p) == shard_id_) continue;
            const auto it = std::lower_bound(
                recv_resps.begin(), recv_resps.end(), p,
                [](const TaggedResp& r, GlobalSeqId val) noexcept { return r.body.gid < val; });
            if (it != recv_resps.end() && it->body.gid == p && it->body.parent_gid != p) {
                parent_gid_[i] = it->body.parent_gid;
                parent_len_[i] = it->body.parent_len;
                ++changed_local;
            }
        }

        if (changed_local > 0) {
            compress_local_chains();
        }
        if (grid.allreduce_max_u64(changed_local) == 0ULL) break;
    }
}

uint64_t ShardedSVUnionFind::apply_edges_and_flatten(const MpiGrid& grid,
                                                     const std::vector<DistUfEdge>& local_edges,
                                                     int omp_threads) {
    const int nt = std::max(1, omp_threads);
    const size_t n = parent_gid_.size();
    uint64_t local_roots_before = 0;
    #pragma omp parallel for schedule(static) num_threads(nt) reduction(+:local_roots_before)
    for (size_t i = 0; i < n; ++i) {
        if (parent_gid_[i] == make_global_id(shard_id_, i)) ++local_roots_before;
    }
    const uint64_t global_roots_before = grid.allreduce_sum_u64(local_roots_before);

    std::vector<DistUfEdge> active = local_edges;
    if (grid.allreduce_sum_u64(active.size()) == 0ULL) {
        return 0ULL;
    }

    // Lift endpoints `(u, v)` to current component roots `(ru, rv)` once before root-hooking
    resolve_current_parents(grid, active, nt);

    std::vector<HookMsg> hooks;
    std::vector<HookMsg> recv_hooks;
    std::vector<DistUfEdge> residual;

    while (grid.allreduce_sum_u64(active.size()) > 0ULL) {
        hooks.clear();
        residual.clear();
        hooks.reserve(active.size());

        for (const auto& e : active) {
            if (e.u == e.v) continue;
            if (is_better_canonical_root(e.u, e.len_u, e.v, e.len_v)) {
                hooks.push_back(HookMsg{e.v, e.u, e.len_u, e.len_v});
            } else {
                hooks.push_back(HookMsg{e.u, e.v, e.len_v, e.len_u});
            }
        }

        // Local pre-combine on identical `loser_gid`
        if (hooks.size() >= 16384u) {
            ips2ra::parallel::sort(
                hooks.begin(), hooks.end(),
                [](const HookMsg& h) noexcept { return h.loser_gid; }, nt);
            // Sort ties within identical `loser_gid` runs by canonical winner
            size_t i = 0;
            while (i < hooks.size()) {
                size_t j = i + 1u;
                while (j < hooks.size() && hooks[j].loser_gid == hooks[i].loser_gid) ++j;
                if (j - i >= 2u) {
                    std::sort(hooks.begin() + static_cast<ptrdiff_t>(i),
                              hooks.begin() + static_cast<ptrdiff_t>(j),
                              [](const HookMsg& a, const HookMsg& b) noexcept {
                                  return is_better_canonical_root(
                                      a.winner_gid, a.winner_len, b.winner_gid, b.winner_len);
                              });
                }
                i = j;
            }
        } else {
            std::sort(hooks.begin(), hooks.end(), [](const HookMsg& a, const HookMsg& b) noexcept {
                if (a.loser_gid != b.loser_gid) return a.loser_gid < b.loser_gid;
                return is_better_canonical_root(a.winner_gid, a.winner_len, b.winner_gid, b.winner_len);
            });
        }

        size_t h_wr = 0;
        size_t idx = 0;
        while (idx < hooks.size()) {
            const HookMsg best = hooks[idx];
            hooks[h_wr++] = best;
            size_t j = idx + 1;
            while (j < hooks.size() && hooks[j].loser_gid == best.loser_gid) {
                if (hooks[j].winner_gid != best.winner_gid) {
                    residual.push_back(DistUfEdge{
                        best.winner_gid, hooks[j].winner_gid, best.winner_len, hooks[j].winner_len});
                }
                ++j;
            }
            idx = j;
        }
        hooks.resize(h_wr);

        grid.route_2d_pods(
            hooks.data(), hooks.size(),
            [](const HookMsg& h) noexcept { return static_cast<int>(shard_of(h.loser_gid)); },
            recv_hooks, nt);

        if (recv_hooks.size() >= 16384u) {
            ips2ra::parallel::sort(
                recv_hooks.begin(), recv_hooks.end(),
                [](const HookMsg& h) noexcept { return h.loser_gid; }, nt);
            size_t i = 0;
            while (i < recv_hooks.size()) {
                size_t j = i + 1u;
                while (j < recv_hooks.size() && recv_hooks[j].loser_gid == recv_hooks[i].loser_gid) ++j;
                if (j - i >= 2u) {
                    std::sort(recv_hooks.begin() + static_cast<ptrdiff_t>(i),
                              recv_hooks.begin() + static_cast<ptrdiff_t>(j),
                              [](const HookMsg& a, const HookMsg& b) noexcept {
                                  return is_better_canonical_root(
                                      a.winner_gid, a.winner_len, b.winner_gid, b.winner_len);
                              });
                }
                i = j;
            }
        } else {
            std::sort(recv_hooks.begin(), recv_hooks.end(), [](const HookMsg& a, const HookMsg& b) noexcept {
                if (a.loser_gid != b.loser_gid) return a.loser_gid < b.loser_gid;
                return is_better_canonical_root(a.winner_gid, a.winner_len, b.winner_gid, b.winner_len);
            });
        }

        size_t r_idx = 0;
        while (r_idx < recv_hooks.size()) {
            const GlobalSeqId loser = recv_hooks[r_idx].loser_gid;
            const size_t lid = static_cast<size_t>(local_of(loser));
            const GlobalSeqId cur_p = parent_gid_[lid];
            const uint32_t cur_pl = parent_len_[lid];

            GlobalSeqId best_w = recv_hooks[r_idx].winner_gid;
            uint32_t best_wl = recv_hooks[r_idx].winner_len;
            if (cur_p != loser && is_better_canonical_root(cur_p, cur_pl, best_w, best_wl)) {
                best_w = cur_p;
                best_wl = cur_pl;
            }

            parent_gid_[lid] = best_w;
            parent_len_[lid] = best_wl;

            if (cur_p != loser && cur_p != best_w) {
                residual.push_back(DistUfEdge{best_w, cur_p, best_wl, cur_pl});
            }

            size_t j = r_idx;
            GlobalSeqId prev_emitted = best_w;
            while (j < recv_hooks.size() && recv_hooks[j].loser_gid == loser) {
                const GlobalSeqId w = recv_hooks[j].winner_gid;
                if (w != best_w && w != prev_emitted) {
                    residual.push_back(DistUfEdge{best_w, w, best_wl, recv_hooks[j].winner_len});
                    prev_emitted = w;
                }
                ++j;
            }
            r_idx = j;
        }

        // Canonicalize & deduplicate residual root-bridge edges before next micro-step
        #pragma omp parallel for schedule(static) num_threads(nt) if(residual.size() >= 16384u)
        for (size_t k = 0; k < residual.size(); ++k) {
            auto& e = residual[k];
            if (!is_better_canonical_root(e.u, e.len_u, e.v, e.len_v)) {
                std::swap(e.u, e.v);
                std::swap(e.len_u, e.len_v);
            }
        }
        if (residual.size() >= 16384u) {
            ips2ra::parallel::sort(
                residual.begin(), residual.end(),
                [](const DistUfEdge& e) noexcept { return e.u; }, nt);
            size_t s = 0;
            while (s < residual.size()) {
                size_t e = s + 1u;
                while (e < residual.size() && residual[e].u == residual[s].u) ++e;
                if (e - s >= 2u) {
                    std::sort(residual.begin() + static_cast<ptrdiff_t>(s),
                              residual.begin() + static_cast<ptrdiff_t>(e),
                              [](const DistUfEdge& a, const DistUfEdge& b) noexcept {
                                  return a.v < b.v;
                              });
                }
                s = e;
            }
        } else {
            std::sort(residual.begin(), residual.end(), [](const DistUfEdge& a, const DistUfEdge& b) noexcept {
                return (a.u != b.u) ? (a.u < b.u) : (a.v < b.v);
            });
        }
        residual.erase(
            std::unique(residual.begin(), residual.end(),
                        [](const DistUfEdge& a, const DistUfEdge& b) noexcept {
                            return a.u == b.u && a.v == b.v;
                        }),
            residual.end());

        active.swap(residual);
    }

    flatten_pointer_jumping(grid, omp_threads);

    uint64_t local_roots_after = 0;
    #pragma omp parallel for schedule(static) num_threads(omp_threads) reduction(+:local_roots_after)
    for (size_t i = 0; i < n; ++i) {
        if (parent_gid_[i] == make_global_id(shard_id_, i)) ++local_roots_after;
    }
    const uint64_t global_roots_after = grid.allreduce_sum_u64(local_roots_after);
    return (global_roots_before >= global_roots_after)
               ? (global_roots_before - global_roots_after)
               : 0ULL;
}

}  // namespace yclust::mpi

#endif  // YCLUST_HAS_MPI
