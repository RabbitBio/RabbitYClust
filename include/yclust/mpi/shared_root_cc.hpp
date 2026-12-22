#pragma once
#ifdef YCLUST_HAS_MPI

#include "yclust/cluster/edge_validator.hpp"
#include "yclust/cluster/union_find.hpp"
#include "yclust/engine/basin_executor.hpp"
#include "yclust/mpi/bucket_sync.hpp"
#include "yclust/mpi/parent_shards.hpp"
#include "yclust/store/seq_provider.hpp"

#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <limits>
#include <vector>

namespace yclust::mpi {

// One rank owns a range of the flat parent array and a (different) range of
// sketch keys. A vertex of the contracted graph is a *previous* CC root.
// No edge or parent array is gathered at a central process.
template<class Id>
class SharedRootCC {
    using Edge = OrderedEdge<Id>;
    using Item = BucketItemT<Id>;
    static constexpr Id nil = std::numeric_limits<Id>::max();

    struct Best {
        Id id;
        uint32_t len;
        bool improves(const Best& other) const noexcept {
            return len > other.len || (len == other.len && id < other.id);
        }
    };
    struct Vote { Id root, best; uint32_t length; int peer; };
    struct Link { Id root; int peer; };
    struct Notice { Id root, best; int peer; };
    struct Occurrence { Id root, component; };
    struct Change { Id root, best; };
    struct Stats {
        uint64_t edges = 0, incidences = 0, shared = 0, shared_inc = 0, boundary = 0;
        uint64_t sweeps = 0, changed = 0, notifications = 0, subscriptions = 0, bytes = 0;
    };
    const MpiGrid& grid_;
    const ParentShards<Id>& shard_;
    const int threads_;
    const bool verbose_;
    uint64_t lost_ = 0, epoch_ = 0;
    std::vector<Id> endpoints_;
    // Mirror of each cross-shard reference. At most one subscription per
    // (subscriber, root). A surviving root cannot lose any old members.
    std::vector<Id> references_;
    std::vector<Link> subscribers_;

    template<class T, class Key>
    void sort_by(std::vector<T>& a, Key key) const {
        if (a.size() >= 16384 && threads_ > 1)
            ips2ra::parallel::sort(a.begin(), a.end(), key, threads_);
        else
            std::sort(a.begin(), a.end(), [&](const T& x, const T& y) { return key(x) < key(y); });
    }

    template<class T, class Destination>
    std::vector<T> route(std::vector<T>& send, Destination dest, Stats& stats) const {
        uint64_t remote = 0;
        #pragma omp parallel for num_threads(threads_) reduction(+:remote) if(send.size() >= 65536)
        for (size_t i = 0; i < send.size(); ++i) remote += dest(send[i]) != grid_.rank();
        stats.bytes += remote * sizeof(T);
        std::vector<T> received;
        grid_.route_2d_pods(send.data(), send.size(), dest, received, threads_);
        std::vector<T>().swap(send);
        return received;
    }

    // Full-pass buckets already fetched the old roots for pruning. Reuse the
    // snapshot after validation, including duplicated pivot rows in slices.
    // A cascade or CPU-ordered DP window has only pass-local endpoint IDs.
    void map_roots(std::vector<Item>* items) {
        if (!lost_) return;
        if (!items) {
            shard_.resolve_labels(endpoints_, true, threads_, true);
            return;
        }
        if (endpoints_.empty()) return;
        sort_by(*items, [](const Item& x) { return x.seq_id; });
        int failed = 0;
        #pragma omp parallel for schedule(static) num_threads(threads_) reduction(|:failed) if(endpoints_.size() >= 16384)
        for (size_t i = 0; i < endpoints_.size(); ++i) {
            const Id x = endpoints_[i];
            const auto it = std::lower_bound(items->begin(), items->end(), x,
                [](const Item& a, Id id) { return a.seq_id < id; });
            if (it == items->end() || it->seq_id != x) failed = 1;
            else endpoints_[i] = it->prior_root;
        }
        if (failed) throw std::logic_error("Missing verified endpoint in bucket snapshot");
    }

    // Original priorities are immutable and never replicated. If all input
    // lengths are directly readable, the full-pass fast path needs no query.
    void priorities(const std::vector<Occurrence>& nodes, std::vector<Best>& best,
                    const std::vector<uint32_t>& lengths, const SeqProvider* resident, Stats& stats) {
        const auto first = shard_.begin_id(grid_.rank());
        best.resize(nodes.size());
        if (resident) {
            #pragma omp parallel for schedule(static) num_threads(threads_) if(nodes.size() >= 16384)
            for (size_t i = 0; i < nodes.size(); ++i)
                best[i] = {nodes[i].root, resident->length(nodes[i].root)};
            return;
        }
        struct Query { Id root, slot; int peer; uint32_t length; };
        std::vector<Query> requests;
        for (size_t i = 0; i < nodes.size(); ++i) {
            const auto r = nodes[i].root;
            if (shard_.owner_of(r) == grid_.rank()) best[i] = {r, lengths[r-first]};
            else requests.push_back({r, static_cast<Id>(i), grid_.rank(), 0});
        }
        auto q = route(requests, [&](const Query& x) { return shard_.owner_of(x.root); }, stats);
        for (auto& x : q) x.length = lengths[x.root-first];
        auto replies = route(q, [](const Query& x) { return x.peer; }, stats);
        for (const auto& x : replies) best[x.slot] = {x.root, x.length};
    }

    void contract(std::vector<Occurrence>& nodes, std::vector<Best>& best,
                  const std::vector<uint32_t>& lengths, const SeqProvider* resident, Stats& stats) {
        // Compress IDs locally. Using a sorted index also preserves the
        // original ID tie break in the parallel UF.
        size_t used = 0;
        for (size_t i = 0; i < endpoints_.size(); i += 2) {
            if (endpoints_[i] == endpoints_[i+1]) continue;
            endpoints_[used++] = endpoints_[i];
            endpoints_[used++] = endpoints_[i+1];
        }
        endpoints_.resize(used);
        stats.edges = used/2;
        {
            struct Ref { Id root; size_t slot; };
            std::vector<Ref> refs(used);
            #pragma omp parallel for schedule(static) num_threads(threads_) if(used >= 16384)
            for (size_t i = 0; i < used; ++i) refs[i] = {endpoints_[i], i};
            sort_by(refs, [](const Ref& x) { return x.root; });
            nodes.reserve(used);
            for (const auto& x : refs) {
                if (nodes.empty() || nodes.back().root != x.root) nodes.push_back({x.root, 0});
                endpoints_[x.slot] = static_cast<Id>(nodes.size()-1);
            }
        }
        stats.incidences = nodes.size();
        priorities(nodes, best, lengths, resident, stats);
        WaitFreeUnionFindT<Id> uf;
        uf.reset(nodes.size(), threads_);
        #pragma omp parallel for schedule(static) num_threads(threads_) if(used >= 16384)
        for (size_t i = 0; i < used; i += 2)
            uf.unite_length_bounded(endpoints_[i], endpoints_[i+1],
                [&](Id v) { return best[v].len; }, 0.0f);
        std::vector<Id>().swap(endpoints_);
        uf.flatten_all(threads_);
        #pragma omp parallel for schedule(static) num_threads(threads_) if(nodes.size() >= 16384)
        for (size_t i = 0; i < nodes.size(); ++i) nodes[i].component = uf.direct_parent(i);
    }

    // Owner-side records only for shared roots. Receivers recognize private
    // roots by the absence of a reply after the first complete exchange.
    struct Shared { Id root; Best best; size_t start, stop; };
    struct Boundary { Id slot; Best last; };
    void propagate(const std::vector<Occurrence>& nodes, std::vector<Best>& best,
                   std::vector<Id>& delta, std::vector<uint8_t>& shared, Stats& stats) {
        const auto first = shard_.begin_id(grid_.rank());
        const auto by_root = [&](const Vote& v) { return shard_.owner_of(v.root); };
        std::vector<Vote> send;
        send.reserve(nodes.size());
        for (const auto& v : nodes) {
            const auto b = best[v.component];
            send.push_back({v.root, b.id, b.len, grid_.rank()});
        }
        std::vector<Shared> owned;
        std::vector<int> peers;
        std::vector<Boundary> boundary;
        for (;;) {
            ++stats.sweeps;
            auto votes = route(send, by_root, stats);
            sort_by(votes, [](const Vote& x) { return x.root; });
            std::vector<Vote> replies;
            size_t cursor = 0;
            for (size_t i = 0, j; i < votes.size(); i = j) {
                const auto r = votes[i].root;
                Best value{votes[i].best, votes[i].length};
                for (j = i+1; j < votes.size() && votes[j].root == r; ++j) {
                    const Best candidate{votes[j].best, votes[j].length};
                    if (candidate.improves(value)) value = candidate;
                }
                if (stats.sweeps == 1) {
                    if (j == i+1) continue;
                    const auto start = peers.size();
                    for (size_t k = i; k < j; ++k) peers.push_back(votes[k].peer);
                    owned.push_back({r, value, start, peers.size()});
                    cursor = owned.size()-1;
                } else {
                    while (cursor < owned.size() && owned[cursor].root < r) ++cursor;
                    if (cursor == owned.size() || owned[cursor].root != r)
                        throw std::logic_error("Vote for a private root");
                    if (!value.improves(owned[cursor].best)) continue;
                    owned[cursor].best = value;
                }
                const auto& group = owned[cursor];
                for (size_t k = group.start; k < group.stop; ++k)
                    replies.push_back({r, value.id, value.len, peers[k]});
            }
            std::vector<Vote>().swap(votes);
            auto updates = route(replies, [](const Vote& v) { return v.peer; }, stats);
            sort_by(updates, [](const Vote& x) { return x.root; });
            cursor = 0;
            for (const auto& v : updates) {
                if (stats.sweeps == 1) {
                    while (cursor < nodes.size() && nodes[cursor].root < v.root) ++cursor;
                    if (cursor == nodes.size() || nodes[cursor].root != v.root)
                        throw std::logic_error("Unknown shared root");
                    shared[cursor] = 1;
                    boundary.push_back({static_cast<Id>(cursor), {v.best, v.length}});
                } else {
                    while (cursor < boundary.size() && nodes[boundary[cursor].slot].root < v.root) ++cursor;
                    if (cursor == boundary.size() || nodes[boundary[cursor].slot].root != v.root)
                        throw std::logic_error("Unknown label update");
                    boundary[cursor].last = {v.best, v.length};
                }
                const Id slot = stats.sweeps == 1 ? static_cast<Id>(cursor) : boundary[cursor].slot;
                auto& winner = best[nodes[slot].component];
                const Best candidate{v.best, v.length};
                if (candidate.improves(winner)) winner = candidate;
            }
            if (stats.sweeps == 1) {
                stats.shared = owned.size();
                stats.shared_inc = boundary.size();
                std::vector<uint8_t> seen(nodes.size());
                for (const auto& b : boundary) {
                    auto& flag = seen[nodes[b.slot].component];
                    stats.boundary += !flag;
                    flag = 1;
                }
            }
            // One shared root in a component always agrees after the first
            // reply. Only connectors can have a better vote to send.
            for (const auto& b : boundary) {
                const auto v = nodes[b.slot];
                const Best winner = best[v.component];
                if (winner.improves(b.last))
                    send.push_back({v.root, winner.id, winner.len, grid_.rank()});
            }
            if (!grid_.allreduce_max_u64(!send.empty())) break;
        }
        for (const auto& x : owned)
            if (x.root != x.best.id) delta[x.root-first] = x.best.id;
    }

    // Retire subscriptions only when their root loses. A notification also
    // covers members which had no collision in this round. Keep the old
    // snapshot immutable until all updates name their final, canonical root.
    void publish(std::vector<Id>& parent, const std::vector<Id>& delta, Stats& stats) {
        const auto first = shard_.begin_id(grid_.rank());
        std::vector<Notice> notices;
        size_t keep = 0;
        for (const auto s : subscribers_) {
            const Id next = delta[s.root-first];
            if (next != nil) notices.push_back({s.root, next, s.peer});
            else subscribers_[keep++] = s;
        }
        subscribers_.resize(keep);
        stats.notifications = notices.size();
        std::vector<Notice> updates;
        if (lost_) {
            updates = route(notices, [](const Notice& n) { return n.peer; }, stats);
            sort_by(updates, [](const Notice& n) { return n.root; });
        }
        // Scan local parents once. No reads of another worker's new parent.
        #pragma omp parallel for schedule(static) num_threads(threads_) if(parent.size() >= 65536)
        for (size_t i = 0; i < parent.size(); ++i) {
            const Id old = parent[i];
            if (old >= first && old-first < delta.size()) {
                const Id next = delta[old-first];
                if (next != nil) parent[i] = next;
            } else if (!updates.empty()) {
                const auto it = std::lower_bound(updates.begin(), updates.end(), old,
                    [](const Notice& n, Id r) { return n.root < r; });
                if (it != updates.end() && it->root == old) parent[i] = it->best;
            }
        }
        // Each changed local root and each notification implies at least
        // one member here. Unchanged remote references stay registered.
        std::vector<Id> targets;
        for (const auto id : delta) if (id != nil) {
            ++stats.changed;
            if (shard_.owner_of(id) != grid_.rank()) targets.push_back(id);
        }
        for (const auto& x : updates)
            if (shard_.owner_of(x.best) != grid_.rank()) targets.push_back(x.best);
        sort_by(targets, [](Id x) { return x; });
        targets.erase(std::unique(targets.begin(), targets.end()), targets.end());
        std::vector<Link> joins;
        std::vector<Id> next;
        next.reserve(references_.size()+targets.size());
        size_t a = 0, b = 0;
        for (const auto r : references_) {
            while (a < targets.size() && targets[a] < r) {
                joins.push_back({targets[a], grid_.rank()});
                next.push_back(targets[a++]);
            }
            if (a < targets.size() && targets[a] == r) ++a;
            if (b < updates.size() && updates[b].root == r) ++b;
            else next.push_back(r);
        }
        if (b != updates.size()) throw std::logic_error("Update for an unregistered root");
        while (a < targets.size()) {
            joins.push_back({targets[a], grid_.rank()});
            next.push_back(targets[a++]);
        }
        references_.swap(next);
        stats.subscriptions = joins.size();
        auto received = route(joins, [&](const Link& q) { return shard_.owner_of(q.root); }, stats);
        subscribers_.insert(subscribers_.end(), received.begin(), received.end());
    }

public:
    SharedRootCC(const MpiGrid& grid, const ParentShards<Id>& shard, int threads, bool verbose)
        : grid_(grid), shard_(shard), threads_(threads), verbose_(verbose) {}

    bool verbose() const noexcept { return verbose_; }
    uint64_t lost() const noexcept { return lost_; }
    void reset() {
        lost_ = epoch_ = 0;
        std::vector<Id>().swap(endpoints_);
        std::vector<Id>().swap(references_);
        std::vector<Link>().swap(subscribers_);
    }
    void append(const std::vector<Edge>& edges) {
        const size_t offset = endpoints_.size();
        if (edges.size() > (endpoints_.max_size()-offset)/2)
            throw std::length_error("Too many local CC endpoints");
        endpoints_.resize(offset+2*edges.size());
        #pragma omp parallel for schedule(static) num_threads(threads_) if(edges.size() >= 16384)
        for (size_t i = 0; i < edges.size(); ++i) {
            endpoints_[offset+2*i] = edges[i].u;
            endpoints_[offset+2*i+1] = edges[i].v;
        }
    }

    // Bucket waves keep a complete key on one worker. A scattered CPU
    // commit may repeat an endpoint across ranks even in the first epoch.
    void finish(std::vector<Id>& parent, const std::vector<uint32_t>& lengths,
                std::vector<Item>* items, const SeqProvider* resident, bool whole_buckets,
                CcTiming* timing = nullptr) try {
        const double enter = timing ? MPI_Wtime() : 0;
        const auto endpoints = grid_.allreduce_max_u64(endpoints_.size());
        const double start = MPI_Wtime();
        if (timing) timing->enter_s += start - enter;
        if (!endpoints) return;
        const double mpi_start = timing ? grid_.metrics().mpi_seconds() : 0;
        Stats s;
        std::vector<Occurrence> nodes;
        std::vector<Best> best;
        map_roots(items);
        contract(nodes, best, lengths, resident, s);
        const double local_end = MPI_Wtime();
        const double mpi_local_end = timing ? grid_.metrics().mpi_seconds() : 0;
        std::vector<Id> delta(parent.size(), nil);
        std::vector<uint8_t> shared(nodes.size());
        if (lost_ || !whole_buckets) propagate(nodes, best, delta, shared, s);

        std::vector<Change> changes;
        for (size_t i = 0; i < nodes.size(); ++i) {
            if (shared[i]) continue;
            const auto& x = nodes[i];
            const Id b = best[x.component].id;
            if (x.root != b) changes.push_back({x.root, b});
        }
        std::vector<Occurrence>().swap(nodes);
        std::vector<Best>().swap(best);
        auto changed = route(changes, [&](const Change& x) { return shard_.owner_of(x.root); }, s);
        const auto first = shard_.begin_id(grid_.rank());
        for (const auto& x : changed) delta[x.root-first] = x.best;
        const double global_end = MPI_Wtime();
        const double mpi_global_end = timing ? grid_.metrics().mpi_seconds() : 0;
        publish(parent, delta, s);
        uint64_t v[]{s.edges, s.incidences, s.shared, s.shared_inc, s.boundary,
                     s.changed, s.notifications, s.subscriptions, s.bytes}, sum[9]{};
        grid_.allreduce_sum_u64_array(v, sum, 9);
        if (timing) {
            timing->local_s += local_end - start;
            timing->global_s += global_end - local_end;
            timing->publish_s += MPI_Wtime() - global_end;
            timing->local_mpi_s += mpi_local_end - mpi_start;
            timing->global_mpi_s += mpi_global_end - mpi_local_end;
            timing->publish_mpi_s += grid_.metrics().mpi_seconds() - mpi_global_end;
        }
        lost_ += sum[5];
        ++epoch_;
        if (lost_ > shard_.begin_id(grid_.size()))
            throw CollectiveValidationError("Local CC retired too many roots");
        if (verbose_ && !grid_.rank()) {
            const uint64_t unique = sum[1] - sum[3] + sum[2];
            std::fprintf(stderr, "[P12] epoch=%llu E=%llu U=%llu I=%llu S=%llu H=%llu J=%llu B=%llu "
                         "T=%llu merged=%llu notify=%llu subscribe=%llu remote_bytes=%llu "
                         "rank0_local_s=%.6f rank0_global_s=%.6f rank0_publish_s=%.6f\n",
                         (unsigned long long)epoch_, (unsigned long long)sum[0], (unsigned long long)unique,
                         (unsigned long long)sum[1], (unsigned long long)sum[2], (unsigned long long)sum[3],
                         (unsigned long long)sum[4], (unsigned long long)(sum[3]-sum[4]),
                         (unsigned long long)s.sweeps, (unsigned long long)sum[5], (unsigned long long)sum[6],
                         (unsigned long long)sum[7], (unsigned long long)sum[8],
                         local_end-start, global_end-local_end, MPI_Wtime()-global_end);
        }
    } catch (const std::exception& e) {
        std::fprintf(stderr, "[P12] rank %d: %s\n", grid_.rank(), e.what());
        MPI_Abort(grid_.comm(), 1);
        throw;
    }
};

} // namespace yclust::mpi
#endif
