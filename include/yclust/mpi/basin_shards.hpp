#pragma once

#include "yclust/engine/basin_executor.hpp"
#include "yclust/mpi/ordinal_source.hpp"
#include "ips2ra.hpp"

#include <memory>
#include <numeric>
#include <queue>

namespace yclust::mpi {

// One pass of inherited edges, keyed by the second ordinal while the final
// components are still unknown. Once the components are known the vertex
// directory and edges are joined on the same shard, then sent to basin owners.
template <class IdT>
class BasinShards {
    using Edge = VerifiedEdgeT<IdT>;
    const MpiGrid& grid_;
    std::vector<Edge> retained_;

    int shard(IdT id) const noexcept { return static_cast<int>(id % grid_.size()); }

    template<class T>
    void transfer(std::vector<T>& data, int from, int to) const {
        static_assert(std::is_trivially_copyable_v<T>);
        if (from == to) return;
        const bool send = grid_.rank() == from;
        const auto bytes = data.size() * sizeof(T);
        MpiGrid::sendrecv_bytes(grid_.comm(), send ? to : MPI_PROC_NULL,
                                data.data(), send ? bytes : 0, send ? MPI_PROC_NULL : from,
                                data.data(), send ? 0 : bytes);
    }

    // The input spans are already largest first. Each rank must receive a
    // subsequence in this order, otherwise the tier cutoffs would be wrong.
    void distribute(const BasinView<IdT>* root, bool weighted, std::vector<RangeSpan>& spans,
                    std::vector<IdT>& ids, std::vector<CentroidSubtreeMeta>& meta) const {
        const int rank = grid_.rank();
        std::vector<std::vector<size_t>> plan;
        if (root) {
            using Load = std::pair<uint64_t, int>;
            std::priority_queue<Load, std::vector<Load>, std::greater<Load>> queue;
            plan.resize(grid_.size());
            for (int r = 0; r < grid_.size(); ++r) queue.emplace(0, r);
            for (size_t b = 0; b < root->spans.size(); ++b) {
                auto [load, r] = queue.top();
                queue.pop();
                plan[r].push_back(b);
                queue.emplace(load + root->spans[b].length, r);
            }
        }
        // Pack at most one destination at a time. Keep rank zero's slice last.
        for (int r = grid_.size() - 1; r >= 0; --r) {
            if (rank && rank != r) continue;
            uint64_t sizes[2] = {};
            if (root) {
                sizes[0] = plan[r].size();
                for (size_t b : plan[r]) sizes[1] += root->spans[b].length;
                if (r) MPI_Send(sizes, 2, MPI_UINT64_T, r, 3600, grid_.comm());
            } else {
                MPI_Recv(sizes, 2, MPI_UINT64_T, 0, 3600, grid_.comm(), MPI_STATUS_IGNORE);
            }
            std::vector<uint32_t> lengths(sizes[0]);
            ids.resize(sizes[1]);
            if (weighted) meta.resize(sizes[1]);
            if (root) {
                size_t i = 0, j = 0;
                for (size_t b : plan[r]) {
                    const auto span = root->spans[b];
                    lengths[j++] = span.length;
                    for (size_t k = 0; k < span.length; ++k, ++i) {
                        const auto id = root->ordinal(root->members[span.offset + k].seq_id);
                        ids[i] = id;
                        if (!weighted) continue;
                        if (!root->meta_ids) {
                            meta[i] = root->meta[id];
                        } else if (root->active && root->meta_ids == root->active->data()) {
                            meta[i] = root->meta[root->members[span.offset + k].seq_id];
                        } else {
                            const auto* begin = root->meta_ids;
                            const auto* end = begin + root->meta_count;
                            const auto* it = std::lower_bound(begin, end, id);
                            meta[i] = it != end && *it == id ? root->meta[it - begin] : CentroidSubtreeMeta{};
                        }
                    }
                }
            }
            transfer(lengths, 0, r);
            transfer(ids, 0, r);
            transfer(meta, 0, r);
            if (rank == r) {
                uint64_t offset = 0;
                for (auto n : lengths) {
                    spans.push_back({offset, n});
                    offset += n;
                }
            }
        }
    }

    void partition_edges(const std::vector<IdT>& sorted, const std::vector<IdT>& basin_of,
                         std::vector<Edge>& edges, std::vector<uint64_t>& offsets, int threads) {
        if (!grid_.allreduce_sum_u64(retained_.size())) return;
        struct Owner { IdT id; int rank; };
        std::vector<Owner> directory;
        {
            std::vector<Owner> local;
            local.reserve(sorted.size());
            for (IdT id : sorted) local.push_back({id, grid_.rank()});
            grid_.route_2d_pods(local.data(), local.size(),
                [&](const Owner& x) { return shard(x.id); }, directory, threads);
        }
        if (directory.size() > 1)
            ips2ra::parallel::sort(directory.begin(), directory.end(),
                [](const Owner& x) { return x.id; }, threads);
        // Records without a destination refer to singleton endpoints. A
        // length-bounded union can also leave u and v in different basins.
        struct Routed { Edge edge; int owner; };
        std::vector<Routed> outgoing;
        outgoing.reserve(retained_.size());
        for (const auto& e : retained_) {
            const auto it = std::lower_bound(directory.begin(), directory.end(), e.v,
                [](const Owner& x, IdT v) { return x.id < v; });
            if (it != directory.end() && it->id == e.v) outgoing.push_back({e, it->rank});
        }
        std::vector<Owner>().swap(directory);
        std::vector<Edge>().swap(retained_);
        std::vector<Routed> incoming;
        grid_.route_2d_pods(outgoing.data(), outgoing.size(),
            [](const Routed& x) { return x.owner; }, incoming, threads);
        std::vector<Routed>().swap(outgoing);

        const auto basin = [&](IdT id) {
            const auto it = std::lower_bound(sorted.begin(), sorted.end(), id);
            return it != sorted.end() && *it == id ? basin_of[it - sorted.begin()] : invalid_seq_id<IdT>();
        };
        std::vector<IdT> tags(incoming.size(), invalid_seq_id<IdT>());
        #pragma omp parallel for schedule(static) num_threads(threads)
        for (size_t i = 0; i < incoming.size(); ++i) {
            const auto& e = incoming[i].edge;
            const IdT b = basin(e.u);
            if (b != invalid_seq_id<IdT>() && b == basin(e.v)) tags[i] = b;
        }
        for (auto b : tags) if (b != invalid_seq_id<IdT>()) ++offsets[b + 1];
        std::partial_sum(offsets.begin(), offsets.end(), offsets.begin());
        edges.resize(offsets.back());
        auto next = offsets;
        for (size_t i = 0; i < tags.size(); ++i)
            if (tags[i] != invalid_seq_id<IdT>()) edges[next[tags[i]]++] = incoming[i].edge;
    }

    // The cache keys include a quantized diagonal. A worker must use the
    // exact frozen slot values, even for pairs not present in inherited edges.
    std::unique_ptr<NegativePairCache> sync_cache(const NegativePairCache* cache, size_t bits) const {
        if (!bits) return {};
        std::unique_ptr<NegativePairCache> replica;
        if (!cache) replica = std::make_unique<NegativePairCache>(bits);
        constexpr size_t block = 1u << 17;
        const size_t slots = size_t{1} << bits;
        std::vector<uint64_t> values(std::min(slots, block));
        for (size_t start = 0; start < slots; start += block) {
            const auto n = std::min(slots - start, block);
            if (cache) for (size_t i = 0; i < n; ++i) values[i] = cache->load_entry(start + i);
            MPI_Bcast(values.data(), static_cast<int>(n), MPI_UINT64_T, 0, grid_.comm());
            if (replica) for (size_t i = 0; i < n; ++i) replica->store_entry(start + i, values[i]);
        }
        return replica;
    }

public:
    uint64_t assigned = 0;
    uint64_t inherited = 0;
    explicit BasinShards(const MpiGrid& grid) : grid_(grid) {}

    void retain(const Edge* data, size_t n) {
        std::vector<Edge> received;
        grid_.route_2d_pods(data, grid_.rank() ? 0 : n,
            [&](const Edge& e) { return shard(e.v); }, received);
        retained_.insert(retained_.end(), received.begin(), received.end());
    }

    BasinStats refine(const SeqProvider& provider, const OrdinalSource& source,
                      const PipelineOptions& opts, const SimilarityProfile* profile,
                      const BasinView<IdT>* root) {
        struct Settings {
            SimilarityProfile profile;
            size_t bits;
            bool weighted, dynamic, hubs;
        } settings{};
        static_assert(std::is_trivially_copyable_v<Settings>);
        if (root) {
            settings = {*profile, root->negatives ? root->negatives->log2_slots() : 0,
                        root->meta != nullptr, opts.enable_dynamic_graph_set_cover, opts.enable_hub_tier_index};
        }
        MPI_Bcast(&settings, sizeof(settings), MPI_BYTE, 0, grid_.comm());
        auto local = opts;
        local.enable_dynamic_graph_set_cover = settings.dynamic;
        local.enable_hub_tier_index = settings.hubs;
        local.show_progress = false;
        std::vector<RangeSpan> spans;
        std::vector<IdT> ids;
        std::vector<CentroidSubtreeMeta> meta;
        distribute(root, settings.weighted, spans, ids, meta);
        assigned += spans.size();
        const int threads = static_cast<int>(opts.threads);
        std::vector<RootMemberPairT<IdT>> members(ids.size());
        std::vector<IdT> sorted(ids.size()), basin_of(ids.size());
        {
            // Sort the metadata keys, leaving the member order of every
            // basin intact, including ties from the original root sort.
            std::vector<IdT> order(ids.size());
            std::iota(order.begin(), order.end(), IdT{0});
            if (order.size() > 1)
                ips2ra::parallel::sort(order.begin(), order.end(), [&](IdT i) { return ids[i]; }, threads);
            std::vector<CentroidSubtreeMeta> weights(meta.size());
            for (size_t i = 0; i < order.size(); ++i) {
                const auto j = order[i];
                sorted[i] = ids[j];
                members[j].seq_id = static_cast<IdT>(i);
                if (settings.weighted) weights[i] = meta[j];
            }
            meta.swap(weights);
            for (size_t b = 0; b < spans.size(); ++b) {
                const auto sp = spans[b];
                for (size_t j = 0; j < sp.length; ++j)
                    basin_of[members[sp.offset + j].seq_id] = static_cast<IdT>(b);
            }
        }
        std::vector<IdT>().swap(ids);
        std::vector<Edge> edges;
        std::vector<uint64_t> offsets(spans.size() + 1, 0);
        partition_edges(sorted, basin_of, edges, offsets, threads);
        std::vector<IdT>().swap(basin_of);
        inherited += edges.size();
        source.prepare(sorted.data(), root ? 0 : sorted.size());
        const auto cache = sync_cache(root ? root->negatives : nullptr, settings.bits);
        std::vector<IdT> reps = sorted;
        const BasinView<IdT> view{spans, members, &sorted, nullptr,
                                  settings.weighted ? meta.data() : nullptr, sorted.data(), sorted.size(),
                                  root ? root->negatives : cache.get(), reps};
        const auto work = refine_basin_tiers(provider, settings.profile, local, view, edges, offsets,
                                             nullptr, "", sorted.size());

        // Singletons keep the CPU initialization. No rank needs a global
        // assignment vector except the caller continuing the cascade.
        for (int r = 0; r < grid_.size(); ++r) {
            if (!root && grid_.rank() != r) continue;
            if (r) {
                uint64_t n = sorted.size();
                if (root) {
                    MPI_Recv(&n, 1, MPI_UINT64_T, r, 3601, grid_.comm(), MPI_STATUS_IGNORE);
                    sorted.resize(n);
                    reps.resize(n);
                } else {
                    MPI_Send(&n, 1, MPI_UINT64_T, 0, 3601, grid_.comm());
                }
                transfer(sorted, r, 0);
                transfer(reps, r, 0);
            }
            if (root) {
                #pragma omp parallel for schedule(static) num_threads(threads)
                for (size_t i = 0; i < sorted.size(); ++i)
                    root->representatives[root->index(sorted[i])] = reps[i];
            }
        }
        uint64_t send[] = {work.dp, work.fast_stars, work.inherited_edges};
        uint64_t sum[3];
        grid_.allreduce_sum_u64_array(send, sum, 3);
        return {sum[0], sum[1], sum[2], grid_.allreduce_max_f64(work.max_ms)};
    }
};

}  // namespace yclust::mpi
