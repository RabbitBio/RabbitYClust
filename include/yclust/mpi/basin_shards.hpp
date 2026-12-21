#pragma once

#include "yclust/engine/basin_executor.hpp"
#include "yclust/mpi/ordinal_source.hpp"
#include "yclust/mpi/member_shards.hpp"
#include "yclust/mpi/subtree_shards.hpp"
#include "yclust/mpi/cascade_shards.hpp"
#include "ips2ra.hpp"

#include <algorithm>
#include <chrono>
#include <ctime>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <memory>
#include <numeric>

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

    MemberShards<IdT> index_;
    const bool by_residues_, profile_, scalar_first_, parallel_scan_;

    struct RankProfile {
        BasinProfile tiers;
        uint64_t basins = 0, members = 0, residues = 0, dp = 0, stars = 0;
        double wall = 0, cpu = 0;
    };

    static double cpu_time() {
        timespec ts{};
        if (clock_gettime(CLOCK_PROCESS_CPUTIME_ID, &ts) != 0) return 0;
        return static_cast<double>(ts.tv_sec) + ts.tv_nsec * 1e-9;
    }

    void report_profile(const RankProfile& local, int threads) const {
        static_assert(std::is_trivially_copyable_v<RankProfile>);
        std::vector<RankProfile> rows(grid_.rank() ? 0 : grid_.size());
        MPI_Gather(&local, sizeof(local), MPI_BYTE, rows.data(), sizeof(local),
                   MPI_BYTE, 0, grid_.comm());
        for (size_t r = 0; r < rows.size(); ++r) {
            const auto& x = rows[r];
            auto sum = x.tiers.giant.kernels;
            sum += x.tiers.medium.kernels;
            sum += x.tiers.micro.kernels;
            const double util = sum.simd_issued ? double(sum.simd_cells) / sum.simd_issued : 0;
            // Kernel times are accumulated across workers. The residual is
            // worker capacity outside these timers, including idle slots.
            std::ostringstream out;
            out << std::fixed << std::setprecision(8)
                << "[MPI basin] rank=" << r << " weight=" << (by_residues_ ? "residues" : "members")
                << " basins=" << x.basins << " members=" << x.members << " residues=" << x.residues
                << " dp=" << x.dp << " estimated_cells=" << sum.estimated_cells
                << " executed_cells=" << sum.simd_cells + sum.scalar_cells
                << " simd_cells=" << sum.simd_cells << " simd_issued=" << sum.simd_issued
                << " scalar_cells=" << sum.scalar_cells << " simd_pairs=" << sum.simd_pairs
                << " scalar_pairs=" << sum.scalar_pairs << " screen_cells=" << sum.screen_cells
                << " screen_pairs=" << sum.screen_pairs << " packets=" << sum.packets
                << " simd_util=" << util << " dp_thread_s=" << sum.thread_seconds
                << " compute_s=" << x.wall << " cpu_s=" << x.cpu << " stars=" << x.stars
                << " dp_cpu_s=" << sum.cpu_ns * 1e-9
                << " non_dp_cpu_s=" << std::max(0., x.cpu - sum.cpu_ns * 1e-9)
                << " other_slot_s=" << std::max(0., threads * x.wall - sum.thread_seconds);
            const auto tier = [&](const char* name, const BasinTierProfile& t) {
                const auto& k = t.kernels;
                out << ' ' << name << "_s=" << t.seconds << ' ' << name << "_dp=" << t.calls
                    << ' ' << name << "_cells=" << k.simd_cells + k.scalar_cells
                    << ' ' << name << "_issued=" << k.simd_issued
                    << ' ' << name << "_dp_thread_s=" << k.thread_seconds;
            };
            tier("giant", x.tiers.giant);
            tier("medium", x.tiers.medium);
            tier("micro", x.tiers.micro);
            const auto& p = x.tiers;
            out << " scalar_first=" << scalar_first_ << " waves=" << p.waves
                << " parallel_scan=" << parallel_scan_ << " scan_chunks=" << p.scan_chunks
                << " scan_members=" << p.scan_members << " scan_assisted=" << p.scan_assisted
                << " prepare_s=" << p.prepare_s << " prepare_tail_s=" << p.prepare_tail_s
                << " cover_s=" << p.cover_s << " cover_tail_s=" << p.cover_tail_s
                << " finish_s=" << p.finish_s << " finish_tail_s=" << p.finish_tail_s;
            const auto batch = [&](const char* name, double wall, const align::BatchProfile& b) {
                out << ' ' << name << "_s=" << wall << ' ' << name << "_tail_s=" << b.tail_s
                    << ' ' << name << "_batches=" << b.parallel_batches
                    << ' ' << name << "_fallbacks=" << b.scalar_tasks
                    << ' ' << name << "_scalar_last=" << b.scalar_last
                    << ' ' << name << "_scalar_tail_s=" << b.scalar_tail_s;
            };
            batch("align", p.align_s, p.align);
            batch("residual", p.residual_s, p.residual);
            std::cerr << out.str() << '\n';
        }
    }

    // Return assignments in bounded chunks. The owner sends original IDs, so
    // the coordinator never needs to translate them through a global inverse.
    void collect(const BasinView<IdT>* root, const std::vector<IdT>& ids,
                 const std::vector<IdT>& reps, int threads) const {
        constexpr size_t batch = 1u << 18;
        std::vector<IdT> keys, values;
        for (int r = 0; r < grid_.size(); ++r) {
            if (!root && grid_.rank() != r) continue;
            uint64_t n = ids.size();
            if (r) {
                if (root) MPI_Recv(&n, 1, MPI_UINT64_T, r, 3601, grid_.comm(), MPI_STATUS_IGNORE);
                else MPI_Send(&n, 1, MPI_UINT64_T, 0, 3601, grid_.comm());
            }
            for (size_t first = 0; first < n; first += batch) {
                const auto count = std::min<size_t>(batch, n-first);
                if (r) {
                    const auto exchange = [&](const auto& input, auto& buffer) {
                        if (root) buffer.resize(count);
                        MpiGrid::sendrecv_bytes(grid_.comm(), root ? MPI_PROC_NULL : 0,
                            root ? nullptr : input.data()+first, root ? 0 : count*sizeof(IdT),
                            root ? r : MPI_PROC_NULL, buffer.data(), root ? count*sizeof(IdT) : 0);
                    };
                    exchange(ids, keys);
                    exchange(reps, values);
                }
                if (root) {
                    const auto* id = r ? keys.data() : ids.data()+first;
                    const auto* rep = r ? values.data() : reps.data()+first;
                    #pragma omp parallel for schedule(static) num_threads(threads) if(count >= 65536)
                    for (size_t i = 0; i < count; ++i) root->representatives[id[i]] = rep[i];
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
    explicit BasinShards(const MpiGrid& grid, bool by_residues = false, bool profile = false,
                         bool scalar_first = false, bool parallel_scan = false)
        : grid_(grid), index_(grid), by_residues_(by_residues), profile_(profile),
          scalar_first_(scalar_first), parallel_scan_(parallel_scan) {}

    BasinSummary group(const ParentShards<IdT>& parents, const std::vector<IdT>* active,
                       int threads, bool local_active, const std::vector<uint32_t>& lengths) {
        auto meter = grid_.metrics().scope(MetricStage::Basin);
        return index_.group(parents, active, threads, local_active, by_residues_ ? &lengths : nullptr);
    }

    void retain(const Edge* data, size_t n) {
        retain_local(data, grid_.rank() ? 0 : n, 1);
    }

    // Edges are already on bucket workers, keyed by original input ordinals.
    void retain_local(const Edge* data, size_t n, int threads) {
        std::vector<Edge> received;
        grid_.route_2d_pods(data, n, [&](const Edge& e) { return shard(e.v); }, received, threads);
        retained_.insert(retained_.end(), received.begin(), received.end());
    }

    BasinStats refine(const SeqProvider& provider, const OrdinalSource& source,
                      const PipelineOptions& opts, const SimilarityProfile* profile,
                      const BasinView<IdT>* root, CascadeShards<IdT>* cascade = nullptr) {
        auto meter = grid_.metrics().scope(MetricStage::Basin);
        struct Settings {
            SimilarityProfile profile;
            size_t bits;
            bool weighted, dynamic, hubs;
        } settings{};
        static_assert(std::is_trivially_copyable_v<Settings>);
        if (root) {
            settings = {*profile, root->negatives ? root->negatives->log2_slots() : 0,
                        root->active && profile->cluster_mode == ClusterMode::SetCover,
                        opts.enable_dynamic_graph_set_cover, opts.enable_hub_tier_index};
        }
        MPI_Bcast(&settings, sizeof(settings), MPI_BYTE, 0, grid_.comm());
        auto local = opts;
        local.enable_dynamic_graph_set_cover = settings.dynamic;
        local.enable_hub_tier_index = settings.hubs;
        local.show_progress = false;
        std::vector<RangeSpan> spans;
        std::vector<IdT> ids;
        const int threads = static_cast<int>(opts.threads);
        const auto descriptors = index_.job_count();
        index_.distribute(spans, ids, threads);
        assigned += spans.size();
        meter.add_work(ids.size());
        const auto peak = grid_.allreduce_max_u64(ids.size());
        const auto max_jobs = grid_.allreduce_max_u64(descriptors);
        if (root && opts.verbose) {
            std::cerr << "[MPI] Basin members on rank 0: " << ids.size()
                      << " (max per rank " << peak << ")\n";
            std::cerr << "[MPI] Basin descriptors on rank 0: " << descriptors
                      << " (max per rank " << max_jobs << ")\n";
        }
        std::vector<RootMemberPairT<IdT>> members(ids.size());
        std::vector<IdT> sorted(ids.size());
        {
            // Sort the metadata keys, leaving the member order of every
            // basin intact, including ties from the original root sort.
            std::vector<IdT> order(ids.size());
            std::iota(order.begin(), order.end(), IdT{0});
            if (order.size() > 1)
                ips2ra::parallel::sort(order.begin(), order.end(), [&](IdT i) { return ids[i]; }, threads);
            for (size_t i = 0; i < order.size(); ++i) {
                const auto j = order[i];
                sorted[i] = ids[j];
                members[j].seq_id = static_cast<IdT>(i);
            }
        }
        std::vector<IdT>().swap(ids);
        std::vector<IdT> basin_of(sorted.size());
        {
            for (size_t b = 0; b < spans.size(); ++b) {
                const auto sp = spans[b];
                for (size_t j = 0; j < sp.length; ++j)
                    basin_of[members[sp.offset + j].seq_id] = static_cast<IdT>(b);
            }
        }
        std::vector<Edge> edges;
        std::vector<uint64_t> offsets(spans.size() + 1, 0);
        partition_edges(sorted, basin_of, edges, offsets, threads);
        std::vector<IdT>().swap(basin_of);
        inherited += edges.size();
        std::vector<CentroidSubtreeMeta> meta;
        if (settings.weighted) {
            if (cascade) meta = cascade->fetch_meta(sorted);
            else meta = build_subtree_shards<IdT>(grid_, provider, root ? &root->representatives : nullptr,
                                                  sorted, threads);
        }
        const bool windowed = source.rma_enabled();
        if (!windowed && source.needs_pull()) {
            auto prepare = grid_.metrics().scope(MetricStage::BasinPrepare);
            prepare.add_work(source.wants_ids() ? sorted.size() : 0);
            source.prepare(sorted.data(), sorted.size());
        }
        const auto cache = sync_cache(root ? root->negatives : nullptr, settings.bits);
        std::vector<IdT> reps = sorted;
        RankProfile counters;
        BasinStats work;
        // Each call sees the same edge storage, so count inherited edges once.
        work.inherited_edges = edges.size();
        const auto refine_batch = [&](const std::vector<RangeSpan>& jobs,
                                      const std::vector<uint64_t>& edge_offsets, size_t count) {
            const BasinView<IdT> view{jobs, members, &sorted, nullptr,
                                      settings.weighted ? meta.data() : nullptr, sorted.data(), sorted.size(),
                                      root ? root->negatives : cache.get(), reps, true,
                                      profile_ ? &counters.tiers : nullptr, scalar_first_, parallel_scan_};
            // TierTimer overwrites the three tier totals. Wave and scan
            // counters already accumulate directly in the shared profile.
            const auto giant = counters.tiers.giant;
            const auto medium = counters.tiers.medium;
            const auto micro = counters.tiers.micro;
            using Clock = std::chrono::steady_clock;
            const auto before = profile_ ? Clock::now() : Clock::time_point{};
            const auto cpu = profile_ ? cpu_time() : 0.;
            BasinStats part;
            {
                auto compute = grid_.metrics().scope(MetricStage::BasinCompute);
                part = refine_basin_tiers(provider, settings.profile, local, view, edges, edge_offsets,
                                          nullptr, "", count);
                compute.add_work(part.dp);
            }
            work.dp += part.dp;
            work.fast_stars += part.fast_stars;
            work.max_ms = std::max(work.max_ms, part.max_ms);
            work.giant_count += part.giant_count;
            work.giant_members += part.giant_members;
            work.giant_dp += part.giant_dp;
            work.giant_seconds += part.giant_seconds;
            if (!profile_) return;
            counters.cpu += cpu_time() - cpu;
            counters.wall += std::chrono::duration<double>(Clock::now() - before).count();
            const auto add = [](BasinTierProfile& dst, const BasinTierProfile& prev) {
                dst.kernels += prev.kernels;
                dst.calls += prev.calls;
                dst.seconds += prev.seconds;
            };
            add(counters.tiers.giant, giant);
            add(counters.tiers.medium, medium);
            add(counters.tiers.micro, micro);

            // Scan after compute and before the next prepare evicts these rows.
            auto scan = grid_.metrics().scope(MetricStage::ProfileScan);
            uint64_t residues = 0;
            #pragma omp parallel for reduction(+:residues) num_threads(threads) schedule(static) if(count >= 65536)
            for (size_t b = 0; b < jobs.size(); ++b) {
                const auto& sp = jobs[b];
                for (size_t j = 0; j < sp.length; ++j)
                    residues += provider.length(sorted[members[sp.offset + j].seq_id]);
            }
            counters.residues += residues;
        };
        if (!windowed) {
            refine_batch(spans, offsets, sorted.size());
        } else {
            // RMA preparation is rank-local. Slice only descriptors, keeping
            // absolute member and edge offsets and the rank-wide ordinal map.
            const size_t limit = std::max<size_t>(1, source.prefetch_rows());
            std::vector<RangeSpan> jobs;
            std::vector<uint64_t> edge_offsets;
            std::vector<IdT> requests;
            for (size_t first = 0; first < spans.size();) {
                size_t end = first;
                size_t count = 0;
                do {
                    count += spans[end++].length;
                } while (end < spans.size() && count < limit && spans[end].length <= limit - count);
                {
                    auto prepare = grid_.metrics().scope(MetricStage::BasinPrepare);
                    jobs.assign(spans.begin() + first, spans.begin() + end);
                    edge_offsets.assign(offsets.begin() + first, offsets.begin() + end + 1);
                    // Residue-weighted placement can reorder spans. A single
                    // oversized basin stays intact and uses on-demand misses.
                    requests.clear();
                    requests.reserve(std::min(limit, count));
                    for (const auto& sp : jobs) {
                        const size_t n = std::min<size_t>(sp.length, limit - requests.size());
                        for (size_t j = 0; j < n; ++j)
                            requests.push_back(sorted[members[sp.offset + j].seq_id]);
                    }
                    prepare.add_work(requests.size());
                    source.prepare(requests.data(), requests.size());
                }
                refine_batch(jobs, edge_offsets, count);
                first = end;
            }
            if (!spans.empty()) source.prepare(nullptr, 0);
        }
        if (profile_) {
            counters.basins = spans.size();
            counters.members = sorted.size();
            counters.dp = work.dp;
            counters.stars = work.fast_stars;
            report_profile(counters, threads);
        }

        // After all previous-pass weights are consumed, only surviving roots
        // change. A singleton in a later pass already points to itself.
        if (!cascade && root && !root->active) {
            root->representatives.resize(provider.num_sequences());
            #pragma omp parallel for schedule(static) num_threads(threads)
            for (size_t i = 0; i < root->representatives.size(); ++i)
                root->representatives[i] = static_cast<IdT>(i);
        }
        if (cascade) cascade->collect(sorted, reps);
        else collect(root, sorted, reps, threads);
        uint64_t send[] = {work.dp, work.fast_stars, work.inherited_edges,
                           work.giant_count, work.giant_members, work.giant_dp};
        uint64_t sum[6];
        grid_.allreduce_sum_u64_array(send, sum, 6);
        if (sum[3]) {
            uint64_t maxima[3]{};
            MPI_Reduce(send + 3, maxima, 3, MPI_UINT64_T, MPI_MAX, 0, grid_.comm());
            const auto seconds = grid_.allreduce_max_f64(work.giant_seconds);
            if (root && opts.verbose)
                std::cerr << "[MPI] Giant basins: count=" << sum[3] << " members=" << sum[4]
                          << " dp=" << sum[5] << " max_count=" << maxima[0]
                          << " max_members=" << maxima[1] << " max_dp=" << maxima[2]
                          << " max_s=" << seconds << '\n';
        }
        return {sum[0], sum[1], sum[2], grid_.allreduce_max_f64(work.max_ms)};
    }
};

}  // namespace yclust::mpi
