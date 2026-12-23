#include "yclust/mpi/memory_plan.hpp"
#include "yclust/mpi/dist_pipeline.hpp"
#include "yclust/engine/round_executor.hpp"
#include "yclust/mpi/round_shards.hpp"
#include "yclust/mpi/checked_io.hpp"
#include "yclust/mpi/component_shards.hpp"
#include "yclust/mpi/basin_shards.hpp"
#include "yclust/mpi/boundary_shards.hpp"
#include "yclust/mpi/mega_hub_shards.hpp"
#include "yclust/mpi/bucket_shards.hpp"
#include "yclust/mpi/ordered_unions.hpp"
#include "yclust/mpi/parent_shards.hpp"
#include "yclust/align/simd_banded_sw.hpp"

#include <algorithm>
#include <array>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <optional>
#include <stdexcept>
#include <type_traits>

namespace yclust::mpi {
namespace {

// Once a command has begun, other ranks may already be inside a collective.
// A single-rank allocation failure cannot use the normal command shutdown.
[[noreturn]] void abort_pipeline(const MpiGrid& grid, const char* reason) {
    std::fprintf(stderr, "[MPI] rank %d failed during pipeline execution: %s\n", grid.rank(), reason);
    MPI_Abort(grid.comm(), 1);
    std::abort();
}

// All collectives are driven by the MPI initialization thread. Each
// instruction names the original ID width, even for an empty worker slice.
class DistributedBatches final : public LshBatchExecutor, public BasinExecutor, public BucketExecutor,
                                 public CascadeExecutor, public RoundExecutor {
    enum class Op : uint8_t {
        Align, Retain, Unite, Connect, Refine, Stop, Fail, Reset, Read, Write, Range, Flatten, Group,
        BeginBuckets, Partition, Filter, FinishBuckets, Cascade, Rounds, Boundary, MegaHub
    };
    struct Header {
        int count;
        bool wide;
        float sim;
        float cov;
        CoverageMode mode;
        FailSpanMode fail;
        Op op = Op::Align;
        BatchStage stage = BatchStage::Lsh;
        uint64_t offset = 0;
        CascadeOp action{};
    };
    const MpiGrid& grid_;
    const SeqProvider& provider_;
    const OrdinalSource& source_;
    const PipelineOptions& opts_;
    const int threads_;
    BasinShards<uint32_t> narrow_;
    BasinShards<uint64_t> wide_;
    std::vector<int> sizes_, starts_;
    static constexpr size_t stages = static_cast<size_t>(BatchStage::Count);
    std::array<uint64_t, stages> evaluations_{};
    uint64_t union_edges_ = 0;
    double merge_seconds_ = 0;

    template<class IdT>
    class Parents final : public ParentStore<IdT> {
        DistributedBatches& batches_;
        ParentShards<IdT> data_;
    public:
        ComponentShards<IdT> components;
        double flatten_seconds = 0;
        uint64_t query_ids = 0, range_ids = 0, updated_ids = 0;
        Parents(DistributedBatches& batches, const MpiGrid& grid)
            : batches_(batches), data_(grid), components(grid, data_) {}
        IdT* shared_data() noexcept override { return data_.shared_data(); }
        const ParentShards<IdT>& shards() const noexcept { return data_; }
        void reset_local(uint64_t n) {
            if (!n) {
                batches_.cascade(IdT{}).parent_active(nullptr);
                batches_.front<IdT>().release_parent_active();
            }
            components.reset();
            const auto& input = batches_.source_.input_shards();
            if (components.local_enabled() && n && n == input.global_num_sequences())
                data_.reset(n, false, input.shard_offsets());
            else
                data_.reset(n, !components.local_enabled());
        }
        void reset(uint64_t n) override {
            batches_.graph_command<IdT>(Op::Reset, 0, 0, n);
            reset_local(n);
            if (n && batches_.opts_.verbose)
                std::cerr << "[MPI] Parent shard on rank 0: " << data_.local_size()
                          << " of " << n << " (" << sizeof(IdT) << " bytes/ID)"
                          << (data_.shared() ? " shared window\n" : " message exchange\n");
        }
        void read(const IdT* ids, IdT* out, size_t n) override {
            query_ids += n;
            batches_.graph_command<IdT>(Op::Read, n);
            data_.read(ids, out, n);
        }
        void write(const IdT* ids, const IdT* values, size_t n) override {
            updated_ids += n;
            batches_.graph_command<IdT>(Op::Write, n);
            data_.write(ids, values, n);
        }
        void read_range(uint64_t start, IdT* out, size_t n) override {
            range_ids += n;
            batches_.graph_command<IdT>(Op::Range, n, 0, start);
            data_.read_range(start, out, n);
        }
        uint64_t flatten_and_count() override {
            const double start = MPI_Wtime();
            batches_.graph_command<IdT>(Op::Flatten);
            const auto result = components.flatten_and_count();
            const double elapsed = MPI_Wtime() - start;
            flatten_seconds += elapsed;
            if (batches_.opts_.verbose && components.incremental_enabled() && !data_.shared()) {
                std::fprintf(stderr, "[MPI] CC flatten: path=%s changed=%llu payload_bytes=%llu seconds=%.6f\n",
                             components.last_incremental() ? "delta" : "full",
                             static_cast<unsigned long long>(components.last_changed()),
                             static_cast<unsigned long long>(components.last_delta_bytes()), elapsed);
            }
            return result;
        }
        void serve(const Header& h) {
            switch (h.op) {
            case Op::Reset: reset_local(h.offset); break;
            case Op::Read: data_.read(nullptr, nullptr, h.count); break;
            case Op::Write: data_.write(nullptr, nullptr, h.count); break;
            case Op::Range: data_.read_range(h.offset, nullptr, h.count); break;
            case Op::Flatten: components.flatten_and_count(); break;
            default: throw std::logic_error("Invalid MPI parent command");
            }
        }
    };
    Parents<uint32_t> parents32_;
    Parents<uint64_t> parents64_;
    BucketShards<uint32_t> front32_;
    BucketShards<uint64_t> front64_;
    bool wide_buckets_ = false;
    bool partitioned_;
    CascadeShards<uint32_t> state32_;
    CascadeShards<uint64_t> state64_;

    // The normal command loop owns pass transitions and FinalCluster.
    // During LSH all ranks temporarily run the same CPU round driver.
    bool in_rounds_ = false;
    template<class IdT>
    class Channel final : public RoundChannel<IdT> {
        DistributedBatches& b;
        const MpiGrid& grid;
        using Neg = RoundNegative;

        void pass(RoundPlan& plan, const std::vector<IdT>* active, std::vector<IdT>& copy) {
            static_assert(std::is_trivially_copyable_v<RoundPlan>);
            MPI_Bcast(&plan, sizeof(plan), MPI_BYTE, 0, grid.comm());
            if (!plan.subset) return;
            if (grid.rank()) copy.resize(plan.active);
            const auto type = sizeof(IdT) == 4 ? MPI_UINT32_T : MPI_UINT64_T;
            for (uint64_t start = 0; start < plan.active; start += 1u << 20) {
                const int n = std::min<uint64_t>(plan.active - start, 1u << 20);
                IdT* data = grid.rank() ? copy.data() : const_cast<IdT*>(active->data());
                MPI_Bcast(data + start, n, type, 0, grid.comm());
            }
        }
    public:
        explicit Channel(DistributedBatches& batches) : b(batches), grid(batches.grid_) {}

        void start(const RoundPlan& plan, const std::vector<IdT>* active) override {
            b.in_rounds_ = true;
            b.graph_command<IdT>(Op::Rounds);
            RoundPlan message = plan;
            std::vector<IdT> unused;
            pass(message, active, unused);
            if (b.opts_.verbose)
                std::cerr << "[MPI] Round teams: ranks=" << grid.size() << " active=" << plan.active
                          << " batch=" << (b.opts_.lsh_round_batch ? b.opts_.lsh_round_batch : plan.columns)
                          << " threads/rank=" << b.threads_ << '\n';
        }

        void serve() {
            b.in_rounds_ = true;
            RoundPlan plan{};
            std::vector<IdT> active;
            pass(plan, nullptr, active);
            auto local = b.opts_;
            local.round_executor = &b;
            execute_round_worker<IdT>(b.provider_, local, plan, plan.subset ? &active : nullptr);
        }

        void snapshot(std::vector<IdT>& frozen) override {
            round_labels(grid, b.parents(IdT{}).shards(), frozen, b.threads_);
        }

        size_t commit(const std::vector<IdT>* active, std::vector<OrderedEdge<IdT>>& edges,
                      const std::vector<VerifiedEdgeT<IdT>>& retained, size_t remaining,
                      RoundSummary& summary, const std::vector<Neg>& negative,
                      const ReplayNegatives& replay) override {
            struct Report { RoundSummary summary; uint64_t updates; };
            static_assert(std::is_trivially_copyable_v<Report> && std::is_trivially_copyable_v<Neg>);
            const Report mine{summary, negative.size()};
            std::vector<Report> all(grid.size());
            MPI_Allgather(&mine, sizeof(mine), MPI_BYTE, all.data(), sizeof(mine), MPI_BYTE, grid.comm());
            // Time CC and edge routing after the slowest round has arrived.
            const double start = MPI_Wtime();
            b.evaluations_[static_cast<size_t>(BatchStage::Lsh)] += summary.vst.pairs_banded_dp;
            b.union_edges_ += round_connect(grid, b.parents(IdT{}).components, b.provider_, active, edges, b.threads_);
            const auto kept = round_retain(grid, b.shards<IdT>(), retained, remaining, b.threads_);
            b.merge_seconds_ += MPI_Wtime() - start;
            summary = {};
            // Cache slots are order-sensitive. Replay the logical stream on
            // each replica. No MPI call originates from an OpenMP worker.
            std::vector<Neg> block;
            constexpr size_t window = 1u << 18;
            for (int r = 0; r < grid.size(); ++r) {
                const auto& row = all[r].summary;
                summary.vst += row.vst;
                summary.count += row.count;
                summary.large += row.large;
                summary.largest = std::max(summary.largest, row.largest);
                summary.filter_s += row.filter_s;
                summary.align_s += row.align_s;
                for (uint64_t offset = 0; offset < all[r].updates; offset += window) {
                    const size_t n = std::min<uint64_t>(window, all[r].updates - offset);
                    block.resize(n);
                    if (r == grid.rank()) std::copy_n(negative.data() + offset, n, block.data());
                    MPI_Bcast(block.data(), static_cast<int>(n * sizeof(Neg)), MPI_BYTE, r, grid.comm());
                    replay(block);
                }
            }
            return kept;
        }

        uint64_t flatten() override {
            auto& owner = b.parents(IdT{});
            const double t = MPI_Wtime();
            const auto count = owner.components.flatten_and_count();
            owner.flatten_seconds += MPI_Wtime() - t;
            return count;
        }
    };
    Channel<uint32_t> rounds32_{*this};
    Channel<uint64_t> rounds64_{*this};

    template<class IdT>
    auto announce() {
        return [this](CascadeOp action, size_t n, uint64_t arg) {
            Header h{};
            h.op = Op::Cascade;
            h.action = action;
            h.wide = sizeof(IdT) == 8;
            h.count = static_cast<int>(n);
            h.offset = arg;
            MPI_Bcast(&h, sizeof(h), MPI_BYTE, 0, grid_.comm());
        };
    }

    template<class IdT>
    CascadeShards<IdT>* state() {
        return partitioned_ ? &cascade(IdT{}) : nullptr;
    }

    template<class IdT>
    auto& front() {
        if constexpr (sizeof(IdT) == 4) return front32_;
        else return front64_;
    }

    template<class IdT>
    void bucket_command(const Header& h) {
        auto& work = front<IdT>();
        switch (h.op) {
        case Op::BeginBuckets:
            work.begin(nullptr, cascade(IdT{}).active(), true);
            cascade(IdT{}).parent_active(work.parent_active());
            break;
        case Op::Partition: work.partition(h.offset, h.count); break;
        case Op::Filter: work.filter(h.count, h.offset, nullptr, nullptr, nullptr); break;
        case Op::FinishBuckets: work.finish(); break;
        default: throw std::logic_error("Invalid bucket command");
        }
    }

    template<class IdT>
    BasinShards<IdT>& shards() {
        if constexpr (sizeof(IdT) == 4) return narrow_;
        else return wide_;
    }

    template<class IdT>
    void graph_command(Op op, size_t n = 0, float ratio = 0, uint64_t offset = 0) const {
        Header h{};
        h.op = op;
        h.wide = sizeof(IdT) == 8;
        h.count = static_cast<int>(n);
        h.cov = ratio;
        h.offset = offset;
        MPI_Bcast(&h, sizeof(h), MPI_BYTE, 0, grid_.comm());
    }

    template<class IdT>
    void merge(const OrderedEdge<IdT>* pairs, size_t n, float ratio,
               const std::vector<IdT>* active) {
        if (!n) return;
        auto& store = parents(IdT{});
        const auto length = [&](IdT id) { return provider_.length(active ? (*active)[id] : id); };
        if (opts_.component_mode == ComponentMode::ConnectedComponents) {
            graph_command<IdT>(Op::Connect, n, 0, active == nullptr);
            union_edges_ += store.components.connect(pairs, n, length,
                                                      active ? nullptr : &source_.input_shards());
            return;
        }
        IdT* const shared = store.shared_data();
        {
            // Stage only this ordered window. The persistent forest stays on
            // the owners, including when a short slice is processed locally.
            detail::ParentWindow<IdT> w;
            bool staged = false;
            if (shared) {
                if (n >= 4096) staged = stage_shared_window(shared, pairs, n, w);
            } else {
                std::vector<IdT> keys(2*n);
                for (size_t i = 0; i < n; ++i) {
                    keys[2*i] = pairs[i].u;
                    keys[2*i+1] = pairs[i].v;
                }
                staged = w.load(store, keys.data(), keys.size());
            }
            if (staged) {
                const auto len = [&](IdT i) { return length(w.ids[i]); };
                if (n < 4096) {
                    for (size_t i = 0; i < n; ++i)
                        w.local.unite_length_bounded(w.slots[2*i], w.slots[2*i+1], len, ratio);
                } else {
                    std::vector<OrderedEdge<IdT>> local(n);
                    for (size_t i = 0; i < n; ++i) local[i] = {w.slots[2*i], w.slots[2*i+1]};
                    graph_command<IdT>(Op::Unite, n, ratio);
                    union_edges_ += commit_ordered_unions(grid_, &w.local, local.data(), n, ratio, len);
                }
                if (shared) {
                    for (size_t i = 0; i < w.ids.size(); ++i) {
                        const IdT p = w.ids[w.local.direct_parent(i)];
                        if (p != shared[w.ids[i]]) shared[w.ids[i]] = p;
                    }
                } else w.commit(store);
                return;
            }
        }
        if (shared) {
            for (size_t i = 0; i < n; ++i) {
                IdT u = detail::shared_root<true>(shared, pairs[i].u);
                IdT v = detail::shared_root<true>(shared, pairs[i].v);
                if (u != v && WaitFreeUnionFindT<IdT>::order_bounded_roots(u, v, length, ratio))
                    shared[v] = u;
            }
            return;
        }
        // Split in order if a deep ancestor closure exceeds scratch space.
        if (n > 1) {
            merge(pairs, n/2, ratio, active);
            merge(pairs+n/2, n-n/2, ratio, active);
        } else {
            IdT u = detail::halve_one(store, pairs->u);
            IdT v = detail::halve_one(store, pairs->v);
            if (u != v && WaitFreeUnionFindT<IdT>::order_bounded_roots(u, v, length, ratio))
                store.write(&v, &u, 1);
        }
    }

    template<class IdT>
    uint64_t boundary(const SimilarityProfile* requested) {
        if (requested) graph_command<IdT>(Op::Boundary);
        SimilarityProfile profile{};
        static_assert(std::is_trivially_copyable_v<SimilarityProfile>);
        if (requested) profile = *requested;
        MPI_Bcast(&profile, sizeof(profile), MPI_BYTE, 0, grid_.comm());
        try {
            return check_boundary_shards(grid_, provider_, source_, cascade(IdT{}), profile,
                evaluations_[static_cast<size_t>(BatchStage::Boundary)], opts_.verbose);
        } catch (const std::exception& err) {
            // Other owners may still be computing or routing a sibling group.
            abort_pipeline(grid_, err.what());
        } catch (...) {
            abort_pipeline(grid_, "unhandled exception during boundary verification");
        }
    }

    template<class IdT>
    uint64_t mega_hubs(const SimilarityProfile* requested, bool singletons_only) {
        if (requested) graph_command<IdT>(Op::MegaHub, singletons_only);
        SimilarityProfile profile{};
        if (requested) profile = *requested;
        MPI_Bcast(&profile, sizeof(profile), MPI_BYTE, 0, grid_.comm());
        try {
            return rehome_mega_hub_shards(grid_, provider_, source_, cascade(IdT{}), profile,
                singletons_only, evaluations_[static_cast<size_t>(BatchStage::MegaHub)], opts_.verbose);
        } catch (const std::exception& err) {
            abort_pipeline(grid_, err.what());
        } catch (...) {
            abort_pipeline(grid_, "unhandled exception during mega-hub refinement");
        }
    }

    template<class IdT>
    void handle_graph(const Header& h) {
        if (h.op == Op::Rounds) {
            try {
                channel(IdT{}).serve();
            } catch (const std::exception& e) {
                // A peer may still be inside a different round collective.
                abort_pipeline(grid_, e.what());
            } catch (...) {
                abort_pipeline(grid_, "unhandled worker exception during round exchange");
            }
        } else if (h.op == Op::BeginBuckets || h.op == Op::Partition ||
            h.op == Op::Filter || h.op == Op::FinishBuckets)
            bucket_command<IdT>(h);
        else if (h.op == Op::Boundary) boundary<IdT>(nullptr);
        else if (h.op == Op::MegaHub) mega_hubs<IdT>(nullptr, h.count != 0);
        else if (h.op == Op::Cascade) cascade(IdT{}).serve(h.action, h.count, h.offset);
        else if (h.op == Op::Retain) shards<IdT>().retain(nullptr, h.count);
        else if (h.op == Op::Connect)
            union_edges_ += parents(IdT{}).components.connect(nullptr, h.count, [](IdT) { return 0u; },
                                                               h.offset ? &source_.input_shards() : nullptr);
        else if (h.op == Op::Unite)
            union_edges_ += commit_ordered_unions<IdT>(grid_, nullptr, nullptr, h.count, h.cov,
                                                       [](IdT) { return 0u; });
        else if (h.op == Op::Refine) shards<IdT>().refine(provider_, source_, opts_, nullptr, nullptr, state<IdT>());
        else {
            // ParentShards reports invalid batches and non-convergence to
            // every rank together. Keep workers in the command loop for the
            // coordinator's Fail broadcast instead of leaving MPI early.
            try {
                if (h.op == Op::Group)
                    shards<IdT>().group(parents(IdT{}).shards(), front<IdT>().parent_active(),
                                        threads_, partitioned_, parents(IdT{}).components.lengths());
                else parents(IdT{}).serve(h);
            } catch (const std::length_error&) {
                throw;
            } catch (const std::logic_error& err) {
                throw CollectiveValidationError(err.what());
            }
        }
    }

    template<class Task>
    void exchange(const Header& h, const Task* tasks, AlignPairResult* results) {
        static_assert(std::is_trivially_copyable_v<Task> && std::is_trivially_copyable_v<AlignPairResult>);
        const int ranks = grid_.size();
        const int rank = grid_.rank();
        auto meter = grid_.metrics().scope(h.stage == BatchStage::Lsh
            ? MetricStage::CoordinatorDP : MetricStage::Refinement);
        const auto layout = [&](int width) {
            for (int r = 0; r < ranks; ++r) {
                const int begin = h.count / ranks * r + std::min(r, h.count % ranks);
                starts_[r] = begin * width;
                sizes_[r] = (h.count / ranks + (r < h.count % ranks)) * width;
            }
        };
        layout(sizeof(Task));
        const int n = sizes_[rank] / sizeof(Task);
        std::vector<Task> mine(rank ? n : 0);
        std::vector<AlignPairResult> output(rank ? n : 0);
        const size_t remote = rank ? n : h.count - n;
        meter.add_work(n);
        meter.add_bytes(remote * (rank ? sizeof(AlignPairResult) : sizeof(Task)),
                        remote * (rank ? sizeof(Task) : sizeof(AlignPairResult)));
        {
            auto call = grid_.metrics().mpi();
            MPI_Scatterv(tasks, sizes_.data(), starts_.data(), MPI_BYTE,
                         rank ? static_cast<void*>(mine.data()) : MPI_IN_PLACE,
                         sizes_[rank], MPI_BYTE, 0, grid_.comm());
        }
        if (source_.needs_pull()) {
            std::vector<decltype(Task::query_id)> ids;
            const auto* batch = rank ? mine.data() : tasks;
            const int requested = source_.wants_ids() ? n : 0;
            ids.reserve(2 * static_cast<size_t>(requested));
            for (int i = 0; i < requested; ++i) {
                const auto& t = batch[i];
                ids.push_back(t.query_id);
                ids.push_back(t.target_id);
            }
            source_.prepare(ids.data(), ids.size());
        }
        align::align_banded_batch_provider_simd(
            provider_, rank ? mine.data() : tasks, rank ? output.data() : results,
            n, h.sim, h.cov, h.mode, h.fail, threads_);
        evaluations_[static_cast<size_t>(h.stage)] += n;
        layout(sizeof(AlignPairResult));
        auto call = grid_.metrics().mpi();
        MPI_Gatherv(rank ? static_cast<void*>(output.data()) : MPI_IN_PLACE,
                    sizes_[rank], MPI_BYTE, results, sizes_.data(), starts_.data(),
                    MPI_BYTE, 0, grid_.comm());
    }

    template<class Task>
    void dispatch(const Task* tasks, AlignPairResult* results, size_t n,
                  float sim, float cov, CoverageMode mode, FailSpanMode fail, BatchStage stage) {
        // Bound replay windows by the estimated working set per rank.
        // Layout-sensitive LSH waves bypass this executor in the CPU driver.
        // A refined result is written at its original task offset.
        size_t limit = 1u << 22;
        if (stage == BatchStage::Lsh && source_.prefetch_rows()) {
            const size_t pairs = std::min(limit, source_.prefetch_rows() / 2);
            limit = std::min(limit, pairs * static_cast<size_t>(grid_.size()));
        }
        while (n) {
            // Counts and byte displacements must fit in MPI's signed int.
            const int count = static_cast<int>(std::min(n, limit));
            Header h{count, std::is_same_v<Task, AlignPairTask64>, sim, cov, mode, fail, Op::Align, stage};
            MPI_Bcast(&h, sizeof(h), MPI_BYTE, 0, grid_.comm());
            exchange(h, tasks, results);
            tasks += count;
            results += count;
            n -= count;
        }
    }

public:
    DistributedBatches(const MpiGrid& grid, const SeqProvider& provider,
                       const OrdinalSource& source, const DistPipelineOptions& config, bool partitioned)
        : grid_(grid), provider_(provider), source_(source), opts_(config.base),
          threads_(static_cast<int>(opts_.threads)),
          narrow_(grid, config.basin_by_residues, config.basin_profile, config.basin_scalar_first,
                  config.basin_parallel_scan),
          wide_(grid, config.basin_by_residues, config.basin_profile, config.basin_scalar_first,
                config.basin_parallel_scan),
          sizes_(grid.size()), starts_(grid.size()), parents32_(*this, grid), parents64_(*this, grid),
          front32_(grid, provider, source, opts_, parents32_.shards(), parents32_.components, narrow_),
          front64_(grid, provider, source, opts_, parents64_.shards(), parents64_.components, wide_),
          partitioned_(partitioned),
          state32_(grid, source.input_shards(), parents32_.shards(), threads_, opts_.verbose, announce<uint32_t>()),
          state64_(grid, source.input_shards(), parents64_.shards(), threads_, opts_.verbose, announce<uint64_t>()) {
        parents32_.components.preserve_lengths(config.basin_by_residues);
        parents64_.components.preserve_lengths(config.basin_by_residues);
        if (config.local_cc) {
            parents32_.components.enable_local(threads_, opts_.verbose);
            parents64_.components.enable_local(threads_, opts_.verbose);
        }
        if (partitioned_ && config.cc_delta_bytes) {
            parents32_.components.enable_incremental(config.cc_delta_bytes, threads_);
            parents64_.components.enable_incremental(config.cc_delta_bytes, threads_);
        }
    }

    int rank() const override { return grid_.rank(); }
    int size() const override { return grid_.size(); }
    Channel<uint32_t>& channel(uint32_t) override { return rounds32_; }
    Channel<uint64_t>& channel(uint64_t) override { return rounds64_; }
    void finish_rounds() override { in_rounds_ = false; }
    bool in_rounds() const { return in_rounds_; }
    uint64_t verify_boundary(uint32_t, const SimilarityProfile& profile) override {
        return boundary<uint32_t>(&profile);
    }
    uint64_t verify_boundary(uint64_t, const SimilarityProfile& profile) override {
        return boundary<uint64_t>(&profile);
    }
    uint64_t rehome_mega_hubs(uint32_t, const SimilarityProfile& profile, bool singletons) override {
        return mega_hubs<uint32_t>(&profile, singletons);
    }
    uint64_t rehome_mega_hubs(uint64_t, const SimilarityProfile& profile, bool singletons) override {
        return mega_hubs<uint64_t>(&profile, singletons);
    }
    CascadeShards<uint32_t>& cascade(uint32_t) override { return state32_; }
    CascadeShards<uint64_t>& cascade(uint64_t) override { return state64_; }

    double begin(const BucketPlan& plan, const std::vector<uint32_t>* active) override {
        wide_buckets_ = false;
        graph_command<uint32_t>(Op::BeginBuckets);
        const auto seconds = front32_.begin(&plan, active, true);
        state32_.parent_active(front32_.parent_active());
        return seconds;
    }
    double begin(const BucketPlan& plan, const std::vector<uint64_t>* active) override {
        wide_buckets_ = true;
        graph_command<uint64_t>(Op::BeginBuckets);
        const auto seconds = front64_.begin(&plan, active, true);
        state64_.parent_active(front64_.parent_active());
        return seconds;
    }
    BucketCounts partition(uint32_t round, uint32_t part, LshRoundTiming* timing) override {
        if (wide_buckets_) {
            graph_command<uint64_t>(Op::Partition, part, 0, round);
            return front64_.partition(round, part, timing);
        }
        graph_command<uint32_t>(Op::Partition, part, 0, round);
        return front32_.partition(round, part, timing);
    }
    void filter(unsigned wave, unsigned waves, NegativePairCache* neg, RootPairNegCache* roots,
                FilteredWave<uint32_t> out) override {
        graph_command<uint32_t>(Op::Filter, wave, 0, waves);
        front32_.filter(wave, waves, neg, roots, &out);
    }
    void filter(unsigned wave, unsigned waves, NegativePairCache* neg, RootPairNegCache* roots,
                FilteredWave<uint64_t> out) override {
        graph_command<uint64_t>(Op::Filter, wave, 0, waves);
        front64_.filter(wave, waves, neg, roots, &out);
    }
    double finish() override {
        if (wide_buckets_) {
            graph_command<uint64_t>(Op::FinishBuckets);
            return front64_.finish();
        }
        graph_command<uint32_t>(Op::FinishBuckets);
        return front32_.finish();
    }

    Parents<uint32_t>& parents(uint32_t) override { return parents32_; }
    Parents<uint64_t>& parents(uint64_t) override { return parents64_; }
    BasinSummary group(const std::vector<uint32_t>* active) override {
        graph_command<uint32_t>(Op::Group);
        return narrow_.group(parents32_.shards(), partitioned_ ? front32_.parent_active() : active,
                             threads_, partitioned_, parents32_.components.lengths());
    }
    BasinSummary group(const std::vector<uint64_t>* active) override {
        graph_command<uint64_t>(Op::Group);
        return wide_.group(parents64_.shards(), partitioned_ ? front64_.parent_active() : active,
                             threads_, partitioned_, parents64_.components.lengths());
    }

    void evaluate(const AlignPairTask* t, AlignPairResult* out, size_t n, float sim,
                  float cov, CoverageMode mode, FailSpanMode fail, BatchStage stage) override {
        dispatch(t, out, n, sim, cov, mode, fail, stage);
    }
    void evaluate(const AlignPairTask64* t, AlignPairResult* out, size_t n, float sim,
                  float cov, CoverageMode mode, FailSpanMode fail, BatchStage stage) override {
        dispatch(t, out, n, sim, cov, mode, fail, stage);
    }
    void retain(const VerifiedEdgeT<uint32_t>* data, size_t n) override {
        graph_command<uint32_t>(Op::Retain, n);
        shards<uint32_t>().retain(data, n);
    }
    void unite(const OrderedEdge<uint32_t>* pairs, size_t n,
               float ratio, const std::vector<uint32_t>* active) override {
        const double start = MPI_Wtime();
        merge(pairs, n, ratio, active);
        merge_seconds_ += MPI_Wtime() - start;
    }
    BasinStats refine(const SimilarityProfile& prof, const BasinView<uint32_t>& view) override {
        graph_command<uint32_t>(Op::Refine);
        return shards<uint32_t>().refine(provider_, source_, opts_, &prof, &view, state<uint32_t>());
    }
    void retain(const VerifiedEdgeT<uint64_t>* data, size_t n) override {
        graph_command<uint64_t>(Op::Retain, n);
        shards<uint64_t>().retain(data, n);
    }
    void unite(const OrderedEdge<uint64_t>* pairs, size_t n,
               float ratio, const std::vector<uint64_t>* active) override {
        const double start = MPI_Wtime();
        merge(pairs, n, ratio, active);
        merge_seconds_ += MPI_Wtime() - start;
    }
    BasinStats refine(const SimilarityProfile& prof, const BasinView<uint64_t>& view) override {
        graph_command<uint64_t>(Op::Refine);
        return shards<uint64_t>().refine(provider_, source_, opts_, &prof, &view, state<uint64_t>());
    }
    void stop(bool failed) {
        Header h{};
        h.op = failed ? Op::Fail : Op::Stop;
        MPI_Bcast(&h, sizeof(h), MPI_BYTE, 0, grid_.comm());
    }
    void serve() {
        while (true) {
            Header h{};
            {
                auto wait = grid_.metrics().scope(MetricStage::CommandWait);
                auto call = grid_.metrics().mpi();
                MPI_Bcast(&h, sizeof(h), MPI_BYTE, 0, grid_.comm());
            }
            if (h.op == Op::Fail) throw std::runtime_error("CPU coordinator failed");
            if (h.op == Op::Stop) return;
            try {
                if (h.op != Op::Align) {
                    if (h.wide) handle_graph<uint64_t>(h);
                    else handle_graph<uint32_t>(h);
                } else if (h.wide) exchange<AlignPairTask64>(h, nullptr, nullptr);
                else exchange<AlignPairTask>(h, nullptr, nullptr);
            } catch (const std::bad_alloc&) {
                abort_pipeline(grid_, "insufficient memory, request more memory or nodes");
            } catch (const std::length_error& err) {
                abort_pipeline(grid_, err.what());
            } catch (const CollectiveValidationError&) {
                // Rank zero unwinds to stop(true), so receive the final header.
                Header failed{};
                MPI_Bcast(&failed, sizeof(failed), MPI_BYTE, 0, grid_.comm());
                throw;
            }
        }
    }
    void report() const {
        constexpr const char* labels[] = {"LSH alignments", "Slide alignments", "Boundary alignments",
                                          "MegaHub alignments", "Ordered union edges", "FinalCluster basins",
                                          "Inherited edges", "Sketch rows", "LSH buckets"};
        constexpr size_t extra = stages + 5;
        std::array<uint64_t, extra + 4> local{}, total{};
        std::copy(evaluations_.begin(), evaluations_.end(), local.begin());
        local[extra] = front32_.local_dp + front64_.local_dp;
        local[extra+1] = front32_.local_passed + front64_.local_passed;
        local[extra+2] = front32_.gathered_dp + front64_.gathered_dp;
        local[extra+3] = front32_.discarded_dp + front64_.discarded_dp;
        local[static_cast<size_t>(BatchStage::Lsh)] += local[extra];
        local[stages] = union_edges_ + front32_.connected + front64_.connected;
        local[stages + 1] = narrow_.assigned + wide_.assigned;
        local[stages + 2] = narrow_.inherited + wide_.inherited;
        local[stages + 3] = front32_.rows + front64_.rows;
        local[stages + 4] = front32_.filtered + front64_.filtered;
        grid_.allreduce_sum_u64_array(local.data(), total.data(), total.size());
        if (grid_.rank() == 0 && opts_.verbose) {
            if (parents32_.flatten_seconds + parents64_.flatten_seconds > 0) {
                std::cerr << "[MPI] Parent operations: merge="
                          << merge_seconds_ + front32_.merge_seconds + front64_.merge_seconds
                          << " s flatten=" << parents32_.flatten_seconds + parents64_.flatten_seconds
                          << " s exchanged IDs (read/range/write)=" << parents32_.query_ids + parents64_.query_ids
                          << "/" << parents32_.range_ids + parents64_.range_ids
                          << "/" << parents32_.updated_ids + parents64_.updated_ids << '\n';
            }
            if (partitioned_) {
                std::cerr << "[MPI] Bucket DP: local_waves=" << front32_.local_waves + front64_.local_waves
                          << " local_tasks=" << total[extra] << " local_passed=" << total[extra+1]
                          << " replay_tasks=" << total[extra+2]
                          << " selected_waves=" << front32_.selected_waves + front64_.selected_waves
                          << " redundant_dp=" << total[extra+3] << '\n';
            }
            for (size_t i = 0; i < extra; ++i) {
                if (!total[i] && i) continue;
                const char* label = i == stages && opts_.component_mode == ComponentMode::ConnectedComponents
                    ? "CC edges" : labels[i];
                std::cerr << "[MPI] " << label << " on workers: " << (total[i] - local[i])
                          << " of " << total[i] << '\n';
            }
        }
    }
};

}  // namespace

PipelineStats DistClusteringPipeline::run_end_to_end(
    const MpiGrid& grid, DistSeqStore& store, const DistPipelineOptions& requested,
    std::vector<GlobalSeqId>& out_local_rep_of) {
    // Keep the same logical schedule on all hosts and ranks, irrespective of
    // available RAM. Neither sequence storage nor scratch placement uses it.
    DistPipelineOptions opts;
    checked_io(grid.comm(), [&] { opts = requested; });
    opts.base.resident_shards = true;
    opts.base.memory_limit_bytes = PipelineOptions::default_plan_bytes;
    if (opts.coordinator && opts.sharded_engine)
        throw std::invalid_argument("Cannot combine the coordinator and sharded engines");
    const bool round_teams = opts.base.lsh_round_batch != 1;
    if (opts.bucket_rotate && !opts.sequence_packed)
        throw std::invalid_argument("Bucket rotation requires owner-packed sequence replies");
    if (opts.bucket_prune && !opts.sequence_packed)
        throw std::invalid_argument("Bucket pruning requires owner-packed sequence replies");
    if (opts.bucket_sync_profile && !opts.bucket_profile)
        throw std::invalid_argument("Bucket synchronization profiling requires bucket profiling");
    if (opts.sequence_packed && !opts.sequence_rma)
        throw std::invalid_argument("Packed replies require sharded sequence access");
    if (opts.sequence_rma && (opts.replicate_input || opts.push_sequences ||
        !opts.bucket_on_demand || !opts.prefetch_sequences || round_teams))
        throw std::invalid_argument("Sequence RMA requires sharded input with on-demand buckets");
    if (opts.local_cc && (round_teams || grid.size() < 2 || opts.sharded_engine || opts.coordinator ||
        opts.cc_delta_bytes || opts.base.use_gpu || !opts.base.enable_edge_validation ||
        opts.base.component_mode != ComponentMode::ConnectedComponents))
        throw std::invalid_argument("Local CC requires single-round distributed CPU CC without replicated deltas");
    if (opts.replicate_input && (grid.size() < 2 || opts.sharded_engine || opts.coordinator ||
        !opts.base.enable_edge_validation || opts.base.component_mode != ComponentMode::ConnectedComponents ||
        opts.prefetch_sequences || opts.push_sequences || opts.bucket_on_demand || opts.base.stream_sketch_rows))
        throw std::invalid_argument("Replicas require canonical multi-rank CC without remote fetch options");
    if (round_teams && (!opts.replicate_input || opts.base.lsh_round_workers != 1 ||
        opts.basin_by_residues || opts.cc_delta_bytes || opts.parallel_buckets))
        throw std::invalid_argument("Distributed round batches require local replicas and one round per rank");
    const bool medium_options = opts.basin_scalar_first || opts.basin_parallel_scan;
    if ((opts.basin_by_residues || opts.basin_profile || medium_options) &&
        (opts.sharded_engine || grid.size() < 2 || opts.coordinator || !opts.base.enable_edge_validation ||
         !opts.base.enable_final_clustering || opts.base.component_mode != ComponentMode::ConnectedComponents))
        throw std::invalid_argument("MPI basin options require distributed validated CC and FinalCluster");
    if (medium_options && (!opts.base.enable_dynamic_graph_set_cover ||
        opts.base.cluster_mode != ClusterMode::SetCover || opts.base.cov_mode == CoverageMode::TargetShort))
        throw std::invalid_argument("Medium basin scheduling requires dynamic SetCover");
    if (opts.cache_profile && (opts.sharded_engine || grid.size() < 2))
        throw std::invalid_argument("Cache profiling requires multi-rank canonical MPI");
    if (opts.cc_delta_bytes && (opts.sharded_engine || grid.size() < 2 || opts.coordinator ||
        !opts.base.enable_edge_validation || opts.base.component_mode != ComponentMode::ConnectedComponents))
        throw std::invalid_argument("Incremental CC requires canonical distributed CC and edge validation");
    if (opts.push_sequences && (opts.sharded_engine || grid.size() < 2 || opts.coordinator ||
        !opts.base.enable_edge_validation || opts.base.component_mode != ComponentMode::ConnectedComponents))
        throw std::invalid_argument("Bucket push requires canonical distributed CC and edge validation");
    if ((opts.parallel_buckets || opts.bucket_on_demand) && (opts.sharded_engine || grid.size() < 2 ||
        opts.coordinator || !opts.base.enable_edge_validation || opts.base.component_mode != ComponentMode::ConnectedComponents))
        throw std::invalid_argument("MPI bucket options require canonical distributed CC and edge validation");
    if ((opts.bucket_overlap || opts.bucket_profile) && !opts.bucket_on_demand)
        throw std::invalid_argument("Bucket overlap and profiling require on-demand buckets");
    if (opts.bucket_on_demand && (!opts.prefetch_sequences || opts.push_sequences))
        throw std::invalid_argument("On-demand buckets require prefetch and exclude bucket push");
    if (opts.bucket_window_batches < 1 || opts.bucket_window_batches > 8)
        throw std::invalid_argument("Expected 1 to 8 compute batches per bucket window");
    check_memory_plan(grid, store, opts);
    if (opts.sharded_engine) return run_sharded(grid, store, opts, out_local_rep_of);
    if (!opts.checkpoint_dir.empty() || opts.resume)
        throw std::invalid_argument("MPI cascade checkpoints require --mpi-sharded-engine");
    if (opts.base.use_gpu)
        throw std::invalid_argument("The canonical MPI path is CPU only");
    if (opts.replicate_input) {
        store.replicate_input(grid, opts.base.threads);
        if (grid.allreduce_max_u64(!store.all_shards_local_or_shm()))
            throw CollectiveValidationError("Incomplete local replica after input exchange");
        if (!grid.rank() && opts.base.verbose)
            std::cerr << "[MPI] Replica ready: all sequence reads local, nodes=" << grid.num_nodes() << '\n';
    }
    if (grid.rank() == 0 && opts.base.verbose)
        std::cerr << "[MPI] CPU decision order, "
                  << (opts.coordinator || grid.size() == 1 ? "coordinator graph" : "sharded parents, edges and whole basins")
                  << (store.all_shards_local_or_shm() ? " (shared input)" : " (partitioned input)") << '\n';
    if (grid.size() > 1) grid.metrics().start(opts.base.verbose, opts.cache_profile);
    const bool distributed = !round_teams && grid.size() > 1 && !opts.coordinator && opts.base.enable_edge_validation &&
                             opts.base.component_mode == ComponentMode::ConnectedComponents;
    opts.node_dp = opts.node_dp && distributed && !opts.base.use_gpu;
    opts.static_buckets = opts.static_buckets && distributed && !opts.base.use_gpu && !opts.push_sequences;
    const OrdinalSource source(grid, store, opts.sequence_cache_bytes, opts.base.verbose,
                               opts.prefetch_sequences, opts.push_sequences, opts.base.threads,
                               opts.parallel_buckets, opts.bucket_on_demand, opts.bucket_window_batches,
                               opts.bucket_overlap, opts.bucket_profile, opts.sequence_rma, opts.sequence_packed,
                               opts.bucket_rotate, opts.bucket_prune, opts.bucket_sync_profile, opts.node_dp,
                               opts.static_buckets);
    if (!grid.rank() && opts.base.verbose && (opts.parallel_buckets || opts.bucket_on_demand || opts.node_dp || opts.static_buckets))
        std::cerr << "[MPI] Bucket options: parallel=" << source.parallel_buckets()
                  << " on_demand=" << source.bucket_on_demand()
                  << " window_batches=" << source.bucket_window_batches()
                  << " rotate=" << opts.bucket_rotate << " prune=" << opts.bucket_prune
                  << " sync=" << opts.bucket_sync_profile << " node_dp=" << opts.node_dp
                  << " node_dp_rank0_active=" << (source.node_dp() != nullptr)
                  << " static_buckets=" << opts.static_buckets << '\n';
    // The distributed frontend carries exact lengths on the input and
    // bucket shards. Avoid a second, global compact-length table on rank 0.
    // Finish local allocations collectively before any workers wait for
    // commands. On failure all ranks can then close the RMA windows together.
    std::optional<SeqProvider> input;
    std::optional<DistributedBatches> commands;
    checked_io(grid.comm(), [&] {
        input.emplace(source, opts.base.threads, distributed || round_teams || grid.rank() != 0,
                      store.global_residues());
        commands.emplace(grid, *input, source, opts, distributed);
    });
    const auto& provider = *input;
    auto& batches = *commands;
    DualWidthIdBuffer representatives;
    PipelineStats stats{};
    if (grid.rank() == 0) {
        try {
            auto cpu = opts.base;
            if (distributed) {
                cpu.bucket_executor = &batches;
                cpu.cascade_executor = &batches;
            }
            if (grid.size() > 1) {
                if (round_teams) cpu.round_executor = &batches;
                else cpu.lsh_executor = &batches;
                if (!opts.coordinator) {
                    cpu.refinement_executor = &batches;
                    cpu.basin_executor = &batches;
                }
            }
            stats = ClusteringPipeline::run_end_to_end(provider, cpu, representatives);
        } catch (const std::bad_alloc&) {
            abort_pipeline(grid, "insufficient memory, request more memory or nodes");
        } catch (const std::length_error& err) {
            abort_pipeline(grid, err.what());
        } catch (const std::exception& err) {
            if (batches.in_rounds()) abort_pipeline(grid, err.what());
            batches.stop(true);
            throw;
        } catch (...) {
            if (batches.in_rounds()) abort_pipeline(grid, "unhandled coordinator exception during round exchange");
            batches.stop(true);
            throw;
        }
        batches.stop(false);
    } else {
        batches.serve();
    }

    static_assert(std::is_trivially_copyable_v<PipelineStats>);
    MPI_Bcast(&stats, sizeof(stats), MPI_BYTE, 0, grid.comm());
    if (grid.size() > 1) batches.report();
    source.report_cache(opts.base.verbose);

    if (distributed) {
        // Assignments already follow the original input cuts. Each owner
        // converts its own final ordinals for the existing ordered writers.
        const auto convert = [&](const auto& shard) {
            if (grid.allreduce_max_u64(shard.size() != store.local_num_sequences()))
                throw CollectiveValidationError("Missing local representative assignments");
            checked_io(grid.comm(), [&] { out_local_rep_of.resize(shard.size()); });
            #pragma omp parallel for schedule(static) num_threads(opts.base.threads) if(shard.size() >= 65536)
            for (size_t i = 0; i < shard.size(); ++i)
                out_local_rep_of[i] = source.global_id(shard[i]);
        };
        if (stats.used_64bit_ids) convert(batches.cascade(uint64_t{}).local());
        else convert(batches.cascade(uint32_t{}).local());
        grid.metrics().report(grid.comm());
        source.report_profile(opts.base.verbose);
        return stats;
    }

    // Convert ordinals only after clustering. Stream the assignment vector to
    // the owners so no other rank needs the full result or a second graph.
    const auto& offsets = store.shard_offsets();
    constexpr size_t chunk = 1u << 20;
    std::vector<GlobalSeqId> buffer;
    checked_io(grid.comm(), [&] {
        out_local_rep_of.resize(store.local_num_sequences());
        if (!grid.rank()) buffer.reserve(std::min<uint64_t>(chunk, store.global_num_sequences()));
    });
    for (int r = 0; r < grid.size(); ++r) {
        const size_t count = offsets[r + 1] - offsets[r];
        for (size_t base = 0; base < count; base += chunk) {
            const int n = static_cast<int>(std::min(chunk, count - base));
            if (grid.rank() == 0) {
                buffer.resize(n);
                for (int i = 0; i < n; ++i)
                    buffer[i] = source.global_id(representatives[offsets[r] + base + i]);
                if (r == 0) std::copy_n(buffer.data(), n, out_local_rep_of.data() + base);
                else MPI_Send(buffer.data(), n, MPI_UINT64_T, r, 0, grid.comm());
            } else if (grid.rank() == r) {
                MPI_Recv(out_local_rep_of.data() + base, n, MPI_UINT64_T, 0, 0,
                         grid.comm(), MPI_STATUS_IGNORE);
            }
        }
    }
    if (grid.size() > 1) grid.metrics().report(grid.comm());
    source.report_profile(opts.base.verbose);
    return stats;
}

}  // namespace yclust::mpi
