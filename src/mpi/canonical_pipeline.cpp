#include "yclust/mpi/dist_pipeline.hpp"
#include "yclust/mpi/basin_shards.hpp"
#include "yclust/mpi/ordered_unions.hpp"
#include "yclust/align/simd_banded_sw.hpp"

#include <algorithm>
#include <array>
#include <iostream>
#include <stdexcept>
#include <type_traits>

namespace yclust::mpi {
namespace {

// All collectives are driven by the MPI initialization thread. Each
// instruction names the original ID width, even for an empty worker slice.
class DistributedBatches final : public LshBatchExecutor, public BasinExecutor {
    enum class Op : uint8_t { Align, Retain, Unite, Refine, Stop, Fail };
    struct Header {
        int count;
        bool wide;
        float sim;
        float cov;
        CoverageMode mode;
        FailSpanMode fail;
        Op op = Op::Align;
        BatchStage stage = BatchStage::Lsh;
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

    template<class IdT>
    BasinShards<IdT>& shards() {
        if constexpr (sizeof(IdT) == 4) return narrow_;
        else return wide_;
    }

    template<class IdT>
    void graph_command(Op op, size_t n = 0, float ratio = 0) const {
        Header h{};
        h.op = op;
        h.wide = sizeof(IdT) == 8;
        h.count = static_cast<int>(n);
        h.cov = ratio;
        MPI_Bcast(&h, sizeof(h), MPI_BYTE, 0, grid_.comm());
    }

    template<class IdT>
    void merge(WaitFreeUnionFindT<IdT>* uf, const OrderedEdge<IdT>* pairs,
               size_t n, float ratio, const std::vector<IdT>* active) {
        union_edges_ += commit_ordered_unions(grid_, uf, pairs, n, ratio, [&](IdT i) {
            return provider_.length(active ? (*active)[i] : i);
        });
    }

    template<class IdT>
    void handle_graph(const Header& h) {
        if (h.op == Op::Retain) shards<IdT>().retain(nullptr, h.count);
        else if (h.op == Op::Unite) merge<IdT>(nullptr, nullptr, h.count, h.cov, nullptr);
        else shards<IdT>().refine(provider_, source_, opts_, nullptr, nullptr);
    }

    template<class Task>
    void exchange(const Header& h, const Task* tasks, AlignPairResult* results) {
        static_assert(std::is_trivially_copyable_v<Task> && std::is_trivially_copyable_v<AlignPairResult>);
        const int ranks = grid_.size();
        const int rank = grid_.rank();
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
        MPI_Scatterv(tasks, sizes_.data(), starts_.data(), MPI_BYTE,
                     rank ? static_cast<void*>(mine.data()) : MPI_IN_PLACE,
                     sizes_[rank], MPI_BYTE, 0, grid_.comm());
        if (source_.needs_pull()) {
            std::vector<decltype(Task::query_id)> ids;
            ids.reserve(2 * mine.size());
            for (const auto& t : mine) {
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
        MPI_Gatherv(rank ? static_cast<void*>(output.data()) : MPI_IN_PLACE,
                    sizes_[rank], MPI_BYTE, results, sizes_.data(), starts_.data(),
                    MPI_BYTE, 0, grid_.comm());
    }

    template<class Task>
    void dispatch(const Task* tasks, AlignPairResult* results, size_t n,
                  float sim, float cov, CoverageMode mode, FailSpanMode fail, BatchStage stage) {
        while (n) {
            // Counts and byte displacements must fit in MPI's signed int.
            const int count = static_cast<int>(std::min<size_t>(n, 1u << 22));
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
                       const OrdinalSource& source, const PipelineOptions& opts)
        : grid_(grid), provider_(provider), source_(source), opts_(opts),
          threads_(static_cast<int>(opts.threads)), narrow_(grid), wide_(grid),
          sizes_(grid.size()), starts_(grid.size()) {}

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
    void unite(WaitFreeUnionFindT<uint32_t>& uf, const OrderedEdge<uint32_t>* pairs, size_t n,
               float ratio, const std::vector<uint32_t>* active) override {
        graph_command<uint32_t>(Op::Unite, n, ratio);
        merge(&uf, pairs, n, ratio, active);
    }
    BasinStats refine(const SimilarityProfile& prof, const BasinView<uint32_t>& view) override {
        graph_command<uint32_t>(Op::Refine);
        return shards<uint32_t>().refine(provider_, source_, opts_, &prof, &view);
    }
    void retain(const VerifiedEdgeT<uint64_t>* data, size_t n) override {
        graph_command<uint64_t>(Op::Retain, n);
        shards<uint64_t>().retain(data, n);
    }
    void unite(WaitFreeUnionFindT<uint64_t>& uf, const OrderedEdge<uint64_t>* pairs, size_t n,
               float ratio, const std::vector<uint64_t>* active) override {
        graph_command<uint64_t>(Op::Unite, n, ratio);
        merge(&uf, pairs, n, ratio, active);
    }
    BasinStats refine(const SimilarityProfile& prof, const BasinView<uint64_t>& view) override {
        graph_command<uint64_t>(Op::Refine);
        return shards<uint64_t>().refine(provider_, source_, opts_, &prof, &view);
    }
    void stop(bool failed) {
        Header h{};
        h.op = failed ? Op::Fail : Op::Stop;
        MPI_Bcast(&h, sizeof(h), MPI_BYTE, 0, grid_.comm());
    }
    void serve() {
        while (true) {
            Header h{};
            MPI_Bcast(&h, sizeof(h), MPI_BYTE, 0, grid_.comm());
            if (h.op == Op::Fail) throw std::runtime_error("CPU coordinator failed");
            if (h.op == Op::Stop) return;
            if (h.op != Op::Align) {
                if (h.wide) handle_graph<uint64_t>(h);
                else handle_graph<uint32_t>(h);
                continue;
            }
            if (h.wide) exchange<AlignPairTask64>(h, nullptr, nullptr);
            else exchange<AlignPairTask>(h, nullptr, nullptr);
        }
    }
    void report() const {
        constexpr const char* labels[] = {"LSH alignments", "Slide alignments", "Boundary alignments",
                                          "MegaHub alignments", "Ordered union edges", "FinalCluster basins",
                                          "Inherited edges"};
        std::array<uint64_t, stages + 3> local{}, total{};
        std::copy(evaluations_.begin(), evaluations_.end(), local.begin());
        local[stages] = union_edges_;
        local[stages + 1] = narrow_.assigned + wide_.assigned;
        local[stages + 2] = narrow_.inherited + wide_.inherited;
        grid_.allreduce_sum_u64_array(local.data(), total.data(), total.size());
        if (grid_.rank() == 0 && opts_.verbose) {
            for (size_t i = 0; i < total.size(); ++i) {
                if (!total[i] && i) continue;
                std::cerr << "[MPI] " << labels[i] << " on workers: " << (total[i] - local[i])
                          << " of " << total[i] << '\n';
            }
        }
    }
};

}  // namespace

PipelineStats DistClusteringPipeline::run_end_to_end(
    const MpiGrid& grid, DistSeqStore& store, const DistPipelineOptions& opts,
    std::vector<GlobalSeqId>& out_local_rep_of) {
    if (opts.coordinator && opts.sharded_engine)
        throw std::invalid_argument("Cannot combine the coordinator and sharded engines");
    if (opts.sharded_engine) return run_sharded(grid, store, opts, out_local_rep_of);
    if (!opts.checkpoint_dir.empty() || opts.resume)
        throw std::invalid_argument("MPI cascade checkpoints require --mpi-sharded-engine");
    if (opts.base.use_gpu)
        throw std::invalid_argument("The canonical MPI path is CPU only");
    if (grid.rank() == 0 && opts.base.verbose)
        std::cerr << "[MPI] CPU decision order, "
                  << (opts.coordinator || grid.size() == 1 ? "coordinator graph" : "sharded edges and whole basins")
                  << (store.all_shards_local_or_shm() ? " (shared input)" : " (on-demand worker input)") << '\n';
    const OrdinalSource source(grid, store);
    const SeqProvider provider(source, opts.base.threads, grid.rank() != 0, opts.base.memory_limit_bytes);
    DistributedBatches batches(grid, provider, source, opts.base);
    DualWidthIdBuffer representatives;
    PipelineStats stats{};
    if (grid.rank() == 0) {
        auto cpu = opts.base;
        if (grid.size() > 1) {
            cpu.lsh_executor = &batches;
            if (!opts.coordinator) {
                cpu.refinement_executor = &batches;
                cpu.basin_executor = &batches;
            }
        }
        try {
            stats = ClusteringPipeline::run_end_to_end(provider, cpu, representatives);
        } catch (...) {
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

    // Convert ordinals only after clustering. Stream the assignment vector to
    // the owners so no other rank needs the full result or a second graph.
    out_local_rep_of.resize(store.local_num_sequences());
    const auto& offsets = store.shard_offsets();
    constexpr size_t chunk = 1u << 20;
    std::vector<GlobalSeqId> buffer;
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
    return stats;
}

}  // namespace yclust::mpi
