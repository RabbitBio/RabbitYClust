#include "yclust/mpi/dist_pipeline.hpp"
#include "yclust/align/simd_banded_sw.hpp"

#include <algorithm>
#include <iostream>
#include <stdexcept>
#include <type_traits>

namespace yclust::mpi {
namespace {

// Read by input ordinal even when a shard is empty. All calls from OpenMP
// workers are local reads. MPI collectives are confined to the calling thread.
class OrdinalSource final : public SequenceSource {
    struct Replica {
        std::vector<uint32_t> lengths;
        std::vector<uint64_t> offsets;
        std::vector<uint8_t> packed;
    };
    const DistSeqStore& store_;
    const std::vector<uint64_t>& offsets_;
    std::vector<Replica> remote_;

    static void broadcast(void* ptr, size_t bytes, int owner, MPI_Comm comm) {
        auto* p = static_cast<uint8_t*>(ptr);
        while (bytes) {
            const int n = static_cast<int>(std::min<size_t>(bytes, 1u << 26));
            MPI_Bcast(p, n, MPI_BYTE, owner, comm);
            p += n;
            bytes -= n;
        }
    }

    uint32_t lookup(uint64_t id, const uint8_t*& data) const {
        const GlobalSeqId gid = global_id(id);
        const auto& replica = remote_[shard_of(gid)];
        if (!replica.lengths.empty()) {
            const size_t i = local_of(gid);
            data = replica.packed.data() + replica.offsets[i];
            return replica.lengths[i];
        }
        uint32_t len;
        size_t bytes;
        if (!store_.try_local_or_shm_packed_slice(gid, len, data, bytes))
            throw std::logic_error("Canonical sequence shard unavailable");
        return len;
    }

public:
    OrdinalSource(const MpiGrid& grid, const DistSeqStore& store)
        : store_(store), offsets_(store.shard_offsets()), remote_(grid.size()) {
        std::vector<int> missing(grid.size(), 0);
        for (int r = 0; r < grid.size(); ++r) {
            if (offsets_[r] == offsets_[r + 1]) continue;
            const uint8_t* ptr;
            uint32_t len;
            size_t bytes;
            missing[r] = !store_.try_local_or_shm_packed_slice(make_global_id(r, 0), len, ptr, bytes);
        }
        auto needed = missing;
        MPI_Allreduce(MPI_IN_PLACE, needed.data(), grid.size(), MPI_INT, MPI_MAX, grid.comm());
        // Usually every rank can directly read every shard. If a process
        // cannot, send packed records once, before the parallel stages.
        for (int r = 0; r < grid.size(); ++r) {
            if (!needed[r]) continue;
            const size_t count = offsets_[r + 1] - offsets_[r];
            Replica temp;
            Replica& copy = missing[r] ? remote_[r] : temp;
            copy.lengths.resize(count);
            if (r == grid.rank()) {
                for (size_t i = 0; i < count; ++i) copy.lengths[i] = store_.length(i);
            }
            broadcast(copy.lengths.data(), count * sizeof(uint32_t), r, grid.comm());
            copy.offsets.resize(count + 1);
            for (size_t i = 0; i < count; ++i)
                copy.offsets[i + 1] = copy.offsets[i] + DistSeqStore::packed_byte_length(copy.lengths[i]);
            if (r == grid.rank()) {
                uint32_t len;
                const uint8_t* data;
                size_t bytes;
                store_.packed_slice(0, len, data, bytes);
                broadcast(const_cast<uint8_t*>(data), copy.offsets.back(), r, grid.comm());
            } else {
                copy.packed.resize(copy.offsets.back() + 16);
                broadcast(copy.packed.data(), copy.offsets.back(), r, grid.comm());
            }
        }
    }

    GlobalSeqId global_id(uint64_t ordinal) const noexcept {
        const auto end = std::upper_bound(offsets_.begin(), offsets_.end(), ordinal);
        const auto rank = static_cast<ShardId>(end - offsets_.begin() - 1);
        return make_global_id(rank, ordinal - offsets_[rank]);
    }
    uint64_t size() const noexcept override { return store_.global_num_sequences(); }
    uint32_t length(uint64_t id) const override {
        const uint8_t* data;
        return lookup(id, data);
    }
    void decode(uint64_t id, char* dst) const override {
        const uint8_t* data;
        const auto len = lookup(id, data);
        DistSeqStore::unpack_5bit_sequence(data, len, dst);
    }
};

// Keep all graph decisions in ClusteringPipeline. Each rank evaluates a
// disjoint slice of each alignment wave and returns it to the same positions.
class DistributedBatches final : public LshBatchExecutor {
    struct Header {
        int count;
        bool wide;
        float sim;
        float cov;
        CoverageMode mode;
        FailSpanMode fail;
    };
    const MpiGrid& grid_;
    const SeqProvider& provider_;
    const int threads_;
    std::vector<int> sizes_, starts_;
    uint64_t local_evaluations_ = 0;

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
        align::align_banded_batch_provider_simd(
            provider_, rank ? mine.data() : tasks, rank ? output.data() : results,
            n, h.sim, h.cov, h.mode, h.fail, threads_);
        local_evaluations_ += n;
        layout(sizeof(AlignPairResult));
        MPI_Gatherv(rank ? static_cast<void*>(output.data()) : MPI_IN_PLACE,
                    sizes_[rank], MPI_BYTE, results, sizes_.data(), starts_.data(),
                    MPI_BYTE, 0, grid_.comm());
    }

    template<class Task>
    void dispatch(const Task* tasks, AlignPairResult* results, size_t n,
                  float sim, float cov, CoverageMode mode, FailSpanMode fail) {
        while (n) {
            // Counts and byte displacements must fit in MPI's signed int.
            const int count = static_cast<int>(std::min<size_t>(n, 1u << 22));
            Header h{count, std::is_same_v<Task, AlignPairTask64>, sim, cov, mode, fail};
            MPI_Bcast(&h, sizeof(h), MPI_BYTE, 0, grid_.comm());
            exchange(h, tasks, results);
            tasks += count;
            results += count;
            n -= count;
        }
    }

public:
    DistributedBatches(const MpiGrid& grid, const SeqProvider& provider, int threads)
        : grid_(grid), provider_(provider), threads_(threads),
          sizes_(grid.size()), starts_(grid.size()) {}

    void evaluate(const AlignPairTask* t, AlignPairResult* out, size_t n, float sim,
                  float cov, CoverageMode mode, FailSpanMode fail) override {
        dispatch(t, out, n, sim, cov, mode, fail);
    }
    void evaluate(const AlignPairTask64* t, AlignPairResult* out, size_t n, float sim,
                  float cov, CoverageMode mode, FailSpanMode fail) override {
        dispatch(t, out, n, sim, cov, mode, fail);
    }
    void stop(bool failed) {
        Header h{};
        h.count = failed ? -1 : 0;
        MPI_Bcast(&h, sizeof(h), MPI_BYTE, 0, grid_.comm());
    }
    void serve() {
        while (true) {
            Header h{};
            MPI_Bcast(&h, sizeof(h), MPI_BYTE, 0, grid_.comm());
            if (h.count < 0) throw std::runtime_error("CPU coordinator failed");
            if (!h.count) return;
            if (h.wide) exchange<AlignPairTask64>(h, nullptr, nullptr);
            else exchange<AlignPairTask>(h, nullptr, nullptr);
        }
    }
    uint64_t evaluations() const noexcept { return local_evaluations_; }
};

}  // namespace

PipelineStats DistClusteringPipeline::run_end_to_end(
    const MpiGrid& grid, DistSeqStore& store, const DistPipelineOptions& opts,
    std::vector<GlobalSeqId>& out_local_rep_of) {
    if (opts.sharded_engine) return run_sharded(grid, store, opts, out_local_rep_of);
    if (!opts.checkpoint_dir.empty() || opts.resume)
        throw std::invalid_argument("MPI cascade checkpoints require --mpi-sharded-engine");
    if (opts.base.use_gpu)
        throw std::invalid_argument("The canonical MPI path is CPU only");
    if (grid.rank() == 0 && opts.base.verbose)
        std::cerr << "[MPI] CPU decision order, graph state on rank 0, parallel LSH alignments"
                  << (store.all_shards_local_or_shm() ? " (shared input)" : " (replicated remote input)") << '\n';
    const OrdinalSource source(grid, store);
    const SeqProvider provider(source, opts.base.threads);
    DistributedBatches batches(grid, provider, static_cast<int>(opts.base.threads));
    DualWidthIdBuffer representatives;
    PipelineStats stats{};
    if (grid.rank() == 0) {
        auto cpu = opts.base;
        if (grid.size() > 1) cpu.lsh_executor = &batches;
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
    const auto total = grid.allreduce_sum_u64(batches.evaluations());
    if (grid.rank() == 0 && opts.base.verbose && grid.size() > 1)
        std::cerr << "[MPI] LSH alignments on workers: " << (total - batches.evaluations())
                  << " of " << total << '\n';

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
