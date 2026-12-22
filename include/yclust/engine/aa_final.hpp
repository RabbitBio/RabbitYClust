#pragma once

#include "yclust/engine/aa_window.hpp"
#include "yclust/engine/basin_executor.hpp"
#include "ips2ra.hpp"

#include <algorithm>
#include <atomic>
#include <cstring>
#include <exception>
#include <future>
#include <limits>
#include <memory>
#include <optional>
#include <stdexcept>
#include <type_traits>
#include <vector>

namespace yclust::aa_window {

// Spans still address the original root-sorted member array. Edge offsets
// point into the retained edge array shared read-only by every batch.
struct FinalBatch {
    std::vector<RangeSpan> spans;
    std::vector<uint64_t> offsets;
    uint64_t members = 0;
    uint64_t residues = 0;
};

// CCs are disjoint, so a member ID occurs exactly once. Sort just the IDs
// of this batch, then fetch adjacent records together in physical order.
// A small directory narrows each lookup to ~64 IDs on average. Both its
// size and the pointer table scale with the batch, even in a late pass.
template<class IdT>
class FinalSource final : public SequenceSource {
    const SeqProvider& file_;
    std::vector<IdT> ids_;
    std::vector<size_t> directory_;
    uint64_t stride_ = 1;
    std::vector<char*, aastore::NoInitAllocator<char*>> ptrs_;
    std::vector<char, aastore::NoInitAllocator<char>> pool_;

public:
    double load_seconds = 0;
    uint64_t size() const noexcept override { return file_.num_sequences(); }
    uint32_t length(uint64_t id) const override { return file_.length(id); }
    void decode(uint64_t id, char* dst) const override {
        if (id >= size()) throw std::out_of_range("Invalid final sequence ID");
        const auto block = id / stride_;
        const auto end = ids_.begin() + directory_[block + 1];
        const auto it = std::lower_bound(ids_.begin() + directory_[block], end, id);
        if (it == end || *it != id)
            throw std::out_of_range("Sequence missing from final CC batch");
        std::memcpy(dst, ptrs_[it - ids_.begin()], length(id));
    }

    FinalSource(const SeqProvider& file, const BasinView<IdT>& all,
                const FinalBatch& batch, int io) : file_(file) {
        const auto start = Clock::now();
        const int base = aa_io::cpu_base(io);
        std::atomic<int> bind_error{0};
        ids_.resize(batch.members);
        #pragma omp parallel num_threads(io)
        {
            aa_io::Binding binding(base, bind_error);
            #pragma omp for schedule(dynamic, 128)
            for (size_t i = 0; i < batch.spans.size(); ++i) {
                const auto& s = batch.spans[i];
                for (size_t j = 0; j < s.length; ++j)
                    ids_[s.head_offset + j] = all.ordinal(all.members[s.offset + j].seq_id);
            }
        }
        ips2ra::parallel::sort(ids_.begin(), ids_.end(), [](IdT id) noexcept { return id; }, io);
        const auto bins = (ids_.size() + 63) / 64;
        stride_ = (size() - 1) / bins + 1;
        const auto blocks = (size() - 1) / stride_ + 1;
        directory_.resize(blocks + 1);
        directory_[blocks] = ids_.size();
        constexpr size_t chunk = 1u << 15;
        const auto chunks = (ids_.size() + chunk - 1) / chunk;
        std::vector<size_t> offsets(chunks + 1);
        #pragma omp parallel num_threads(io)
        {
            aa_io::Binding binding(base, bind_error);
            #pragma omp for schedule(static)
            for (size_t i = 0; i < blocks; ++i)
                directory_[i] = std::lower_bound(ids_.begin(), ids_.end(), i * stride_) - ids_.begin();
            #pragma omp for schedule(static)
            for (size_t c = 0; c < chunks; ++c) {
                const size_t end = std::min(ids_.size(), (c + 1) * chunk);
                size_t bytes = 0;
                for (size_t i = c * chunk; i < end; ++i) bytes += length(ids_[i]);
                offsets[c + 1] = bytes;
            }
        }
        for (size_t c = 0; c < chunks; ++c) offsets[c + 1] += offsets[c];
        if (offsets.back() != batch.residues)
            throw std::logic_error("Final CC decoded size mismatch");
        pool_.resize(std::max<size_t>(1, batch.residues));
        ptrs_.resize(batch.members);
        aastore::ReadOptions ro;
        ro.threads = 1;
        ro.input_sorted = true;
        ro.io_backend = aastore::IoBackend::Pread;
        ro.merge_gap_bytes = 16384;
        ro.max_merged_range_bytes = 1u << 20;
        std::atomic<bool> failed{false};
        std::exception_ptr error;
        #pragma omp parallel num_threads(io)
        {
            aa_io::Binding binding(base, bind_error);
            std::vector<aastore::SequenceId> ordered;
            #pragma omp for schedule(dynamic, 1)
            for (size_t c = 0; c < chunks; ++c) {
                if (failed.load(std::memory_order_relaxed)) continue;
                try {
                    const size_t begin = c * chunk, end = std::min(ids_.size(), begin + chunk);
                    ordered.assign(ids_.begin() + begin, ids_.begin() + end);
                    char* next = pool_.data() + offsets[c];
                    for (size_t i = begin; i < end; ++i) {
                        ptrs_[i] = next;
                        next += length(ids_[i]);
                    }
                    file_.raw_store().get_into(ordered, ptrs_.data() + begin, ordered.size(), ro);
                } catch (...) {
                    if (!failed.exchange(true)) error = std::current_exception();
                }
            }
        }
        if (error) std::rethrow_exception(error);
        if (const int err = bind_error.load())
            throw std::system_error(err, std::generic_category(), "Final CC reader affinity");
        load_seconds = elapsed(start);
    }
};

template<class IdT>
BasinStats refine_disk_basins(const SeqProvider& file, const SimilarityProfile& prof,
                              const PipelineOptions& opts, const BasinView<IdT>& all,
                              std::vector<VerifiedEdgeT<IdT>>& edges,
                              const std::vector<uint64_t>& offsets,
                              IBatchAligner* gpu, const std::string& tag) {
    const auto started = Clock::now();
    const auto initial = aastore::direct_io::snapshot();
    const int threads = static_cast<int>(std::max<size_t>(1, opts.threads));
    const int io = readers(threads);
    const uint64_t budget = file.final_buffer_bytes();
    const auto& spans = all.spans;
    const LocalGreedyClustererT<IdT> greedy(
        prof, file, all.meta, opts.enable_hub_tier_index, all.meta_ids, all.meta_count);
    const bool graph = opts.enable_dynamic_graph_set_cover && prof.cluster_mode == ClusterMode::SetCover &&
                       prof.cov_mode != CoverageMode::TargetShort;
    const size_t giant = graph && prof.fast_mode ? 256 : LocalGreedyClustererT<IdT>::kParallelBasinThreshold;
    const size_t micro = LocalGreedyClustererT<IdT>::kMicroGroupThreshold;
    constexpr auto done = std::numeric_limits<uint64_t>::max();
    std::vector<uint64_t> sizes(spans.size());
    uint64_t members = 0, residues = 0, solved = 0, saved = 0, saved_residues = 0, stars = 0;
    #pragma omp parallel num_threads(threads) reduction(+:members,residues,solved,saved,saved_residues,stars)
    {
        std::vector<IdT> ids;
        std::vector<std::pair<IdT, IdT>> assignments;
        #pragma omp for schedule(dynamic, 128)
        for (size_t i = 0; i < spans.size(); ++i) {
            const auto& s = spans[i];
            const auto count = offsets[i + 1] - offsets[i];
            // Only move the existing seed-only decision ahead of I/O.
            // Non-graph giants take cluster_group_parallel without seed edges.
            const bool check = (graph || s.length < giant) && s.length <= 4096 && count >= s.length - 1;
            if (check) ids.resize(s.length);
            uint64_t bytes = 0;
            for (size_t j = 0; j < s.length; ++j) {
                const auto id = all.ordinal(all.members[s.offset + j].seq_id);
                bytes += file.length(id);
                if (check) ids[j] = id;
            }
            members += s.length;
            residues += bytes;
            sizes[i] = bytes;
            assignments.clear();
            if (!check || !greedy.try_resolve_star_from_seed_edges(
                    ids.data(), ids.size(), edges.data() + offsets[i], count, assignments)) continue;
            for (const auto& a : assignments) all.representatives[all.index(a.first)] = a.second;
            sizes[i] = done;
            ++solved;
            saved += s.length;
            saved_residues += bytes;
            // Match the fast-star counters of the original CPU tiers.
            if (s.length <= micro || (graph && s.length < giant)) ++stars;
        }
    }

    BasinStats stats{};
    stats.inherited_edges = edges.size();
    stats.fast_stars = stars;
    const uint64_t half = budget / 2;
    const uint64_t target = residues - saved_residues <= budget ? budget : half;
    std::vector<FinalBatch> batches;
    size_t keep = 0;
    for (size_t i = 0; i < spans.size(); ++i) {
        if (sizes[i] == done) {
            if (spans[i].length >= giant) {
                ++stats.giant_count;
                stats.giant_members += spans[i].length;
            }
            continue;
        }
        if (batches.empty() || sizes[i] > target || batches.back().residues > target - sizes[i]) {
            batches.emplace_back();
            batches.back().offsets.push_back(keep);
        }
        auto& b = batches.back();
        auto s = spans[i];
        // CC spans never have bucket heads. Reuse this field for the
        // starting position in the batch's (not yet sorted) ID array.
        s.head_offset = b.members;
        b.spans.push_back(s);
        b.members += s.length;
        b.residues += sizes[i];
        const size_t n = offsets[i + 1] - offsets[i];
        // Drop the solved CCs' edges without duplicating the inherited graph.
        static_assert(std::is_trivially_copyable_v<VerifiedEdgeT<IdT>>);
        if (n && keep != offsets[i])
            std::memmove(edges.data() + keep, edges.data() + offsets[i], n * sizeof(edges[0]));
        keep += n;
        b.offsets.push_back(keep);
    }
    edges.resize(keep);
    std::vector<uint64_t>().swap(sizes);
    const auto planned = Clock::now();

    uint64_t loaded = 0, loaded_residues = 0, oversize = 0, oversize_residues = 0;
    uint64_t peak = 0, prefetches = 0, overlap_ns = 0;
    double load_s = 0, wait_s = 0, refine_s = 0;
    using Source = FinalSource<IdT>;
    const auto load = [&](size_t i) { return std::make_unique<Source>(file, all, batches[i], io); };
    // The async future joins before any referenced state is destroyed,
    // including during unwinding if refinement or the producer fails.
    std::future<std::unique_ptr<Source>> next;
    for (size_t i = 0; i < batches.size(); ++i) {
        auto& b = batches[i];
        const auto wait = Clock::now();
        std::unique_ptr<Source> src;
        if (b.residues > budget) {
            // One CC cannot be split. Read directly into the regular
            // clusterer's scratch instead of making an extra decoded copy.
            oversize += b.members;
            oversize_residues += b.residues;
        } else {
            src = next.valid() ? next.get() : load(i);
            load_s += src->load_seconds;
            loaded += b.members;
            loaded_residues += b.residues;
        }
        wait_s += elapsed(wait);
        const bool overlap = threads > io && b.residues <= half && i + 1 < batches.size() &&
                             batches[i + 1].residues <= half;
        auto local_opts = opts;
        if (overlap) {
            local_opts.threads = threads - io;
            next = std::async(std::launch::async, load, i + 1);
            ++prefetches;
        }
        peak = std::max(peak, (src ? b.residues : 0) + (overlap ? batches[i + 1].residues : 0));
        const BasinView<IdT> part{b.spans, all.members, all.active, all.dense_lookup, all.meta,
                                  all.meta_ids, all.meta_count, all.negatives, all.representatives};
        std::optional<SeqProvider> local;
        if (src) local.emplace(*src, 1, true);
        const auto compute = Clock::now();
        // In this interval only the background producer reads packed.bin.
        // Do not charge synchronous oversized-CC reads as hidden I/O.
        const auto before_io = overlap ? aastore::direct_io::snapshot().active_ns : 0;
        const auto work = refine_basin_tiers(local ? *local : file, prof, local_opts, part,
                                             edges, b.offsets, gpu, tag, b.members);
        if (overlap) overlap_ns += aastore::direct_io::snapshot().active_ns - before_io;
        refine_s += elapsed(compute);
        stats.dp += work.dp;
        stats.fast_stars += work.fast_stars;
        stats.max_ms = std::max(stats.max_ms, work.max_ms);
        stats.giant_count += work.giant_count;
        stats.giant_members += work.giant_members;
        stats.giant_dp += work.giant_dp;
        stats.giant_seconds += work.giant_seconds;
        b = FinalBatch{};
    }
    const auto after = aastore::direct_io::snapshot();
    std::fprintf(stderr, "[AA final] pass=\"%s\" s=%.3f cc=%llu members=%llu residues=%llu "
        "solved_cc=%llu saved_members=%llu saved_residues=%llu unique=%llu loaded_residues=%llu "
        "oversize_members=%llu oversize_residues=%llu batches=%zu prefetches=%llu "
        "budget=%llu peak_buffers=%llu bytes=%llu io=%.6f io_overlap=%.6f load=%.6f wait=%.6f "
        "plan=%.6f refine=%.6f wall=%.6f\n",
        tag.empty() ? "single" : tag.c_str(), prof.similarity,
        (unsigned long long)spans.size(), (unsigned long long)members, (unsigned long long)residues,
        (unsigned long long)solved, (unsigned long long)saved, (unsigned long long)saved_residues,
        (unsigned long long)loaded, (unsigned long long)loaded_residues, (unsigned long long)oversize,
        (unsigned long long)oversize_residues, batches.size(), (unsigned long long)prefetches,
        (unsigned long long)budget, (unsigned long long)peak, (unsigned long long)(after.bytes - initial.bytes),
        (after.active_ns - initial.active_ns) * 1e-9, overlap_ns * 1e-9, load_s, wait_s,
        elapsed(started, planned), refine_s, elapsed(started));
    return stats;
}

} // namespace yclust::aa_window
