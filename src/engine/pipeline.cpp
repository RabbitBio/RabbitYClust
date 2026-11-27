#include "yclust/engine/pipeline.hpp"

#include "ips2ra.hpp"
#include "yclust/align/cuda_aligner.hpp"
#include "yclust/cluster/union_find.hpp"
#include "yclust/sketch/khf_sketcher.hpp"
#include "yclust/sketch/kmer_blacklist.hpp"

#include <omp.h>

#include <algorithm>
#include <chrono>
#include <cstdio>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <stdexcept>

namespace yclust {

namespace {

struct RoundSortEntry {
    uint64_t hash_key;
    LocalSeqId seq_id;
    uint16_t pos16;
    uint16_t pad;
};

static_assert(sizeof(RoundSortEntry) == 16, "RoundSortEntry must be 16 bytes");

struct RangeSpan {
    uint64_t offset;
    uint32_t length;
};

struct RootMemberPair {
    LocalSeqId root_id;
    LocalSeqId seq_id;
};

// Extract contiguous equal-key runs of length >= 2 from a sorted array.
template <typename T, typename KeyFn>
void collect_runs_ge2(const std::vector<T>& sorted_vec,
                      KeyFn key_fn,
                      std::vector<RangeSpan>& out_runs) {
    out_runs.clear();
    const size_t n = sorted_vec.size();
    if (n < 2) return;

    size_t start = 0;
    auto cur_key = key_fn(sorted_vec[0]);
    for (size_t i = 1; i < n; ++i) {
        const auto k = key_fn(sorted_vec[i]);
        if (k != cur_key) {
            const size_t len = i - start;
            if (len >= 2) {
                out_runs.push_back(RangeSpan{static_cast<uint64_t>(start),
                                             static_cast<uint32_t>(len)});
            }
            start = i;
            cur_key = k;
        }
    }
    if (n - start >= 2) {
        out_runs.push_back(RangeSpan{static_cast<uint64_t>(start),
                                     static_cast<uint32_t>(n - start)});
    }
}

// Column accessor abstracting in-memory SketchMatrix vs on-disk SketchStoreIO streaming.
class ISketchSource {
public:
    virtual ~ISketchSource() = default;
    virtual uint32_t num_hashes() const noexcept = 0;
    virtual void load_column(uint32_t col_idx, PackedSketch* dst, uint64_t n, size_t threads) const = 0;
};

class MemorySketchSource final : public ISketchSource {
public:
    explicit MemorySketchSource(const SketchMatrix& mat) : mat_(mat) {}
    uint32_t num_hashes() const noexcept override { return mat_.header.num_hashes; }
    void load_column(uint32_t col_idx, PackedSketch* dst, uint64_t n, size_t threads) const override {
        const PackedSketch* src = mat_.columns[col_idx].data();
        #pragma omp parallel for schedule(static) num_threads(std::max<int>(1, static_cast<int>(threads)))
        for (uint64_t i = 0; i < n; ++i) {
            dst[i] = src[i];
        }
    }

private:
    const SketchMatrix& mat_;
};

class DiskSketchSource final : public ISketchSource {
public:
    DiskSketchSource(const std::filesystem::path& path, const SketchFileHeader& hdr)
        : path_(path), hdr_(hdr) {}
    uint32_t num_hashes() const noexcept override { return hdr_.num_hashes; }
    void load_column(uint32_t col_idx, PackedSketch* dst, uint64_t n, size_t threads) const override {
        SketchStoreIO::read_column(path_, col_idx, dst, n, threads);
    }

private:
    std::filesystem::path path_;
    SketchFileHeader hdr_;
};

// Sketch only an active subset of LocalSeqIds (used in Pass 2 of micro-core cascade so already
// collapsed redundant copies consume ZERO sketching compute and ZERO SketchMatrix memory!).
SketchMatrix build_subset_sketch_matrix(const SeqProvider& provider,
                                        const std::vector<LocalSeqId>& active_ids,
                                        const SimilarityProfile& prof,
                                        uint32_t min_seq_len,
                                        uint32_t m_override,
                                        const KmerBlacklist* bl,
                                        size_t threads,
                                        double& out_sec) {
    const auto t0 = std::chrono::steady_clock::now();
    SketchBuildOptions sb_opts{};
    sb_opts.min_seq_len = min_seq_len;
    sb_opts.num_hashes_override = m_override;
    sb_opts.threads = threads;
    sb_opts.blacklist = bl;

    KHFSketcher sketcher(prof, sb_opts);
    const uint32_t m_hashes = sketcher.num_hashes();
    const uint64_t sub_n = active_ids.size();

    SketchMatrix mat;
    mat.allocate(m_hashes, sub_n);
    mat.header.min_seq_len = min_seq_len;
    mat.header.alphabet_size = prof.alphabet_size;
    mat.header.seed_span = prof.seed_span;
    mat.header.seed_weight = prof.seed_weight;
    mat.header.target_similarity = prof.similarity;
    mat.header.target_coverage = prof.coverage;

    constexpr size_t kBatchSize = 4096;
    const size_t num_batches = (sub_n + kBatchSize - 1) / kBatchSize;
    const int nthreads = static_cast<int>(std::max<size_t>(1, threads));

    #pragma omp parallel num_threads(nthreads)
    {
        ScratchArena arena(4ULL * 1024 * 1024);
        std::vector<aastore::SequenceId> id_scratch;
        std::vector<std::string_view> views(kBatchSize);
        alignas(64) PackedSketch sk_row[KHFSketcher::kMaxHashes];

        #pragma omp for schedule(dynamic, 1)
        for (size_t b = 0; b < num_batches; ++b) {
            const size_t start = b * kBatchSize;
            const size_t cnt = std::min<size_t>(kBatchSize, sub_n - start);
            arena.reset();
            size_t chars = 0;
            for (size_t k = 0; k < cnt; ++k) {
                chars += provider.length(active_ids[start + k]);
            }
            arena.ensure_capacity(chars + cnt * sizeof(char*) + 65536);
            provider.fetch_into_arena(
                active_ids.data() + start, cnt, arena, views.data(), id_scratch, /*input_sorted=*/true);

            for (size_t k = 0; k < cnt; ++k) {
                sketcher.sketch_sequence(views[k], sk_row);
                const size_t dst_idx = start + k;
                for (uint32_t c = 0; c < m_hashes; ++c) {
                    mat.columns[c][dst_idx] = sk_row[c];
                }
            }
        }
    }

    out_sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    return mat;
}

// Core single-pass execution over either all sequences (`active_ids == nullptr`) or a subset
// `active_ids[0..sub_n-1]`. Writes final representative Global/LocalSeqId for each active item
// into `out_active_rep[0..sub_n-1]`.
void execute_single_pass(const SeqProvider& provider,
                         const ISketchSource& sketch_src,
                         const SimilarityProfile& prof,
                         const PipelineOptions& opts,
                         const std::vector<LocalSeqId>* active_ids,
                         std::vector<LocalSeqId>& out_active_rep,
                         PipelineStats& stats_accum) {
    const int nthreads = static_cast<int>(std::max<size_t>(1, opts.threads));
    const uint64_t sub_n = active_ids ? active_ids->size() : provider.num_sequences();
    out_active_rep.resize(static_cast<size_t>(sub_n));
    if (sub_n == 0) return;

    const auto map_to_seq_id = [&](uint64_t sub_idx) noexcept -> LocalSeqId {
        return active_ids ? (*active_ids)[static_cast<size_t>(sub_idx)]
                          : static_cast<LocalSeqId>(sub_idx);
    };

    // Union-Find indexed over `sub_idx in [0..sub_n-1]`
    WaitFreeUnionFind sub_uf(sub_n);

    // Map back from `LocalSeqId` -> `sub_idx` only when running on a subset
    std::vector<LocalSeqId> global_to_sub;
    if (active_ids) {
        global_to_sub.assign(static_cast<size_t>(provider.num_sequences()), kInvalidLocalId);
        #pragma omp parallel for schedule(static) num_threads(nthreads)
        for (size_t idx = 0; idx < sub_n; ++idx) {
            global_to_sub[(*active_ids)[idx]] = static_cast<LocalSeqId>(idx);
        }
    }

    const uint32_t r_band = (opts.hashes_per_band_override > 0)
                                ? opts.hashes_per_band_override
                                : prof.hashes_per_band;
    const uint32_t avail_cols = sketch_src.num_hashes();
    const uint32_t max_bands = avail_cols / std::max<uint32_t>(1, r_band);
    const uint32_t target_rounds = (opts.max_rounds_override > 0)
                                       ? std::min<uint32_t>(max_bands, opts.max_rounds_override / std::max<uint32_t>(1, r_band))
                                       : max_bands;

    std::vector<PackedSketch> col_buf1(static_cast<size_t>(sub_n));
    std::vector<PackedSketch> col_buf2;
    if (r_band >= 2) col_buf2.resize(static_cast<size_t>(sub_n));

    // Auto-select MSB radix streaming bits if `16 * sub_n` exceeds 25% of memory budget
    uint32_t radix_bits = opts.radix_bits;
    if (radix_bits == 0 && opts.memory_limit_bytes > 0) {
        const uint64_t sort_bytes = sub_n * sizeof(RoundSortEntry);
        const uint64_t budget = std::max<uint64_t>(64ULL * 1024 * 1024, opts.memory_limit_bytes / 4);
        while ((sort_bytes >> radix_bits) > budget && radix_bits < 8) {
            ++radix_bits;
        }
    }
    radix_bits = std::min<uint32_t>(radix_bits, 8u);
    const uint32_t num_partitions = 1u << radix_bits;
    const uint32_t part_shift = 48u - radix_bits;

    std::vector<RoundSortEntry> sort_entries;
    sort_entries.reserve(static_cast<size_t>((sub_n >> radix_bits) + 4096));
    std::vector<RangeSpan> collision_buckets;
    std::vector<size_t> thread_counts(static_cast<size_t>(nthreads + 1), 0);

    NegativePairCache neg_cache(22);  // 4M lock-free slots = 32 MiB cross-round negative pair cache
    AnchorEdgeValidator validator(prof, provider, &neg_cache);
    std::unique_ptr<IBatchAligner> gpu_aligner;
#ifdef YCLUST_HAS_CUDA
    if (opts.use_gpu && CudaBatchAligner::available_gpu_count() > 0) {
        gpu_aligner = std::make_unique<CudaBatchAligner>(
            provider, prof.similarity, prof.coverage, CoverageMode::Bidirectional);
        if (opts.verbose) {
            std::cerr << "  [GPU] Initialized " << gpu_aligner->backend_name()
                      << " for batch banded Gotoh edge validation\n";
        }
    }
#endif
    uint64_t prev_components = sub_n;
    uint32_t stalled_streak = 0;
    const uint32_t min_rounds_before_stop = (prof.similarity >= 0.80f) ? 8u : 16u;

    const auto t_group_start = std::chrono::steady_clock::now();

    for (uint32_t round = 0; round < target_rounds; ++round) {
        const auto t_r0 = std::chrono::steady_clock::now();
        const uint32_t col0 = round * r_band;
        sketch_src.load_column(col0, col_buf1.data(), sub_n, opts.threads);
        if (r_band >= 2) {
            sketch_src.load_column(col0 + 1, col_buf2.data(), sub_n, opts.threads);
        }

        // Compute 48-bit band hash key for index `sidx` (UINT64_MAX if invalid/short)
        auto compute_band_hkey = [&](uint64_t sidx, uint16_t& out_pos16) noexcept -> uint64_t {
            const PackedSketch sk1 = col_buf1[static_cast<size_t>(sidx)];
            if (sk1.empty()) {
                out_pos16 = PackedSketch::kPosInvalid;
                return UINT64_MAX;
            }
            uint64_t hkey = sk1.hash48();
            if (r_band >= 2) {
                const PackedSketch sk2 = col_buf2[static_cast<size_t>(sidx)];
                if (sk2.empty()) {
                    out_pos16 = PackedSketch::kPosInvalid;
                    return UINT64_MAX;
                }
                hkey = simd::murmur3_fmix64(hkey, sk2.hash48()) >> 16;
            }
            out_pos16 = sk1.pos16();
            return hkey;
        };

        EdgeValidationStats round_vst{};
        uint64_t round_bucket_count = 0;
        uint32_t round_max_bucket = 0;

        // Stream over `2^radix_bits` MSB hash partitions with pre-sort root-hash deduplication!
        for (uint32_t part = 0; part < num_partitions; ++part) {
            auto keep_entry = [&](uint64_t idx, uint64_t& out_hkey, uint16_t& out_pos16) noexcept -> bool {
                const uint64_t hkey = compute_band_hkey(idx, out_pos16);
                if (hkey == UINT64_MAX) return false;
                if (radix_bits > 0 && ((hkey >> part_shift) != part)) return false;

                // Lossless Pre-Sort Root-Collision Elision:
                // After `flatten_all`, `direct_parent(idx)` is the current component root `r`.
                // If `idx != r` has the EXACT SAME band hash `hkey` as `r` in this round and
                // `len(r) >= len(idx)`, `r` itself is ALREADY entering bucket `hkey`! Skipping `idx`
                // eliminates redundant intra-cluster copies before sorting with zero loss of recall!
                if (round > 0) {
                    const LocalSeqId r = sub_uf.direct_parent(static_cast<LocalSeqId>(idx));
                    if (r != static_cast<LocalSeqId>(idx)) {
                        uint16_t r_pos = 0;
                        const uint64_t r_hkey = compute_band_hkey(r, r_pos);
                        if (r_hkey == hkey &&
                            provider.length(map_to_seq_id(r)) >= provider.length(map_to_seq_id(idx))) {
                            return false;
                        }
                    }
                }
                out_hkey = hkey;
                return true;
            };

            // Two-pass lock-free parallel count + prefix-sum scatter into compact `sort_entries`
            std::fill(thread_counts.begin(), thread_counts.end(), 0);
            #pragma omp parallel num_threads(nthreads)
            {
                const int tid = omp_get_thread_num();
                size_t my_cnt = 0;
                #pragma omp for schedule(static)
                for (uint64_t idx = 0; idx < sub_n; ++idx) {
                    uint64_t hk = 0;
                    uint16_t p16 = 0;
                    if (keep_entry(idx, hk, p16)) ++my_cnt;
                }
                thread_counts[static_cast<size_t>(tid + 1)] = my_cnt;
            }

            for (int t = 0; t < nthreads; ++t) {
                thread_counts[static_cast<size_t>(t + 1)] += thread_counts[static_cast<size_t>(t)];
            }
            const size_t valid_cnt = thread_counts[static_cast<size_t>(nthreads)];
            if (valid_cnt < 2) continue;

            sort_entries.resize(valid_cnt);
            #pragma omp parallel num_threads(nthreads)
            {
                const int tid = omp_get_thread_num();
                size_t wr = thread_counts[static_cast<size_t>(tid)];
                #pragma omp for schedule(static)
                for (uint64_t idx = 0; idx < sub_n; ++idx) {
                    uint64_t hk = 0;
                    uint16_t p16 = 0;
                    if (keep_entry(idx, hk, p16)) {
                        sort_entries[wr++] = RoundSortEntry{
                            hk, static_cast<LocalSeqId>(idx), p16, 0};
                    }
                }
            }

            // Parallel in-place super-scalar radix sort (IPS2Ra) on compact non-empty partition
            ips2ra::parallel::sort(
                sort_entries.begin(),
                sort_entries.end(),
                [](const RoundSortEntry& e) noexcept { return e.hash_key; },
                nthreads);

            collect_runs_ge2(
                sort_entries,
                [](const RoundSortEntry& e) noexcept { return e.hash_key; },
                collision_buckets);
            if (collision_buckets.empty()) continue;

            // LPT schedule: sort collision buckets descending by size so largest buckets start first!
            ips2ra::parallel::sort(
                collision_buckets.begin(),
                collision_buckets.end(),
                [](const RangeSpan& r) noexcept { return UINT32_MAX - r.length; },
                nthreads);

            round_bucket_count += collision_buckets.size();
            round_max_bucket = std::max(round_max_bucket, collision_buckets[0].length);

            if (!opts.enable_edge_validation) {
                #pragma omp parallel for schedule(dynamic, 64) num_threads(nthreads)
                for (size_t bi = 0; bi < collision_buckets.size(); ++bi) {
                    const auto& span = collision_buckets[bi];
                    const LocalSeqId head_sub = sort_entries[span.offset].seq_id;
                    for (uint32_t k = 1; k < span.length; ++k) {
                        sub_uf.unite(head_sub, sort_entries[span.offset + k].seq_id);
                    }
                }
            } else if (gpu_aligner != nullptr) {
                std::vector<std::vector<AlignPairTask>> thread_gpu_tasks(static_cast<size_t>(nthreads));
                #pragma omp parallel num_threads(nthreads)
                {
                    const int tid = omp_get_thread_num();
                    auto& my_tasks = thread_gpu_tasks[static_cast<size_t>(tid)];
                    EdgeValidatorWorkspace vws;
                    std::vector<BucketItem> bucket_items;
                    std::vector<std::pair<LocalSeqId, LocalSeqId>> ungapped_edges;
                    EdgeValidationStats local_vst{};

                    #pragma omp for schedule(dynamic, 16)
                    for (size_t bi = 0; bi < collision_buckets.size(); ++bi) {
                        const auto& span = collision_buckets[bi];
                        bucket_items.resize(span.length);
                        for (uint32_t k = 0; k < span.length; ++k) {
                            const auto& se = sort_entries[span.offset + k];
                            const LocalSeqId sub_idx = se.seq_id;
                            const LocalSeqId real_seq_id = map_to_seq_id(sub_idx);
                            bucket_items[k] = BucketItem{
                                real_seq_id,
                                sub_uf.find(sub_idx),
                                provider.compact_length(real_seq_id),
                                se.pos16};
                        }

                        ungapped_edges.clear();
                        local_vst += validator.collect_gpu_tasks(
                            bucket_items.data(), bucket_items.size(), vws, ungapped_edges, my_tasks);

                        for (const auto& [real_u, real_v] : ungapped_edges) {
                            const LocalSeqId su = active_ids ? global_to_sub[real_u] : real_u;
                            const LocalSeqId sv = active_ids ? global_to_sub[real_v] : real_v;
                            sub_uf.unite(su, sv);
                        }
                    }

                    #pragma omp critical
                    {
                        round_vst += local_vst;
                    }
                }

                size_t total_gpu_tasks = 0;
                for (const auto& v : thread_gpu_tasks) total_gpu_tasks += v.size();
                if (total_gpu_tasks > 0) {
                    std::vector<AlignPairTask> all_tasks;
                    all_tasks.reserve(total_gpu_tasks);
                    for (auto& v : thread_gpu_tasks) {
                        all_tasks.insert(all_tasks.end(), v.begin(), v.end());
                        std::vector<AlignPairTask>().swap(v);
                    }
                    std::vector<AlignPairResult> all_res(total_gpu_tasks);
                    gpu_aligner->align_batch(all_tasks.data(), all_res.data(), total_gpu_tasks);

                    uint64_t gpu_accepted = 0;
                    #pragma omp parallel for schedule(static) num_threads(nthreads) reduction(+:gpu_accepted)
                    for (size_t k = 0; k < total_gpu_tasks; ++k) {
                        if (all_res[k].passed) {
                            const LocalSeqId real_u = all_tasks[k].query_id;
                            const LocalSeqId real_v = all_tasks[k].target_id;
                            const LocalSeqId su = active_ids ? global_to_sub[real_u] : real_u;
                            const LocalSeqId sv = active_ids ? global_to_sub[real_v] : real_v;
                            sub_uf.unite(su, sv);
                            ++gpu_accepted;
                        } else {
                            neg_cache.insert(all_tasks[k].query_id, all_tasks[k].target_id, all_tasks[k].diag_hint);
                        }
                    }
                    round_vst.pairs_banded_accepted += gpu_accepted;
                    round_vst.validated_edges += gpu_accepted;
                }
            } else {
                #pragma omp parallel num_threads(nthreads)
                {
                    EdgeValidatorWorkspace vws;
                    std::vector<BucketItem> bucket_items;
                    std::vector<std::pair<LocalSeqId, LocalSeqId>> validated_edges;
                    EdgeValidationStats local_vst{};

                    #pragma omp for schedule(dynamic, 16)
                    for (size_t bi = 0; bi < collision_buckets.size(); ++bi) {
                        const auto& span = collision_buckets[bi];
                        bucket_items.resize(span.length);
                        for (uint32_t k = 0; k < span.length; ++k) {
                            const auto& se = sort_entries[span.offset + k];
                            const LocalSeqId sub_idx = se.seq_id;
                            const LocalSeqId real_seq_id = map_to_seq_id(sub_idx);
                            bucket_items[k] = BucketItem{
                                real_seq_id,
                                sub_uf.find(sub_idx),
                                provider.compact_length(real_seq_id),
                                se.pos16};
                        }

                        validated_edges.clear();
                        local_vst += validator.validate_bucket(
                            bucket_items.data(), bucket_items.size(), vws, validated_edges);

                        for (const auto& [real_u, real_v] : validated_edges) {
                            const LocalSeqId su = active_ids ? global_to_sub[real_u] : real_u;
                            const LocalSeqId sv = active_ids ? global_to_sub[real_v] : real_v;
                            sub_uf.unite(su, sv);
                        }
                    }

                    #pragma omp critical
                    {
                        round_vst += local_vst;
                    }
                }
            }
        }

        sub_uf.flatten_all(nthreads);
        const uint64_t cur_components = sub_uf.count_sets(nthreads);
        const uint64_t newly_merged = (prev_components >= cur_components)
                                          ? (prev_components - cur_components)
                                          : 0;
        const double r_ms = std::chrono::duration<double, std::milli>(
            std::chrono::steady_clock::now() - t_r0).count();

        if (opts.verbose) {
            std::cerr << "  [Round " << std::setw(2) << round << "] "
                      << "buckets=" << round_bucket_count
                      << " (max=" << round_max_bucket << ")"
                      << ", same_root_skip=" << round_vst.buckets_same_root_skipped
                      << ", meta_prune=" << round_vst.buckets_meta_pruned
                      << ", diag_ok=" << round_vst.pairs_diag_accepted
                      << ", neg_hit=" << round_vst.pairs_neg_cache_skipped
                      << ", dp=" << round_vst.pairs_banded_dp
                      << ", merged=" << newly_merged
                      << " -> components=" << cur_components
                      << " (" << std::fixed << std::setprecision(1) << r_ms << " ms)\n";
        }

        prev_components = cur_components;
        ++stats_accum.rounds_executed;

        const bool low_merge_round =
            static_cast<double>(newly_merged) <=
            static_cast<double>(prof.early_stop_merge_ratio) * static_cast<double>(cur_components);
        stalled_streak = low_merge_round ? (stalled_streak + 1) : 0;

        if (round + 1 >= min_rounds_before_stop && stalled_streak >= 4) {
            stats_accum.early_stopped = true;
            if (opts.verbose) {
                std::cerr << "  [EarlyStop] Convergence reached at round " << round
                          << " after 4 consecutive low-merge rounds\n";
            }
            break;
        }
    }

    stats_accum.grouping_seconds += std::chrono::duration<double>(
        std::chrono::steady_clock::now() - t_group_start).count();

    // ---- Phase 4: Final Intra-Basin Exact Greedy Clustering ----
    const auto t_final_start = std::chrono::steady_clock::now();

    if (!opts.enable_final_clustering) {
        // Assign longest sequence in each connected component as the basin representative
        std::vector<RootMemberPair> pairs(static_cast<size_t>(sub_n));
        #pragma omp parallel for schedule(static) num_threads(nthreads)
        for (uint64_t idx = 0; idx < sub_n; ++idx) {
            pairs[static_cast<size_t>(idx)] = RootMemberPair{
                sub_uf.direct_parent(static_cast<LocalSeqId>(idx)),
                static_cast<LocalSeqId>(idx)};
        }
        ips2ra::parallel::sort(
            pairs.begin(), pairs.end(),
            [](const RootMemberPair& p) noexcept { return p.root_id; },
            nthreads);

        size_t s = 0;
        while (s < pairs.size()) {
            size_t e = s + 1;
            while (e < pairs.size() && pairs[e].root_id == pairs[s].root_id) ++e;
            LocalSeqId best_real_rep = map_to_seq_id(pairs[s].seq_id);
            uint32_t best_len = provider.length(best_real_rep);
            for (size_t k = s + 1; k < e; ++k) {
                const LocalSeqId cand_id = map_to_seq_id(pairs[k].seq_id);
                const uint32_t clen = provider.length(cand_id);
                if (clen > best_len || (clen == best_len && cand_id < best_real_rep)) {
                    best_len = clen;
                    best_real_rep = cand_id;
                }
            }
            for (size_t k = s; k < e; ++k) {
                out_active_rep[pairs[k].seq_id] = best_real_rep;
            }
            s = e;
        }
        return;
    }

    // Group active items by Union-Find component root
    std::vector<RootMemberPair> root_pairs(static_cast<size_t>(sub_n));
    #pragma omp parallel for schedule(static) num_threads(nthreads)
    for (uint64_t idx = 0; idx < sub_n; ++idx) {
        const LocalSeqId sub_i = static_cast<LocalSeqId>(idx);
        const LocalSeqId r = sub_uf.direct_parent(sub_i);
        root_pairs[static_cast<size_t>(idx)] = RootMemberPair{r, sub_i};
        // Pre-initialize everyone to self (singletons stay self with 0 extra work!)
        out_active_rep[static_cast<size_t>(idx)] = map_to_seq_id(sub_i);
    }

    ips2ra::parallel::sort(
        root_pairs.begin(),
        root_pairs.end(),
        [](const RootMemberPair& p) noexcept { return p.root_id; },
        nthreads);

    std::vector<RangeSpan> basins;
    collect_runs_ge2(
        root_pairs,
        [](const RootMemberPair& p) noexcept { return p.root_id; },
        basins);

    // LPT schedule: largest candidate basins launch first across dynamic workers!
    ips2ra::parallel::sort(
        basins.begin(),
        basins.end(),
        [](const RangeSpan& r) noexcept { return UINT32_MAX - r.length; },
        nthreads);

    if (opts.verbose) {
        std::cerr << "  [FinalCluster] Refining " << basins.size()
                  << " non-singleton homology basins (max_basin="
                  << (basins.empty() ? 0u : basins[0].length) << ")...\n";
    }

    LocalGreedyClusterer greedy(prof, provider);
    uint64_t total_dp = 0;

    #pragma omp parallel num_threads(nthreads) reduction(+:total_dp)
    {
        GreedyClusterWorkspace gws;
        std::vector<LocalSeqId> basin_real_ids;
        std::vector<std::pair<LocalSeqId, LocalSeqId>> assignments;

        #pragma omp for schedule(dynamic, 1)
        for (size_t bi = 0; bi < basins.size(); ++bi) {
            const auto& span = basins[bi];
            basin_real_ids.resize(span.length);
            for (uint32_t k = 0; k < span.length; ++k) {
                basin_real_ids[k] = map_to_seq_id(root_pairs[span.offset + k].seq_id);
            }

            assignments.clear();
            const auto gst = greedy.cluster_group(
                basin_real_ids.data(), basin_real_ids.size(), gws, assignments);
            total_dp += gst.banded_alignments;

            for (const auto& [real_member, real_rep] : assignments) {
                const size_t dst_sub = active_ids ? static_cast<size_t>(global_to_sub[real_member])
                                                  : static_cast<size_t>(real_member);
                out_active_rep[dst_sub] = real_rep;
            }
        }
    }

    stats_accum.final_cluster_seconds += std::chrono::duration<double>(
        std::chrono::steady_clock::now() - t_final_start).count();

    if (opts.verbose) {
        std::cerr << "  [FinalCluster] Completed in " << std::fixed << std::setprecision(3)
                  << stats_accum.final_cluster_seconds << " s (banded_dp=" << total_dp << ")\n";
    }
}

void summarize_final_clusters(const std::vector<LocalSeqId>& rep_of,
                              size_t threads,
                              PipelineStats& stats) {
    stats.total_sequences = rep_of.size();
    if (rep_of.empty()) return;

    std::vector<LocalSeqId> sorted_reps = rep_of;
    ips2ra::parallel::sort(
        sorted_reps.begin(),
        sorted_reps.end(),
        [](LocalSeqId x) noexcept { return x; },
        static_cast<int>(threads));

    uint64_t clusters = 0;
    uint64_t singletons = 0;
    uint64_t max_sz = 0;

    size_t s = 0;
    while (s < sorted_reps.size()) {
        size_t e = s + 1;
        while (e < sorted_reps.size() && sorted_reps[e] == sorted_reps[s]) ++e;
        const uint64_t sz = e - s;
        ++clusters;
        if (sz == 1) ++singletons;
        if (sz > max_sz) max_sz = sz;
        s = e;
    }

    stats.total_clusters = clusters;
    stats.singleton_clusters = singletons;
    stats.largest_cluster_size = max_sz;
}

}  // namespace

PipelineStats ClusteringPipeline::run_from_sketch_file(
    const SeqProvider& provider,
    const std::filesystem::path& sketch_path,
    const PipelineOptions& opts,
    std::vector<LocalSeqId>& out_rep_of) {
    const auto t0 = std::chrono::steady_clock::now();
    const SketchFileHeader hdr = SketchStoreIO::read_header(sketch_path);
    if (hdr.num_sequences != provider.num_sequences()) {
        throw std::runtime_error("Sequence count mismatch between .aastore DB and .sketch file");
    }

    const SimilarityProfile prof = SimilarityProfile::from_similarity(
        opts.similarity, opts.coverage, opts.cov_mode);
    DiskSketchSource disk_src(sketch_path, hdr);

    PipelineStats stats{};
    execute_single_pass(provider, disk_src, prof, opts, /*active_ids=*/nullptr, out_rep_of, stats);
    summarize_final_clusters(out_rep_of, opts.threads, stats);
    stats.total_seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    return stats;
}

PipelineStats ClusteringPipeline::run_end_to_end(
    const SeqProvider& provider,
    const PipelineOptions& opts,
    std::vector<LocalSeqId>& out_rep_of) {
    const auto t0 = std::chrono::steady_clock::now();
    SimilarityProfile target_prof = SimilarityProfile::from_similarity(
        opts.similarity, opts.coverage, opts.cov_mode);
    if (opts.kmer_weight_override > 0 || opts.alphabet_override > 0) {
        target_prof.apply_seed_override(opts.kmer_weight_override, opts.alphabet_override);
    }

    PipelineStats stats{};
    const uint64_t total_n = provider.num_sequences();
    if (total_n == 0) return stats;

    const bool do_cascade = opts.allow_micro_core_cascade && target_prof.enable_micro_core_prepass;

    if (!do_cascade) {
        KmerBlacklist bl;
        if (!opts.blacklist_path.empty()) {
            bl.load_from_file(opts.blacklist_path, target_prof);
        }
        SketchBuildOptions sb_opts{};
        sb_opts.min_seq_len = opts.min_seq_len;
        sb_opts.num_hashes_override = opts.max_rounds_override;
        sb_opts.threads = opts.threads;
        sb_opts.blacklist = bl.empty() ? nullptr : &bl;

        KHFSketcher sketcher(target_prof, sb_opts);
        SketchMatrix mat;
        const auto sk_stats = sketcher.build_all(provider, mat);
        stats.sketch_seconds += sk_stats.elapsed_seconds;

        MemorySketchSource mem_src(mat);
        execute_single_pass(provider, mem_src, target_prof, opts, /*active_ids=*/nullptr, out_rep_of, stats);
    } else {
        // ---- Pass 1: Safe High-Identity (0.92) Micro-Core Pre-Condensation ----
        const SimilarityProfile core_prof = SimilarityProfile::from_similarity(
            target_prof.micro_core_similarity,
            target_prof.micro_core_coverage,
            CoverageMode::Bidirectional);

        if (opts.verbose) {
            std::cerr << "[Cascade Pass 1/2] Condensing >= " << core_prof.similarity
                      << " micro-cores across " << total_n << " sequences...\n";
        }

        SketchBuildOptions sb1{};
        sb1.min_seq_len = opts.min_seq_len;
        sb1.threads = opts.threads;
        KHFSketcher sketcher1(core_prof, sb1);
        SketchMatrix mat1;
        const auto sk1 = sketcher1.build_all(provider, mat1);
        stats.sketch_seconds += sk1.elapsed_seconds;

        PipelineOptions pass1_opts = opts;
        pass1_opts.similarity = core_prof.similarity;
        pass1_opts.coverage = core_prof.coverage;
        pass1_opts.cov_mode = CoverageMode::Bidirectional;
        pass1_opts.max_rounds_override = 0;

        std::vector<LocalSeqId> core_rep_of;
        {
            MemorySketchSource src1(mat1);
            execute_single_pass(provider, src1, core_prof, pass1_opts, /*active_ids=*/nullptr, core_rep_of, stats);
        }
        // Release Pass 1 SketchMatrix memory before allocating Pass 2!
        mat1.columns.clear();
        mat1.columns.shrink_to_fit();

        // Extract unique sorted micro-core representative IDs
        std::vector<LocalSeqId> core_reps;
        core_reps.reserve(static_cast<size_t>(total_n / 2 + 1));
        for (uint64_t i = 0; i < total_n; ++i) {
            if (core_rep_of[static_cast<size_t>(i)] == static_cast<LocalSeqId>(i)) {
                core_reps.push_back(static_cast<LocalSeqId>(i));
            }
        }

        if (opts.verbose) {
            std::cerr << "[Cascade Pass 2/2] Condensed " << total_n << " -> " << core_reps.size()
                      << " micro-cores (" << std::fixed << std::setprecision(1)
                      << (100.0 * core_reps.size() / total_n)
                      << "%); running target s=" << target_prof.similarity
                      << " reduced-alphabet spaced-seed clustering...\n";
        }

        // ---- Pass 2: Subset-only Sketching & Basin Clustering on Micro-Core Representatives ----
        KmerBlacklist bl2;
        if (!opts.blacklist_path.empty()) {
            bl2.load_from_file(opts.blacklist_path, target_prof);
        }
        double sk2_sec = 0.0;
        SketchMatrix mat2 = build_subset_sketch_matrix(
            provider, core_reps, target_prof, opts.min_seq_len, opts.max_rounds_override,
            bl2.empty() ? nullptr : &bl2, opts.threads, sk2_sec);
        stats.sketch_seconds += sk2_sec;

        std::vector<LocalSeqId> pass2_rep_of_sub;
        {
            MemorySketchSource src2(mat2);
            execute_single_pass(provider, src2, target_prof, opts, &core_reps, pass2_rep_of_sub, stats);
        }

        // Map `core_rep_id -> final_rep_id` and compose `out_rep_of[i] = final_map[core_rep_of[i]]`
        std::vector<LocalSeqId> core_to_final(static_cast<size_t>(total_n), kInvalidLocalId);
        #pragma omp parallel for schedule(static) num_threads(static_cast<int>(opts.threads))
        for (size_t idx = 0; idx < core_reps.size(); ++idx) {
            core_to_final[core_reps[idx]] = pass2_rep_of_sub[idx];
        }

        out_rep_of.resize(static_cast<size_t>(total_n));
        #pragma omp parallel for schedule(static) num_threads(static_cast<int>(opts.threads))
        for (uint64_t i = 0; i < total_n; ++i) {
            const LocalSeqId cr = core_rep_of[static_cast<size_t>(i)];
            out_rep_of[static_cast<size_t>(i)] = core_to_final[cr];
        }
    }

    summarize_final_clusters(out_rep_of, opts.threads, stats);
    stats.total_seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    return stats;
}

double ClusteringPipeline::write_cluster_tsv(
    const SeqProvider& provider,
    const std::vector<LocalSeqId>& rep_of,
    const std::filesystem::path& output_path,
    OutputFormat fmt,
    size_t threads) {
    const auto t0 = std::chrono::steady_clock::now();
    const uint64_t n = rep_of.size();

    FILE* fp = std::fopen(output_path.c_str(), "wb");
    if (!fp) {
        throw std::runtime_error("Failed to open output cluster file: " + output_path.string());
    }

    const aastore::Store& store = provider.raw_store();
    if (!store.has_names()) {
        // Fallback: output 0-based numeric IDs
        std::string buf;
        buf.reserve(8 * 1024 * 1024);
        char line[64];
        for (uint64_t i = 0; i < n; ++i) {
            const uint32_t a = (fmt == OutputFormat::MmseqsRepMember) ? rep_of[i] : static_cast<uint32_t>(i);
            const uint32_t b = (fmt == OutputFormat::MmseqsRepMember) ? static_cast<uint32_t>(i) : rep_of[i];
            const int len = std::snprintf(line, sizeof(line), "%u\t%u\n", a, b);
            buf.append(line, static_cast<size_t>(len));
            if (buf.size() >= 8 * 1024 * 1024) {
                std::fwrite(buf.data(), 1, buf.size(), fp);
                buf.clear();
            }
        }
        if (!buf.empty()) std::fwrite(buf.data(), 1, buf.size(), fp);
        std::fclose(fp);
        return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    }

    // Load all names cleanly in large sequential batches to keep memory small while maximizing I/O speed
    std::vector<aastore::SequenceId> all_ids(static_cast<size_t>(n));
    const int nthreads = static_cast<int>(std::max<size_t>(1, threads));
    #pragma omp parallel for schedule(static) num_threads(nthreads)
    for (uint64_t i = 0; i < n; ++i) {
        all_ids[static_cast<size_t>(i)] = i;
    }

    aastore::ReadOptions ro{};
    ro.threads = std::max<size_t>(1, threads);
    ro.input_sorted = true;
    const aastore::RecordBatch name_batch = store.batch_get_records(all_ids, aastore::RecordFields::Name, ro);

    std::vector<std::string> thread_bufs(static_cast<size_t>(nthreads));
    #pragma omp parallel num_threads(nthreads)
    {
        const int tid = omp_get_thread_num();
        std::string& local_buf = thread_bufs[static_cast<size_t>(tid)];
        local_buf.reserve(8 * 1024 * 1024);

        #pragma omp for schedule(static)
        for (uint64_t i = 0; i < n; ++i) {
            const std::string_view mem_name = name_batch.name_view(static_cast<size_t>(i));
            const std::string_view rep_name = name_batch.name_view(rep_of[static_cast<size_t>(i)]);
            if (fmt == OutputFormat::MmseqsRepMember) {
                local_buf.append(rep_name);
                local_buf.push_back('\t');
                local_buf.append(mem_name);
            } else {
                local_buf.append(mem_name);
                local_buf.push_back('\t');
                local_buf.append(rep_name);
            }
            local_buf.push_back('\n');

            if (local_buf.size() >= 8 * 1024 * 1024) {
                #pragma omp critical
                {
                    std::fwrite(local_buf.data(), 1, local_buf.size(), fp);
                }
                local_buf.clear();
            }
        }
    }

    for (int t = 0; t < nthreads; ++t) {
        if (!thread_bufs[static_cast<size_t>(t)].empty()) {
            std::fwrite(thread_bufs[static_cast<size_t>(t)].data(), 1, thread_bufs[static_cast<size_t>(t)].size(), fp);
        }
    }
    std::fclose(fp);
    return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
}

}  // namespace yclust
