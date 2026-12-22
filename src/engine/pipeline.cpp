#include "yclust/engine/pipeline.hpp"
#include "yclust/engine/basin_executor.hpp"
#include "yclust/engine/bucket_executor.hpp"
#include "yclust/engine/cascade_store.hpp"
#include "yclust/engine/bucket_slices.hpp"
#include "yclust/engine/minhash_sort.hpp"
#include "yclust/engine/sketch_round.hpp"
#include "yclust/engine/round_executor.hpp"
#include "yclust/engine/lsh_team.hpp"
#include "yclust/engine/aa_window.hpp"
#include "yclust/engine/aa_final.hpp"

#include "ips2ra.hpp"
#include "yclust/align/banded_align.hpp"
#include "yclust/align/cuda_aligner.hpp"
#include "yclust/align/diag_filter.hpp"
#include "yclust/align/simd_banded_sw.hpp"
#include "yclust/cluster/union_find.hpp"
#include "yclust/core/progress.hpp"
#include "yclust/sketch/khf_sketcher.hpp"
#include "yclust/sketch/kmer_blacklist.hpp"

#include <omp.h>
#include <fcntl.h>
#include <unistd.h>

#include <algorithm>
#include <array>
#include <atomic>
#include <cerrno>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <exception>
#include <cstring>
#include <iomanip>
#include <iostream>
#include <memory>
#include <mutex>
#include <numeric>
#include <stdexcept>
#include <thread>
#include <unordered_map>

namespace yclust {

namespace {

template <typename IdT = LocalSeqId>
struct RoundSortEntryT {
    uint64_t hash_key;
    IdT seq_id;
    uint16_t pos16;
    uint16_t pad;
};

static_assert(sizeof(RoundSortEntryT<uint32_t>) == 16, "32-bit RoundSortEntryT must be 16 bytes");
static_assert(sizeof(RoundSortEntryT<uint64_t>) == 24, "64-bit RoundSortEntryT must be 24 bytes");

inline void pwrite_all(int fd, const void* buf, size_t bytes, uint64_t offset) {
    const char* p = static_cast<const char*>(buf);
    size_t rem = bytes;
    uint64_t cur_off = offset;
    while (rem > 0) {
        const ssize_t w = ::pwrite(fd, p, std::min<size_t>(rem, 1ULL << 30), static_cast<off_t>(cur_off));
        if (w < 0) {
            if (errno == EINTR) continue;
            throw std::runtime_error(std::string("Spill sketch pwrite failed: ") + std::strerror(errno));
        }
        p += w;
        rem -= static_cast<size_t>(w);
        cur_off += static_cast<uint64_t>(w);
    }
}

inline void pread_all(int fd, void* buf, size_t bytes, uint64_t offset) {
    char* p = static_cast<char*>(buf);
    size_t rem = bytes;
    uint64_t cur_off = offset;
    while (rem > 0) {
        const ssize_t r = ::pread(fd, p, std::min<size_t>(rem, 1ULL << 30), static_cast<off_t>(cur_off));
        if (r < 0) {
            if (errno == EINTR) continue;
            throw std::runtime_error(std::string("Spill sketch pread failed: ") + std::strerror(errno));
        }
        if (r == 0) {
            throw std::runtime_error("Unexpected EOF during spill sketch pread");
        }
        p += r;
        rem -= static_cast<size_t>(r);
        cur_off += static_cast<uint64_t>(r);
    }
}

// Sample up to 4,096 evenly strided sequences to measure true dataset Renyi collision entropy
// H2 = -log2(sum_c p_c^2) under `prof.alphabet_lut` in <2 ms (dataset-agnostic self-calibration!).
template <typename IdT = LocalSeqId>
double sample_renyi_collision_entropy(const SeqProvider& provider,
                                      const std::vector<IdT>* active_ids,
                                      const SimilarityProfile& prof) {
    const uint64_t n = active_ids ? active_ids->size() : provider.num_sequences();
    if (n == 0 || prof.alphabet_size <= 1) return 3.68;

    const size_t sample_cnt = static_cast<size_t>(std::min<uint64_t>(n, 4096));
    std::vector<IdT> sids(sample_cnt);
    for (size_t k = 0; k < sample_cnt; ++k) {
        const uint64_t idx = (static_cast<uint64_t>(k) * n) / static_cast<uint64_t>(sample_cnt);
        sids[k] = active_ids ? (*active_ids)[static_cast<size_t>(idx)] : static_cast<IdT>(idx);
    }

    ScratchArena arena(4ULL * 1024 * 1024);
    size_t total_chars = 0;
    for (IdT id : sids) total_chars += provider.length(id);
    arena.ensure_capacity(total_chars + sample_cnt * sizeof(char*) + 65536);
    std::vector<std::string_view> views(sample_cnt);
    std::vector<aastore::SequenceId> id_scratch;
    provider.fetch_into_arena(sids.data(), sample_cnt, arena, views.data(), id_scratch, /*input_sorted=*/true);

    uint64_t counts[32] = {};
    uint64_t total_valid = 0;
    for (std::string_view sv : views) {
        for (char ch : sv) {
            const uint8_t c = prof.alphabet_lut[static_cast<unsigned char>(ch)];
            if (c < prof.alphabet_size && c < 32) {
                ++counts[c];
                ++total_valid;
            }
        }
    }
    if (total_valid == 0) return 3.68;

    double sum_sq = 0.0;
    const double inv = 1.0 / static_cast<double>(total_valid);
    for (uint8_t c = 0; c < prof.alphabet_size; ++c) {
        const double p = static_cast<double>(counts[c]) * inv;
        sum_sq += p * p;
    }
    return (sum_sq > 0.0) ? -std::log2(sum_sq) : 3.68;
}

// Sliding Length-Band Dual-Alphabet Complementary Seed Representative Consolidation:
// Eliminates stepping-stone dependency on sparse/twilight datasets and rescues isolated [0.50, 0.70)
// homologs missed by exact 15-class LSH, combining an exact 15-class spaced-6-mer (`11010111`) with a
// 12-class BLOSUM62 biochemical spaced-7-mer (`1101011011`, capturing all simultaneous {I,L,V,M}, {S,T},
// {N,Q}, {D,E}, {F,Y}, {K,R} substitutions in O(1)), 64-partition L2-resident parallel index build,
// AVX-512 multi-diagonal screening, and tile-batched Multi-GPU / 64-core Gotoh SW verification!
template <typename IdT>
void consolidate_surviving_reps_sliding_window(const SeqProvider& provider,
                                               const SimilarityProfile& prof,
                                               const std::vector<IdT>* active_ids,
                                               std::vector<IdT>& inout_active_rep,
                                               const CentroidSubtreeMeta* subtree_meta,
                                               const IdT* subtree_sorted_ids,
                                               size_t subtree_sorted_cnt,
                                               IBatchAligner* gpu_aligner,
                                               LshBatchExecutor* executor,
                                               size_t threads,
                                               bool verbose,
                                               CascadeStore<IdT>* cascade = nullptr) {
    if (prof.similarity >= 0.80f || prof.cov_mode == CoverageMode::TargetShort) return;
    if (prof.alphabet_size > 16) return;
    constexpr IdT kInvId = invalid_seq_id<IdT>();
    if constexpr (sizeof(IdT) == 8) {
        gpu_aligner = nullptr;
    }

    const auto t0 = std::chrono::steady_clock::now();
    const int nthreads = static_cast<int>(std::max<size_t>(1, threads));
    const bool is_set_cover = (prof.cluster_mode == ClusterMode::SetCover &&
                               prof.cov_mode == CoverageMode::Bidirectional);
    const bool is_cc_mode = (prof.cluster_mode == ClusterMode::ConnectedComponent);
    const bool deep_twilight = (prof.similarity < 0.65f);
    const bool ultra_twilight = (prof.similarity < 0.48f);

#ifdef YCLUST_HAS_CUDA
    if (gpu_aligner != nullptr) {
        static_cast<CudaBatchAligner*>(gpu_aligner)->set_criteria(
            prof.similarity, prof.coverage, prof.cov_mode);
        static_cast<CudaBatchAligner*>(gpu_aligner)->set_host_helper_threads(0);
        static_cast<CudaBatchAligner*>(gpu_aligner)->set_fail_span_mode(
            (prof.similarity < 0.80f && prof.band_width < 96) ? 2u : 0u);
    }
#endif

    // 1. Collect unique surviving representative IDs
    std::vector<IdT> reps;
    if (cascade) {
        // Assignments are flat at entry. Each surviving representative
        // occurs exactly once as a self link, in original ordinal order.
        scan_assignments(inout_active_rep, cascade, [&](size_t base, const IdT* labels, size_t count) {
            for (size_t k = 0; k < count; ++k)
                if (labels[k] == base + k) reps.push_back(labels[k]);
        });
    } else {
        reps = inout_active_rep;
        ips2ra::parallel::sort(
            reps.begin(), reps.end(), [](IdT x) noexcept { return x; }, nthreads);
        reps.erase(std::unique(reps.begin(), reps.end()), reps.end());
    }
    const size_t num_reps = reps.size();
    if (num_reps <= 1) return;
    if (num_reps > std::numeric_limits<uint32_t>::max())
        throw std::overflow_error("Representative consolidation requires 32-bit representative slots");

    // Sort strictly by descending sequence length (tie-broken by ascending IdT, 64-bit clean)
    {
        struct RepSortItem {
            uint64_t key;
            IdT id;
            uint32_t len;
        };
        std::vector<RepSortItem> ritems(num_reps);
        #pragma omp parallel for schedule(static) num_threads(nthreads)
        for (size_t i = 0; i < num_reps; ++i) {
            const IdT id = reps[i];
            const uint32_t l = provider.length(id);
            uint64_t sk = 0;
            if constexpr (sizeof(IdT) == 4) {
                sk = (static_cast<uint64_t>(UINT32_MAX - l) << 32) | static_cast<uint64_t>(id);
            } else {
                const uint64_t inv_l16 = static_cast<uint64_t>(0xFFFFu - std::min<uint32_t>(l, 0xFFFFu));
                sk = (inv_l16 << 48) | (static_cast<uint64_t>(id) & 0x0000FFFFFFFFFFFFULL);
            }
            ritems[i] = RepSortItem{sk, id, l};
        }
        ips2ra::parallel::sort(
            ritems.begin(), ritems.end(), [](const RepSortItem& x) noexcept { return x.key; }, nthreads);
        if constexpr (sizeof(IdT) == 8) {
            size_t i = 0;
            while (i < num_reps) {
                if (ritems[i].len < 0xFFFFu && (static_cast<uint64_t>(ritems[i].id) >> 48) == 0ULL) {
                    ++i;
                    continue;
                }
                const uint64_t top16 = ritems[i].key >> 48;
                size_t j = i + 1;
                while (j < num_reps && (ritems[j].key >> 48) == top16) ++j;
                if (j - i > 1) {
                    std::sort(ritems.begin() + static_cast<ptrdiff_t>(i),
                              ritems.begin() + static_cast<ptrdiff_t>(j),
                              [](const RepSortItem& a, const RepSortItem& b) noexcept {
                                  return (a.len != b.len) ? (a.len > b.len) : (a.id < b.id);
                              });
                }
                i = j;
            }
        }
        #pragma omp parallel for schedule(static) num_threads(nthreads)
        for (size_t i = 0; i < num_reps; ++i) {
            reps[i] = ritems[i].id;
        }
    }
    std::vector<uint32_t> slot_len(num_reps);
    #pragma omp parallel for schedule(static) num_threads(nthreads)
    for (size_t i = 0; i < num_reps; ++i) {
        slot_len[i] = provider.length(reps[i]);
    }

    auto get_sub_meta = [&](IdT id) noexcept -> CentroidSubtreeMeta {
        if (subtree_meta == nullptr) return CentroidSubtreeMeta{};
        if (subtree_sorted_ids == nullptr) return subtree_meta[static_cast<size_t>(id)];
        const IdT* end_p = subtree_sorted_ids + subtree_sorted_cnt;
        const IdT* it = std::lower_bound(subtree_sorted_ids, end_p, id);
        if (it != end_p && *it == id) return subtree_meta[static_cast<size_t>(it - subtree_sorted_ids)];
        return CentroidSubtreeMeta{};
    };

    // Compute exact subtree weight & [min_len, max_len] for each surviving representative slot
    const bool dense_slot_map = !cascade && (provider.num_sequences() <= 100000000ULL);
    std::vector<uint32_t> id_to_slot;
    std::unordered_map<IdT, uint32_t> sparse_id_to_slot;
    if (dense_slot_map) {
        id_to_slot.assign(static_cast<size_t>(provider.num_sequences()), UINT32_MAX);
        #pragma omp parallel for schedule(static) num_threads(nthreads)
        for (size_t s = 0; s < num_reps; ++s) {
            id_to_slot[static_cast<size_t>(reps[s])] = static_cast<uint32_t>(s);
        }
    } else {
        sparse_id_to_slot.reserve(num_reps * 2 + 16);
        for (size_t s = 0; s < num_reps; ++s) {
            sparse_id_to_slot.emplace(reps[s], static_cast<uint32_t>(s));
        }
    }
    std::vector<uint32_t> slot_weight(num_reps, 0);
    std::vector<uint32_t> slot_min_len(num_reps, UINT32_MAX);
    std::vector<uint32_t> slot_max_len(num_reps, 0);
    scan_assignments(inout_active_rep, cascade, [&](size_t base, const IdT* labels, size_t count) {
        for (size_t k = 0; k < count; ++k) {
            const size_t idx = base + k;
            const IdT r = labels[k];
            uint32_t rs = UINT32_MAX;
            if (dense_slot_map) {
                rs = id_to_slot[static_cast<size_t>(r)];
            } else {
                const auto it = sparse_id_to_slot.find(r);
                if (it != sparse_id_to_slot.end()) rs = it->second;
            }
            if (rs == UINT32_MAX) continue;
            const IdT m = active_ids ? (*active_ids)[idx] : static_cast<IdT>(idx);
            const uint32_t ml = provider.length(m);
            uint32_t w = 1u;
            uint32_t lo = ml;
            uint32_t hi = ml;
            if (subtree_meta != nullptr) {
                const auto sm = get_sub_meta(m);
                if (sm.weight > 0) {
                    w = sm.weight;
                    lo = std::min<uint32_t>(lo, sm.min_len);
                    hi = std::max<uint32_t>(hi, sm.max_len);
                }
            }
            slot_weight[rs] += w;
            if (lo < slot_min_len[rs]) slot_min_len[rs] = lo;
            if (hi > slot_max_len[rs]) slot_max_len[rs] = hi;
        }
    });
    std::vector<uint32_t>().swap(id_to_slot);
    sparse_id_to_slot.clear();

    auto slot_subtree_fits = [&](uint32_t min_l, uint32_t max_l, uint32_t target_len, bool allow_mostly) noexcept -> bool {
        if (pass_length_gate(min_l, target_len, prof.coverage, prof.cov_mode) &&
            pass_length_gate(max_l, target_len, prof.coverage, prof.cov_mode)) {
            return true;
        }
        if (!allow_mostly || subtree_meta != nullptr || prof.cov_mode != CoverageMode::Bidirectional || prof.coverage <= 0.0f) {
            return false;
        }
        const uint32_t r_lo = static_cast<uint32_t>(std::ceil(static_cast<float>(target_len) * prof.coverage));
        const uint32_t r_hi = static_cast<uint32_t>(static_cast<float>(target_len) / prof.coverage);
        const uint32_t ov_lo = std::max(min_l, r_lo);
        const uint32_t ov_hi = std::min(max_l, r_hi);
        if (ov_hi < ov_lo) return false;
        const uint64_t span = static_cast<uint64_t>(max_l - min_l) + 1ULL;
        const uint64_t ov   = static_cast<uint64_t>(ov_hi - ov_lo) + 1ULL;
        return (ov * 20ULL >= span * 17ULL);  // >= 85% span overlap; outliers cleanly re-homed by `slide_two_hop`!
    };

    // Dual complementary 24-bit tables (`head_a`: 15-class spaced-6-mer `11010111` span 8;
    // `head_b`: 12-class biochemical spaced-7-mer `1101011011` span 10 with 16-bit exact fingerprint -> 2 x 64 MiB):
    constexpr size_t kTableSize = 1ULL << 24;
    constexpr size_t kMaxPoolNodes = 64ULL << 20;   // 64M nodes (~768 MiB transient cap, keeps peak RSS tight!)
    constexpr size_t kNumParts = 64;                // 64 disjoint 1 MiB L2-resident hash table slices (`key >> 18`)
    struct SlideNode {
        uint32_t rep_slot;
        uint16_t pos16;
        uint16_t fp16;
        uint32_t next;
    };

    std::vector<uint32_t> head_a(kTableSize, UINT32_MAX);
    std::vector<uint32_t> head_b(deep_twilight ? kTableSize : 0, UINT32_MAX);
    std::vector<SlideNode> pool;
    pool.reserve(std::min<size_t>(kMaxPoolNodes, num_reps * (deep_twilight ? 112 : 64) + 4096));

    const uint8_t* lut = prof.alphabet_lut;
    // 12-class BLOSUM62 biochemical equivalence LUT for `head_b`:
    // 0:A, 1:C, 2:{D,E}, 3:{F,Y}, 4:G, 5:H, 6:{I,L,V,M}, 7:{K,R}, 8:{N,Q}, 9:P, 10:{S,T}, 11:W
    uint8_t lut12[256];
    std::fill(std::begin(lut12), std::end(lut12), kInvalidResidue);
    {
        auto set12 = [&](char ch, uint8_t cls) noexcept {
            const auto u = static_cast<unsigned char>(ch);
            lut12[u] = cls;
            lut12[u + ('a' - 'A')] = cls;
        };
        set12('A', 0);
        set12('C', 1);
        set12('D', 2); set12('E', 2);
        set12('F', 3); set12('Y', 3);
        set12('G', 4);
        set12('H', 5);
        set12('I', 6); set12('L', 6); set12('V', 6); set12('M', 6);
        set12('K', 7); set12('R', 7);
        set12('N', 8); set12('Q', 8);
        set12('P', 9);
        set12('S', 10); set12('T', 10);
        set12('W', 11);
    }

    // Template A: 15-class (or 12-class when `s < 0.48f`) `11010111` over span 8 (24 bits direct)
    auto extract_spaced6_a = [](uint64_t w) noexcept -> uint32_t {
        return static_cast<uint32_t>(
            (w & 0xFFFu) |
            (((w >> 16) & 0xFu) << 12) |
            (((w >> 24) & 0xFFu) << 16));
    };
    auto window_distinct_ge4_8 = [ultra_twilight](uint64_t w) noexcept -> bool {
        uint32_t m = 0;
        int ilvm = 0;
        for (int s = 0; s < 8; ++s) {
            const uint32_t nib = static_cast<uint32_t>((w >> (s * 4)) & 0xFu);
            m |= (1u << nib);
            if (nib == 6u) ++ilvm;
        }
        if (ultra_twilight) {
            return (__builtin_popcount(m) >= 3) && (ilvm <= 5);
        }
        return __builtin_popcount(m) >= 4;
    };
    auto spaced6_sample_bits = [](uint32_t key) noexcept -> uint32_t {
        return static_cast<uint32_t>((static_cast<uint64_t>(key) * 0x9E3779B97F4A7C15ULL) >> 61);
    };
    auto get_sample_mask_a = [&](size_t len) noexcept -> uint32_t {
        if (deep_twilight) {
            return (len > 512) ? 3u : ((len > 220) ? 1u : 0u);
        }
        return (len > 400) ? 7u : ((len > 160) ? 3u : 1u);
    };

    // Template B:
    // - For `0.48f <= s < 0.65f`: 12-class `1101011011` over span 10 (7 residues = 28 bits -> 24-bit bucket + 16-bit fp)
    // - For `s < 0.48f`: complementary 12-class spaced-6-mer `110101011` over span 9 (6 residues = 24 bits direct, fp16 = 0)
    auto extract_spaced7_b = [](uint64_t w12) noexcept -> uint32_t {
        return static_cast<uint32_t>(
            (w12 & 0xFFu) |
            (((w12 >> 12) & 0xFFu) << 8) |
            (((w12 >> 24) & 0xFu) << 16) |
            (((w12 >> 32) & 0xFFu) << 20));
    };
    auto valid_spaced7_b = [](uint32_t raw28) noexcept -> bool {
        uint32_t m = 0;
        int ilvm = 0;
        for (int s = 0; s < 7; ++s) {
            const uint32_t nib = (raw28 >> (s * 4)) & 0xFu;
            m |= (1u << nib);
            if (nib == 6u) ++ilvm;
        }
        return (__builtin_popcount(m) >= 4) && (ilvm <= 4);
    };
    auto extract_spaced6_b = [](uint64_t w12) noexcept -> uint32_t {
        return static_cast<uint32_t>(
            (w12 & 0xFFu) |
            (((w12 >> 12) & 0xFu) << 8) |
            (((w12 >> 20) & 0xFu) << 12) |
            (((w12 >> 28) & 0xFFu) << 16));
    };
    auto valid_spaced6_b = [](uint32_t raw24) noexcept -> bool {
        uint32_t m = 0;
        int ilvm = 0;
        for (int s = 0; s < 6; ++s) {
            const uint32_t nib = (raw24 >> (s * 4)) & 0xFu;
            m |= (1u << nib);
            if (nib == 6u) ++ilvm;
        }
        return (__builtin_popcount(m) >= 3) && (ilvm <= 4);
    };
    auto get_sample_mask_b = [](size_t len) noexcept -> uint32_t {
        return (len > 512) ? 3u : ((len > 220) ? 1u : 0u);
    };

    std::vector<IdT> rep_target(num_reps);
    for (size_t i = 0; i < num_reps; ++i) rep_target[i] = reps[i];

    // Reusable per-block 64-partition staging buffers for lock-free deterministic L2-resident parallel indexing:
    struct RawSlideSeed {
        uint32_t slot;
        uint32_t tagged_key;  // bit 24: table_id (0=head_a, 1=head_b), bits 0..23: bucket index
        uint16_t pos16;
        uint16_t fp16;
    };
    std::vector<std::array<std::vector<RawSlideSeed>, kNumParts>> blk_seed_bins(static_cast<size_t>(nthreads));
    std::array<size_t, kNumParts> part_counts{};
    std::array<uint32_t, kNumParts> part_write_base{};

    auto insert_slot_range_parallel = [&](size_t s_begin, size_t s_end,
                                          const std::vector<std::string_view>& views,
                                          bool only_unmerged) {
        for (size_t chunk_beg = s_begin; chunk_beg < s_end; chunk_beg += 16384) {
            const size_t chunk_end = std::min<size_t>(s_end, chunk_beg + 16384);
            const size_t chunk_n = chunk_end - chunk_beg;
            const size_t num_blks = std::min<size_t>(
                static_cast<size_t>(nthreads), std::max<size_t>(1, (chunk_n + 63) / 64));

            #pragma omp parallel for schedule(static, 1) num_threads(static_cast<int>(num_blks))
            for (size_t bi = 0; bi < num_blks; ++bi) {
                auto& bins = blk_seed_bins[bi];
                for (size_t pt = 0; pt < kNumParts; ++pt) bins[pt].clear();

                const size_t k_lo = (chunk_n * bi) / num_blks;
                const size_t k_hi = (chunk_n * (bi + 1)) / num_blks;
                for (size_t k = k_lo; k < k_hi; ++k) {
                    const uint32_t slot = static_cast<uint32_t>(chunk_beg + k);
                    if (only_unmerged && rep_target[slot] != reps[slot]) continue;
                    const std::string_view seq = views[slot];
                    if (seq.size() < 8) continue;

                    const uint32_t mask_a = get_sample_mask_a(seq.size());
                    const uint32_t mask_b = get_sample_mask_b(seq.size());
                    uint64_t rw = 0;
                    uint32_t run = 0;
                    uint64_t rw12 = 0;
                    uint32_t run12 = 0;

                    for (size_t p = 0; p < seq.size(); ++p) {
                        const unsigned char uc = static_cast<unsigned char>(seq[p]);
                        const uint8_t ca = lut[uc];
                        if (ca == kInvalidResidue) {
                            run = 0;
                            rw = 0;
                        } else {
                            rw = ((rw << 4) | ca) & 0xFFFFFFFFULL;
                            if (++run >= 8 && window_distinct_ge4_8(rw)) {
                                const uint32_t key_a = extract_spaced6_a(rw);
                                if ((spaced6_sample_bits(key_a) & mask_a) == 0) {
                                    const uint16_t sp = static_cast<uint16_t>(std::min<size_t>(65534, p + 1 - 8));
                                    bins[(key_a >> 18) & 63u].push_back(RawSlideSeed{slot, key_a, sp, 0});
                                }
                            }
                        }

                        if (deep_twilight) {
                            const uint8_t cb = lut12[uc];
                            if (cb == kInvalidResidue) {
                                run12 = 0;
                                rw12 = 0;
                            } else {
                                rw12 = ((rw12 << 4) | cb) & 0xFFFFFFFFFFULL;
                                ++run12;
                                if (ultra_twilight) {
                                    if (run12 >= 9) {
                                        const uint32_t key_b = extract_spaced6_b(rw12);
                                        if (valid_spaced6_b(key_b) &&
                                            (spaced6_sample_bits(key_b) & mask_b) == 0) {
                                            const uint16_t sp = static_cast<uint16_t>(std::min<size_t>(65534, p + 1 - 9));
                                            bins[(key_b >> 18) & 63u].push_back(
                                                RawSlideSeed{slot, (1u << 24) | key_b, sp, 0});
                                        }
                                    }
                                } else if (run12 >= 10) {
                                    const uint32_t raw28 = extract_spaced7_b(rw12);
                                    if (valid_spaced7_b(raw28)) {
                                        const uint64_t h64 = static_cast<uint64_t>(raw28) * 0x9E3779B97F4A7C15ULL;
                                        const uint32_t sbits_b = static_cast<uint32_t>((h64 >> 37) & 7u);
                                        if ((sbits_b & mask_b) == 0) {
                                            const uint32_t key_b = static_cast<uint32_t>(h64 >> 40);
                                            const uint16_t fp16 = static_cast<uint16_t>(raw28 & 0xFFFFu);
                                            const uint16_t sp = static_cast<uint16_t>(std::min<size_t>(65534, p + 1 - 10));
                                            bins[(key_b >> 18) & 63u].push_back(
                                                RawSlideSeed{slot, (1u << 24) | key_b, sp, fp16});
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
            }

            size_t total_new = 0;
            const size_t base_pool = pool.size();
            for (size_t pt = 0; pt < kNumParts; ++pt) {
                size_t cnt = 0;
                for (size_t bi = 0; bi < num_blks; ++bi) cnt += blk_seed_bins[bi][pt].size();
                part_counts[pt] = cnt;
                part_write_base[pt] = static_cast<uint32_t>(base_pool + total_new);
                total_new += cnt;
            }
            if (total_new == 0) continue;
            pool.resize(base_pool + total_new);

            const int part_threads = std::min<int>(nthreads, static_cast<int>(kNumParts));
            #pragma omp parallel for schedule(static, 1) num_threads(part_threads)
            for (size_t pt = 0; pt < kNumParts; ++pt) {
                if (part_counts[pt] == 0) continue;
                uint32_t wp = part_write_base[pt];
                for (size_t bi = 0; bi < num_blks; ++bi) {
                    for (const RawSlideSeed& sd : blk_seed_bins[bi][pt]) {
                        const bool is_b = (sd.tagged_key >> 24) != 0;
                        const uint32_t key = sd.tagged_key & 0xFFFFFFu;
                        uint32_t& cur_h = is_b ? head_b[key] : head_a[key];
                        if (cur_h == UINT32_MAX || pool[cur_h].rep_slot != sd.slot || pool[cur_h].fp16 != sd.fp16) {
                            pool[wp] = SlideNode{sd.slot, sd.pos16, sd.fp16, cur_h};
                            cur_h = wp++;
                        }
                    }
                }
            }
        }
    };

    // L2-cache-resident 8192-slot 2-diagonal non-cancelling accumulator per thread (160 KiB):
    constexpr size_t kSlideAccCap = 8192;
    constexpr size_t kSlideAccMask = kSlideAccCap - 1;
    struct SlideCand {
        uint32_t slot;
        uint16_t hits;
        uint8_t votes;
        int16_t diag;
        uint16_t end_p;
    };
    struct SlideWork {
        struct AccSlot {
            uint32_t rep_slot = 0;
            uint32_t gen = 0;
            int16_t diag1 = 0;
            int16_t diag2 = 0;
            uint16_t last_qp1 = 0;
            uint16_t hits = 0;
            uint8_t votes1 = 0;
            uint8_t votes2 = 0;
            uint16_t last_qp2 = 0;
        };
        ScratchArena arena{2ULL * 1024 * 1024};
        std::vector<AccSlot> acc;
        uint32_t cur_gen = 1;
        std::vector<uint32_t> touched_idx;
        std::vector<SlideCand> cands;

        void init_for(size_t /*n*/) {
            acc.assign(kSlideAccCap, AccSlot{});
            cur_gen = 1;
            touched_idx.reserve(512);
            cands.reserve(128);
        }

        void begin_query() {
            touched_idx.clear();
            if (++cur_gen == 0) {
                for (auto& s : acc) s.gen = 0;
                cur_gen = 1;
            }
        }
    };

    const int32_t colinear_tol = std::max<int32_t>(16, prof.band_width);

    // Sliding tile cache of decoded representative views in `[min_valid_slot .. b_end)`:
    constexpr size_t kTileSize = 16384;
    constexpr size_t kMaxCandsPerQuery = 8;
    const size_t num_tiles = (num_reps + kTileSize - 1) / kTileSize;
    std::vector<std::unique_ptr<ScratchArena>> tile_arenas(num_tiles);
    std::vector<std::string_view> rep_views(num_reps);
    size_t released_tiles_up_to = 0;

    auto verify_pair_fast = [&](std::string_view seq_q,
                                std::string_view seq_t,
                                int32_t diag_hint,
                                uint16_t seed_hits,
                                ScratchArena& arena) -> bool {
        const size_t cp = arena.checkpoint();
        const int32_t diag = (diag_hint == align::kUnknownDiagHint)
                                 ? align::estimate_best_diagonal(seq_q, seq_t, arena, lut)
                                 : diag_hint;
        const auto de = align::evaluate_anchor_diagonal(seq_q, seq_t, diag, prof);
        if (de.decision == align::DiagDecision::AcceptUngapped) {
            arena.rewind(cp);
            return true;
        }
        if (de.decision != align::DiagDecision::Reject || seed_hits >= 4) {
            if (prof.fast_mode) {
                const auto fs = align::evaluate_fast_single_shift_splice(seq_q, seq_t, diag, prof, arena);
                arena.rewind(cp);
                return fs.passed;
            }
            const auto sw = align::banded_smith_waterman(
                seq_q, seq_t, diag, prof.band_width,
                prof.similarity, prof.coverage, prof.cov_mode, arena);
            arena.rewind(cp);
            return sw.passed;
        }
        arena.rewind(cp);
        return false;
    };

    struct PendingSlideCand {
        uint32_t cand_slot = UINT32_MAX;
        int32_t diag = 0;
    };

    // 12-ns single-window pre-screen for 1-hit twilight candidates: checks full-overlap ungapped matches
    // (`3 ns`) plus a 64-aa local window around the seed across 17 contiguous shifts `[-8..+8]` (`12 ns`),
    // pruning >97% of random 1-hit collisions without scanning 73 shifts across the entire target!
    auto quick_one_hit_prefilter = [&](std::string_view vq,
                                       std::string_view vt,
                                       int32_t diag,
                                       uint16_t seed_end_p) noexcept -> bool {
        const int32_t qlen = static_cast<int32_t>(vq.size());
        const int32_t tlen = static_cast<int32_t>(vt.size());
        if (qlen <= 0 || tlen <= 0) return false;

        const uint32_t min_req_cols = static_cast<uint32_t>(
            static_cast<float>(std::max(qlen, tlen)) * prof.coverage);
        const int32_t q_start = (diag >= 0) ? diag : 0;
        const int32_t t_start = (diag >= 0) ? 0 : -diag;
        if (q_start < qlen && t_start < tlen) {
            const int32_t ov = std::min(qlen - q_start, tlen - t_start);
            if (ov > 0) {
                if (ultra_twilight) {
                    const uint32_t ug12 = align::count_equiv_matches_simd(
                        vq.data() + q_start, vt.data() + t_start, static_cast<size_t>(ov), lut);
                    if (ug12 * 3u >= min_req_cols) return true;
                } else {
                    const uint32_t ug = align::count_exact_matches_simd(
                        vq.data() + q_start, vt.data() + t_start, static_cast<size_t>(ov));
                    if (ug * 4u >= min_req_cols) return true;
                }
            }
        }

        const int32_t wlen = std::min<int32_t>(64, qlen);
        const int32_t q0 = std::clamp<int32_t>(static_cast<int32_t>(seed_end_p) - 36, 0, qlen - wlen);
        const int32_t h1 = wlen / 2;
        const int32_t h2 = wlen - h1;
        uint32_t best_lo = 0;
        uint32_t best_hi = 0;
        for (int32_t sh = -8; sh <= 8; ++sh) {
            const int32_t tp0 = q0 - (diag + sh);
            if (tp0 >= 0 && tp0 + h1 <= tlen) {
                const uint32_t c1 = ultra_twilight
                                        ? align::count_equiv_matches_simd(
                                              vq.data() + q0, vt.data() + tp0, static_cast<size_t>(h1), lut)
                                        : align::count_exact_matches_simd(
                                              vq.data() + q0, vt.data() + tp0, static_cast<size_t>(h1));
                if (c1 > best_lo) best_lo = c1;
            }
            const int32_t tp1 = tp0 + h1;
            if (tp1 >= 0 && tp1 + h2 <= tlen) {
                const uint32_t c2 = ultra_twilight
                                        ? align::count_equiv_matches_simd(
                                              vq.data() + q0 + h1, vt.data() + tp1, static_cast<size_t>(h2), lut)
                                        : align::count_exact_matches_simd(
                                              vq.data() + q0 + h1, vt.data() + tp1, static_cast<size_t>(h2));
                if (c2 > best_hi) best_hi = c2;
            }
        }
        const uint32_t req_local = ultra_twilight
                                       ? std::max<uint32_t>(
                                             11u, static_cast<uint32_t>(static_cast<float>(wlen) * 0.27f))
                                       : std::max<uint32_t>(
                                             7u, static_cast<uint32_t>(static_cast<float>(wlen) * prof.similarity * 0.45f));
        return (best_lo + best_hi) >= req_local;
    };

    auto probe_posting_chain = [&](const std::vector<uint32_t>& htab,
                                   uint32_t key,
                                   uint16_t fp16,
                                   int32_t qp,
                                   uint16_t end_p16,
                                   uint32_t q_slot,
                                   uint32_t len_q,
                                   uint32_t min_valid_slot,
                                   uint32_t tile_start_slot,
                                   int max_steps,
                                   SlideWork& sws) noexcept {
        uint32_t nid = htab[key];
        int steps = 0;
        while (nid != UINT32_MAX && steps < max_steps) {
            const SlideNode& nd = pool[nid];
            if (nd.rep_slot < min_valid_slot) break;
            if (nd.rep_slot < q_slot && nd.fp16 == fp16) {
                const uint32_t rs = nd.rep_slot;
                if (rs >= tile_start_slot || rep_target[rs] == reps[rs]) {
                    const uint32_t len_r = slot_len[rs];
                    if (pass_length_gate(len_q, len_r, prof.coverage, prof.cov_mode)) {
                        const uint16_t w = deep_twilight
                                               ? ((len_r > 512) ? 4u : ((len_r > 220) ? 2u : 1u))
                                               : ((len_r > 400) ? 4u : ((len_r > 160) ? 2u : 1u));
                        const int32_t d = qp - static_cast<int32_t>(nd.pos16);
                        const int16_t d16 = static_cast<int16_t>(std::clamp(d, -32767, 32767));

                        size_t h = ((static_cast<uint64_t>(rs) * 11400714819323198485ULL) >> 51) & kSlideAccMask;
                        size_t probes = 0;
                        while (probes < 8) {
                            auto& sl = sws.acc[h];
                            if (sl.gen != sws.cur_gen) {
                                sl.rep_slot = rs;
                                sl.gen = sws.cur_gen;
                                sl.diag1 = d16;
                                sl.diag2 = 0;
                                sl.last_qp1 = end_p16;
                                sl.last_qp2 = 0;
                                sl.hits = w;
                                sl.votes1 = 1;
                                sl.votes2 = 0;
                                sws.touched_idx.push_back(static_cast<uint32_t>(h));
                                break;
                            }
                            if (sl.rep_slot == rs) {
                                if (std::abs(d - static_cast<int32_t>(sl.diag1)) <= colinear_tol) {
                                    if (end_p16 >= static_cast<uint32_t>(sl.last_qp1) + 2u) {
                                        if (sl.votes1 < 255) ++sl.votes1;
                                        sl.hits = static_cast<uint16_t>(
                                            std::min<uint32_t>(65535u, static_cast<uint32_t>(sl.hits) + w));
                                        sl.last_qp1 = end_p16;
                                    }
                                } else if (sl.votes2 == 0) {
                                    sl.diag2 = d16;
                                    sl.last_qp2 = end_p16;
                                    sl.votes2 = 1;
                                } else if (std::abs(d - static_cast<int32_t>(sl.diag2)) <= colinear_tol) {
                                    if (end_p16 >= static_cast<uint32_t>(sl.last_qp2) + 2u) {
                                        if (sl.votes2 < 255) ++sl.votes2;
                                        sl.hits = static_cast<uint16_t>(
                                            std::min<uint32_t>(65535u, static_cast<uint32_t>(sl.hits) + w));
                                        sl.last_qp2 = end_p16;
                                        if (sl.votes2 > sl.votes1) {
                                            std::swap(sl.diag1, sl.diag2);
                                            std::swap(sl.votes1, sl.votes2);
                                            std::swap(sl.last_qp1, sl.last_qp2);
                                        }
                                    }
                                } else if (sl.votes2 == 1) {
                                    sl.diag2 = d16;
                                    sl.last_qp2 = end_p16;
                                }
                                break;
                            }
                            h = (h + 1) & kSlideAccMask;
                            ++probes;
                        }
                    }
                }
            }
            nid = nd.next;
            ++steps;
        }
    };

    auto collect_query_candidates = [&](uint32_t q_slot,
                                        std::string_view seq_q,
                                        uint32_t min_valid_slot,
                                        uint32_t tile_start_slot,
                                        SlideWork& sws,
                                        PendingSlideCand* out_pending,
                                        uint8_t& out_cnt) -> uint32_t {
        out_cnt = 0;
        if (seq_q.size() < 8 || min_valid_slot >= q_slot) return UINT32_MAX;
        sws.begin_query();

        const uint32_t len_q = static_cast<uint32_t>(seq_q.size());
        const uint32_t mask_a = get_sample_mask_a(len_q);
        const uint32_t mask_b = get_sample_mask_b(len_q);
        const int max_steps = deep_twilight ? 24 : 16;
        uint64_t rw = 0;
        uint32_t run = 0;
        uint64_t rw12 = 0;
        uint32_t run12 = 0;

        for (size_t p = 0; p < seq_q.size(); ++p) {
            const unsigned char uc = static_cast<unsigned char>(seq_q[p]);
            const uint16_t end_p16 = static_cast<uint16_t>(std::min<size_t>(65534, p + 1));
            const uint8_t ca = lut[uc];
            if (ca == kInvalidResidue) {
                run = 0;
                rw = 0;
            } else {
                rw = ((rw << 4) | ca) & 0xFFFFFFFFULL;
                if (++run >= 8 && window_distinct_ge4_8(rw)) {
                    const uint32_t key_a = extract_spaced6_a(rw);
                    if ((spaced6_sample_bits(key_a) & mask_a) == 0) {
                        const int32_t qp_a = static_cast<int32_t>(p + 1 - 8);
                        probe_posting_chain(head_a, key_a, 0, qp_a, end_p16, q_slot, len_q,
                                            min_valid_slot, tile_start_slot, max_steps, sws);
                    }
                }
            }

            if (deep_twilight) {
                const uint8_t cb = lut12[uc];
                if (cb == kInvalidResidue) {
                    run12 = 0;
                    rw12 = 0;
                } else {
                    rw12 = ((rw12 << 4) | cb) & 0xFFFFFFFFFFULL;
                    ++run12;
                    if (ultra_twilight) {
                        if (run12 >= 9) {
                            const uint32_t key_b = extract_spaced6_b(rw12);
                            if (valid_spaced6_b(key_b) &&
                                (spaced6_sample_bits(key_b) & mask_b) == 0) {
                                const int32_t qp_b = static_cast<int32_t>(p + 1 - 9);
                                probe_posting_chain(head_b, key_b, 0, qp_b, end_p16, q_slot, len_q,
                                                    min_valid_slot, tile_start_slot, max_steps, sws);
                            }
                        }
                    } else if (run12 >= 10) {
                        const uint32_t raw28 = extract_spaced7_b(rw12);
                        if (valid_spaced7_b(raw28)) {
                            const uint64_t h64 = static_cast<uint64_t>(raw28) * 0x9E3779B97F4A7C15ULL;
                            const uint32_t sbits_b = static_cast<uint32_t>((h64 >> 37) & 7u);
                            if ((sbits_b & mask_b) == 0) {
                                const uint32_t key_b = static_cast<uint32_t>(h64 >> 40);
                                const uint16_t fp16 = static_cast<uint16_t>(raw28 & 0xFFFFu);
                                const int32_t qp_b = static_cast<int32_t>(p + 1 - 10);
                                probe_posting_chain(head_b, key_b, fp16, qp_b, end_p16, q_slot, len_q,
                                                    min_valid_slot, tile_start_slot, max_steps, sws);
                            }
                        }
                    }
                }
            }
        }

        auto passes_setcover_gate = [&](uint32_t cand_slot) noexcept -> bool {
            if (!is_set_cover) return true;
            const uint32_t len_hit = static_cast<uint32_t>(rep_views[cand_slot].size());
            const bool mostly_q = (slot_weight[q_slot] * 2u <= slot_weight[cand_slot]);
            const bool can_absorb_q =
                (slot_weight[q_slot] <= std::max<uint32_t>(4u, slot_weight[cand_slot] * 2u)) &&
                slot_subtree_fits(slot_min_len[q_slot], slot_max_len[q_slot], len_hit, mostly_q);
            const bool mostly_hit = (slot_weight[cand_slot] * 2u <= slot_weight[q_slot]);
            const bool q_can_absorb_hit =
                (slot_weight[q_slot] > slot_weight[cand_slot]) &&
                slot_subtree_fits(slot_min_len[cand_slot], slot_max_len[cand_slot], len_q, mostly_hit);
            return can_absorb_q || q_can_absorb_hit;
        };

        // Pass 1: Evaluate multi-seed candidates (`votes1 >= 2` or short high-weight hits) first
        sws.cands.clear();
        for (uint32_t ti : sws.touched_idx) {
            const auto& sl = sws.acc[ti];
            if (sl.votes1 >= 2 || (len_q <= 180 && sl.hits >= 2)) {
                sws.cands.push_back(SlideCand{sl.rep_slot, sl.hits, sl.votes1, sl.diag1, sl.last_qp1});
            }
        }
        if (!sws.cands.empty()) {
            std::sort(sws.cands.begin(), sws.cands.end(), [&](const SlideCand& a, const SlideCand& b) {
                if (is_set_cover) {
                    const bool ha = (slot_weight[a.slot] >= 2);
                    const bool hb = (slot_weight[b.slot] >= 2);
                    if (ha != hb && a.hits >= 2 && b.hits >= 2) return ha;
                }
                if (a.votes != b.votes) return a.votes > b.votes;
                if (a.hits != b.hits) return a.hits > b.hits;
                return a.slot < b.slot;
            });

            for (size_t ci = 0; ci < sws.cands.size() && out_cnt < kMaxCandsPerQuery; ++ci) {
                const auto& cd = sws.cands[ci];
                if (!passes_setcover_gate(cd.slot)) continue;
                int32_t diag = static_cast<int32_t>(cd.diag);
                if (cd.votes < 4 && !quick_one_hit_prefilter(seq_q, rep_views[cd.slot], diag, cd.end_p)) {
                    continue;
                }
                auto de = align::evaluate_anchor_diagonal(seq_q, rep_views[cd.slot], diag, prof);
                if (de.decision == align::DiagDecision::AcceptUngapped) {
                    out_cnt = 0;
                    return cd.slot;
                }
                if (de.decision == align::DiagDecision::Reject && cd.votes >= 6) {
                    const size_t cp = sws.arena.checkpoint();
                    diag = align::estimate_best_diagonal(seq_q, rep_views[cd.slot], sws.arena, lut);
                    sws.arena.rewind(cp);
                    de = align::evaluate_anchor_diagonal(seq_q, rep_views[cd.slot], diag, prof);
                    if (de.decision == align::DiagDecision::AcceptUngapped) {
                        out_cnt = 0;
                        return cd.slot;
                    }
                }
                if (de.decision != align::DiagDecision::Reject) {
                    out_pending[out_cnt++] = PendingSlideCand{cd.slot, diag};
                }
            }
        }

        // Pass 2: 1-hit twilight homolog rescue whenever Pass 1 found < 2 promising alignments!
        if ((deep_twilight && out_cnt < 2 && len_q <= 600) ||
            (!deep_twilight && out_cnt == 0 && prof.similarity < 0.65f && len_q <= 150)) {
            sws.cands.clear();
            for (uint32_t ti : sws.touched_idx) {
                const auto& sl = sws.acc[ti];
                if (sl.votes1 == 1 && !(len_q <= 180 && sl.hits >= 2)) {
                    if (!passes_setcover_gate(sl.rep_slot)) continue;
                    if (quick_one_hit_prefilter(seq_q, rep_views[sl.rep_slot], sl.diag1, sl.last_qp1)) {
                        sws.cands.push_back(SlideCand{sl.rep_slot, sl.hits, 1, sl.diag1, sl.last_qp1});
                    }
                }
            }
            if (!sws.cands.empty()) {
                std::sort(sws.cands.begin(), sws.cands.end(), [&](const SlideCand& a, const SlideCand& b) {
                    if (is_set_cover) {
                        const bool ha = (slot_weight[a.slot] >= 2);
                        const bool hb = (slot_weight[b.slot] >= 2);
                        if (ha != hb) return ha;
                    }
                    return a.slot > b.slot;  // Closest length (`len_r -> len_q`) first!
                });
                const size_t max_p2 = std::min<size_t>(sws.cands.size(), 16);
                for (size_t ci = 0; ci < max_p2 && out_cnt < kMaxCandsPerQuery; ++ci) {
                    const auto& cd = sws.cands[ci];
                    const int32_t diag = static_cast<int32_t>(cd.diag);
                    const auto de = align::evaluate_anchor_diagonal(seq_q, rep_views[cd.slot], diag, prof);
                    if (de.decision == align::DiagDecision::AcceptUngapped) {
                        out_cnt = 0;
                        return cd.slot;
                    }
                    if (de.decision != align::DiagDecision::Reject) {
                        out_pending[out_cnt++] = PendingSlideCand{cd.slot, diag};
                    }
                }
            }
        }
        return UINT32_MAX;
    };

    // Pre-allocate thread workspaces ONCE (zero heap allocations across tiles!)
    std::vector<SlideWork> thread_sws(static_cast<size_t>(nthreads));
    #pragma omp parallel num_threads(nthreads)
    {
        thread_sws[static_cast<size_t>(omp_get_thread_num())].init_for(num_reps);
    }

    uint32_t min_valid_slot = 0;
    uint64_t merged_reps = 0;
    size_t next_pool_cap = kMaxPoolNodes;
    std::vector<uint32_t> target_slot(num_reps);
    for (size_t i = 0; i < num_reps; ++i) target_slot[i] = static_cast<uint32_t>(i);
    std::vector<uint32_t> absorbed_into(num_reps, 0);
    std::vector<aastore::SequenceId> tile_id_scratch;
    std::vector<uint32_t> proposed_hit(kTileSize, UINT32_MAX);
    std::vector<PendingSlideCand> tile_pending(kTileSize * kMaxCandsPerQuery);
    std::vector<uint8_t> tile_pending_cnt(kTileSize, 0);
    std::vector<uint32_t> tile_task_off(kTileSize + 1, 0);
    std::vector<AlignPairTaskT<IdT>> tile_tasks;
    std::vector<AlignPairResult> tile_results;
    ScratchArena chain_arena(2ULL * 1024 * 1024);

    for (size_t t_idx = 0; t_idx < num_tiles; ++t_idx) {
        const size_t b_start = t_idx * kTileSize;
        const size_t b_end = std::min<size_t>(num_reps, b_start + kTileSize);
        const size_t tile_n = b_end - b_start;

        // Advance sliding length window left boundary `min_valid_slot` and free expired tile arenas
        const uint32_t longest_in_tile = slot_len[b_start];
        while (min_valid_slot < b_start &&
               !pass_length_gate(longest_in_tile, slot_len[min_valid_slot],
                                 prof.coverage, prof.cov_mode)) {
            ++min_valid_slot;
        }
        const size_t first_needed_tile = min_valid_slot / kTileSize;
        while (released_tiles_up_to < first_needed_tile) {
            tile_arenas[released_tiles_up_to].reset();
            ++released_tiles_up_to;
        }

        // Bounded-memory pool recycle with hysteresis (`+32M` headroom) so consecutive tiles NEVER thrash!
        if (pool.size() >= next_pool_cap) {
            std::fill(head_a.begin(), head_a.end(), UINT32_MAX);
            if (!head_b.empty()) std::fill(head_b.begin(), head_b.end(), UINT32_MAX);
            pool.clear();
            insert_slot_range_parallel(min_valid_slot, b_start, rep_views, /*only_unmerged=*/true);
            next_pool_cap = std::max<size_t>(kMaxPoolNodes, pool.size() + (32ULL << 20));
        }

        // 1. Batch-decode all representatives in current tile `[b_start .. b_end)` once into `tile_arenas[t_idx]`
        size_t tile_bytes = 0;
        for (size_t k = 0; k < tile_n; ++k) tile_bytes += slot_len[b_start + k];
        tile_arenas[t_idx] = std::make_unique<ScratchArena>(tile_bytes + tile_n * sizeof(char*) + 65536);
        provider.fetch_into_arena(
            reps.data() + b_start, tile_n, *tile_arenas[t_idx], rep_views.data() + b_start,
            tile_id_scratch, false, static_cast<size_t>(nthreads));

        // 2. Parallel 64-partition L2-resident index build for current tile `[b_start .. b_end)`
        insert_slot_range_parallel(b_start, b_end, rep_views, /*only_unmerged=*/false);

        // 3A. Parallel dual-alphabet seed probe + AVX-512 multi-diagonal screen across `[b_start .. b_end)`
        #pragma omp parallel num_threads(nthreads)
        {
            SlideWork& th_sws = thread_sws[static_cast<size_t>(omp_get_thread_num())];
            #pragma omp for schedule(dynamic, 16)
            for (size_t k = 0; k < tile_n; ++k) {
                const uint32_t q_slot = static_cast<uint32_t>(b_start + k);
                proposed_hit[k] = collect_query_candidates(
                    q_slot, rep_views[q_slot], min_valid_slot, static_cast<uint32_t>(b_start),
                    th_sws, &tile_pending[k * kMaxCandsPerQuery], tile_pending_cnt[k]);
            }
        }

        // 3B. Tile-batched Multi-GPU (`CudaBatchAligner`) or 64-core priority-short-circuit CPU Gotoh SW!
        tile_task_off[0] = 0;
        for (size_t k = 0; k < tile_n; ++k) {
            tile_task_off[k + 1] = tile_task_off[k] + tile_pending_cnt[k];
        }
        const uint32_t total_tile_dp = tile_task_off[tile_n];
        if (total_tile_dp > 0) {
            if (!prof.fast_mode && total_tile_dp >= 128) {
                tile_tasks.resize(total_tile_dp);
                tile_results.resize(total_tile_dp);
                std::vector<std::pair<uint32_t, uint32_t>> tile_view_slots;
                const bool use_views = !gpu_aligner && !executor;
                if (use_views) tile_view_slots.resize(total_tile_dp);

                #pragma omp parallel for schedule(static) num_threads(nthreads)
                for (size_t k = 0; k < tile_n; ++k) {
                    const uint8_t cnt = tile_pending_cnt[k];
                    if (cnt == 0) continue;
                    const IdT qid = reps[b_start + k];
                    const uint32_t q_slot = static_cast<uint32_t>(b_start + k);
                    const uint32_t off = tile_task_off[k];
                    const PendingSlideCand* pc = &tile_pending[k * kMaxCandsPerQuery];
                    for (uint8_t ci = 0; ci < cnt; ++ci) {
                        tile_tasks[off + ci] = AlignPairTaskT<IdT>{
                            qid, reps[pc[ci].cand_slot],
                            static_cast<int16_t>(std::clamp(pc[ci].diag, -32767, 32767)),
                            prof.band_width};
                        if (use_views) {
                            tile_view_slots[off + ci] = {q_slot, pc[ci].cand_slot};
                        }
                    }
                }
                // Each tile is a snapshot. Return results in candidate priority
                // order before resolving any chains or advancing the window.
                if (executor && !gpu_aligner) {
                    const FailSpanMode fmode =
                        (prof.similarity < 0.80f && prof.band_width < 96) ? FailSpanMode::SlideRetry : FailSpanMode::None;
                    executor->evaluate(tile_tasks.data(), tile_results.data(), total_tile_dp,
                                       prof.similarity, prof.coverage, prof.cov_mode, fmode, BatchStage::Slide);
                } else if constexpr (sizeof(IdT) == 4) {
                    if (gpu_aligner != nullptr) {
                        gpu_aligner->align_batch(tile_tasks.data(), tile_results.data(), total_tile_dp);
                    } else {
                        const FailSpanMode fmode =
                            (prof.similarity < 0.80f && prof.band_width < 96) ? FailSpanMode::SlideRetry : FailSpanMode::None;
                        align::align_banded_batch_views_simd(
                            tile_tasks.data(), tile_results.data(), total_tile_dp,
                            [&](size_t ti) noexcept {
                                return std::pair<std::string_view, std::string_view>{
                                    rep_views[tile_view_slots[ti].first], rep_views[tile_view_slots[ti].second]};
                            },
                            prof.similarity, prof.coverage, prof.cov_mode, fmode, nthreads);
                    }
                } else {
                    const FailSpanMode fmode =
                        (prof.similarity < 0.80f && prof.band_width < 96) ? FailSpanMode::SlideRetry : FailSpanMode::None;
                    align::align_banded_batch_views_simd(
                        tile_tasks.data(), tile_results.data(), total_tile_dp,
                        [&](size_t ti) noexcept {
                            return std::pair<std::string_view, std::string_view>{
                                rep_views[tile_view_slots[ti].first], rep_views[tile_view_slots[ti].second]};
                        },
                        prof.similarity, prof.coverage, prof.cov_mode, fmode, nthreads);
                }

                // Resolve highest-priority passing candidate (with GPU/CPU wide-band parity for un-escalated >32-aa indels!)
                struct SlideWideRetry {
                    uint32_t k;
                    uint8_t ci;
                    uint32_t cand_slot;
                };
                std::vector<SlideWideRetry> wide_retries;
                std::vector<AlignPairTaskT<IdT>> wide_tasks;

                for (size_t k = 0; k < tile_n; ++k) {
                    const uint8_t cnt = tile_pending_cnt[k];
                    if (cnt == 0 || proposed_hit[k] != UINT32_MAX) continue;
                    const uint32_t off = tile_task_off[k];
                    const PendingSlideCand* pc = &tile_pending[k * kMaxCandsPerQuery];
                    const std::string_view vq = rep_views[b_start + k];
                    const IdT qid = reps[b_start + k];
                    for (uint8_t ci = 0; ci < cnt; ++ci) {
                        const auto& gr = tile_results[off + ci];
                        if (gr.passed) {
                            proposed_hit[k] = pc[ci].cand_slot;
                            break;
                        }
                        if (!gr.escalated && prof.similarity < 0.80f && prof.band_width < 96) {
                            const std::string_view vt = rep_views[pc[ci].cand_slot];
                            const uint32_t req_q = static_cast<uint32_t>(
                                static_cast<float>(vq.size()) * prof.coverage - 1e-3f);
                            const uint32_t req_t = static_cast<uint32_t>(
                                static_cast<float>(vt.size()) * prof.coverage - 1e-3f);
                            const bool span_clipped =
                                (gr.q_aligned_span < req_q || gr.t_aligned_span < req_t) &&
                                (static_cast<uint32_t>(gr.q_aligned_span) * 3u >= req_q);
                            if (span_clipped && gr.identity >= prof.similarity * 0.94f) {
                                const uint16_t bw_wide = static_cast<uint16_t>(std::min<size_t>(
                                    192, std::max<size_t>(96, std::max(vq.size(), vt.size()) / 4)));
                                wide_retries.push_back(SlideWideRetry{
                                    static_cast<uint32_t>(k), ci, pc[ci].cand_slot});
                                wide_tasks.push_back(AlignPairTaskT<IdT>{
                                    qid, reps[pc[ci].cand_slot],
                                    static_cast<int16_t>(std::clamp(pc[ci].diag, -32767, 32767)),
                                    bw_wide});
                            }
                        }
                    }
                }

                if (!wide_tasks.empty()) {
                    std::vector<AlignPairResult> wide_results(wide_tasks.size());
                    if (executor && !gpu_aligner) {
                        executor->evaluate(wide_tasks.data(), wide_results.data(), wide_tasks.size(),
                                           prof.similarity, prof.coverage, prof.cov_mode, FailSpanMode::None,
                                           BatchStage::Slide);
                    } else if constexpr (sizeof(IdT) == 4) {
                        if (gpu_aligner != nullptr && wide_tasks.size() >= 64) {
                            gpu_aligner->align_batch(wide_tasks.data(), wide_results.data(), wide_tasks.size());
                        } else {
                            align::align_banded_batch_views_simd(
                                wide_tasks.data(), wide_results.data(), wide_tasks.size(),
                                [&](size_t wi) noexcept {
                                    const auto& wr = wide_retries[wi];
                                    return std::pair<std::string_view, std::string_view>{
                                        rep_views[b_start + wr.k], rep_views[wr.cand_slot]};
                                },
                                prof.similarity, prof.coverage, prof.cov_mode, FailSpanMode::None, nthreads);
                        }
                    } else {
                        align::align_banded_batch_views_simd(
                            wide_tasks.data(), wide_results.data(), wide_tasks.size(),
                            [&](size_t wi) noexcept {
                                const auto& wr = wide_retries[wi];
                                return std::pair<std::string_view, std::string_view>{
                                    rep_views[b_start + wr.k], rep_views[wr.cand_slot]};
                            },
                            prof.similarity, prof.coverage, prof.cov_mode, FailSpanMode::None, nthreads);
                    }
                    // `wide_retries` is strictly ordered by `(k, ci)` ascending, and only contains `ci` before any
                    // narrow-band hit on `k`, so the first passing `wi` for each `k` strictly outranks `proposed_hit[k]`!
                    uint32_t resolved_k = UINT32_MAX;
                    for (size_t wi = 0; wi < wide_retries.size(); ++wi) {
                        const auto& wr = wide_retries[wi];
                        if (wr.k == resolved_k) continue;
                        if (wide_results[wi].passed) {
                            proposed_hit[wr.k] = wr.cand_slot;
                            resolved_k = wr.k;
                        }
                    }
                }
            } else {
                #pragma omp parallel num_threads(nthreads)
                {
                    SlideWork& th_sws = thread_sws[static_cast<size_t>(omp_get_thread_num())];
                    #pragma omp for schedule(dynamic, 16)
                    for (size_t k = 0; k < tile_n; ++k) {
                        const uint8_t cnt = tile_pending_cnt[k];
                        if (cnt == 0 || proposed_hit[k] != UINT32_MAX) continue;
                        const std::string_view vq = rep_views[b_start + k];
                        const PendingSlideCand* pc = &tile_pending[k * kMaxCandsPerQuery];
                        for (uint8_t ci = 0; ci < cnt; ++ci) {
                            const std::string_view vt = rep_views[pc[ci].cand_slot];
                            const size_t cp = th_sws.arena.checkpoint();
                            if (prof.fast_mode) {
                                const auto fs = align::evaluate_fast_single_shift_splice(
                                    vq, vt, pc[ci].diag, prof, th_sws.arena);
                                th_sws.arena.rewind(cp);
                                if (fs.passed) {
                                    proposed_hit[k] = pc[ci].cand_slot;
                                    break;
                                }
                                continue;
                            }
                            const auto sw = align::banded_smith_waterman(
                                vq, vt, pc[ci].diag, prof.band_width,
                                prof.similarity, prof.coverage, prof.cov_mode, th_sws.arena);
                            th_sws.arena.rewind(cp);
                            if (sw.passed) {
                                proposed_hit[k] = pc[ci].cand_slot;
                                break;
                            }
                            if (!sw.escalated && prof.similarity < 0.80f && prof.band_width < 96) {
                                const uint32_t req_q = static_cast<uint32_t>(
                                    static_cast<float>(vq.size()) * prof.coverage - 1e-3f);
                                const uint32_t req_t = static_cast<uint32_t>(
                                    static_cast<float>(vt.size()) * prof.coverage - 1e-3f);
                                const bool span_clipped =
                                    (sw.q_aligned_span < req_q || sw.t_aligned_span < req_t) &&
                                    (static_cast<uint32_t>(sw.q_aligned_span) * 3u >= req_q);
                                if (span_clipped && sw.identity >= prof.similarity * 0.94f) {
                                    const size_t cpw = th_sws.arena.checkpoint();
                                    const uint16_t bw_wide = static_cast<uint16_t>(std::min<size_t>(
                                        192, std::max<size_t>(96, std::max(vq.size(), vt.size()) / 4)));
                                    const auto sw_w = align::banded_smith_waterman(
                                        vq, vt, pc[ci].diag, bw_wide,
                                        prof.similarity, prof.coverage, prof.cov_mode, th_sws.arena);
                                    th_sws.arena.rewind(cpw);
                                    if (sw_w.passed) {
                                        proposed_hit[k] = pc[ci].cand_slot;
                                        break;
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }

        // 4. Deterministic greedy chain resolution within tile (Set-Cover-aware, zero dropped homologs!)
        for (size_t k = 0; k < tile_n; ++k) {
            const uint32_t hit_slot = proposed_hit[k];
            if (hit_slot == UINT32_MAX) continue;
            const uint32_t q_slot = static_cast<uint32_t>(b_start + k);
            if (rep_target[q_slot] != reps[q_slot]) continue;

            const uint32_t len_q = slot_len[q_slot];
            uint32_t cur_hit = hit_slot;
            while (target_slot[cur_hit] != cur_hit) cur_hit = target_slot[cur_hit];
            if (cur_hit == q_slot) continue;

            if (is_cc_mode) {
                // Single-linkage connected component: `(q_slot, hit_slot)` already passed exact SW,
                // and `cur_hit <= hit_slot < q_slot` guarantees `reps[cur_hit]` is strictly longer
                // (or equal length with smaller SeqId) than `reps[q_slot]`.
                rep_target[q_slot] = reps[cur_hit];
                target_slot[q_slot] = cur_hit;
                ++absorbed_into[cur_hit];
                slot_weight[cur_hit] += slot_weight[q_slot];
                slot_min_len[cur_hit] = std::min(slot_min_len[cur_hit], slot_min_len[q_slot]);
                slot_max_len[cur_hit] = std::max(slot_max_len[cur_hit], slot_max_len[q_slot]);
                ++merged_reps;
                continue;
            }

            if (cur_hit == hit_slot && rep_target[hit_slot] == reps[hit_slot]) {
                const uint32_t len_hit = slot_len[hit_slot];
                if (is_set_cover) {
                    const bool mostly_hit = (slot_weight[hit_slot] * 2u <= slot_weight[q_slot]);
                    // Prefer folding lighter cluster into heavier Set-Cover hub when subtree lengths fit!
                    if (slot_weight[q_slot] > slot_weight[hit_slot] &&
                        slot_subtree_fits(slot_min_len[hit_slot], slot_max_len[hit_slot], len_q, mostly_hit)) {
                        rep_target[hit_slot] = reps[q_slot];
                        target_slot[hit_slot] = q_slot;
                        ++absorbed_into[q_slot];
                        slot_weight[q_slot] += slot_weight[hit_slot];
                        slot_min_len[q_slot] = std::min(slot_min_len[q_slot], slot_min_len[hit_slot]);
                        slot_max_len[q_slot] = std::max(slot_max_len[q_slot], slot_max_len[hit_slot]);
                        ++merged_reps;
                        continue;
                    }
                    const bool mostly_q = (slot_weight[q_slot] * 2u <= slot_weight[hit_slot]);
                    if (slot_weight[q_slot] > std::max<uint32_t>(4u, slot_weight[hit_slot] * 2u) ||
                        !slot_subtree_fits(slot_min_len[q_slot], slot_max_len[q_slot], len_hit, mostly_q)) {
                        continue;
                    }
                }
                rep_target[q_slot] = reps[hit_slot];
                target_slot[q_slot] = hit_slot;
                ++absorbed_into[hit_slot];
                slot_weight[hit_slot] += slot_weight[q_slot];
                slot_min_len[hit_slot] = std::min(slot_min_len[hit_slot], slot_min_len[q_slot]);
                slot_max_len[hit_slot] = std::max(slot_max_len[hit_slot], slot_max_len[q_slot]);
                ++merged_reps;
            } else {
                const uint32_t root_slot = cur_hit;
                const IdT root_rep = reps[root_slot];
                const uint32_t len_root = provider.length(root_rep);
                const bool mostly_q = (slot_weight[q_slot] * 2u <= slot_weight[root_slot]);
                if (root_slot >= min_valid_slot && root_slot < b_end &&
                    rep_target[root_slot] == root_rep &&
                    (!is_set_cover ||
                     (slot_weight[q_slot] <= std::max<uint32_t>(4u, slot_weight[root_slot] * 2u) &&
                      slot_subtree_fits(slot_min_len[q_slot], slot_max_len[q_slot], len_root, mostly_q))) &&
                    pass_length_gate(len_q, len_root, prof.coverage, prof.cov_mode) &&
                    verify_pair_fast(rep_views[q_slot], rep_views[root_slot],
                                     align::kUnknownDiagHint, 4, chain_arena)) {
                    rep_target[q_slot] = root_rep;
                    target_slot[q_slot] = root_slot;
                    ++absorbed_into[root_slot];
                    slot_weight[root_slot] += slot_weight[q_slot];
                    slot_min_len[root_slot] = std::min(slot_min_len[root_slot], slot_min_len[q_slot]);
                    slot_max_len[root_slot] = std::max(slot_max_len[root_slot], slot_max_len[q_slot]);
                    ++merged_reps;
                }
            }
        }
    }

    // Release remaining tile arenas before member boundary check
    tile_arenas.clear();

    if (merged_reps > 0) {
        const bool dense_remap = !cascade && (provider.num_sequences() <= 100000000ULL);
        std::vector<IdT> remap;
        std::vector<uint8_t> rep_was_chained;
        std::unordered_map<IdT, std::pair<IdT, uint8_t>> sparse_remap;
        if (dense_remap) {
            remap.assign(static_cast<size_t>(provider.num_sequences()), kInvId);
            rep_was_chained.assign(static_cast<size_t>(provider.num_sequences()), 0);
            #pragma omp parallel for schedule(static) num_threads(nthreads)
            for (size_t i = 0; i < num_reps; ++i) {
                uint32_t cur = target_slot[i];
                const uint32_t first_hop = cur;
                while (target_slot[cur] != cur) {
                    cur = target_slot[cur];
                }
                remap[static_cast<size_t>(reps[i])] = reps[cur];
                if (cur != first_hop) {
                    rep_was_chained[static_cast<size_t>(reps[i])] = 1;
                }
            }
        } else {
            sparse_remap.reserve(merged_reps * 2 + 16);
            for (size_t i = 0; i < num_reps; ++i) {
                uint32_t cur = target_slot[i];
                const uint32_t first_hop = cur;
                while (target_slot[cur] != cur) {
                    cur = target_slot[cur];
                }
                if (reps[cur] != reps[i]) {
                    sparse_remap.emplace(reps[i], std::pair<IdT, uint8_t>{reps[cur], (cur != first_hop) ? uint8_t{1} : uint8_t{0}});
                }
            }
        }

        // Apply remap while collecting any pre-existing non-rep members (`m -> old_rep -> new_rep`)
        // or multi-hop consolidated reps for boundary verification!
        std::vector<std::pair<IdT, size_t>> slide_two_hop;
        const auto remapped = [&](IdT old_rep) -> std::pair<IdT, uint8_t> {
            if (dense_remap) return {remap[old_rep], rep_was_chained[old_rep]};
            const auto it = sparse_remap.find(old_rep);
            if (it != sparse_remap.end()) return it->second;
            return {kInvId, 0};
        };
        AssignmentChanges<IdT> changes(inout_active_rep, cascade);
        scan_assignments(inout_active_rep, cascade, [&](size_t base, const IdT* labels, size_t count) {
            #pragma omp parallel num_threads(nthreads)
            {
                std::vector<std::pair<IdT, size_t>> local_th;
                #pragma omp for schedule(static)
                for (size_t k = 0; k < count; ++k) {
                    const size_t idx = base + k;
                    const IdT old_rep = labels[k];
                    const auto [new_rep, chained] = remapped(old_rep);
                    if (new_rep != kInvId && new_rep != old_rep) {
                        changes.set(static_cast<IdT>(idx), new_rep);
                        if (!is_cc_mode) {
                            const IdT real_m = active_ids ? (*active_ids)[idx] : static_cast<IdT>(idx);
                            if (real_m != old_rep || chained) {
                                local_th.emplace_back(old_rep, idx);
                            }
                        }
                    }
                }
                if (!local_th.empty()) {
                    #pragma omp critical
                    {
                        slide_two_hop.insert(slide_two_hop.end(), local_th.begin(), local_th.end());
                    }
                }
            }
            changes.flush();
        });

        if (!slide_two_hop.empty()) {
            // This snapshot already contains the final chain target for
            // each changed root. Worker threads never issue store reads.
            const auto target = [&](IdT old_rep, size_t idx) {
                return cascade ? remapped(old_rep).first : inout_active_rep[idx];
            };
            std::vector<std::pair<IdT, size_t>> drifted;
            std::vector<std::pair<IdT, size_t>> cpu_check;
            cpu_check.reserve(slide_two_hop.size());

            // Pre-filter length-incompatible pairs & batch-screen on Multi-GPU when available!
            for (const auto& pr : slide_two_hop) {
                const IdT old_rep = pr.first;
                const size_t sub_idx = pr.second;
                const IdT real_m = active_ids ? (*active_ids)[sub_idx] : static_cast<IdT>(sub_idx);
                const IdT new_rep = target(old_rep, sub_idx);
                if (!pass_length_gate(provider.length(real_m), provider.length(new_rep), prof.coverage, prof.cov_mode)) {
                    drifted.emplace_back(old_rep, sub_idx);
                } else {
                    cpu_check.push_back(pr);
                }
            }

            bool gpu_checked = false;
            if (!prof.fast_mode && cpu_check.size() >= 256) {
                gpu_checked = true;
                std::vector<AlignPairTaskT<IdT>> th_tasks(cpu_check.size());
                std::vector<AlignPairResult> th_res(cpu_check.size());
                #pragma omp parallel for schedule(static) num_threads(nthreads)
                for (size_t k = 0; k < cpu_check.size(); ++k) {
                    const size_t sub_idx = cpu_check[k].second;
                    const IdT real_m = active_ids ? (*active_ids)[sub_idx] : static_cast<IdT>(sub_idx);
                    const IdT new_rep = target(cpu_check[k].first, sub_idx);
                    const int32_t lm = static_cast<int32_t>(provider.length(real_m));
                    const int32_t lnr = static_cast<int32_t>(provider.length(new_rep));
                    const int16_t d_hint = static_cast<int16_t>(std::clamp((lm - lnr) / 2, -32767, 32767));
                    th_tasks[k] = AlignPairTaskT<IdT>{real_m, new_rep, d_hint, 64};
                }
                if (executor && !gpu_aligner) {
                    executor->evaluate(th_tasks.data(), th_res.data(), cpu_check.size(),
                                       prof.similarity, prof.coverage, prof.cov_mode, FailSpanMode::None,
                                       BatchStage::Slide);
                } else if constexpr (sizeof(IdT) == 4) {
                    if (gpu_aligner != nullptr) {
#ifdef YCLUST_HAS_CUDA
                        static_cast<CudaBatchAligner*>(gpu_aligner)->set_fail_span_mode(0u);
#endif
                        gpu_aligner->align_batch(th_tasks.data(), th_res.data(), cpu_check.size());
#ifdef YCLUST_HAS_CUDA
                        static_cast<CudaBatchAligner*>(gpu_aligner)->set_fail_span_mode(
                            (prof.similarity < 0.80f && prof.band_width < 96) ? 2u : 0u);
#endif
                    } else {
                        align::align_banded_batch_provider_simd(
                            provider, th_tasks.data(), th_res.data(), cpu_check.size(),
                            prof.similarity, prof.coverage, prof.cov_mode, FailSpanMode::None, nthreads);
                    }
                } else {
                    align::align_banded_batch_provider_simd(
                        provider, th_tasks.data(), th_res.data(), cpu_check.size(),
                        prof.similarity, prof.coverage, prof.cov_mode, FailSpanMode::None, nthreads);
                }
                std::vector<std::pair<IdT, size_t>> rem;
                rem.reserve(cpu_check.size() / 4 + 64);
                for (size_t k = 0; k < cpu_check.size(); ++k) {
                    if (!th_res[k].passed) rem.push_back(cpu_check[k]);
                }
                cpu_check.swap(rem);
            }

            if (!cpu_check.empty()) {
                #pragma omp parallel num_threads(nthreads)
                {
                    ScratchArena arena(2ULL * 1024 * 1024);
                    std::vector<aastore::SequenceId> id_sc;
                    std::vector<std::pair<IdT, size_t>> local_drifted;

                    #pragma omp for schedule(dynamic, 32)
                    for (size_t k = 0; k < cpu_check.size(); ++k) {
                        const IdT old_rep = cpu_check[k].first;
                        const size_t sub_idx = cpu_check[k].second;
                        const IdT real_m = active_ids ? (*active_ids)[sub_idx] : static_cast<IdT>(sub_idx);
                        const IdT new_rep = target(old_rep, sub_idx);
                        const uint32_t lm = provider.length(real_m);
                        const uint32_t lnr = provider.length(new_rep);
                        arena.reset();
                        arena.ensure_capacity(lm + lnr + 262144);
                        IdT pair_ids[2] = {real_m, new_rep};
                        std::string_view pviews[2];
                        provider.fetch_into_arena(pair_ids, 2, arena, pviews, id_sc, false);
                        bool ok = verify_pair_fast(pviews[0], pviews[1], align::kUnknownDiagHint, 4, arena);
                        if (!ok && !gpu_checked && !prof.fast_mode) {
                            const size_t cp = arena.checkpoint();
                            const int32_t wide_diag = std::clamp(
                                (static_cast<int32_t>(lm) - static_cast<int32_t>(lnr)) / 2, -32767, 32767);
                            const auto sw_wide = align::banded_smith_waterman(
                                pviews[0], pviews[1], wide_diag, 64,
                                prof.similarity, prof.coverage, prof.cov_mode, arena);
                            arena.rewind(cp);
                            ok = sw_wide.passed;
                        }
                        if (!ok) {
                            local_drifted.emplace_back(old_rep, sub_idx);
                        }
                    }
                    if (!local_drifted.empty()) {
                        #pragma omp critical
                        {
                            drifted.insert(drifted.end(), local_drifted.begin(), local_drifted.end());
                        }
                    }
                }
            }

            if (!drifted.empty()) {
                std::sort(drifted.begin(), drifted.end(), [&](const auto& a, const auto& b) {
                    if (a.first != b.first) return a.first < b.first;
                    const IdT ma = active_ids ? (*active_ids)[a.second] : static_cast<IdT>(a.second);
                    const IdT mb = active_ids ? (*active_ids)[b.second] : static_cast<IdT>(b.second);
                    const uint32_t la = provider.length(ma);
                    const uint32_t lb = provider.length(mb);
                    return (la != lb) ? (la > lb) : (ma < mb);
                });
                size_t s = 0;
                while (s < drifted.size()) {
                    size_t e = s + 1;
                    while (e < drifted.size() && drifted[e].first == drifted[s].first) ++e;
                    const IdT sub_rep = active_ids ? (*active_ids)[drifted[s].second]
                                                   : static_cast<IdT>(drifted[s].second);
                    for (size_t k = s; k < e; ++k) {
                        changes.set(static_cast<IdT>(drifted[k].second), sub_rep);
                        if (cascade && (k + 1) % CascadeStore<IdT>::window == 0) changes.flush();
                    }
                    s = e;
                }
                changes.flush();
            }
        }
    }

    if (verbose) {
        const double sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        std::cerr << "  [SlideConsolidate] Consolidated " << merged_reps
                  << " isolated borderline representatives across " << num_reps
                  << " candidates in " << std::fixed << std::setprecision(3) << sec << " s\n";
    }
    (void)active_ids;
}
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
                out_runs.push_back(RangeSpan::checked(start, len));
            }
            start = i;
            cur_key = k;
        }
    }
    if (n - start >= 2) {
        out_runs.push_back(RangeSpan::checked(start, n - start));
    }
}

inline void sort_range_spans_desc_deterministic(std::vector<RangeSpan>& spans,
                                                size_t backing_elem_count,
                                                int nthreads) {
    if (spans.size() < 2) return;
    auto span_less = [](const RangeSpan& a, const RangeSpan& b) noexcept {
        return (a.length != b.length) ? (a.length > b.length) : (a.offset < b.offset);
    };
    if (spans.size() >= 4096 && nthreads > 1) {
        ips2ra::parallel::sort(
            spans.begin(),
            spans.end(),
            [](const RangeSpan& r) noexcept {
                return (static_cast<uint64_t>(UINT32_MAX - r.length) << 32) |
                       (r.offset & 0xFFFFFFFFULL);
            },
            nthreads);
        if (backing_elem_count > static_cast<size_t>(UINT32_MAX)) {
            size_t s = 0;
            while (s < spans.size()) {
                const uint64_t k0 = (static_cast<uint64_t>(UINT32_MAX - spans[s].length) << 32) |
                                    (spans[s].offset & 0xFFFFFFFFULL);
                size_t e = s + 1;
                while (e < spans.size() &&
                       (((static_cast<uint64_t>(UINT32_MAX - spans[e].length) << 32) |
                         (spans[e].offset & 0xFFFFFFFFULL)) == k0)) {
                    ++e;
                }
                if (e - s > 1) {
                    std::sort(spans.begin() + static_cast<ptrdiff_t>(s),
                              spans.begin() + static_cast<ptrdiff_t>(e),
                              span_less);
                }
                s = e;
            }
        }
    } else {
        std::sort(spans.begin(), spans.end(), span_less);
    }
}

// Column accessor abstracting in-memory SketchMatrix, on-demand 8-lane Block-Streaming, and on-disk SketchStoreIO.
class ISketchSource {
public:
    virtual ~ISketchSource() = default;
    virtual uint32_t num_hashes() const noexcept = 0;
    virtual bool is_block_streamed() const noexcept { return false; }
    virtual const KHFSketcher* raw_sketcher() const noexcept { return nullptr; }
    virtual const std::string& progress_label() const noexcept {
        static const std::string kEmpty;
        return kEmpty;
    }
    virtual double* sketch_sec_accum() const noexcept { return nullptr; }
    virtual void release_buffers() const noexcept {}
    virtual void load_column(uint32_t col_idx, PackedSketch* dst, uint64_t n, size_t threads) const = 0;
};

class MemorySketchSource final : public ISketchSource {
public:
    explicit MemorySketchSource(SketchMatrix& mat) : mat_(mat) {}
    uint32_t num_hashes() const noexcept override { return mat_.header.num_hashes; }
    void release_buffers() const noexcept override {
        mat_ = SketchMatrix{};
    }
    void load_column(uint32_t col_idx, PackedSketch* dst, uint64_t n, size_t threads) const override {
        const PackedSketch* src = mat_.columns[col_idx].data();
        #pragma omp parallel for schedule(static) num_threads(std::max<int>(1, static_cast<int>(threads)))
        for (uint64_t i = 0; i < n; ++i) {
            dst[i] = src[i];
        }
    }

private:
    SketchMatrix& mat_;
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

// On-demand 8-lane AVX-512 Block-Streaming Sketch source (`64 B/seq` peak vs `256..384 B/seq`):
// Computes 8 columns (`1` ZMM block covering all 8 complementary spaced seeds) only when LSH enters
// `block_idx = col_idx / 8`, so columns beyond `EarlyStop` consume ZERO compute and ZERO RAM!
template <typename IdT = LocalSeqId>
class StreamingBlockSketchSource final : public ISketchSource {
public:
    StreamingBlockSketchSource(const SeqProvider& provider,
                               const std::vector<IdT>* active_ids,
                               const SimilarityProfile& prof,
                               const SketchBuildOptions& sb_opts,
                               double* sketch_sec_accum, bool streamed = true)
        : provider_(provider),
          active_ids_(active_ids),
          sketcher_(prof, sb_opts),
          show_progress_(sb_opts.show_progress),
          progress_label_(sb_opts.progress_label),
          sketch_sec_accum_(sketch_sec_accum), streamed_(streamed) {}

    uint32_t num_hashes() const noexcept override { return sketcher_.num_hashes(); }
    bool is_block_streamed() const noexcept override { return streamed_; }
    const KHFSketcher* raw_sketcher() const noexcept override { return &sketcher_; }
    const std::string& progress_label() const noexcept override { return progress_label_; }
    double* sketch_sec_accum() const noexcept override { return sketch_sec_accum_; }

    void release_buffers() const noexcept override {
        for (size_t l = 0; l < 8; ++l) {
            std::vector<PackedSketch>().swap(block_cols_[l]);
        }
        cached_block_idx_ = UINT32_MAX;
    }

    void load_column(uint32_t col_idx, PackedSketch* dst, uint64_t n, size_t threads) const override {
        const uint32_t b_idx = col_idx / 8u;
        const uint32_t lane  = col_idx & 7u;
        if (b_idx != cached_block_idx_) {
            compute_block(b_idx, n, threads);
        }
        const PackedSketch* src = block_cols_[lane].data();
        #pragma omp parallel for schedule(static) num_threads(std::max<int>(1, static_cast<int>(threads)))
        for (uint64_t i = 0; i < n; ++i) {
            dst[i] = src[i];
        }
    }

private:
    void compute_block(uint32_t b_idx, uint64_t n, size_t threads) const {
        const auto t0 = std::chrono::steady_clock::now();
        for (size_t l = 0; l < 8; ++l) {
            if (block_cols_[l].size() < static_cast<size_t>(n)) {
                block_cols_[l].resize(static_cast<size_t>(n));
            }
        }
        const int nthreads = static_cast<int>(std::max<size_t>(1, threads));
        const uint32_t num_blks = std::max<uint32_t>(1u, sketcher_.num_hashes() / 8u);
        const std::string lbl = progress_label_ + " [B" + std::to_string(b_idx + 1) + "/" + std::to_string(num_blks) + "]";
        ProgressBar pbar(lbl, n, show_progress_);

        if (active_ids_ == nullptr) {
            constexpr uint64_t kChunkSize = 8192;
            const uint64_t num_chunks = (n + kChunkSize - 1) / kChunkSize;
            #pragma omp parallel num_threads(nthreads)
            {
                alignas(64) PackedSketch sk8[8];
                #pragma omp for schedule(dynamic, 1)
                for (uint64_t ci = 0; ci < num_chunks; ++ci) {
                    const uint64_t begin_id = ci * kChunkSize;
                    const uint64_t end_id = std::min<uint64_t>(n, (ci + 1) * kChunkSize);
                    const aastore::Batch batch = provider_.fetch_range(begin_id, end_id, 1);
                    const size_t cnt = batch.size();
                    for (size_t off = 0; off < cnt; ++off) {
                        const size_t dst_idx = static_cast<size_t>(begin_id) + off;
                        sketcher_.sketch_sequence_block8(batch.view(off), b_idx, sk8);
                        for (size_t l = 0; l < 8; ++l) {
                            block_cols_[l][dst_idx] = sk8[l];
                        }
                    }
                    pbar.add(cnt);
                }
            }
        } else {
            constexpr size_t kBatchSize = 4096;
            const size_t num_batches = (static_cast<size_t>(n) + kBatchSize - 1) / kBatchSize;
            #pragma omp parallel num_threads(nthreads)
            {
                ScratchArena arena(4ULL * 1024 * 1024);
                std::vector<aastore::SequenceId> id_scratch;
                std::vector<std::string_view> views(kBatchSize);
                alignas(64) PackedSketch sk8[8];

                #pragma omp for schedule(dynamic, 1)
                for (size_t b = 0; b < num_batches; ++b) {
                    const size_t start = b * kBatchSize;
                    const size_t cnt = std::min<size_t>(kBatchSize, static_cast<size_t>(n) - start);
                    arena.reset();
                    size_t chars = 0;
                    for (size_t k = 0; k < cnt; ++k) {
                        chars += provider_.length((*active_ids_)[start + k]);
                    }
                    arena.ensure_capacity(chars + cnt * sizeof(char*) + 65536);
                    provider_.fetch_into_arena(
                        active_ids_->data() + start, cnt, arena, views.data(), id_scratch, /*input_sorted=*/true);
                    for (size_t k = 0; k < cnt; ++k) {
                        const size_t dst_idx = start + k;
                        sketcher_.sketch_sequence_block8(views[k], b_idx, sk8);
                        for (size_t l = 0; l < 8; ++l) {
                            block_cols_[l][dst_idx] = sk8[l];
                        }
                    }
                    pbar.add(cnt);
                }
            }
        }
        pbar.finish();
        cached_block_idx_ = b_idx;
        if (sketch_sec_accum_ != nullptr) {
            *sketch_sec_accum_ += std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        }
    }

    const SeqProvider& provider_;
    const std::vector<IdT>* active_ids_ = nullptr;
    KHFSketcher sketcher_;
    bool show_progress_ = false;
    std::string progress_label_;
    double* sketch_sec_accum_ = nullptr;
    bool streamed_;  // MPI reuses the layout metadata without allocating root columns.
    mutable uint32_t cached_block_idx_ = UINT32_MAX;
    mutable std::array<std::vector<PackedSketch>, 8> block_cols_;
};

// Zero-Resident (`0 B/seq` sketch RAM) 8-Lane Paged Radix-Spill Row-Streaming Sketcher for 10B..30B+ scale:
// - Streams sequences ONCE per 8-round AVX-512 block in `262,144`-seq chunks (`4,096`-seq L2 decode sub-batches),
//   buckets `RoundSortEntryT<IdT>` across `P = 2^radix_bits` MSB partitions in cache, and writes 1 contiguous
//   sequential slice per chunk to at most `8` auto-unlinked (`SIGKILL`-safe!) temporary file descriptors!
// - Eliminates BOTH `block_cols_[8][N]` (`1.92 TB` at 30B) and `col_buf1[N]` (`240 GB` at 30B), while reading
//   each `(lane, part)` slice in parallel across all cores and closing each lane FD immediately after its round!
template <typename IdT>
class RowSpillBlockSketcher {
public:
    using Entry = RoundSortEntryT<IdT>;

    RowSpillBlockSketcher(const SeqProvider& provider,
                          const std::vector<IdT>* active_ids,
                          const KHFSketcher& sketcher,
                          const SimilarityProfile& prof,
                          const PipelineOptions& opts,
                          uint64_t sub_n,
                          uint32_t target_rounds,
                          uint32_t radix_bits,
                          const std::string& label,
                          double* sketch_sec_accum)
        : provider_(provider),
          active_ids_(active_ids),
          sketcher_(sketcher),
          prof_(prof),
          opts_(opts),
          sub_n_(sub_n),
          target_rounds_(target_rounds),
          radix_bits_(radix_bits),
          num_parts_(1u << radix_bits),
          part_shift_(48u - radix_bits),
          chunk_size_(std::clamp<uint64_t>(sub_n / 256ULL, 16384ULL, 262144ULL)),
          num_chunks_((sub_n + chunk_size_ - 1) / chunk_size_),
          label_(label),
          sketch_sec_accum_(sketch_sec_accum) {
        fds_.fill(-1);
        spill_base_dir_ = opts.spill_dir.empty()
                              ? std::filesystem::current_path()
                              : std::filesystem::path(opts.spill_dir);
    }

    ~RowSpillBlockSketcher() { release_all(); }

    RowSpillBlockSketcher(const RowSpillBlockSketcher&) = delete;
    RowSpillBlockSketcher& operator=(const RowSpillBlockSketcher&) = delete;

    void release_lane(uint32_t lane) noexcept {
        if (lane < 8 && fds_[lane] >= 0) {
            ::close(fds_[lane]);
            fds_[lane] = -1;
        }
        if (lane < 8) {
            std::vector<uint64_t>().swap(chunk_file_off_[lane]);
            std::vector<uint32_t>().swap(chunk_part_cnt_[lane]);
        }
    }

    void release_all() noexcept {
        for (uint32_t l = 0; l < 8; ++l) release_lane(l);
        cached_blk_ = UINT32_MAX;
    }

    void load_partition(uint32_t round,
                        uint32_t part,
                        std::vector<Entry>& out_entries,
                        int nthreads) {
        const uint32_t b_idx = round / 8u;
        const uint32_t lane  = round & 7u;
        if (b_idx != cached_blk_) {
            build_block_spill(b_idx, nthreads);
        }

        std::vector<uint64_t> dst_off(static_cast<size_t>(num_chunks_ + 1), 0ULL);
        const uint32_t* cnt_tbl = chunk_part_cnt_[lane].data();
        for (uint64_t ci = 0; ci < num_chunks_; ++ci) {
            dst_off[static_cast<size_t>(ci + 1)] =
                dst_off[static_cast<size_t>(ci)] + cnt_tbl[ci * num_parts_ + part];
        }
        const uint64_t total_items = dst_off[static_cast<size_t>(num_chunks_)];
        out_entries.resize(static_cast<size_t>(total_items));
        if (total_items == 0) return;

        const int fd = fds_[lane];
        const uint64_t* base_offs = chunk_file_off_[lane].data();
        #pragma omp parallel for schedule(dynamic, 1) num_threads(nthreads)
        for (uint64_t ci = 0; ci < num_chunks_; ++ci) {
            const uint32_t c_cnt = cnt_tbl[ci * num_parts_ + part];
            if (c_cnt == 0) continue;
            uint64_t pre_items = 0;
            const uint32_t* row = cnt_tbl + ci * num_parts_;
            for (uint32_t q = 0; q < part; ++q) pre_items += row[q];
            const uint64_t byte_off = base_offs[ci] + pre_items * sizeof(Entry);
            pread_all(fd, out_entries.data() + dst_off[static_cast<size_t>(ci)],
                      static_cast<size_t>(c_cnt) * sizeof(Entry), byte_off);
        }
    }

private:
    void build_block_spill(uint32_t b_idx, int nthreads) {
        const auto t0 = std::chrono::steady_clock::now();
        release_all();

        const uint32_t r_base = b_idx * 8u;
        const uint32_t lanes_in_blk =
            (r_base < target_rounds_) ? std::min<uint32_t>(8u, target_rounds_ - r_base) : 0u;
        if (lanes_in_blk == 0) return;

        std::error_code ec;
        std::filesystem::create_directories(spill_base_dir_, ec);
        const long pid = static_cast<long>(::getpid());
        static std::atomic<uint64_t> s_uid{0};
        const uint64_t uid = s_uid.fetch_add(1ULL, std::memory_order_relaxed);

        std::array<std::atomic<uint64_t>, 8> file_cursors;
        for (uint32_t l = 0; l < lanes_in_blk; ++l) {
            file_cursors[l].store(0ULL, std::memory_order_relaxed);
            chunk_file_off_[l].assign(static_cast<size_t>(num_chunks_), 0ULL);
            chunk_part_cnt_[l].assign(static_cast<size_t>(num_chunks_) * num_parts_, 0u);

            const std::filesystem::path fpath =
                spill_base_dir_ / ("yclust_rowspill_" + std::to_string(pid) + "_" +
                                   std::to_string(uid) + "_b" + std::to_string(b_idx) +
                                   "_l" + std::to_string(l) + ".tmp");
            const int fd = ::open(fpath.c_str(), O_CREAT | O_TRUNC | O_RDWR | O_CLOEXEC, 0600);
            if (fd < 0) {
                release_all();
                throw std::runtime_error("Failed to create sketch spill file in " +
                                         spill_base_dir_.string() + ": " + std::strerror(errno));
            }
            // Immediate unlink guarantees 0 leftover disk files even on SIGKILL / crash!
            ::unlink(fpath.c_str());
            fds_[l] = fd;
        }

        std::array<SketchRoundKey, 8> rules;
        for (uint32_t l = 0; l < lanes_in_blk; ++l)
            rules[l] = SketchRoundKey(prof_, sub_n_, sketcher_.num_hashes(), 1, r_base + l,
                                      true, opts_.enable_length_pos_keying);

        const uint32_t num_blks = std::max<uint32_t>(1u, sketcher_.num_hashes() / 8u);
        const std::string lbl = (label_.empty() ? std::string("Sketch") : label_) +
                                " [RowSpill B" + std::to_string(b_idx + 1) + "/" + std::to_string(num_blks) + "]";
        ProgressBar pbar(lbl, sub_n_, opts_.verbose && opts_.show_progress);

        #pragma omp parallel num_threads(nthreads)
        {
            ScratchArena decode_arena(4ULL * 1024 * 1024);
            std::vector<aastore::SequenceId> id_sc;
            std::vector<std::string_view> views(4096);
            std::array<std::vector<Entry>, 8> raw_lanes;
            std::vector<Entry> part_sorted;
            std::vector<uint32_t> p_cnt(num_parts_, 0u);
            std::vector<uint32_t> p_off(num_parts_, 0u);
            alignas(64) PackedSketch sk8[8];

            auto emit_seq_sk8 = [&](uint64_t sidx, uint32_t slen, const PackedSketch* sk) noexcept {
                const double log_s = rules[0].use_length ? std::log(static_cast<double>(std::max(1u, slen))) : 0.0;
                for (uint32_t l = 0; l < lanes_in_blk; ++l) {
                    const uint64_t hkey = rules[l].key_with_log(sk[l], {}, slen, log_s);
                    if (hkey == UINT64_MAX) continue;
                    raw_lanes[l].push_back(Entry{hkey, static_cast<IdT>(sidx), sk[l].pos16(), 0u});
                }
            };

            #pragma omp for schedule(dynamic, 1)
            for (uint64_t ci = 0; ci < num_chunks_; ++ci) {
                const uint64_t s_beg = ci * chunk_size_;
                const uint64_t s_end = std::min<uint64_t>(sub_n_, s_beg + chunk_size_);
                const size_t chunk_len = static_cast<size_t>(s_end - s_beg);
                for (uint32_t l = 0; l < lanes_in_blk; ++l) {
                    raw_lanes[l].clear();
                    raw_lanes[l].reserve(chunk_len);
                }

                constexpr uint64_t kSubBatch = 4096;
                for (uint64_t sb = s_beg; sb < s_end; sb += kSubBatch) {
                    const uint64_t se = std::min<uint64_t>(s_end, sb + kSubBatch);
                    const size_t cnt = static_cast<size_t>(se - sb);
                    if (active_ids_ == nullptr) {
                        const aastore::Batch batch = provider_.fetch_range(sb, se, 1);
                        for (size_t k = 0; k < cnt; ++k) {
                            const std::string_view sv = batch.view(k);
                            sketcher_.sketch_sequence_block8(sv, b_idx, sk8);
                            emit_seq_sk8(sb + k, static_cast<uint32_t>(sv.size()), sk8);
                        }
                    } else {
                        decode_arena.reset();
                        size_t chars = 0;
                        for (size_t k = 0; k < cnt; ++k) {
                            chars += provider_.length((*active_ids_)[static_cast<size_t>(sb + k)]);
                        }
                        decode_arena.ensure_capacity(chars + cnt * sizeof(char*) + 65536);
                        provider_.fetch_into_arena(
                            active_ids_->data() + sb, cnt, decode_arena, views.data(), id_sc, /*input_sorted=*/true);
                        for (size_t k = 0; k < cnt; ++k) {
                            sketcher_.sketch_sequence_block8(views[k], b_idx, sk8);
                            emit_seq_sk8(sb + k, static_cast<uint32_t>(views[k].size()), sk8);
                        }
                    }
                }

                // Bucket each lane across `num_parts_` in cache and issue 1 contiguous sequential `pwrite`!
                for (uint32_t l = 0; l < lanes_in_blk; ++l) {
                    const auto& rl = raw_lanes[l];
                    const size_t n_valid = rl.size();
                    if (n_valid == 0) continue;

                    std::fill(p_cnt.begin(), p_cnt.end(), 0u);
                    if (radix_bits_ == 0) {
                        p_cnt[0] = static_cast<uint32_t>(n_valid);
                        chunk_part_cnt_[l][ci * num_parts_] = static_cast<uint32_t>(n_valid);
                        const uint64_t bytes = n_valid * sizeof(Entry);
                        const uint64_t f_off = file_cursors[l].fetch_add(bytes, std::memory_order_relaxed);
                        chunk_file_off_[l][ci] = f_off;
                        pwrite_all(fds_[l], rl.data(), bytes, f_off);
                    } else {
                        for (const auto& e : rl) {
                            ++p_cnt[static_cast<size_t>(e.hash_key >> part_shift_)];
                        }
                        uint32_t run = 0;
                        uint32_t* dst_cnt_row = chunk_part_cnt_[l].data() + ci * num_parts_;
                        for (uint32_t p = 0; p < num_parts_; ++p) {
                            dst_cnt_row[p] = p_cnt[p];
                            p_off[p] = run;
                            run += p_cnt[p];
                        }
                        part_sorted.resize(n_valid);
                        for (const auto& e : rl) {
                            part_sorted[p_off[static_cast<size_t>(e.hash_key >> part_shift_)]++] = e;
                        }
                        const uint64_t bytes = n_valid * sizeof(Entry);
                        const uint64_t f_off = file_cursors[l].fetch_add(bytes, std::memory_order_relaxed);
                        chunk_file_off_[l][ci] = f_off;
                        pwrite_all(fds_[l], part_sorted.data(), bytes, f_off);
                    }
                }
                pbar.add(chunk_len);
            }
        }
        pbar.finish();
        cached_blk_ = b_idx;
        if (sketch_sec_accum_ != nullptr) {
            *sketch_sec_accum_ += std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        }
    }

    const SeqProvider& provider_;
    const std::vector<IdT>* active_ids_ = nullptr;
    const KHFSketcher& sketcher_;
    SimilarityProfile prof_;
    PipelineOptions opts_;
    uint64_t sub_n_ = 0;
    uint32_t target_rounds_ = 0;
    uint32_t radix_bits_ = 0;
    uint32_t num_parts_ = 1;
    uint32_t part_shift_ = 48;
    uint64_t chunk_size_ = 262144ULL;
    uint64_t num_chunks_ = 0;
    std::string label_;
    double* sketch_sec_accum_ = nullptr;
    std::filesystem::path spill_base_dir_;
    uint32_t cached_blk_ = UINT32_MAX;
    std::array<int, 8> fds_{};
    std::array<std::vector<uint64_t>, 8> chunk_file_off_;
    std::array<std::vector<uint32_t>, 8> chunk_part_cnt_;
};

// Sketch only an active subset of sequence IDs (used in Pass 2 of micro-core cascade on small/medium sets).
template <typename IdT = LocalSeqId>
SketchMatrix build_subset_sketch_matrix(const SeqProvider& provider,
                                        const std::vector<IdT>& active_ids,
                                        const SimilarityProfile& prof,
                                        uint32_t min_seq_len,
                                        uint32_t m_override,
                                        const KmerBlacklist* bl,
                                        size_t threads,
                                        bool show_progress,
                                        const std::string& progress_label,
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
    ProgressBar pbar(progress_label, sub_n, show_progress);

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
            pbar.add(cnt);
        }
    }
    pbar.finish();

    out_sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    return mat;
}

// Core single-pass execution over either all sequences (`active_ids == nullptr`) or a subset
// `active_ids[0..sub_n-1]`. Parameterized over `IdT` (`uint32_t` < 4.29B, `uint64_t` for 10B..30B+).
template <typename IdT>
void execute_single_pass(const SeqProvider& provider,
                         const ISketchSource& sketch_src,
                         const SimilarityProfile& prof,
                         const PipelineOptions& opts,
                         const std::vector<IdT>* active_ids,
                         std::vector<IdT>& out_active_rep,
                         PipelineStats& stats_accum,
                         bool is_final_pass = true,
                         const std::string& pass_tag = "",
                         IBatchAligner* external_gpu_aligner = nullptr,
                         const CentroidSubtreeMeta* subtree_meta = nullptr,
                         const IdT* subtree_sorted_ids = nullptr,
                         size_t subtree_sorted_cnt = 0) {
    using RoundSortEntry = RoundSortEntryT<IdT>;
    using RootMemberPair = RootMemberPairT<IdT>;
    using BucketItemId   = BucketItemT<IdT>;
    using VerEdgeId      = VerifiedEdgeT<IdT>;
    using AlignTaskId    = AlignPairTaskT<IdT>;
    constexpr IdT kInvId = invalid_seq_id<IdT>();

    const int requested_threads = static_cast<int>(std::max<size_t>(1, opts.threads));
    auto* cascade = opts.cascade_executor ? &opts.cascade_executor->cascade(IdT{}) : nullptr;
    const bool sharded_subset = cascade && active_ids;
    const uint64_t sub_n = cascade ? cascade->active_count() :
        (active_ids ? active_ids->size() : provider.num_sequences());
    if (sub_n == 0) {
        if (!active_ids || !opts.basin_executor) out_active_rep.clear();
        return;
    }

    // Keep one team size across LSH rounds. Do not change the OpenMP defaults
    // or the placement selected by the caller. Large, streamed and distributed
    // passes retain their existing scheduling and cache behavior.
    const bool local_pass = !opts.round_executor && !opts.lsh_executor && !opts.basin_executor && !opts.refinement_executor &&
        !opts.use_gpu && !external_gpu_aligner && opts.enable_edge_validation &&
        !sketch_src.is_block_streamed() && provider.storage_mode() == aastore::StorageMode::FullMemory &&
        sub_n < 5000000ULL;
    int nthreads = detail::lsh_team_size(requested_threads, sub_n, local_pass);
    if (nthreads < requested_threads && !detail::spans_numa_nodes(requested_threads))
        nthreads = requested_threads;
    if (opts.verbose && nthreads < requested_threads) {
        std::cerr << "  [NUMA] LSH threads=" << nthreads << " of " << requested_threads
                  << " (active sequences=" << sub_n << ")\n";
    }

    const auto map_to_seq_id = [&](uint64_t sub_idx) noexcept -> IdT {
        return active_ids ? (*active_ids)[static_cast<size_t>(sub_idx)]
                          : static_cast<IdT>(sub_idx);
    };

    // Components are indexed by pass-local ID. Only the legacy ordered
    // engine can reject a validated edge based on the two current roots.
    const bool cc = opts.component_mode == ComponentMode::ConnectedComponents;
    auto* store = opts.basin_executor ? &opts.basin_executor->parents(IdT{}) : nullptr;
    auto* teams = opts.round_executor;
    auto* channel = teams ? &teams->channel(IdT{}) : nullptr;
    WaitFreeUnionFindT<IdT> sub_uf(store || teams ? 0 : sub_n);
    if (store && !teams) store->reset(sub_n);
    IdT* const shared = store ? store->shared_data() : nullptr;
    // Round teams have a read-only label snapshot throughout LSH. The
    // coordinator returns to the sharded parent reader before refinement.
    auto* parents = shared || teams ? nullptr : store;
    const auto parent_at = [&](IdT i) noexcept {
        return shared ? shared[i] : sub_uf.direct_parent(i);
    };
    std::vector<IdT> frozen;
    const auto find_read = [&](IdT i) noexcept {
        if (!frozen.empty()) return frozen[i];
        return shared ? detail::shared_root<false>(shared, i) : sub_uf.find(i);
    };
    const auto find_ordered = [&](IdT i) noexcept {
        return shared ? detail::shared_root<true>(shared, i) : sub_uf.find(i);
    };
    constexpr size_t parent_batch = ParentStore<IdT>::batch;
    const float uf_min_span_ratio =
        (cc || !opts.enable_uf_root_length_limit || prof.cov_mode == CoverageMode::TargetShort ||
         prof.cluster_mode == ClusterMode::ConnectedComponent)
            ? 0.0f
            : ((prof.cluster_mode == ClusterMode::SetCover && prof.cov_mode == CoverageMode::Bidirectional)
                   ? (prof.coverage * prof.coverage * prof.coverage * prof.coverage)
                   : (prof.coverage * prof.coverage));
    std::atomic<uint64_t> span_rejections{0};
    const auto unite_sub = [&](IdT su, IdT sv) noexcept {
        sub_uf.unite_length_bounded(
            su, sv,
            [&](IdT s) noexcept { return provider.length(map_to_seq_id(s)); },
            uf_min_span_ratio, &span_rejections);
    };

    // Map back from `IdT` -> `sub_idx`: use O(1) dense table on small/medium DBs, and 0-Byte `std::lower_bound`
    // on strictly sorted `active_ids` when `total_n` is huge (`>= 200M` / `707M` / `10B` / `30B`, saving up to 240 GiB!).
    const uint64_t g2s_dense_budget = std::max<uint64_t>(256ULL << 20, opts.memory_limit_bytes / 8ULL);
    const bool use_dense_g2s =
        !cascade && (active_ids != nullptr) &&
        (provider.num_sequences() < 200000000ULL) &&
        (provider.num_sequences() * sizeof(IdT) <= g2s_dense_budget);
    std::vector<IdT> global_to_sub;
    if (use_dense_g2s) {
        global_to_sub.assign(static_cast<size_t>(provider.num_sequences()), kInvId);
        #pragma omp parallel for schedule(static) num_threads(nthreads)
        for (size_t idx = 0; idx < sub_n; ++idx) {
            global_to_sub[static_cast<size_t>((*active_ids)[idx])] = static_cast<IdT>(idx);
        }
    }
    const auto lookup_sub_idx = [&](IdT real_id) noexcept -> IdT {
        if (active_ids == nullptr) return real_id;
        if (use_dense_g2s) return global_to_sub[static_cast<size_t>(real_id)];
        const auto it = std::lower_bound(active_ids->begin(), active_ids->end(), real_id);
        return static_cast<IdT>(it - active_ids->begin());
    };

    const uint32_t r_band = (opts.hashes_per_band_override > 0)
                                ? opts.hashes_per_band_override
                                : prof.hashes_per_band;
    const uint32_t avail_cols = sketch_src.num_hashes();
    const uint32_t max_bands = avail_cols / std::max<uint32_t>(1, r_band);
    const uint32_t target_rounds = (opts.max_rounds_override > 0)
                                       ? std::min<uint32_t>(max_bands, opts.max_rounds_override / std::max<uint32_t>(1, r_band))
                                       : max_bands;

    // Preserve the OpenMP partition boundaries even when MPI streams the
    // same sketch blocks directly from memory.
    const bool partition_rows =
        sketch_src.is_block_streamed() &&
        (sketch_src.raw_sketcher() != nullptr) &&
        ((r_band == 1u && opts.stream_sketch_rows) || needs_row_spill(sub_n, r_band, opts.memory_limit_bytes));
    const bool use_row_spill_sketch = partition_rows && !opts.resident_shards;
    if (use_row_spill_sketch) {
        stats_accum.used_row_spill_sketch = true;
    }

    auto* buckets = opts.bucket_executor;
    // Auto-select MSB radix streaming bits (scaled up to 11 bits = 2,048 partitions for 10B..30B!)
    uint32_t radix_bits = opts.radix_bits;
    const uint32_t max_radix_bits = partition_rows ? 11u : 8u;
    if (radix_bits == 0) {
        if (partition_rows) radix_bits = 1u;
        if (opts.memory_limit_bytes > 0) {
            const uint64_t sort_bytes = sub_n * sizeof(RoundSortEntry);
            const uint64_t budget = std::max<uint64_t>(64ULL * 1024 * 1024, opts.memory_limit_bytes / 4);
            while ((sort_bytes >> radix_bits) > budget && radix_bits < max_radix_bits) {
                ++radix_bits;
            }
        }
    }
    radix_bits = std::min<uint32_t>(radix_bits, max_radix_bits);
    const uint32_t num_partitions = 1u << radix_bits;
    const uint32_t part_shift = 48u - radix_bits;

    std::unique_ptr<RowSpillBlockSketcher<IdT>> row_spill_engine;
    if (buckets) {
        stats_accum.sketch_seconds += buckets->begin(
            {prof, sub_n, avail_cols, r_band, radix_bits, sketch_src.is_block_streamed(),
             is_final_pass && !opts.blacklist_path.empty()}, active_ids);
    } else if (use_row_spill_sketch) {
        row_spill_engine = std::make_unique<RowSpillBlockSketcher<IdT>>(
            provider, active_ids, *sketch_src.raw_sketcher(), prof, opts,
            sub_n, target_rounds, radix_bits, sketch_src.progress_label(),
            sketch_src.sketch_sec_accum());
    }

    // Once a partition has been grouped its hash keys are dead. Reuse those
    // slots for the direct parents used by pruning/pivots, then for wave roots.
    // Repeated head pivots still issue each find in the CPU's logical order.
    auto cache_parents = [&](auto& sort_entries, const auto& collision_buckets,
                             size_t first, size_t stride, size_t end, bool direct, bool halve) {
        std::vector<IdT> ids, values;
        std::vector<RoundSortEntry*> dest;
        auto flush = [&] {
            if (ids.empty()) return;
            values.resize(ids.size());
            if (direct) parents->read(ids.data(), values.data(), ids.size());
            else parents->roots(ids.data(), values.data(), ids.size(), halve);
            for (size_t i = 0; i < ids.size(); ++i) dest[i]->hash_key = values[i];
            ids.clear();
            dest.clear();
        };
        auto append = [&](size_t offset, size_t count) {
            for (size_t i = 0; i < count; ++i) {
                auto& e = sort_entries[offset+i];
                if (!parents) {
                    e.hash_key = find_ordered(e.seq_id);
                } else {
                    ids.push_back(e.seq_id);
                    dest.push_back(&e);
                    if (ids.size() == parent_batch) flush();
                }
            }
        };
        for (size_t i = first; i < end; i += stride) {
            const auto& span = collision_buckets[i];
            append(span.head_offset, span.head_count);
            append(span.offset, span.length);
        }
        flush();
    };

    // Disable negative-pair caches on ultra-scale sets (`sub_n >= 50M`), where >300M rejected pairs/round
    // thrash cache capacity (0.025% hit rate) and trigger billions of random DRAM/UF reads & writes!
    const bool enable_lsh_neg_caches = (sub_n < 50000000ULL);
    const size_t neg_log2 = 22;
    std::unique_ptr<NegativePairCache> neg_cache =
        enable_lsh_neg_caches ? std::make_unique<NegativePairCache>(neg_log2) : nullptr;
    std::unique_ptr<RootPairNegCache> root_neg_cache =
        (enable_lsh_neg_caches && opts.enable_root_neg_cache && sub_n >= 5000000ULL)
            ? std::make_unique<RootPairNegCache>(neg_log2)
            : nullptr;
    const bool run_final_clustering = opts.enable_final_clustering && cluster_mode_runs_final(prof.cluster_mode);
    const bool collect_verified_edges = run_final_clustering && opts.enable_lsh_edge_inheritance;
    // Bound `lsh_verified_edges` + `FinalCluster` edge partitioning (`tagged` + `basin_edges`) strictly within
    // `--memory-limit`: peak transition footprint is `~3 * sizeof(VerEdgeId)` bytes per retained edge.
    const uint64_t edge_peak_bytes_per_item = static_cast<uint64_t>(sizeof(VerEdgeId)) * 3ULL;
    const uint64_t edge_ram_budget =
        (opts.memory_limit_bytes > 0)
            ? std::max<uint64_t>(4096ULL, opts.memory_limit_bytes / 3ULL)
            : UINT64_MAX;
    const uint64_t budget_max_edges = edge_ram_budget / edge_peak_bytes_per_item;
    const size_t max_verified_edges = static_cast<size_t>(
        std::min<uint64_t>(std::max<uint64_t>(16ULL << 20, sub_n), budget_max_edges));
    // Flush retained edges in bounded chunks. The cap counts the original
    // ordered stream, including edges whose endpoints later end up apart.
    size_t flushed_edges = 0;
    std::vector<VerEdgeId> lsh_verified_edges;
    const auto flush_retained = [&] {
        if (opts.basin_executor && !lsh_verified_edges.empty()) {
            opts.basin_executor->retain(lsh_verified_edges.data(), lsh_verified_edges.size());
            flushed_edges += lsh_verified_edges.size();
            lsh_verified_edges.clear();
        }
    };
    if (!teams && collect_verified_edges && max_verified_edges > 0) {
        const uint64_t init_res =
            std::min<uint64_t>({sub_n / 2 + 1024, 32ULL << 20, static_cast<uint64_t>(max_verified_edges)});
        lsh_verified_edges.reserve(opts.basin_executor ? std::min<size_t>(BasinExecutor::window, init_res) : init_res);
    }

    const CoverageMode lsh_cov_mode = lsh_alignment_coverage(prof);

    std::unique_ptr<IBatchAligner> owned_gpu_aligner;
    IBatchAligner* gpu_aligner =
        (sizeof(IdT) == 4 && !opts.fast_mode && !prof.fast_mode) ? external_gpu_aligner : nullptr;
#ifdef YCLUST_HAS_CUDA
    if (sizeof(IdT) == 4 && !opts.fast_mode && !prof.fast_mode) {
        if (gpu_aligner != nullptr) {
            static_cast<CudaBatchAligner*>(gpu_aligner)->set_criteria(
                prof.similarity, prof.coverage, lsh_cov_mode);
            static_cast<CudaBatchAligner*>(gpu_aligner)->set_host_helper_threads(0);
        } else if (opts.use_gpu && CudaBatchAligner::available_gpu_count() > 0) {
            owned_gpu_aligner = std::make_unique<CudaBatchAligner>(
                provider, prof.similarity, prof.coverage, lsh_cov_mode,
                /*max_gpus=*/0, /*force_streaming=*/(prof.similarity >= 0.85f));
            gpu_aligner = owned_gpu_aligner.get();
            if (opts.verbose) {
                std::cerr << "  [GPU] Initialized " << gpu_aligner->backend_name()
                          << " for batch banded Gotoh edge validation\n";
            }
        }
    }
#endif
    uint64_t prev_components = sub_n;
    uint32_t stalled_streak = 0;
    const double stop_t =
        std::clamp((std::log2(std::max(1.0, static_cast<double>(sub_n))) - 22.0) / 3.6, 0.0, 1.0);
    const double min_r_hi = (prof.similarity >= 0.62f) ? 12.0 : 16.0;
    const uint32_t min_rounds_before_stop =
        !is_final_pass
            ? static_cast<uint32_t>(std::lround(16.0 - 10.0 * stop_t))
            : ((prof.similarity >= 0.80f)
                   ? static_cast<uint32_t>(std::lround(20.0 - 12.0 * stop_t))
                   : static_cast<uint32_t>(std::lround(24.0 - (24.0 - min_r_hi) * stop_t)));
    const double base_hi_tau = std::max(1.0e-5, static_cast<double>(prof.early_stop_merge_ratio));
    const double early_stop_tau =
        !is_final_pass
            ? (3.0e-4 * std::pow(5.0, stop_t))
            : ((prof.similarity >= 0.80f)
                   ? (base_hi_tau * std::pow(8.0e-4 / base_hi_tau, stop_t))
                   : (3.2e-4 * std::pow(2.5, stop_t)));
    const double dp_yield_tau =
        !is_final_pass
            ? 0.012
            : ((prof.similarity >= 0.80f) ? 0.0035 : 0.0075);
    const uint32_t req_stalled_streak = (stop_t >= 0.35) ? 2u : 3u;

    using PrecompNegSlot = RoundNegative;

    // Replays ordered `PrecompNegSlot` entries across 64 disjoint contiguous L2 cache stripes
    // (`512 KiB` per stripe at `neg_log2 = 22`), preserving 100% bit-exact `-t 1` cache state!
    auto replay_neg_slots_deterministic = [&](const std::vector<PrecompNegSlot>& entries) {
        if (entries.empty()) return;
        if (entries.size() < 16384 || nthreads == 1 || neg_log2 < 8) {
            for (const auto& en : entries) {
                if (en.is_root == 0) {
                    neg_cache->store_entry(en.slot, en.val);
                } else if (root_neg_cache != nullptr) {
                    root_neg_cache->record_tag_exclusive(en.slot, en.val);
                }
            }
            return;
        }
        constexpr size_t kNumStripes = detail::kCacheStripes;
        const size_t stripe_shift = neg_log2 - detail::kCacheStripeBits;
        #pragma omp parallel for schedule(static, 1) num_threads(nthreads)
        for (size_t p = 0; p < kNumStripes; ++p) {
            for (const auto& en : entries) {
                if ((static_cast<size_t>(en.slot) >> stripe_shift) != p) continue;
                if (en.is_root == 0) {
                    neg_cache->store_entry(en.slot, en.val);
                } else if (root_neg_cache != nullptr) {
                    root_neg_cache->record_tag_exclusive(en.slot, en.val);
                }
            }
        }
    };

    const auto t_group_start = std::chrono::steady_clock::now();
    const std::string lsh_label = pass_tag.empty() ? "LSH Grouping" : ("LSH " + pass_tag);
    ProgressBar lsh_bar(lsh_label,
                        static_cast<uint64_t>(target_rounds) * static_cast<uint64_t>(num_partitions),
                        opts.verbose && opts.show_progress);

    // Each batch observes a frozen partition and negative cache. The live CC
    // can accept edges immediately because its links are monotone and invisible
    // to the workers. Replay order-sensitive metadata in logical round order.
    const bool batched = opts.lsh_round_batch != 1;
    if (batched && (!cc || !opts.enable_edge_validation || (store && !teams) || buckets || cascade ||
                    opts.lsh_executor || gpu_aligner || use_row_spill_sketch))
        throw std::invalid_argument("Round batching requires CPU CC with resident sketch columns");
    const uint32_t batch_size = std::max(1u, opts.lsh_round_batch ? opts.lsh_round_batch : target_rounds);
    const uint32_t lane_count = std::max(1u, std::min({target_rounds, batch_size,
        opts.lsh_round_workers ? opts.lsh_round_workers : 4u, static_cast<uint32_t>(nthreads)}));
    if (lane_count > 1 && (omp_in_parallel() || omp_get_thread_limit() < nthreads))
        throw std::invalid_argument("Round workers need a top-level OpenMP thread budget of at least -t");
    if (batched && opts.verbose) {
        const auto workers = teams ? std::min<uint32_t>(teams->size(), batch_size) : lane_count;
        std::cerr << "  [RoundBatch] width=" << batch_size << " workers=" << workers
                  << (teams ? " threads/rank=" : " threads=") << nthreads << " planned=" << target_rounds << '\n';
    }
    struct RoundLane : RoundSummary {
        std::vector<PackedSketch> col_buf1, col_buf2;
        std::vector<RoundSortEntry> sort_entries;
        std::vector<RangeSpan> collision_buckets;
        std::vector<size_t> thread_counts;
        std::vector<EdgeValidatorWorkspaceT<IdT>> thread_vws;
        std::vector<PrecompNegSlot> negatives;
        std::vector<VerEdgeId> retained;
        std::vector<OrderedEdge<IdT>> connections;
        std::exception_ptr error;
    };
    std::vector<RoundLane> lanes(lane_count);
    for (auto& lane : lanes) {
        if (!buckets && !use_row_spill_sketch) {
            lane.col_buf1.resize(sub_n);
            if (r_band >= 2) lane.col_buf2.resize(sub_n);
        }
        if (!buckets) lane.sort_entries.reserve((sub_n >> radix_bits) + 4096);
    }
    if (batched) frozen.resize(sub_n);
    const size_t snapshot_size = batched && neg_cache ? (size_t{1} << neg_log2) : 0;
    std::vector<uint64_t> pair_slots(snapshot_size), root_slots(root_neg_cache ? snapshot_size : 0);
    NegativePairCache pair_view(neg_log2, NegativeCacheSnapshot{pair_slots.data()});
    RootPairNegCache root_view(neg_log2, NegativeCacheSnapshot{root_slots.data()});
    AnchorEdgeValidatorT<IdT> validator(prof, provider,
        pair_slots.empty() ? neg_cache.get() : &pair_view,
        root_slots.empty() ? root_neg_cache.get() : &root_view);

    auto round_key = [&](uint32_t r) {
        return SketchRoundKey(prof, sub_n, avail_cols, r_band, r,
                              sketch_src.is_block_streamed(), opts.enable_length_pos_keying);
    };
    // Only consecutive rounds have a single coordinator timeline. Concurrent
    // lanes overlap and must never share a timer or add their wall times.
    LshRoundTiming stages;
    auto* timing = !batched && !teams && std::getenv("YCLUST_LSH_TIMING") ? &stages : nullptr;
    auto run_round = [&](uint32_t round, RoundLane& lane, int nthreads,
                         std::vector<VerEdgeId>& lsh_verified_edges, size_t max_verified_edges) {
        auto& col_buf1 = lane.col_buf1;
        auto& col_buf2 = lane.col_buf2;
        auto& sort_entries = lane.sort_entries;
        auto& collision_buckets = lane.collision_buckets;
        auto& thread_counts = lane.thread_counts;
        auto& thread_vws = lane.thread_vws;
        thread_counts.resize(nthreads + 1);
        if (opts.enable_edge_validation && !buckets && thread_vws.size() < size_t(nthreads))
            thread_vws.resize(nthreads);
        auto record_negatives = [&](const std::vector<PrecompNegSlot>& entries) {
            if (batched) lane.negatives.insert(lane.negatives.end(), entries.begin(), entries.end());
            else replay_neg_slots_deterministic(entries);
        };
        double round_filter_s = 0.0;
        double round_align_s = 0.0;
        const auto rule = round_key(round);
        auto compute_band_hkey = [&](uint64_t sidx, uint16_t& out_pos16) noexcept -> uint64_t {
            const auto first = col_buf1[sidx];
            out_pos16 = first.pos16();
            return rule.key(first, r_band >= 2 ? col_buf2[sidx] : PackedSketch{},
                            rule.use_length ? provider.length(map_to_seq_id(sidx)) : 0u);
        };

        EdgeValidationStats round_vst{};
        uint64_t round_bucket_count = 0;
        uint64_t round_large_buckets = 0;
        uint32_t round_max_bucket = 0;

        for (uint32_t part = 0; part < num_partitions; ++part) {
            if (timing && part) timing->enter(LshRoundTiming::Prepare);
            // In CC mode only component labels are observable. At the start
            // of each round the previous forest has already been flattened.
            const bool need_roots = cc && part != 0;
            const bool preserve_paths = !cc && part + 1 < num_partitions;
            const auto pruning_label = [&](IdT id) noexcept {
                return need_roots || batched ? find_read(id) : parent_at(id);
            };
            size_t num_spans = 0;
            if (buckets) {
                const auto counts = buckets->partition(round, part, timing);
                round_bucket_count += counts.collisions;
                round_large_buckets += counts.large;
                round_max_bucket = std::max(round_max_bucket, counts.largest);
                num_spans = counts.spans;
                if (!num_spans) {
                    lsh_bar.add(1);
                    continue;
                }
            } else if (use_row_spill_sketch) {
                row_spill_engine->load_partition(round, part, sort_entries, nthreads);
                if (sort_entries.size() < 2) {
                    lsh_bar.add(1);
                    continue;
                }
                sort_minhash_keys(sort_entries,
                    [](const RoundSortEntry& e) noexcept { return e.hash_key; }, nthreads, timing);
                collect_runs_ge2(
                    sort_entries,
                    [](const RoundSortEntry& e) noexcept { return e.hash_key; },
                    collision_buckets);
                if (collision_buckets.empty()) {
                    lsh_bar.add(1);
                    continue;
                }

                // Restore canonical ascending `seq_id` order inside each collision bucket and apply
                // exact zero-allocation same-bucket `direct_parent` pruning (`r_hkey == hkey`)!
                if (parents && round > 0)
                    cache_parents(sort_entries, collision_buckets, 0, 1, collision_buckets.size(), !need_roots, false);
                #pragma omp parallel for schedule(dynamic, 64) num_threads(nthreads)
                for (size_t bi = 0; bi < collision_buckets.size(); ++bi) {
                    auto& cb = collision_buckets[bi];
                    RoundSortEntry* beg = sort_entries.data() + cb.offset;
                    RoundSortEntry* end = beg + cb.length;
                    std::sort(beg, end, [](const RoundSortEntry& a, const RoundSortEntry& b) noexcept {
                        return a.seq_id < b.seq_id;
                    });
                    if (round > 0) {
                        uint32_t kept = 0;
                        for (uint32_t k = 0; k < cb.length; ++k) {
                            const IdT idx = beg[k].seq_id;
                            const IdT r = parents ? static_cast<IdT>(beg[k].hash_key) : pruning_label(idx);
                            bool drop = false;
                            if (r != idx &&
                                provider.length(map_to_seq_id(r)) >= provider.length(map_to_seq_id(idx))) {
                                const auto* it = std::lower_bound(
                                    beg, end, r,
                                    [](const RoundSortEntry& e, IdT val) noexcept { return e.seq_id < val; });
                                if (it != end && it->seq_id == r) {
                                    drop = true;
                                }
                            }
                            beg[k].pad = drop ? 0u : 1u;
                            if (!drop) ++kept;
                        }
                        if (kept < cb.length) {
                            uint32_t wr = 0;
                            for (uint32_t k = 0; k < cb.length; ++k) {
                                if (beg[k].pad != 0u) {
                                    beg[k].pad = 0u;
                                    beg[wr++] = beg[k];
                                }
                            }
                            cb.length = wr;
                        } else {
                            for (uint32_t k = 0; k < cb.length; ++k) beg[k].pad = 0u;
                        }
                    }
                }
                if (round > 0) {
                    size_t b_wr = 0;
                    for (size_t bi = 0; bi < collision_buckets.size(); ++bi) {
                        if (collision_buckets[bi].length >= 2) {
                            collision_buckets[b_wr++] = collision_buckets[bi];
                        }
                    }
                    collision_buckets.resize(b_wr);
                    if (collision_buckets.empty()) {
                        lsh_bar.add(1);
                        continue;
                    }
                }
            } else {
                auto same_bucket_parent = [&](IdT idx, IdT r, uint64_t hkey) noexcept {
                    if (idx == r) return false;
                    uint16_t pos = 0;
                    return compute_band_hkey(r, pos) == hkey &&
                           provider.length(map_to_seq_id(r)) >= provider.length(map_to_seq_id(idx));
                };
                auto keep_entry = [&](uint64_t idx, uint64_t& out_hkey, uint16_t& out_pos16) noexcept -> bool {
                    const uint64_t hkey = compute_band_hkey(idx, out_pos16);
                    if (hkey == UINT64_MAX) return false;
                    if (radix_bits > 0 && ((hkey >> part_shift) != part)) return false;

                    if (round > 0 && !parents && same_bucket_parent(idx, pruning_label(idx), hkey))
                        return false;
                    out_hkey = hkey;
                    return true;
                };

                int actual_threads = 0;
                std::fill(thread_counts.begin(), thread_counts.end(), 0);
                #pragma omp parallel num_threads(nthreads)
                {
                    const int tid = omp_get_thread_num();
                    if (tid == 0) actual_threads = omp_get_num_threads();
                    size_t my_cnt = 0;
                    #pragma omp for schedule(static)
                    for (uint64_t idx = 0; idx < sub_n; ++idx) {
                        uint64_t hk = 0;
                        uint16_t p16 = 0;
                        if (keep_entry(idx, hk, p16)) ++my_cnt;
                    }
                    thread_counts[static_cast<size_t>(tid + 1)] = my_cnt;
                }
                // ips2ra requires the full requested team for its barriers.
                if (batched && actual_threads != nthreads)
                    throw std::runtime_error("Round worker did not receive its OpenMP team");

                for (int t = 0; t < nthreads; ++t) {
                    thread_counts[static_cast<size_t>(t + 1)] += thread_counts[static_cast<size_t>(t)];
                }
                const size_t valid_cnt = thread_counts[static_cast<size_t>(nthreads)];
                if (valid_cnt < 2) {
                    lsh_bar.add(1);
                    continue;
                }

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
                                hk, static_cast<IdT>(idx), p16, 0};
                        }
                    }
                }

                // Fetch just this partition's IDs, outside the OpenMP region.
                // Compact before sorting to preserve the CPU's absolute bucket offsets.
                if (parents && round > 0) {
                    std::vector<IdT> ids, direct;
                    for (size_t start = 0; start < valid_cnt; start += parent_batch) {
                        const size_t n = std::min(parent_batch, valid_cnt-start);
                        ids.resize(n);
                        for (size_t i = 0; i < n; ++i) ids[i] = sort_entries[start+i].seq_id;
                        const auto span = static_cast<uint64_t>(ids.back()) - ids.front() + 1;
                        const bool dense = !need_roots && span <= 2*n;
                        direct.resize(dense ? span : n);
                        if (need_roots)
                            parents->roots(ids.data(), direct.data(), n, false);
                        else if (dense)
                            parents->read_range(ids.front(), direct.data(), span);
                        else
                            parents->read(ids.data(), direct.data(), n);
                        #pragma omp parallel for schedule(static) num_threads(nthreads) if(n >= 16384)
                        for (size_t i = 0; i < n; ++i) {
                            auto& e = sort_entries[start+i];
                            const IdT p = direct[dense ? e.seq_id-ids.front() : i];
                            if (same_bucket_parent(e.seq_id, p, e.hash_key)) e.hash_key = UINT64_MAX;
                        }
                    }
                    sort_entries.erase(std::remove_if(sort_entries.begin(), sort_entries.end(),
                        [](const auto& e) { return e.hash_key == UINT64_MAX; }), sort_entries.end());
                    if (sort_entries.size() < 2) {
                        lsh_bar.add(1);
                        continue;
                    }
                }
                sort_minhash_keys(sort_entries,
                    [](const RoundSortEntry& e) noexcept { return e.hash_key; }, nthreads, timing);

                collect_runs_ge2(
                    sort_entries,
                    [](const RoundSortEntry& e) noexcept { return e.hash_key; },
                    collision_buckets);
                if (collision_buckets.empty()) {
                    lsh_bar.add(1);
                    continue;
                }

                // Canonicalize intra-bucket `seq_id` order (eliminating unstable parallel radix-sort permutations!)
                #pragma omp parallel for schedule(dynamic, 256) num_threads(nthreads)
                for (size_t bi = 0; bi < collision_buckets.size(); ++bi) {
                    const auto& cb = collision_buckets[bi];
                    RoundSortEntry* beg = sort_entries.data() + cb.offset;
                    if (cb.length == 2u) {
                        if (beg[1].seq_id < beg[0].seq_id) std::swap(beg[0], beg[1]);
                    } else {
                        std::sort(beg, beg + cb.length,
                                  [](const RoundSortEntry& a, const RoundSortEntry& b) noexcept {
                                      return a.seq_id < b.seq_id;
                                  });
                    }
                }
            }

            if (!buckets) {
                sort_range_spans_desc_deterministic(collision_buckets, sort_entries.size(), nthreads);

                round_bucket_count += collision_buckets.size();
                round_max_bucket = std::max(round_max_bucket, collision_buckets[0].length);
                for (const auto& cb : collision_buckets) {
                    if (cb.length <= 128) break;
                    ++round_large_buckets;
                }

                if (opts.enable_edge_validation && collision_buckets[0].length > detail::max_unsplit_bucket) {
                    size_t num_super = 0;
                    while (num_super < collision_buckets.size() &&
                           collision_buckets[num_super].length > detail::max_unsplit_bucket) {
                        ++num_super;
                    }
                    std::vector<RangeSpan> expanded;
                    expanded.reserve(collision_buckets.size() + num_super * 8);
                    if (parents) cache_parents(sort_entries, collision_buckets, 0, 1, num_super, !need_roots, false);
                    for (size_t bi = 0; bi < num_super; ++bi) {
                        const RangeSpan sp = collision_buckets[bi];
                        detail::slice_bucket(sp, sort_entries.data() + sp.offset,
                            [&](const auto& e) { return parents ? static_cast<IdT>(e.hash_key) : pruning_label(e.seq_id); },
                            [&](const auto& e) { return map_to_seq_id(e.seq_id); },
                            [&](const auto& e) { return provider.length(map_to_seq_id(e.seq_id)); }, expanded);
                    }
                    expanded.insert(expanded.end(),
                                    collision_buckets.begin() + static_cast<ptrdiff_t>(num_super),
                                    collision_buckets.end());
                    collision_buckets.swap(expanded);
                }
                num_spans = collision_buckets.size();
            }
            if (timing) timing->enter(LshRoundTiming::Validate);

            // Helper to deduplicate intra-wave `(min_u, max_u, cdiag >> 3)` tasks before DP execution (64-bit clean!)
            auto dedup_align_tasks = [&](std::vector<AlignTaskId>& tasks, int sort_threads) {
                if (tasks.size() < 2) return;
                struct KeyedTask {
                    uint64_t key;
                    AlignTaskId task;
                };
                std::vector<KeyedTask> kt(tasks.size());
                #pragma omp parallel for schedule(static) num_threads(sort_threads)
                for (size_t i = 0; i < tasks.size(); ++i) {
                    const auto& t = tasks[i];
                    const uint64_t lo = std::min(t.query_id, t.target_id);
                    const uint64_t hi = std::max(t.query_id, t.target_id);
                    const int32_t cdiag = (t.query_id < t.target_id) ? t.diag_hint : -t.diag_hint;
                    const uint64_t dbin = static_cast<uint64_t>(static_cast<uint16_t>((cdiag + 4) >> 3));
                    const uint64_t pair64 = (sizeof(IdT) == 4) ? ((lo << 32) | hi) : mix_seq_pair64(lo, hi);
                    const uint64_t h = simd::murmur3_fmix64(pair64, dbin * 0x9E3779B97F4A7C15ULL);
                    kt[i] = KeyedTask{h, t};
                }
                auto task_less = [](const AlignTaskId& a, const AlignTaskId& b) noexcept {
                    if (a.query_id != b.query_id) return a.query_id < b.query_id;
                    if (a.target_id != b.target_id) return a.target_id < b.target_id;
                    if (a.diag_hint != b.diag_hint) return a.diag_hint < b.diag_hint;
                    return a.band_width < b.band_width;
                };
                if (tasks.size() >= 8192 && sort_threads > 1) {
                    ips2ra::parallel::sort(
                        kt.begin(), kt.end(),
                        [](const KeyedTask& x) noexcept { return x.key; }, sort_threads);
                } else {
                    std::sort(kt.begin(), kt.end(),
                              [](const KeyedTask& a, const KeyedTask& b) noexcept { return a.key < b.key; });
                }
                // Collapse each equal-`key` run to its canonical minimum task (100% invariant to unstable parallel sort!)
                size_t wr = 0;
                size_t s = 0;
                while (s < kt.size()) {
                    size_t e = s + 1;
                    AlignTaskId best = kt[s].task;
                    while (e < kt.size() && kt[e].key == kt[s].key) {
                        if (task_less(kt[e].task, best)) best = kt[e].task;
                        ++e;
                    }
                    tasks[wr++] = best;
                    s = e;
                }
                tasks.resize(wr);
            };

            if (!opts.enable_edge_validation) {
                if (store) {
                    std::vector<OrderedEdge<IdT>> edges;
                    const auto flush = [&] {
                        if (!edges.empty()) opts.basin_executor->unite(edges.data(), edges.size(),
                                                                      uf_min_span_ratio, active_ids);
                        edges.clear();
                    };
                    for (const auto& span : collision_buckets) {
                        const IdT head = sort_entries[span.offset].seq_id;
                        for (uint32_t k = 1; k < span.length; ++k) {
                            edges.push_back({head, sort_entries[span.offset+k].seq_id});
                            if (edges.size() == BasinExecutor::window) flush();
                        }
                    }
                    flush();
                } else if (uf_min_span_ratio == 0.0f && !preserve_paths) {
                    #pragma omp parallel for schedule(dynamic, 64) num_threads(nthreads)
                    for (size_t bi = 0; bi < collision_buckets.size(); ++bi) {
                        const auto& span = collision_buckets[bi];
                        const IdT head_sub = sort_entries[span.offset].seq_id;
                        for (uint32_t k = 1; k < span.length; ++k) {
                            unite_sub(head_sub, sort_entries[span.offset + k].seq_id);
                        }
                    }
                } else {
                    for (size_t bi = 0; bi < collision_buckets.size(); ++bi) {
                        const auto& span = collision_buckets[bi];
                        const IdT head_sub = sort_entries[span.offset].seq_id;
                        for (uint32_t k = 1; k < span.length; ++k) {
                            unite_sub(head_sub, sort_entries[span.offset + k].seq_id);
                        }
                    }
                }
            } else {
                // Unified Wave-Synchronized LSH Edge Validation Pipeline (100% Algorithmic Symmetry across GPU & CPU!):
                // - Both GPU (`gpu_aligner != nullptr`) and Pure-CPU (`gpu_aligner == nullptr`) execute the exact same
                //   wave decomposition, canonical task deduplication, and deterministic task-order wave-end union +
                //   `lsh_verified_edges` collection!
                // - On GPU: double-buffers CPU bucket pre-filtering of Wave `w` concurrently with Multi-GPU SW of Wave `w - 1`.
                // - On CPU: schedules deduplicated wave tasks across 64 cores via an LPT index permutation (preserving L1
                //   query reuse & eliminating stragglers) WITHOUT non-deterministic intra-wave `ru == rv` short-circuits,
                //   guaranteeing identical homology basin chord density for FinalCluster Dynamic Set-Cover!
                const size_t nb = num_spans;
                bool gpu_is_streaming = false;
#ifdef YCLUST_HAS_CUDA
                if (gpu_aligner != nullptr) {
                    gpu_is_streaming = static_cast<CudaBatchAligner*>(gpu_aligner)->is_streaming();
                }
#endif
                const size_t num_waves =
                    (prof.fast_mode || sub_n < 5000000ULL || nb < 32768 ||
                     prof.similarity >= 0.85f || sub_n >= 50000000ULL)
                        ? 1
                        : 4;
                const bool async_gpu_double_buf = (gpu_aligner != nullptr && num_waves > 1 && !gpu_is_streaming);
                const int filter_threads =
                    (async_gpu_double_buf && nthreads > 12) ? (nthreads - 6) : nthreads;
#ifdef YCLUST_HAS_CUDA
                if (gpu_aligner != nullptr) {
                    static_cast<CudaBatchAligner*>(gpu_aligner)->set_host_helper_threads(
                        async_gpu_double_buf ? 8 : 0);
                    static_cast<CudaBatchAligner*>(gpu_aligner)->set_fail_span_mode(
                        (neg_cache != nullptr && root_neg_cache != nullptr) ? 1u : 0u);
                }
#endif
                struct WaveBuf {
                    std::vector<AlignTaskId> tasks;
                    std::vector<AlignPairResult> results;
                };
                WaveBuf bufs[2];
                WaveBuf* bg_wb = nullptr;
                std::thread bg_gpu_thread;
                double align_only_wall_s = 0.0;

                auto edge_order = [&](const VerEdgeId& a, const VerEdgeId& b) noexcept {
                    const uint32_t lua = provider.length(a.u);
                    const uint32_t lva = provider.length(a.v);
                    const uint32_t da = (lua > lva) ? (lua - lva) : (lva - lua);
                    const uint32_t lub = provider.length(b.u);
                    const uint32_t lvb = provider.length(b.v);
                    const uint32_t db = (lub > lvb) ? (lub - lvb) : (lvb - lub);
                    if (da != db) return da < db;
                    if (a.u != b.u) return a.u < b.u;
                    if (a.v != b.v) return a.v < b.v;
                    return a.id_q15 > b.id_q15;
                };

                auto sort_edge_range_deterministic = [&](VerEdgeId* ptr, size_t len) {
                    if (len < 2) return;
                    if (len >= 16384 && (cc || nthreads > 1)) {
                        struct KeyedVerEdge {
                            uint64_t key;
                            VerEdgeId e;
                        };
                        std::vector<KeyedVerEdge> kv(len);
                        #pragma omp parallel for schedule(static) num_threads(nthreads)
                        for (size_t k = 0; k < len; ++k) {
                            const auto& e = ptr[k];
                            const uint32_t lu = provider.length(e.u);
                            const uint32_t lv = provider.length(e.v);
                            const uint32_t d = std::min<uint32_t>(65535u, (lu > lv) ? (lu - lv) : (lv - lu));
                            kv[k] = KeyedVerEdge{(static_cast<uint64_t>(d) << 48) |
                                                     ((static_cast<uint64_t>(e.u) & 0xFFFFFFFFULL) << 16) |
                                                     (static_cast<uint64_t>(e.v) & 0xFFFFULL),
                                                 e};
                        }
                        ips2ra::parallel::sort(
                            kv.begin(), kv.end(), [](const KeyedVerEdge& x) noexcept { return x.key; }, nthreads);

                        std::vector<RangeSpan> tie_runs;
                        size_t s = 0;
                        while (s < kv.size()) {
                            size_t e = s + 1;
                            while (e < kv.size() && kv[e].key == kv[s].key) ++e;
                            if (e - s > 1) {
                                tie_runs.push_back(RangeSpan::checked(s, e - s));
                            }
                            s = e;
                        }
                        #pragma omp parallel for schedule(static) num_threads(nthreads)
                        for (size_t k = 0; k < len; ++k) {
                            ptr[k] = kv[k].e;
                        }
                        std::vector<KeyedVerEdge>().swap(kv);

                        if (!tie_runs.empty()) {
                            #pragma omp parallel for schedule(dynamic, 64) num_threads(nthreads)
                            for (size_t ri = 0; ri < tie_runs.size(); ++ri) {
                                VerEdgeId* rb = ptr + tie_runs[ri].offset;
                                std::sort(rb, rb + tie_runs[ri].length, edge_order);
                            }
                        }
                    } else {
                        std::sort(ptr, ptr + len, edge_order);
                    }
                };

                auto commit_edge_slice = [&](const VerEdgeId* ptr, size_t len) {
                    // Local CC uses monotone atomic links. The set of edges
                    // retained for FinalCluster still follows the global order.
                    if (teams) {
                        // CC needs every edge, even past the inheritance cap.
                        const size_t first = lane.connections.size();
                        lane.connections.resize(first + len);
                        #pragma omp parallel for schedule(static) num_threads(nthreads) if(len >= 16384)
                        for (size_t k = 0; k < len; ++k)
                            lane.connections[first + k] = {lookup_sub_idx(ptr[k].u), lookup_sub_idx(ptr[k].v)};
                        if (!collect_verified_edges || lsh_verified_edges.size() >= max_verified_edges) return;
                    } else if (cc && !store) {
                        #pragma omp parallel for schedule(static) num_threads(nthreads) if(len >= 16384)
                        for (size_t k = 0; k < len; ++k) {
                            const auto& e = ptr[k];
                            if (e.u != e.v) unite_sub(lookup_sub_idx(e.u), lookup_sub_idx(e.v));
                        }
                        if (!collect_verified_edges || flushed_edges + lsh_verified_edges.size() >= max_verified_edges)
                            return;
                    }
                    std::vector<OrderedEdge<IdT>> ordered;
                    const bool split = opts.basin_executor != nullptr && !teams;
                    if (split) ordered.reserve(std::min(len, BasinExecutor::window));
                    const auto commit = [&] {
                        if (ordered.empty()) return;
                        if (sharded_subset) {
                            // MPI receives SW endpoints in original coordinates.
                            // Translate the entire commit window before touching CC.
                            std::vector<IdT> ids(2*ordered.size());
                            for (size_t i = 0; i < ordered.size(); ++i) {
                                ids[2*i] = ordered[i].u;
                                ids[2*i+1] = ordered[i].v;
                            }
                            cascade->translate(ids.data(), ids.size());
                            for (size_t i = 0; i < ordered.size(); ++i)
                                ordered[i] = {ids[2*i], ids[2*i+1]};
                        }
                        opts.basin_executor->unite(ordered.data(), ordered.size(),
                                                   uf_min_span_ratio, active_ids);
                        ordered.clear();
                    };
                    IdT prev_u = kInvId;
                    IdT prev_v = kInvId;
                    bool has_prev = false;
                    for (size_t k = 0; k < len; ++k) {
                        const auto& ve = ptr[k];
                        if (ve.u == ve.v) continue;
                        if (has_prev && ve.u == prev_u && ve.v == prev_v) continue;
                        prev_u = ve.u;
                        prev_v = ve.v;
                        has_prev = true;
                        if (split) {
                            if (sharded_subset) ordered.push_back({ve.u, ve.v});
                            else ordered.push_back({lookup_sub_idx(ve.u), lookup_sub_idx(ve.v)});
                            if (ordered.size() == BasinExecutor::window) commit();
                        } else if (!cc) {
                            unite_sub(lookup_sub_idx(ve.u), lookup_sub_idx(ve.v));
                        }
                        if (collect_verified_edges && flushed_edges + lsh_verified_edges.size() < max_verified_edges) {
                            lsh_verified_edges.push_back(ve);
                            if (split && lsh_verified_edges.size() == BasinExecutor::window) flush_retained();
                        }
                    }
                    commit();
                };

                auto apply_deterministic_unions = [&](std::vector<VerEdgeId>& edges) {
                    if (edges.empty()) return;
                    if (cc && (!collect_verified_edges ||
                               flushed_edges + lsh_verified_edges.size() >= max_verified_edges)) {
                        commit_edge_slice(edges.data(), edges.size());
                        return;
                    }

                    // Ultra-scale memory-bounded deterministic path (`>= 16M` accepted edges on `>= 50M` datasets,
                    // e.g. 286M ungapped edges in 707M Round 0): partition into 16 ascending `|len(u) - len(v)|`
                    // bins first so `KeyedVerEdge` allocates at most 1 bin at a time, while preserving 100% `-t` bit-exactness!
                    if (sub_n >= 50000000ULL && edges.size() >= 16777216ULL) {
                        constexpr size_t kDeltaBins = 16;
                        auto delta_bin16 = [](uint32_t d) noexcept -> size_t {
                            if (d < 4u) return static_cast<size_t>(d);
                            if (d < 8u) return 4u + ((d - 4u) >> 1u);
                            if (d < 16u) return 6u + ((d - 8u) >> 2u);
                            if (d < 32u) return 8u + ((d - 16u) >> 3u);
                            if (d < 64u) return 10u + ((d - 32u) >> 4u);
                            if (d < 128u) return 12u + ((d - 64u) >> 5u);
                            return (d < 256u) ? 14u : 15u;
                        };

                        std::vector<std::array<size_t, kDeltaBins>> th_hist(static_cast<size_t>(nthreads));
                        for (auto& h : th_hist) h.fill(0);

                        #pragma omp parallel num_threads(nthreads)
                        {
                            auto& my_h = th_hist[static_cast<size_t>(omp_get_thread_num())];
                            #pragma omp for schedule(static)
                            for (size_t k = 0; k < edges.size(); ++k) {
                                const auto& e = edges[k];
                                const uint32_t lu = provider.length(e.u);
                                const uint32_t lv = provider.length(e.v);
                                const uint32_t d = (lu > lv) ? (lu - lv) : (lv - lu);
                                ++my_h[delta_bin16(d)];
                            }
                        }

                        std::array<size_t, kDeltaBins + 1> bin_off{};
                        std::vector<std::array<size_t, kDeltaBins>> th_off(static_cast<size_t>(nthreads));
                        size_t running = 0;
                        for (size_t b = 0; b < kDeltaBins; ++b) {
                            bin_off[b] = running;
                            for (int t = 0; t < nthreads; ++t) {
                                th_off[static_cast<size_t>(t)][b] = running;
                                running += th_hist[static_cast<size_t>(t)][b];
                            }
                        }
                        bin_off[kDeltaBins] = running;

                        std::vector<VerEdgeId> bucketed(edges.size());
                        #pragma omp parallel num_threads(nthreads)
                        {
                            auto& my_w = th_off[static_cast<size_t>(omp_get_thread_num())];
                            #pragma omp for schedule(static)
                            for (size_t k = 0; k < edges.size(); ++k) {
                                VerEdgeId e = edges[k];
                                if (e.u > e.v) std::swap(e.u, e.v);
                                const uint32_t lu = provider.length(e.u);
                                const uint32_t lv = provider.length(e.v);
                                const uint32_t d = (lu > lv) ? (lu - lv) : (lv - lu);
                                bucketed[my_w[delta_bin16(d)]++] = e;
                            }
                        }
                        std::vector<VerEdgeId>().swap(edges);

                        for (size_t b = 0; b < kDeltaBins; ++b) {
                            const size_t b_lo = bin_off[b];
                            const size_t b_hi = bin_off[b + 1];
                            if (b_lo == b_hi) continue;
                            sort_edge_range_deterministic(bucketed.data() + b_lo, b_hi - b_lo);
                            commit_edge_slice(bucketed.data() + b_lo, b_hi - b_lo);
                        }
                        return;
                    }

                    sort_edge_range_deterministic(edges.data(), edges.size());
                    commit_edge_slice(edges.data(), edges.size());
                };

                auto apply_wave_results = [&](WaveBuf& wb) {
                    const size_t cnt = wb.tasks.size();
                    if (cnt == 0) return;

                    // 1. Collect accepted wave edges (parallelized for large waves) & apply UF unions
                    std::vector<VerEdgeId> acc_edges;
                    if (cnt >= 262144 && nthreads > 1) {
                        std::vector<std::vector<VerEdgeId>> th_acc(static_cast<size_t>(nthreads));
                        #pragma omp parallel num_threads(nthreads)
                        {
                            auto& loc = th_acc[static_cast<size_t>(omp_get_thread_num())];
                            #pragma omp for schedule(static)
                            for (size_t k = 0; k < cnt; ++k) {
                                if (!wb.results[k].passed) continue;
                                IdT u = wb.tasks[k].query_id;
                                IdT v = wb.tasks[k].target_id;
                                if (u > v) std::swap(u, v);
                                loc.push_back(VerEdgeId{u, v, pack_identity_q15(wb.results[k].identity), 0});
                            }
                        }
                        std::vector<size_t> acc_off(static_cast<size_t>(nthreads + 1), 0);
                        for (int t = 0; t < nthreads; ++t) {
                            acc_off[static_cast<size_t>(t + 1)] =
                                acc_off[static_cast<size_t>(t)] + th_acc[static_cast<size_t>(t)].size();
                        }
                        acc_edges.resize(acc_off[static_cast<size_t>(nthreads)]);
                        #pragma omp parallel for schedule(static, 1) num_threads(nthreads)
                        for (int t = 0; t < nthreads; ++t) {
                            const auto& loc = th_acc[static_cast<size_t>(t)];
                            if (!loc.empty()) {
                                std::copy(loc.begin(), loc.end(), acc_edges.begin() + static_cast<ptrdiff_t>(acc_off[static_cast<size_t>(t)]));
                            }
                        }
                    } else {
                        acc_edges.reserve(cnt / 16 + 64);
                        for (size_t k = 0; k < cnt; ++k) {
                            if (!wb.results[k].passed) continue;
                            IdT u = wb.tasks[k].query_id;
                            IdT v = wb.tasks[k].target_id;
                            if (u > v) std::swap(u, v);
                            acc_edges.push_back(VerEdgeId{
                                u, v, pack_identity_q15(wb.results[k].identity), 0});
                        }
                    }
                    const uint64_t wave_accepted = acc_edges.size();
                    apply_deterministic_unions(acc_edges);

                    const bool used_rn_mode =
                        (!is_final_pass || prof.similarity >= 0.80f || prof.similarity < 0.62f);
                    // 2. Deterministic L2-striped negative cache updates (100% invariant to `nthreads`!)
                    if (neg_cache != nullptr && cnt <= (2ULL << neg_log2)) {
                        std::vector<PrecompNegSlot> neg_slots;
                        const auto record_roots = [&](auto& slots, size_t k, IdT ru, IdT rv) {
                            if (ru == rv) return;
                            const auto [rs, tag] = root_neg_cache->compute_tag(ru, rv, wb.tasks[k].diag_hint);
                            slots.push_back(PrecompNegSlot{static_cast<uint32_t>(rs), 1, tag});
                        };
                        const auto collect_negative = [&](auto& slots, size_t k, auto&& roots) {
                            const auto& result = wb.results[k];
                            if (result.passed) return;
                            const IdT u = wb.tasks[k].query_id, v = wb.tasks[k].target_id;
                            const auto [ns, fp] = neg_cache->compute_entry(u, v, wb.tasks[k].diag_hint);
                            slots.push_back(PrecompNegSlot{static_cast<uint32_t>(ns), 0, fp});
                            if (!root_neg_cache || (!used_rn_mode && result.aligned_cols == 0)) return;
                            const auto lu = std::max<uint32_t>(1u, provider.length(u));
                            const auto lv = std::max<uint32_t>(1u, provider.length(v));
                            const float min_c = std::min(static_cast<float>(result.q_aligned_span) / lu,
                                                         static_cast<float>(result.t_aligned_span) / lv);
                            if (result.identity < prof.similarity - 0.22f || min_c < prof.coverage - 0.22f) {
                                if (sharded_subset) roots(u,v);
                                else roots(lookup_sub_idx(u), lookup_sub_idx(v));
                            }
                        };
                        if (root_neg_cache && (parents || preserve_paths || sharded_subset)) {
                            // Fetch only failed pairs which will actually consult the root cache.
                            // Both caches are independent. Preserve task order within each one.
                            std::vector<IdT> keys, values;
                            std::vector<size_t> tasks;
                            const auto flush = [&] {
                                if (keys.empty()) return;
                                values.resize(keys.size());
                                if (sharded_subset) cascade->translate(keys.data(), keys.size());
                                if (parents) parents->roots(keys.data(), values.data(), keys.size(), preserve_paths);
                                else for (size_t i = 0; i < keys.size(); ++i)
                                    values[i] = preserve_paths ? find_ordered(keys[i]) : find_read(keys[i]);
                                for (size_t i = 0; i < tasks.size(); ++i)
                                    record_roots(neg_slots, tasks[i], values[2*i], values[2*i+1]);
                                tasks.clear();
                                keys.clear();
                            };
                            for (size_t k = 0; k < cnt; ++k) {
                                collect_negative(neg_slots, k, [&](IdT u, IdT v) {
                                    keys.push_back(u);
                                    keys.push_back(v);
                                    tasks.push_back(k);
                                });
                                if (keys.size() == parent_batch) flush();
                            }
                            flush();
                        } else {
                            const auto collect_local = [&](auto& slots, size_t k) {
                                collect_negative(slots, k, [&](IdT u, IdT v) {
                                    const IdT ru = find_read(u);
                                    const IdT rv = find_read(v);
                                    record_roots(slots, k, ru, rv);
                                });
                            };
                            if (cnt >= 16384 && nthreads > 1) {
                                std::vector<std::vector<PrecompNegSlot>> th_neg(static_cast<size_t>(nthreads));
                                #pragma omp parallel num_threads(nthreads)
                                {
                                    auto& loc = th_neg[omp_get_thread_num()];
                                    #pragma omp for schedule(static)
                                    for (size_t k = 0; k < cnt; ++k) collect_local(loc, k);
                                }
                                size_t total = 0;
                                for (const auto& v : th_neg) total += v.size();
                                neg_slots.reserve(total);
                                for (const auto& v : th_neg) neg_slots.insert(neg_slots.end(), v.begin(), v.end());
                            } else {
                                neg_slots.reserve(cnt);
                                for (size_t k = 0; k < cnt; ++k) collect_local(neg_slots, k);
                            }
                        }
                        record_negatives(neg_slots);
                    }

                    round_vst.pairs_banded_accepted += wave_accepted;
                    round_vst.validated_edges += wave_accepted;
                    wb.tasks.clear();
                };

                // A pass-local index addresses the component table. AAStore,
                // alignment and retained edges always use the original ID.
                const auto make_disk_bucket = [&](size_t i, std::vector<BucketItemId>& items) {
                    const auto& span = collision_buckets[i];
                    const size_t hc = span.head_count;
                    items.resize(hc + span.length);
                    for (size_t j = 0; j < items.size(); ++j) {
                        const auto& e = sort_entries[j < hc ? span.head_offset+j : span.offset+j-hc];
                        const auto id = map_to_seq_id(e.seq_id);
                        items[j] = BucketItemId{id, find_read(e.seq_id), provider.compact_length(id), e.pos16};
                    }
                };
                const bool staged_disk = provider.disk_schedule() && raw_lsh_wave(sub_n, r_band, num_waves);
                std::optional<ScanSource> gathered;
                std::optional<SeqProvider> cached_input;
                std::optional<AnchorEdgeValidatorT<IdT>> cached_validator;
                if (provider.disk_schedule()) {
                    if (buckets || batched || gpu_aligner || parents || !cc || opts.lsh_executor)
                        throw std::invalid_argument("AAStore disk scheduling requires CPU CC with sequential LSH rounds");
                    if (!staged_disk) {
                        gathered.emplace(provider);
                        aa_window::gather_partition<IdT>(*gathered, provider, prof, nb, num_waves,
                                                        nthreads, round, part, make_disk_bucket);
                        cached_input.emplace(*gathered, 1, true);
                        cached_validator.emplace(prof, *cached_input, neg_cache.get(), root_neg_cache.get());
                    }
                }
                const auto& wave_validator = cached_validator ? *cached_validator : validator;
                auto run_cpu_wave_align = [&](WaveBuf& wb) {
                    const size_t cnt = wb.tasks.size();
                    if (cnt == 0) return;
                    wb.results.resize(cnt);
                    const FailSpanMode fmode =
                        (neg_cache != nullptr && root_neg_cache != nullptr &&
                         (!is_final_pass || prof.similarity >= 0.80f || prof.similarity < 0.62f) &&
                         cnt <= (2ULL << neg_log2))
                            ? FailSpanMode::RootNegOnly
                            : FailSpanMode::None;
                    // For intermediate identities in the last pass, failed
                    // alignments with nonzero aligned_cols can update the
                    // root cache. Keep the CPU packet layout: re-packing can
                    // move a tail pair between SIMD screening and exact SW.
                    const bool layout_sensitive = root_neg_cache && fmode == FailSpanMode::None &&
                                                  cnt <= (2ULL << neg_log2);
                    if (opts.lsh_executor && !layout_sensitive) {
                        opts.lsh_executor->evaluate(wb.tasks.data(), wb.results.data(), cnt,
                            prof.similarity, prof.coverage, lsh_cov_mode, fmode);
                    } else {
                        align::align_banded_batch_provider_simd(
                            cached_input ? *cached_input : provider, wb.tasks.data(), wb.results.data(), cnt,
                            prof.similarity, prof.coverage, lsh_cov_mode, fmode, nthreads, batched ? 32 : requested_threads);
                    }
                };

                const auto t_pipe0 = std::chrono::steady_clock::now();
                for (size_t w = 0; w < num_waves; ++w) {
                    WaveBuf& cur_buf = bufs[w & 1];
                    cur_buf.tasks.clear();

                    // 1. Filter Wave `w` on CPU (runs concurrently with `bg_gpu_thread` on Wave `w - 1` when GPU is active!)
                    std::vector<std::vector<AlignTaskId>> thread_dp_tasks(static_cast<size_t>(filter_threads));
                    std::vector<std::vector<VerEdgeId>> thread_ungapped(static_cast<size_t>(filter_threads));

                    std::vector<DeferredNegCacheUpdateT<IdT>> distributed_updates;
                    std::vector<VerEdgeId> staged_aligned;
                    if (staged_disk) {
                        const auto mode = provider.read_schedule();
                        if (mode == ReadSchedule::Scan || mode == ReadSchedule::Ready || mode == ReadSchedule::Disk) {
                            aa_window::scan_wave<IdT>(provider, prof, nb, nthreads, requested_threads,
                                round, part, make_disk_bucket, thread_ungapped, staged_aligned, round_vst,
                                align_only_wall_s, mode != ReadSchedule::Scan, mode == ReadSchedule::Disk);
                        } else {
                            aa_window::stream<IdT>(provider, prof, nb, nthreads, requested_threads,
                                round, part, make_disk_bucket, thread_ungapped, staged_aligned, round_vst, align_only_wall_s);
                        }
                    } else if (buckets) {
                        const size_t remaining = collect_verified_edges
                            ? max_verified_edges - flushed_edges - lsh_verified_edges.size() : 0;
                        buckets->filter(w, num_waves, neg_cache.get(), root_neg_cache.get(),
                            FilteredWave<IdT>{cur_buf.tasks, thread_ungapped[0],
                                              distributed_updates, round_vst,
                                              remaining, flushed_edges, align_only_wall_s});
                    } else {
                        const size_t wave_buckets = (w < nb) ? ((nb - 1 - w) / num_waves + 1) : 0;
                        // Unsorted waves need stable packet order. Use numbered
                        // blocks so that threads can still share the largest
                        // buckets at the beginning of the sorted span list.
                        constexpr size_t block_buckets = 64;
                        const bool raw_blocks = batched && raw_lsh_wave(sub_n, r_band, num_waves);
                        if (raw_blocks)
                            thread_dp_tasks.resize((wave_buckets + block_buckets - 1) / block_buckets);
                        const bool flat = part == 0 && w == 0;
                        const bool cached = parents || (preserve_paths && !flat);
                        if (cached) cache_parents(sort_entries, collision_buckets, w, num_waves, nb, flat, preserve_paths);
                        #pragma omp parallel num_threads(filter_threads)
                        {
                            const size_t tid = static_cast<size_t>(omp_get_thread_num());
                            auto& my_ungapped = thread_ungapped[tid];
                            EdgeValidatorWorkspaceT<IdT>& vws = thread_vws[tid];
                            vws.defer_neg_cache_writes = (neg_cache != nullptr);
                            vws.deferred_neg_updates.clear();
                            std::vector<BucketItemId> bucket_items;
                            std::vector<VerEdgeId> ungapped_edges;
                            EdgeValidationStats local_vst{};

                            const auto visit_bucket = [&](size_t wi, auto& my_tasks) {
                                const size_t bi = w + wi * num_waves;
                                const auto& span = collision_buckets[bi];
                                const uint32_t hc = span.head_count;
                                bucket_items.resize(hc + span.length);
                                for (uint32_t h = 0; h < hc; ++h) {
                                    const auto& se = sort_entries[span.head_offset + h];
                                    const IdT sub_idx = se.seq_id;
                                    const IdT real_seq_id = map_to_seq_id(sub_idx);
                                    bucket_items[h] = BucketItemId{
                                        real_seq_id,
                                        cached ? static_cast<IdT>(se.hash_key) : find_read(sub_idx),
                                        provider.compact_length(real_seq_id),
                                        se.pos16};
                                }
                                for (uint32_t k = 0; k < span.length; ++k) {
                                    const auto& se = sort_entries[span.offset + k];
                                    const IdT sub_idx = se.seq_id;
                                    const IdT real_seq_id = map_to_seq_id(sub_idx);
                                    bucket_items[hc + k] = BucketItemId{
                                        real_seq_id,
                                        cached ? static_cast<IdT>(se.hash_key) : find_read(sub_idx),
                                        provider.compact_length(real_seq_id),
                                        se.pos16};
                                }

                                ungapped_edges.clear();
                                vws.cur_bucket_ord = static_cast<uint32_t>(wi);
                                vws.cur_local_neg_seq = 0;
                                const size_t before_dp = my_tasks.size();
                                local_vst += wave_validator.collect_gpu_tasks(
                                    bucket_items.data(), bucket_items.size(), vws, ungapped_edges, my_tasks);
                                local_vst.pairs_banded_dp -= (my_tasks.size() - before_dp);

                                if (!ungapped_edges.empty()) {
                                    my_ungapped.insert(my_ungapped.end(), ungapped_edges.begin(), ungapped_edges.end());
                                }
                            };
                            if (raw_blocks) {
                                #pragma omp for schedule(dynamic, 1)
                                for (size_t block = 0; block < thread_dp_tasks.size(); ++block) {
                                    const size_t begin = block * block_buckets;
                                    const size_t end = std::min(begin + block_buckets, wave_buckets);
                                    for (size_t wi = begin; wi < end; ++wi)
                                        visit_bucket(wi, thread_dp_tasks[block]);
                                }
                            } else {
                                #pragma omp for schedule(dynamic, 1)
                                for (size_t wi = 0; wi < wave_buckets; ++wi)
                                    visit_bucket(wi, thread_dp_tasks[tid]);
                            }

                            #pragma omp critical
                            {
                                round_vst += local_vst;
                            }
                        }
                    }

                    size_t wave_ungapped_cnt = 0;
                    for (const auto& v : thread_ungapped) wave_ungapped_cnt += v.size();
                    if (wave_ungapped_cnt > 0) {
                        std::vector<VerEdgeId> all_ungapped;
                        if (sub_n >= 50000000ULL && wave_ungapped_cnt >= 16777216ULL &&
                            (cc || filter_threads > 1)) {
                            // Parallel prefix-sum scatter directly into 16-bucket deterministic `apply_deterministic_unions`
                            std::vector<size_t> ug_off(static_cast<size_t>(filter_threads + 1), 0);
                            for (int t = 0; t < filter_threads; ++t) {
                                ug_off[static_cast<size_t>(t + 1)] =
                                    ug_off[static_cast<size_t>(t)] + thread_ungapped[static_cast<size_t>(t)].size();
                            }
                            all_ungapped.resize(wave_ungapped_cnt);
                            #pragma omp parallel for schedule(static, 1) num_threads(filter_threads)
                            for (int t = 0; t < filter_threads; ++t) {
                                auto& v = thread_ungapped[static_cast<size_t>(t)];
                                size_t dst = ug_off[static_cast<size_t>(t)];
                                for (VerEdgeId ve : v) {
                                    if (ve.u > ve.v) std::swap(ve.u, ve.v);
                                    all_ungapped[dst++] = ve;
                                }
                                std::vector<VerEdgeId>().swap(v);
                            }
                            apply_deterministic_unions(all_ungapped);
                        } else {
                            all_ungapped.reserve(wave_ungapped_cnt);
                            for (auto& v : thread_ungapped) {
                                for (VerEdgeId ve : v) {
                                    if (ve.u > ve.v) std::swap(ve.u, ve.v);
                                    all_ungapped.push_back(ve);
                                }
                                std::vector<VerEdgeId>().swap(v);
                            }
                            if (all_ungapped.size() >= 8192 && filter_threads > 1) {
                                if constexpr (sizeof(IdT) == 4) {
                                    ips2ra::parallel::sort(
                                        all_ungapped.begin(), all_ungapped.end(),
                                        [](const VerEdgeId& e) noexcept {
                                            return (static_cast<uint64_t>(e.u) << 32) | static_cast<uint64_t>(e.v);
                                        },
                                        filter_threads);
                                } else {
                                    ips2ra::parallel::sort(
                                        all_ungapped.begin(), all_ungapped.end(),
                                        [](const VerEdgeId& e) noexcept { return static_cast<uint64_t>(e.u); },
                                        filter_threads);
                                    std::vector<RangeSpan> u_runs;
                                    collect_runs_ge2(
                                        all_ungapped,
                                        [](const VerEdgeId& e) noexcept { return e.u; },
                                        u_runs);
                                    #pragma omp parallel for schedule(dynamic, 64) num_threads(filter_threads)
                                    for (size_t ri = 0; ri < u_runs.size(); ++ri) {
                                        auto beg = all_ungapped.begin() + static_cast<ptrdiff_t>(u_runs[ri].offset);
                                        auto end = beg + static_cast<ptrdiff_t>(u_runs[ri].length);
                                        std::sort(beg, end, [](const VerEdgeId& a, const VerEdgeId& b) noexcept {
                                            return (a.v != b.v) ? (a.v < b.v) : (a.id_q15 > b.id_q15);
                                        });
                                    }
                                }
                            } else {
                                std::sort(all_ungapped.begin(), all_ungapped.end(),
                                          [](const VerEdgeId& a, const VerEdgeId& b) {
                                              if (a.u != b.u) return a.u < b.u;
                                              if (a.v != b.v) return a.v < b.v;
                                              return a.id_q15 > b.id_q15;
                                          });
                            }
                            size_t u_wr = 0;
                            for (size_t k = 0; k < all_ungapped.size(); ++k) {
                                if (u_wr > 0 && all_ungapped[k].u == all_ungapped[u_wr - 1].u &&
                                    all_ungapped[k].v == all_ungapped[u_wr - 1].v) {
                                    if (all_ungapped[k].id_q15 > all_ungapped[u_wr - 1].id_q15) {
                                        all_ungapped[u_wr - 1].id_q15 = all_ungapped[k].id_q15;
                                    }
                                    continue;
                                }
                                all_ungapped[u_wr++] = all_ungapped[k];
                            }
                            all_ungapped.resize(u_wr);
                            apply_deterministic_unions(all_ungapped);
                        }
                    }

                    // No window can publish its own edges early. Commit only
                    // after the live wave's complete ungapped edge stream.
                    if (!staged_aligned.empty()) apply_deterministic_unions(staged_aligned);
                    size_t wave_task_cnt = cur_buf.tasks.size();
                    for (const auto& v : thread_dp_tasks) wave_task_cnt += v.size();
                    if (wave_task_cnt > 0) {
                        if (!buckets && wave_task_cnt >= 8192ULL && filter_threads > 1) {
                            std::vector<size_t> tk_off(thread_dp_tasks.size() + 1, 0);
                            for (size_t t = 0; t < thread_dp_tasks.size(); ++t) {
                                tk_off[t + 1] = tk_off[t] + thread_dp_tasks[t].size();
                            }
                            cur_buf.tasks.resize(wave_task_cnt);
                            #pragma omp parallel for schedule(static, 1) num_threads(filter_threads)
                            for (size_t t = 0; t < thread_dp_tasks.size(); ++t) {
                                auto& v = thread_dp_tasks[t];
                                if (!v.empty()) {
                                    std::copy(v.begin(), v.end(),
                                              cur_buf.tasks.begin() + static_cast<ptrdiff_t>(tk_off[static_cast<size_t>(t)]));
                                    std::vector<AlignTaskId>().swap(v);
                                }
                            }
                        } else if (!buckets) {
                            cur_buf.tasks.reserve(wave_task_cnt);
                            for (auto& v : thread_dp_tasks) {
                                cur_buf.tasks.insert(cur_buf.tasks.end(), v.begin(), v.end());
                                std::vector<AlignTaskId>().swap(v);
                            }
                        }
                        // On >=50M single-band (`r_band == 1`) rounds, intra-round task duplicate rate is <0.1%
                        // (empirically 0.09% on 707M), whereas sorting 312M..648M KeyedTasks costs 7.5..15.6 GiB & ~30s/round!
                        if (!raw_lsh_wave(sub_n, r_band, num_waves)) {
                            dedup_align_tasks(cur_buf.tasks, filter_threads);
                        }
                        round_vst.pairs_banded_dp += cur_buf.tasks.size();
                    }

                    // 2. Join previous GPU wave `w - 1` (if active) and apply its UF unions & negative cache updates!
                    if (bg_gpu_thread.joinable()) {
                        const auto t_wait0 = std::chrono::steady_clock::now();
                        bg_gpu_thread.join();
                        apply_wave_results(*bg_wb);
                        bg_wb = nullptr;
                        align_only_wall_s += std::chrono::duration<double>(
                            std::chrono::steady_clock::now() - t_wait0).count();
                    }

                    // 2b. Deterministically commit diagonal-filter negative cache rejects from Wave `w`
                    if (neg_cache != nullptr) {
                        size_t def_cnt = distributed_updates.size();
                        for (const auto& ws : thread_vws) def_cnt += ws.deferred_neg_updates.size();
                        if (def_cnt > 0 && def_cnt <= (2ULL << neg_log2)) {
                            using DefUpd = DeferredNegCacheUpdateT<IdT>;
                            auto all_def = std::move(distributed_updates);
                            all_def.reserve(def_cnt);
                            for (auto& ws : thread_vws) {
                                auto& dv = ws.deferred_neg_updates;
                                all_def.insert(all_def.end(), dv.begin(), dv.end());
                                dv.clear();
                            }
                            if (all_def.size() >= 8192 && nthreads > 1) {
                                ips2ra::parallel::sort(
                                    all_def.begin(), all_def.end(),
                                    [](const DefUpd& u) noexcept { return u.order_key; }, nthreads);
                            } else {
                                std::sort(all_def.begin(), all_def.end(),
                                          [](const DefUpd& x, const DefUpd& y) noexcept {
                                              return x.order_key < y.order_key;
                                          });
                            }
                            std::vector<PrecompNegSlot> def_slots(all_def.size());
                            #pragma omp parallel for schedule(static) num_threads(nthreads) if(all_def.size() >= 8192 && nthreads > 1)
                            for (size_t k = 0; k < all_def.size(); ++k) {
                                const auto& u = all_def[k];
                                if (u.is_root == 0) {
                                    const auto [ns, nfp] = neg_cache->compute_entry(u.a, u.b, u.diag);
                                    def_slots[k] = PrecompNegSlot{static_cast<uint32_t>(ns), 0, nfp};
                                } else {
                                    const auto [rs, rtag] = root_neg_cache->compute_tag(u.a, u.b, u.diag);
                                    def_slots[k] = PrecompNegSlot{static_cast<uint32_t>(rs), 1, rtag};
                                }
                            }
                            record_negatives(def_slots);
                        } else if (def_cnt > 0) {
                            for (auto& ws : thread_vws) ws.deferred_neg_updates.clear();
                        }
                    }

                    // 3. Dispatch current wave `w` (async GPU double-buffer vs synchronous final GPU wave / Pure-CPU wave)
                    if (!cur_buf.tasks.empty()) {
                        if constexpr (sizeof(IdT) == 4) {
                            if (gpu_aligner != nullptr) {
                                cur_buf.results.resize(cur_buf.tasks.size());
                                if (async_gpu_double_buf && (w + 1 < num_waves)) {
                                    WaveBuf* wbp = &cur_buf;
                                    bg_wb = wbp;
                                    bg_gpu_thread = std::thread([gpu_aligner, wbp]() {
                                        gpu_aligner->align_batch(
                                            wbp->tasks.data(), wbp->results.data(), wbp->tasks.size());
                                    });
                                } else {
#ifdef YCLUST_HAS_CUDA
                                    static_cast<CudaBatchAligner*>(gpu_aligner)->set_host_helper_threads(0);
#endif
                                    const auto t_last0 = std::chrono::steady_clock::now();
                                    gpu_aligner->align_batch(
                                        cur_buf.tasks.data(), cur_buf.results.data(), cur_buf.tasks.size());
                                    apply_wave_results(cur_buf);
                                    align_only_wall_s += std::chrono::duration<double>(
                                        std::chrono::steady_clock::now() - t_last0).count();
                                }
                            } else {
                                const auto t_cpu0 = std::chrono::steady_clock::now();
                                run_cpu_wave_align(cur_buf);
                                apply_wave_results(cur_buf);
                                align_only_wall_s += std::chrono::duration<double>(
                                    std::chrono::steady_clock::now() - t_cpu0).count();
                            }
                        } else {
                            const auto t_cpu0 = std::chrono::steady_clock::now();
                            run_cpu_wave_align(cur_buf);
                            apply_wave_results(cur_buf);
                            align_only_wall_s += std::chrono::duration<double>(
                                std::chrono::steady_clock::now() - t_cpu0).count();
                        }
                    }
                }
                if (bg_gpu_thread.joinable()) {
                    const auto t_wait0 = std::chrono::steady_clock::now();
                    bg_gpu_thread.join();
                    apply_wave_results(*bg_wb);
                    bg_wb = nullptr;
                    align_only_wall_s += std::chrono::duration<double>(
                        std::chrono::steady_clock::now() - t_wait0).count();
                }
                const double pipe_wall_s = std::chrono::duration<double>(
                    std::chrono::steady_clock::now() - t_pipe0).count();
                const double part_align_s = std::min(pipe_wall_s, align_only_wall_s);
                round_align_s += part_align_s;
                round_filter_s += std::max(0.0, pipe_wall_s - part_align_s);
            }
            lsh_bar.add(1);
        }

        // Even a last partition with no collisions is followed by the
        // round commit, flattening and component count.
        if (timing && timing->phase != LshRoundTiming::Validate)
            timing->enter(LshRoundTiming::Validate);
        if (row_spill_engine) {
            // Close unlinked spill FD for `round & 7` immediately so disk blocks are freed round-by-round!
            row_spill_engine->release_lane(round & 7u);
        }

        lane.vst = round_vst;
        lane.count = round_bucket_count;
        lane.large = round_large_buckets;
        lane.largest = round_max_bucket;
        lane.align_s = round_align_s;
        lane.filter_s = round_filter_s;
    };

    size_t distributed_retained = 0;
    const bool profile_cells = !teams && !store && !buckets && !gpu_aligner && !opts.lsh_executor &&
                               std::getenv("YCLUST_OMP_DP_METRICS") != nullptr;
    if (profile_cells) align::DpMetrics::start();
    for (uint32_t first = 0; first < target_rounds; ) {
        const auto t_r0 = std::chrono::steady_clock::now();
        if (timing) {
            stages = {};
            stages.since = t_r0;
        }
        const uint32_t width = std::min(batch_size, target_rounds - first);
        const uint32_t round = first + width - 1;
        EdgeValidationStats round_vst{};
        uint64_t round_bucket_count = 0, round_large_buckets = 0;
        uint32_t round_max_bucket = 0;
        double round_filter_s = 0.0, round_align_s = 0.0;
        if (batched) {
            if (channel) {
                channel->snapshot(frozen);
            } else {
                #pragma omp parallel for schedule(static) num_threads(nthreads)
                for (size_t i = 0; i < frozen.size(); ++i)
                    frozen[i] = parent_at(static_cast<IdT>(i));
            }
            if (first && snapshot_size) {
                #pragma omp parallel for schedule(static) num_threads(nthreads)
                for (size_t i = 0; i < snapshot_size; ++i) {
                    pair_slots[i] = neg_cache->load_entry(i);
                    if (root_neg_cache) root_slots[i] = root_neg_cache->load_entry(i);
                }
            }
        }
        for (uint32_t r = first; r <= round; ) {
            if (teams) {
                // Rank order is logical round order within this tile. If a
                // batch spans several tiles, its labels and caches stay frozen.
                const uint32_t count = std::min<uint32_t>(teams->size(), round + 1 - r);
                const uint32_t slot = static_cast<uint32_t>(teams->rank());
                auto& lane = lanes.front();
                const size_t remaining = max_verified_edges - distributed_retained;
                static_cast<RoundSummary&>(lane) = {};
                if (slot < count) {
                    const auto key = round_key(r + slot);
                    sketch_src.load_column(key.col0, lane.col_buf1.data(), sub_n, nthreads);
                    if (r_band >= 2)
                        sketch_src.load_column(key.col0 + 1, lane.col_buf2.data(), sub_n, nthreads);
                    run_round(r + slot, lane, nthreads, lane.retained, remaining);
                }
                distributed_retained += channel->commit(active_ids, lane.connections, lane.retained,
                    remaining, lane, lane.negatives, replay_neg_slots_deterministic);
                lane.connections.clear();
                lane.retained.clear();
                lane.negatives.clear();
                round_vst += lane.vst;
                round_bucket_count += lane.count;
                round_large_buckets += lane.large;
                round_max_bucket = std::max(round_max_bucket, lane.largest);
                round_align_s += lane.align_s / count;
                round_filter_s += lane.filter_s / count;
                r += count;
                continue;
            }
            const int workers = static_cast<int>(std::min(lane_count, round + 1 - r));
            // The streamed sketch owns one mutable eight-column block. Load
            // columns serially (each parallel inside), then release the teams.
            if (!buckets && !use_row_spill_sketch) {
                for (int w = 0; w < workers; ++w) {
                    const auto key = round_key(r + w);
                    sketch_src.load_column(key.col0, lanes[w].col_buf1.data(), sub_n, nthreads);
                    if (r_band >= 2)
                        sketch_src.load_column(key.col0 + 1, lanes[w].col_buf2.data(), sub_n, nthreads);
                }
            }
            const size_t available = max_verified_edges - lsh_verified_edges.size();
            if (workers == 1) {
                run_round(r, lanes[0], nthreads, batched ? lanes[0].retained : lsh_verified_edges,
                          batched ? available : max_verified_edges);
            } else {
                // libgomp 8 tracks nested parallelism separately from the
                // active-level limit. Save and restore both legacy and new ICVs.
                const int nested = omp_get_nested();
                const int levels = omp_get_max_active_levels(), dynamic = omp_get_dynamic();
                if (!nested) omp_set_nested(1);
                omp_set_max_active_levels(2);
                omp_set_dynamic(0);
                #pragma omp parallel for schedule(static, 1) num_threads(workers)
                for (int w = 0; w < workers; ++w) {
                    const int team = nthreads / workers + (w < nthreads % workers);
                    align::ScopedRoundWorker guard(true);
                    omp_set_num_threads(team);
                    try {
                        if (omp_get_num_threads() != workers)
                            throw std::runtime_error("OpenMP did not allocate all requested round workers");
                        run_round(r + w, lanes[w], team, lanes[w].retained, available);
                    } catch (...) {
                        lanes[w].error = std::current_exception();
                    }
                }
                omp_set_dynamic(dynamic);
                if (!nested) omp_set_nested(0);
                omp_set_max_active_levels(levels);
            }
            for (int w = 0; w < workers; ++w) {
                auto& lane = lanes[w];
                if (lane.error) std::rethrow_exception(lane.error);
                if (batched) {
                    const size_t keep = std::min(max_verified_edges - lsh_verified_edges.size(),
                                                 lane.retained.size());
                    lsh_verified_edges.insert(lsh_verified_edges.end(), lane.retained.begin(),
                                              lane.retained.begin() + keep);
                    lane.retained.clear();
                    replay_neg_slots_deterministic(lane.negatives);
                    lane.negatives.clear();
                }
                round_vst += lane.vst;
                round_bucket_count += lane.count;
                round_large_buckets += lane.large;
                round_max_bucket = std::max(round_max_bucket, lane.largest);
                // Concurrent worker phases overlap. Attribute their mean
                // contribution, and measure total grouping wall time directly.
                round_align_s += lane.align_s / workers;
                round_filter_s += lane.filter_s / workers;
            }
            r += workers;
        }
        first += width;
        if (!store && !teams) sub_uf.flatten_all(nthreads);
        const uint64_t cur_components = channel ? channel->flatten() :
            (store ? store->flatten_and_count() : sub_uf.count_sets(nthreads));
        const uint64_t newly_merged = (prev_components >= cur_components)
                                          ? (prev_components - cur_components)
                                          : 0;
        const auto round_end = std::chrono::steady_clock::now();
        const double r_ms = std::chrono::duration<double, std::milli>(round_end - t_r0).count();
        const double r_sec = r_ms * 1e-3;
        if (timing) {
            stages.enter(LshRoundTiming::Prepare, round_end);
            const auto& s = stages.seconds;
            std::fprintf(stderr, "[LSH timing] round=%u parts=%u prepare_s=%.9f sort_s=%.9f "
                         "buckets_s=%.9f validate_cc_s=%.9f total_s=%.9f\n",
                         round, num_partitions, s[LshRoundTiming::Prepare], s[LshRoundTiming::Sort],
                         s[LshRoundTiming::Buckets], s[LshRoundTiming::Validate], r_sec);
        }

        stats_accum.edge_filter_seconds += round_filter_s;
        stats_accum.edge_align_seconds += round_align_s;
        stats_accum.lsh_sort_scan_seconds += std::max(0.0, r_sec - round_filter_s - round_align_s);
        stats_accum.lsh_buckets_evaluated += round_vst.buckets_seen;
        stats_accum.lsh_ungapped_accepted += round_vst.pairs_diag_accepted;
        stats_accum.lsh_diag_rejected += round_vst.pairs_diag_rejected;
        stats_accum.lsh_root_neg_skipped += round_vst.pairs_root_neg_skipped;
        stats_accum.lsh_banded_dp_calls += round_vst.pairs_banded_dp;
        if (round_vst.pairs_banded_dp >= round_vst.pairs_banded_accepted) {
            stats_accum.lsh_banded_dp_rejected +=
                (round_vst.pairs_banded_dp - round_vst.pairs_banded_accepted);
        }

        if (opts.verbose) {
            lsh_bar.clear_line();
            std::cerr << "  [Round " << std::setw(2) << round << "] "
                      << "buckets=" << round_bucket_count
                      << " (max=" << round_max_bucket << ", >128=" << round_large_buckets << ")"
                      << ", same_root_skip=" << round_vst.buckets_same_root_skipped
                      << ", meta_prune=" << round_vst.buckets_meta_pruned
                      << ", diag_ok=" << round_vst.pairs_diag_accepted
                      << ", neg_hit=" << (round_vst.pairs_neg_cache_skipped + round_vst.pairs_root_neg_skipped)
                      << ", dp=" << round_vst.pairs_banded_dp
                      << ", merged=" << newly_merged
                      << " -> components=" << cur_components
                      << " (" << std::fixed << std::setprecision(1) << r_ms << " ms)\n";
        }

        prev_components = cur_components;
        stats_accum.rounds_executed += width;

        const double merge_ratio =
            static_cast<double>(newly_merged) / static_cast<double>(std::max<uint64_t>(1ULL, cur_components));
        const double dp_yield =
            static_cast<double>(newly_merged) / static_cast<double>(std::max<uint64_t>(1ULL, round_vst.pairs_banded_dp));
        // For B, check the average yield per round only at a batch boundary.
        const bool low_merge_round =
            (merge_ratio <= width * early_stop_tau) ||
            (sub_n >= 20000000ULL && round_vst.pairs_banded_dp >= width * 32768ULL &&
             dp_yield <= dp_yield_tau && merge_ratio <= width * 3.5 * early_stop_tau);
        stalled_streak = low_merge_round ? (stalled_streak + width) : 0;

        if (sub_n >= 8192 && round + 1 >= min_rounds_before_stop && stalled_streak >= req_stalled_streak) {
            stats_accum.early_stopped = true;
            if (opts.verbose) {
                std::cerr << "  [EarlyStop] Convergence reached at round " << round
                          << " after " << stalled_streak << " consecutive low-yield rounds"
                          << " (merge_ratio=" << std::scientific << std::setprecision(2) << merge_ratio
                          << ", dp_yield=" << std::fixed << std::setprecision(2) << (100.0 * dp_yield) << "%)\n";
            }
            break;
        }
        if (opts.verbose) {
            lsh_bar.redraw();
        }
    }
    if (profile_cells) {
        const auto cells = align::DpMetrics::stop();
        std::cerr << "  [LSH-DP] estimated_cells=" << cells.estimated_cells
                  << " simd_cells=" << cells.simd_cells << " scalar_cells=" << cells.scalar_cells << '\n';
    }
    lsh_bar.finish();
    if (opts.verbose) {
        std::cerr << "  [UF] min_root_ratio=" << std::to_string(uf_min_span_ratio)
                  << ", rejected_by_length=";
        if (store && uf_min_span_ratio > 0) std::cerr << "unavailable";
        else std::cerr << span_rejections.load(std::memory_order_relaxed);
        std::cerr << ", mode=" << (cc ? "cc" : "ordered-uf") << '\n';
    }

    // Immediately release LSH transient buffers, spill FDs & Sketch columns (~100 GiB on 707M!) BEFORE FinalCluster!
    if (buckets) stats_accum.sketch_seconds += buckets->finish();
    row_spill_engine.reset();
    sketch_src.release_buffers();
    lanes.clear();
    std::vector<IdT>().swap(frozen);
    root_neg_cache.reset();

    stats_accum.grouping_seconds += std::chrono::duration<double>(
        std::chrono::steady_clock::now() - t_group_start).count();
    if (teams) {
        teams->finish_rounds();
        if (teams->rank()) return;
        parents = shared ? nullptr : store;
    }

    // ---- Phase 4: Final Intra-Basin Clustering (Sparse Homology Graph + Dynamic Set-Cover / Greedy) ----
    nthreads = requested_threads;
    const auto t_final_start = std::chrono::steady_clock::now();

    // Consume the flattened shards directly into the member index. Do not
    // materialize a second full-size parent vector on the coordinator.
    auto fill_members = [&](std::vector<RootMemberPair>& pairs, bool init_reps) {
        std::vector<IdT> block;
        const size_t step = parents ? parent_batch : sub_n;
        for (size_t start = 0; start < sub_n; start += step) {
            const size_t n = std::min<size_t>(step, sub_n-start);
            if (parents) {
                block.resize(n);
                parents->read_range(start, block.data(), n);
            }
            #pragma omp parallel for schedule(static) num_threads(nthreads)
            for (size_t i = 0; i < n; ++i) {
                const IdT idx = static_cast<IdT>(start+i);
                pairs[idx] = RootMemberPair{parents ? block[i] : parent_at(idx), idx};
                if (init_reps) out_active_rep[idx] = map_to_seq_id(idx);
            }
        }
        if (store) store->reset(0);
    };

    if (!run_final_clustering) {
        uint64_t cc_components = 0, cc_non_singleton = 0;
        if (cascade) {
            cc_components = cascade->emit_components(stats_accum, is_final_pass);
            cc_non_singleton = stats_accum.non_singleton_basins;
            store->reset(0);
        } else {
            out_active_rep.resize(static_cast<size_t>(sub_n));
            std::vector<VerEdgeId>().swap(lsh_verified_edges);
            std::vector<RootMemberPair> pairs(static_cast<size_t>(sub_n));
            fill_members(pairs, false);
            ips2ra::parallel::sort(
                pairs.begin(), pairs.end(),
                [](const RootMemberPair& p) noexcept { return p.root_id; },
                nthreads);

            const size_t np = pairs.size();
            uint64_t cc_basin_seqs = 0;
            uint64_t cc_gt_1k = 0;
            uint64_t cc_gt_10k = 0;
            uint64_t cc_gt_100k = 0;
            std::vector<std::vector<uint32_t>> th_ns_sizes(static_cast<size_t>(nthreads));

            bool oversized = false;
            #pragma omp parallel num_threads(nthreads) reduction(||:oversized) \
                reduction(+:cc_components, cc_non_singleton, cc_basin_seqs, cc_gt_1k, cc_gt_10k, cc_gt_100k)
            {
                const size_t nt = static_cast<size_t>(omp_get_num_threads());
                const size_t t = static_cast<size_t>(omp_get_thread_num());
                auto& loc_sizes = th_ns_sizes[t];
                auto run_aligned = [&](size_t pos) noexcept -> size_t {
                    if (pos == 0 || pos >= np || pairs[pos].root_id != pairs[pos - 1].root_id) {
                        return pos;
                    }
                    const IdT split_root = pairs[pos].root_id;
                    const auto it = std::upper_bound(
                        pairs.begin() + static_cast<ptrdiff_t>(pos),
                        pairs.end(),
                        split_root,
                        [](IdT val, const RootMemberPair& p) noexcept { return val < p.root_id; });
                    return static_cast<size_t>(it - pairs.begin());
                };
                const size_t lo = run_aligned((np * t) / nt);
                const size_t hi = run_aligned((np * (t + 1)) / nt);
                size_t s = lo;
                while (s < hi) {
                    size_t e = s + 1;
                    while (e < np && pairs[e].root_id == pairs[s].root_id) ++e;
                    IdT best_real_rep = map_to_seq_id(pairs[s].seq_id);
                    uint32_t best_len = provider.length(best_real_rep);
                    for (size_t k = s + 1; k < e; ++k) {
                        const IdT cand_id = map_to_seq_id(pairs[k].seq_id);
                        const uint32_t clen = provider.length(cand_id);
                        if (clen > best_len || (clen == best_len && cand_id < best_real_rep)) {
                            best_len = clen;
                            best_real_rep = cand_id;
                        }
                    }
                    for (size_t k = s; k < e; ++k) {
                        out_active_rep[static_cast<size_t>(pairs[k].seq_id)] = best_real_rep;
                    }
                    ++cc_components;
                    if (e - s > std::numeric_limits<uint32_t>::max()) {
                        oversized = true;
                        break;
                    }
                    const uint32_t comp_len = static_cast<uint32_t>(e - s);
                    if (comp_len > 1) {
                        ++cc_non_singleton;
                        cc_basin_seqs += comp_len;
                        if (comp_len > 1024) ++cc_gt_1k;
                        if (comp_len > 10000) ++cc_gt_10k;
                        if (comp_len > 100000) ++cc_gt_100k;
                        if (is_final_pass) loc_sizes.push_back(comp_len);
                    }
                    s = e;
                }
            }

            if (oversized) throw std::overflow_error("Basin size exceeds the 32-bit length limit");
            if (is_final_pass) {
                stats_accum.non_singleton_basins = cc_non_singleton;
                stats_accum.sequences_in_basins = cc_basin_seqs;
                stats_accum.basins_gt_1k = cc_gt_1k;
                stats_accum.basins_gt_10k = cc_gt_10k;
                stats_accum.basins_gt_100k = cc_gt_100k;
                if (cc_non_singleton > 0) {
                    std::vector<uint32_t> ns_sizes;
                    ns_sizes.reserve(static_cast<size_t>(cc_non_singleton));
                    for (const auto& v : th_ns_sizes) {
                        ns_sizes.insert(ns_sizes.end(), v.begin(), v.end());
                    }
                    ips2ra::parallel::sort(
                        ns_sizes.begin(), ns_sizes.end(),
                        [](uint32_t x) noexcept { return UINT32_MAX - x; }, nthreads);
                    const size_t nb = ns_sizes.size();
                    stats_accum.basin_max = ns_sizes[0];
                    stats_accum.basin_p50 = ns_sizes[(nb - 1) - static_cast<size_t>(0.50 * static_cast<double>(nb - 1))];
                    stats_accum.basin_p90 = ns_sizes[(nb - 1) - static_cast<size_t>(0.90 * static_cast<double>(nb - 1))];
                    stats_accum.basin_p99 = ns_sizes[(nb - 1) - static_cast<size_t>(0.99 * static_cast<double>(nb - 1))];
                    for (size_t k = 0; k < std::min<size_t>(5, nb); ++k) {
                        stats_accum.basin_top5[k] = ns_sizes[k];
                    }
                }
            }
        }
        const double cc_sec = std::chrono::duration<double>(
            std::chrono::steady_clock::now() - t_final_start).count();
        stats_accum.final_cluster_seconds += cc_sec;
        if (opts.verbose) {
            std::cerr << "  [" << (pass_tag.empty() ? std::string("ConnectedComponent")
                                                     : ("ConnectedComponent " + pass_tag))
                      << "] Emitted " << cc_components << " components (" << cc_non_singleton
                      << " non-singleton) in " << std::fixed << std::setprecision(3) << cc_sec << " s\n";
        }

        const bool auto_consolidate_cc =
            (prof.cluster_mode == ClusterMode::ConnectedComponent &&
             active_ids == nullptr && is_final_pass && opts.enable_final_clustering &&
             prof.similarity < 0.62f && sub_n <= 5000000ULL);
        if ((active_ids == nullptr && opts.enable_rep_consolidation && opts.enable_final_clustering) ||
            auto_consolidate_cc) {
            const auto t_sc0 = std::chrono::steady_clock::now();
            consolidate_surviving_reps_sliding_window(
                provider, prof, active_ids, out_active_rep, subtree_meta,
                subtree_sorted_ids, subtree_sorted_cnt, gpu_aligner, opts.refinement_executor, opts.threads, opts.verbose, cascade);
            stats_accum.final_cluster_seconds += std::chrono::duration<double>(
                std::chrono::steady_clock::now() - t_sc0).count();
        }
        return;
    }

    flush_retained();
    std::vector<RootMemberPair> root_pairs;
    std::vector<RangeSpan> basins;
    BasinSummary summary;
    if (store) {
        // MPI returns assignments by original ordinal. No longer need the
        // inverse lookup or a full root/member vector on the coordinator.
        std::vector<IdT>().swap(global_to_sub);
        summary = opts.basin_executor->group(active_ids);
        store->reset(0);
    } else {
        out_active_rep.resize(static_cast<size_t>(sub_n));
        root_pairs.resize(static_cast<size_t>(sub_n));
        fill_members(root_pairs, true);
        ips2ra::parallel::sort(
            root_pairs.begin(), root_pairs.end(),
            [](const RootMemberPair& p) noexcept { return p.root_id; }, nthreads);
        collect_runs_ge2(root_pairs, [](const RootMemberPair& p) noexcept { return p.root_id; }, basins);
        sort_range_spans_desc_deterministic(basins, sub_n, nthreads);
        for (const auto& b : basins) summary.add(b.length);
        summary.quantiles([&](uint64_t k) { return basins[basins.size()-1-k].length; });
    }

    // Partition LSH `VerifiedEdgeT<IdT>`s into contiguous per-basin slices `basin_edges[basin_edge_off[bi] .. bi+1]`!
    // Uses `IdT` (`uint32_t` / `uint64_t`) basin indices and switches from dense `O(sub_n)` lookup to a compact
    // sorted `(root_id, basin_idx)` table at `sub_n >= 200M`, eliminating `120..240 GiB` dense root tables at 10B..30B!
    std::vector<VerEdgeId> basin_edges;
    std::vector<uint64_t> basin_edge_off(opts.basin_executor ? 0 : basins.size() + 1, 0);
    if (!store && !basins.empty() && !lsh_verified_edges.empty()) {
        const bool use_compact_root_map = (sub_n >= 200000000ULL);
        std::vector<IdT> root_to_basin;
        struct RootBasinEntry {
            IdT root_id;
            IdT basin_idx;
        };
        std::vector<RootBasinEntry> compact_root_map;
        if (use_compact_root_map) {
            compact_root_map.resize(basins.size());
            #pragma omp parallel for schedule(static) num_threads(nthreads)
            for (size_t bi = 0; bi < basins.size(); ++bi) {
                compact_root_map[bi] = RootBasinEntry{
                    root_pairs[basins[bi].offset].root_id, static_cast<IdT>(bi)};
            }
            ips2ra::parallel::sort(
                compact_root_map.begin(), compact_root_map.end(),
                [](const RootBasinEntry& e) noexcept { return e.root_id; }, nthreads);
        } else {
            root_to_basin.assign(static_cast<size_t>(sub_n), kInvId);
            #pragma omp parallel for schedule(static) num_threads(nthreads)
            for (size_t bi = 0; bi < basins.size(); ++bi) {
                const IdT r = root_pairs[basins[bi].offset].root_id;
                root_to_basin[static_cast<size_t>(r)] = static_cast<IdT>(bi);
            }
        }

        const auto lookup_basin_idx = [&](IdT r) noexcept -> IdT {
            if (!use_compact_root_map) {
                return root_to_basin[static_cast<size_t>(r)];
            }
            const auto it = std::lower_bound(
                compact_root_map.begin(), compact_root_map.end(), r,
                [](const RootBasinEntry& e, IdT key) noexcept { return e.root_id < key; });
            return (it != compact_root_map.end() && it->root_id == r) ? it->basin_idx : kInvId;
        };

        struct TaggedEdge {
            IdT basin_idx;
            VerEdgeId edge;
        };
        std::vector<TaggedEdge> tagged(lsh_verified_edges.size());
        #pragma omp parallel for schedule(static) num_threads(nthreads)
        for (size_t i = 0; i < lsh_verified_edges.size(); ++i) {
            const auto& ve = lsh_verified_edges[i];
            const IdT su = lookup_sub_idx(ve.u);
            const IdT sv = lookup_sub_idx(ve.v);
            const IdT ru = sub_uf.direct_parent(su);
            const IdT rv = sub_uf.direct_parent(sv);
            const IdT bidx = (ru == rv) ? lookup_basin_idx(ru) : kInvId;
            tagged[i] = TaggedEdge{bidx, ve};
        }
        std::vector<VerEdgeId>().swap(lsh_verified_edges);
        std::vector<IdT>().swap(root_to_basin);
        std::vector<RootBasinEntry>().swap(compact_root_map);

        ips2ra::parallel::sort(
            tagged.begin(), tagged.end(),
            [](const TaggedEdge& t) noexcept { return t.basin_idx; }, nthreads);

        size_t valid_end = tagged.size();
        while (valid_end > 0 && tagged[valid_end - 1].basin_idx == kInvId) --valid_end;
        size_t lo = 0, hi = valid_end;
        while (lo < hi) {
            const size_t mid = lo + (hi - lo) / 2;
            if (tagged[mid].basin_idx == kInvId) hi = mid;
            else lo = mid + 1;
        }
        valid_end = lo;

        for (size_t i = 0; i < valid_end; ++i) {
            ++basin_edge_off[static_cast<size_t>(tagged[i].basin_idx) + 1];
        }
        for (size_t bi = 0; bi < basins.size(); ++bi) {
            basin_edge_off[bi + 1] += basin_edge_off[bi];
        }
        basin_edges.resize(valid_end);
        #pragma omp parallel for schedule(static) num_threads(nthreads)
        for (size_t i = 0; i < valid_end; ++i) {
            basin_edges[i] = tagged[i].edge;
        }
        std::vector<TaggedEdge>().swap(tagged);
    } else {
        std::vector<VerEdgeId>().swap(lsh_verified_edges);
    }

#ifdef YCLUST_HAS_CUDA
    if (gpu_aligner != nullptr) {
        static_cast<CudaBatchAligner*>(gpu_aligner)->set_criteria(
            prof.similarity, prof.coverage, prof.cov_mode);
        static_cast<CudaBatchAligner*>(gpu_aligner)->set_host_helper_threads(0);
        static_cast<CudaBatchAligner*>(gpu_aligner)->set_fail_span_mode(0u);
    }
#endif

    const uint64_t total_basin_seqs = summary.members;
    if (is_final_pass) {
        stats_accum.non_singleton_basins = summary.count;
        stats_accum.sequences_in_basins = total_basin_seqs;
        stats_accum.basins_gt_1k = summary.gt1k;
        stats_accum.basins_gt_10k = summary.gt10k;
        stats_accum.basins_gt_100k = summary.gt100k;
        stats_accum.basin_max = summary.top[0];
        stats_accum.basin_p50 = summary.p50;
        stats_accum.basin_p90 = summary.p90;
        stats_accum.basin_p99 = summary.p99;
        std::copy_n(summary.top, 5, stats_accum.basin_top5);
    }

    if (opts.verbose) {
        std::cerr << "  [FinalCluster] Refining " << summary.count
                  << " non-singleton homology basins (seqs=" << total_basin_seqs
                  << ", max_basin=" << summary.top[0]
                  << ", >1k=" << summary.gt1k
                  << ", >10k=" << summary.gt10k
                  << ", top5=[";
        for (size_t k = 0; k < std::min<size_t>(5, summary.count); ++k) {
            if (k > 0) std::cerr << ",";
            std::cerr << summary.top[k];
        }
        std::cerr << "])...\n";
    }

    sub_uf.reset(0, 1);
    const BasinView<IdT> view{basins, root_pairs, active_ids, global_to_sub.empty() ? nullptr : global_to_sub.data(),
                              subtree_meta, subtree_sorted_ids, subtree_sorted_cnt, neg_cache.get(), out_active_rep};
    const auto refine = [&](const SeqProvider& local) {
        return refine_basin_tiers(local, prof, opts, view, basin_edges, basin_edge_off,
                                  gpu_aligner, pass_tag, total_basin_seqs);
    };
    const auto metrics = [&] {
        if (opts.basin_executor) return opts.basin_executor->refine(prof, view);
        if (!provider.disk_schedule()) return refine(provider);
        return aa_window::refine_disk_basins(provider, prof, opts, view, basin_edges,
                                             basin_edge_off, gpu_aligner, pass_tag);
    }();
    const auto total_dp = metrics.dp;
    const auto fast_stars = metrics.fast_stars;
    const auto max_single_basin_ms = metrics.max_ms;
    stats_accum.inherited_lsh_edges += metrics.inherited_edges;

    stats_accum.fast_star_basins_resolved += fast_stars;

    const bool auto_consolidate_single =
        (active_ids == nullptr && is_final_pass && opts.enable_final_clustering &&
         prof.similarity < 0.62f && sub_n <= 5000000ULL);
    if ((active_ids == nullptr && opts.enable_rep_consolidation) || auto_consolidate_single) {
        consolidate_surviving_reps_sliding_window(
            provider, prof, active_ids, out_active_rep, subtree_meta,
            subtree_sorted_ids, subtree_sorted_cnt, gpu_aligner, opts.refinement_executor, opts.threads, opts.verbose, cascade);
    }

    const double pass_final_sec = std::chrono::duration<double>(
        std::chrono::steady_clock::now() - t_final_start).count();
    stats_accum.intra_basin_greedy_seconds += pass_final_sec;
    stats_accum.final_cluster_seconds += pass_final_sec;
    stats_accum.greedy_banded_dp_calls += total_dp;
    if (is_final_pass) {
        stats_accum.max_single_basin_seconds = max_single_basin_ms * 1e-3;
    }

    if (opts.verbose) {
        std::cerr << "  [FinalCluster] Completed pass in " << std::fixed << std::setprecision(3)
                  << pass_final_sec << " s (banded_dp=" << total_dp
                  << ", fast_stars=" << fast_stars
                  << ", max_single_basin=" << std::setprecision(1) << max_single_basin_ms << " ms)\n";
    }
}

// The coordinator submits bounded waves after the OpenMP candidate scan has
// joined. Keep retries tied to the original result slots, including identity
// for MegaHub scoring. Only the caller decides which failed pairs to retry.
template <typename IdT, typename MakeRetry>
size_t evaluate_rehome_wave(LshBatchExecutor& executor,
                            BatchStage stage,
                            const SimilarityProfile& prof,
                            const std::vector<AlignPairTaskT<IdT>>& tasks,
                            std::vector<AlignPairResult>& results,
                            MakeRetry make_retry) {
    results.resize(tasks.size());
    if (tasks.empty()) return 0;
    executor.evaluate(tasks.data(), results.data(), tasks.size(), prof.similarity, prof.coverage,
                      prof.cov_mode, FailSpanMode::None, stage);
    std::vector<size_t> retry_idx;
    std::vector<AlignPairTaskT<IdT>> retries;
    for (size_t i = 0; i < tasks.size(); ++i) {
        if (results[i].passed) continue;
        auto retry = tasks[i];
        if (!make_retry(retry)) continue;
        retry_idx.push_back(i);
        retries.push_back(retry);
    }
    if (!retries.empty()) {
        std::vector<AlignPairResult> retried(retries.size());
        executor.evaluate(retries.data(), retried.data(), retries.size(), prof.similarity, prof.coverage,
                          prof.cov_mode, FailSpanMode::None, stage);
        for (size_t i = 0; i < retries.size(); ++i) {
            if (retried[i].passed) results[retry_idx[i]] = retried[i];
        }
    }
    return tasks.size() + retries.size();
}

// Only the main thread changes profiling sessions, after all workers join.
// Each tier is measured separately so a slow rank can be traced back to
// its giant, medium or micro basins without timing individual basins.
class TierTimer {
    using Clock = std::chrono::steady_clock;
    Clock::time_point start_;
    BasinTierProfile* current_ = nullptr;
    uint64_t previous_calls_ = 0;
public:
    void begin(BasinTierProfile& tier) {
        current_ = &tier;
        align::DpMetrics::start();
        start_ = Clock::now();
    }
    void finish(uint64_t calls) {
        current_->seconds = std::chrono::duration<double>(Clock::now() - start_).count();
        current_->kernels = align::DpMetrics::stop();
        current_->calls = calls - previous_calls_;
        previous_calls_ = calls;
        current_ = nullptr;
    }
    ~TierTimer() {
        if (current_) align::DpMetrics::stop();
    }
};

}  // namespace

template <class IdT>
BasinStats refine_basin_tiers(const SeqProvider& provider, const SimilarityProfile& prof,
                              const PipelineOptions& opts, const BasinView<IdT>& view,
                              const std::vector<VerifiedEdgeT<IdT>>& basin_edges,
                              const std::vector<uint64_t>& basin_edge_off,
                              IBatchAligner* gpu_aligner, const std::string& pass_tag,
                              uint64_t total_basin_seqs) {
    using VerEdgeId = VerifiedEdgeT<IdT>;
    using AlignTaskId = AlignPairTaskT<IdT>;
    const int nthreads = static_cast<int>(std::max<size_t>(1, opts.threads));
    const auto& basins = view.spans;
    const auto& root_pairs = view.members;
    auto& out_active_rep = view.representatives;
    const auto map_to_seq_id = [&](IdT i) { return view.ordinal(i); };
    const auto lookup_sub_idx = [&](IdT id) { return view.index(id); };

    const bool use_graph_set_cover = opts.enable_dynamic_graph_set_cover &&
                                     (prof.cluster_mode == ClusterMode::SetCover) &&
                                     (prof.cov_mode != CoverageMode::TargetShort);
    LocalGreedyClustererT<IdT> greedy(
        prof, provider, view.meta, opts.enable_hub_tier_index, view.meta_ids, view.meta_count,
        use_graph_set_cover && view.distributed_workers);
#ifdef YCLUST_HAS_CUDA
    if (gpu_aligner != nullptr) {
        static_cast<CudaBatchAligner*>(gpu_aligner)->set_criteria(
            prof.similarity, prof.coverage, prof.cov_mode);
        static_cast<CudaBatchAligner*>(gpu_aligner)->set_host_helper_threads(0);
        static_cast<CudaBatchAligner*>(gpu_aligner)->set_fail_span_mode(0u);
    }
#endif

    uint64_t total_dp = 0;
    uint64_t fast_stars = 0;
    double max_single_basin_ms = 0.0;
    const std::string fc_label = pass_tag.empty() ? "FinalCluster" : ("FinalCluster " + pass_tag);
    ProgressBar fc_bar(fc_label, total_basin_seqs, opts.verbose && opts.show_progress);

    const uint32_t micro_cutoff = static_cast<uint32_t>(LocalGreedyClustererT<IdT>::kMicroGroupThreshold);
    const uint32_t giant_cutoff =
        use_graph_set_cover
            ? (prof.fast_mode ? 256u : static_cast<uint32_t>(LocalGreedyClustererT<IdT>::kParallelBasinThreshold))
            : static_cast<uint32_t>(LocalGreedyClustererT<IdT>::kParallelBasinThreshold);
    size_t giant_end = 0;
    uint64_t giant_members = 0;
    while (giant_end < basins.size() && basins[giant_end].length >= giant_cutoff) {
        giant_members += basins[giant_end].length;
        ++giant_end;
    }
    size_t micro_begin = giant_end;
    while (micro_begin < basins.size() && basins[micro_begin].length > micro_cutoff) {
        ++micro_begin;
    }

    // Tier 1 uses a lower cutoff in fast graph mode. Measure wall time for
    // the whole tier, since concurrent basin times can overlap.
    TierTimer timer;
    if (view.profile) timer.begin(view.profile->giant);
    double giant_seconds = 0;
    if (giant_end > 0) {
        const auto tier_start = std::chrono::steady_clock::now();
        // MPI already distributes whole giants. Separate std::thread hosts
        // can bind their OpenMP teams to overlapping places within one rank.
        // Reuse that rank's full team on each giant when binding is enabled.
        // Keep grouping smaller fast-mode jobs and the standalone CPU path.
        const bool bound_rank = view.distributed_workers &&
                                giant_cutoff >= LocalGreedyClustererT<IdT>::kParallelBasinThreshold &&
                                omp_get_proc_bind() != omp_proc_bind_false;
        if (!bound_rank && giant_end >= 2 && gpu_aligner == nullptr && nthreads >= 4) {
            const size_t max_conc = std::min<size_t>(4, static_cast<size_t>(nthreads) / 4);
            std::vector<GreedyClusterWorkspaceT<IdT>> slot_ws(max_conc);
            std::vector<std::vector<IdT>> slot_ids(max_conc);
            std::vector<std::vector<std::pair<IdT, IdT>>> slot_assign(max_conc);
            std::vector<uint64_t> slot_dp(max_conc, 0);
            std::vector<double> slot_ms(max_conc, 0.0);
            std::vector<size_t> slot_threads(max_conc, 1);

            for (size_t g0 = 0; g0 < giant_end;) {
                size_t g1 = g0 + 1;
                uint64_t grp_seqs = basins[g0].length;
                while (g1 < giant_end && (g1 - g0) < max_conc &&
                       (grp_seqs + basins[g1].length) <= 262144ULL) {
                    grp_seqs += basins[g1].length;
                    ++g1;
                }
                const size_t gn = g1 - g0;

                if (gn == 1) {
                    const auto tb0 = std::chrono::steady_clock::now();
                    const auto& span = basins[g0];
                    slot_ids[0].resize(span.length);
                    #pragma omp parallel for schedule(static) num_threads(nthreads)
                    for (uint32_t k = 0; k < span.length; ++k) {
                        slot_ids[0][k] = map_to_seq_id(root_pairs[span.offset + k].seq_id);
                    }
                    const VerEdgeId* seed_ptr =
                        basin_edges.empty() ? nullptr : (basin_edges.data() + basin_edge_off[g0]);
                    const size_t seed_cnt =
                        basin_edges.empty() ? 0 : (basin_edge_off[g0 + 1] - basin_edge_off[g0]);

                    slot_assign[0].clear();
                    const auto gst = use_graph_set_cover
                                         ? greedy.cluster_basin_graph_set_cover(
                                               slot_ids[0].data(), slot_ids[0].size(), seed_ptr, seed_cnt,
                                               opts.threads, nullptr, view.negatives,
                                               slot_ws[0], slot_assign[0], &fc_bar)
                                         : greedy.cluster_group_parallel(
                                               slot_ids[0].data(), slot_ids[0].size(),
                                               opts.threads, slot_ws[0], slot_assign[0], &fc_bar);
                    total_dp += gst.banded_alignments;

                    #pragma omp parallel for schedule(static) num_threads(nthreads)
                    for (size_t a = 0; a < slot_assign[0].size(); ++a) {
                        const auto [real_member, real_rep] = slot_assign[0][a];
                        const size_t dst_sub = static_cast<size_t>(lookup_sub_idx(real_member));
                        out_active_rep[dst_sub] = real_rep;
                    }
                    const double b_ms = std::chrono::duration<double, std::milli>(
                        std::chrono::steady_clock::now() - tb0).count();
                    if (b_ms > max_single_basin_ms) max_single_basin_ms = b_ms;
                } else {
                    size_t rem_threads = static_cast<size_t>(nthreads);
                    uint64_t rem_seqs = grp_seqs;
                    for (size_t s = 0; s < gn; ++s) {
                        if (s + 1 == gn) {
                            slot_threads[s] = std::max<size_t>(2, rem_threads);
                        } else {
                            const size_t min_reserve = 2 * (gn - 1 - s);
                            const size_t prop = static_cast<size_t>(
                                (static_cast<uint64_t>(rem_threads) * basins[g0 + s].length + rem_seqs / 2) /
                                std::max<uint64_t>(1ULL, rem_seqs));
                            const size_t alloc_t = std::clamp<size_t>(
                                prop, 2, (rem_threads > min_reserve) ? (rem_threads - min_reserve) : 2);
                            slot_threads[s] = alloc_t;
                            rem_threads = (rem_threads > alloc_t) ? (rem_threads - alloc_t) : 0;
                            rem_seqs -= basins[g0 + s].length;
                        }
                    }

                    std::vector<std::thread> workers;
                    workers.reserve(gn - 1);
                    auto run_slot = [&](size_t s) {
                        const size_t bi = g0 + s;
                        const auto tb0 = std::chrono::steady_clock::now();
                        const auto& span = basins[bi];
                        auto& ids_vec = slot_ids[s];
                        ids_vec.resize(span.length);
                        for (uint32_t k = 0; k < span.length; ++k) {
                            ids_vec[k] = map_to_seq_id(root_pairs[span.offset + k].seq_id);
                        }
                        const VerEdgeId* seed_ptr =
                            basin_edges.empty() ? nullptr : (basin_edges.data() + basin_edge_off[bi]);
                        const size_t seed_cnt =
                            basin_edges.empty() ? 0 : (basin_edge_off[bi + 1] - basin_edge_off[bi]);

                        slot_assign[s].clear();
                        const auto gst = use_graph_set_cover
                                             ? greedy.cluster_basin_graph_set_cover(
                                                   ids_vec.data(), ids_vec.size(), seed_ptr, seed_cnt,
                                                   slot_threads[s], nullptr, view.negatives,
                                                   slot_ws[s], slot_assign[s], &fc_bar)
                                             : greedy.cluster_group_parallel(
                                                   ids_vec.data(), ids_vec.size(),
                                                   slot_threads[s], slot_ws[s], slot_assign[s], &fc_bar);
                        slot_dp[s] = gst.banded_alignments;
                        slot_ms[s] = std::chrono::duration<double, std::milli>(
                            std::chrono::steady_clock::now() - tb0).count();
                    };

                    for (size_t s = 1; s < gn; ++s) {
                        workers.emplace_back(run_slot, s);
                    }
                    run_slot(0);
                    for (auto& th : workers) th.join();

                    for (size_t s = 0; s < gn; ++s) {
                        total_dp += slot_dp[s];
                        if (slot_ms[s] > max_single_basin_ms) max_single_basin_ms = slot_ms[s];
                        const auto& asg = slot_assign[s];
                        #pragma omp parallel for schedule(static) num_threads(nthreads)
                        for (size_t a = 0; a < asg.size(); ++a) {
                            const auto [real_member, real_rep] = asg[a];
                            const size_t dst_sub = static_cast<size_t>(lookup_sub_idx(real_member));
                            out_active_rep[dst_sub] = real_rep;
                        }
                    }
                }
                g0 = g1;
            }
        } else {
            GreedyClusterWorkspaceT<IdT> giant_ws;
            std::vector<IdT> giant_ids;
            std::vector<std::pair<IdT, IdT>> giant_assign;

            for (size_t bi = 0; bi < giant_end; ++bi) {
                const auto tb0 = std::chrono::steady_clock::now();
                const auto& span = basins[bi];
                giant_ids.resize(span.length);
                #pragma omp parallel for schedule(static) num_threads(nthreads)
                for (uint32_t k = 0; k < span.length; ++k) {
                    giant_ids[k] = map_to_seq_id(root_pairs[span.offset + k].seq_id);
                }

                const VerEdgeId* seed_ptr = basin_edges.empty() ? nullptr : (basin_edges.data() + basin_edge_off[bi]);
                const size_t seed_cnt = basin_edges.empty() ? 0 : (basin_edge_off[bi + 1] - basin_edge_off[bi]);

                giant_assign.clear();
                const auto gst = use_graph_set_cover
                                     ? greedy.cluster_basin_graph_set_cover(
                                           giant_ids.data(), giant_ids.size(), seed_ptr, seed_cnt,
                                           opts.threads, gpu_aligner, view.negatives, giant_ws, giant_assign, &fc_bar)
                                     : greedy.cluster_group_parallel(
                                           giant_ids.data(), giant_ids.size(), opts.threads, giant_ws, giant_assign, &fc_bar);
                total_dp += gst.banded_alignments;

                #pragma omp parallel for schedule(static) num_threads(nthreads)
                for (size_t a = 0; a < giant_assign.size(); ++a) {
                    const auto [real_member, real_rep] = giant_assign[a];
                    const size_t dst_sub = static_cast<size_t>(lookup_sub_idx(real_member));
                    out_active_rep[dst_sub] = real_rep;
                }
                const double b_ms = std::chrono::duration<double, std::milli>(
                    std::chrono::steady_clock::now() - tb0).count();
                if (b_ms > max_single_basin_ms) max_single_basin_ms = b_ms;
            }
        }
        giant_seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - tier_start).count();
    }
    const uint64_t giant_dp = total_dp;
    if (view.profile) {
        timer.finish(total_dp);
        timer.begin(view.profile->medium);
    }

    // Tier 2 (`17..16383` in Set-Cover & Longest-First)
    if (micro_begin > giant_end) {
        if (use_graph_set_cover) {
            constexpr size_t kMaxMedWave = 2048;
            constexpr uint64_t kTargetWaveSeqs = 327680ULL;
            constexpr uint64_t kHardMaxWaveSeqs = 524288ULL;
            const size_t min_wave_basins = std::max<size_t>(64, static_cast<size_t>(nthreads) * 2);
            const size_t min_hard_basins = std::max<size_t>(16, static_cast<size_t>(nthreads));

            std::vector<GreedyClusterWorkspaceT<IdT>> th_ws(static_cast<size_t>(nthreads));
            std::vector<BasinGraphStateT<IdT>> states(std::min<size_t>(512, micro_begin - giant_end));
            std::vector<std::vector<AlignTaskId>> th_tasks(static_cast<size_t>(nthreads));
            std::vector<std::vector<BasinGraphPendingRef>> th_refs(static_cast<size_t>(nthreads));
            auto* const metrics = view.profile;
            using WaveClock = std::chrono::steady_clock;
            BasinScanTeam scan;
            if (view.parallel_scan && nthreads > 1) scan.workers.resize(nthreads);
            for (size_t w0 = giant_end; w0 < micro_begin;) {
                auto mark = metrics ? WaveClock::now() : WaveClock::time_point{};
                const auto elapsed = [&] {
                    const auto now = WaveClock::now();
                    const double seconds = std::chrono::duration<double>(now - mark).count();
                    mark = now;
                    return seconds;
                };
                size_t w1 = w0;
                uint64_t wave_seqs = 0;
                while (w1 < micro_begin && (w1 - w0) < kMaxMedWave) {
                    const uint64_t next_s = wave_seqs + basins[w1].length;
                    const size_t cur_n = w1 - w0;
                    if (cur_n >= min_wave_basins && next_s > kTargetWaveSeqs) break;
                    if (cur_n >= min_hard_basins && next_s > kHardMaxWaveSeqs) break;
                    wave_seqs = next_s;
                    ++w1;
                }
                const size_t wn = w1 - w0;
                if (states.size() < wn) states.resize(wn);
                for (auto& v : th_tasks) v.clear();
                for (auto& v : th_refs) v.clear();

                // Step A: Parallel graph preparation + 1-center star check + SIMD ungapped accept
                align::WorkerFinish prepared(metrics ? nthreads : 0);
                scan.finish = metrics ? &prepared : nullptr;
                #pragma omp parallel num_threads(nthreads) reduction(+:fast_stars)
                {
                    const size_t tid = static_cast<size_t>(omp_get_thread_num());
                    std::vector<IdT> b_ids;
                    #pragma omp for schedule(dynamic, 1) nowait
                    for (size_t wi = 0; wi < wn; ++wi) {
                        const size_t bi = w0 + wi;
                        const auto& span = basins[bi];
                        b_ids.resize(span.length);
                        for (uint32_t k = 0; k < span.length; ++k) {
                            b_ids[k] = map_to_seq_id(root_pairs[span.offset + k].seq_id);
                        }
                        const VerEdgeId* seed_ptr =
                            basin_edges.empty() ? nullptr : (basin_edges.data() + basin_edge_off[bi]);
                        const size_t seed_cnt =
                            basin_edges.empty() ? 0 : (basin_edge_off[bi + 1] - basin_edge_off[bi]);

                        greedy.prepare_basin_graph(
                            b_ids.data(), b_ids.size(), seed_ptr, seed_cnt,
                            static_cast<uint32_t>(wi), 1, view.negatives,
                            th_ws[tid], states[wi], th_tasks[tid], th_refs[tid],
                            scan.workers.empty() ? nullptr : &scan);
                        if (states[wi].resolved_fast) ++fast_stars;
                    }
                    if (metrics) prepared.record(omp_get_thread_num());
                }
                if (metrics) {
                    ++metrics->waves;
                    metrics->prepare_tail_s += prepared.mean_gap();
                    metrics->prepare_s += elapsed();
                }

                // Step B: Unified Multi-GPU or 64-Core AVX-512/AVX2 SIMD DP across all `wn` basins!
                size_t wave_dp = 0;
                for (const auto& v : th_tasks) wave_dp += v.size();
                if (wave_dp > 0) {
                    std::vector<AlignTaskId> wave_tasks;
                    std::vector<BasinGraphPendingRef> wave_refs;
                    wave_tasks.reserve(wave_dp);
                    wave_refs.reserve(wave_dp);
                    for (size_t t = 0; t < static_cast<size_t>(nthreads); ++t) {
                        wave_tasks.insert(wave_tasks.end(), th_tasks[t].begin(), th_tasks[t].end());
                        wave_refs.insert(wave_refs.end(), th_refs[t].begin(), th_refs[t].end());
                    }
                    total_dp += wave_dp;

                    std::vector<AlignPairResult> wave_res(wave_dp);
                    const auto cpu_align = [&] {
                        align::align_banded_batch_views_simd(
                            wave_tasks.data(), wave_res.data(), wave_dp,
                            [&](size_t k) noexcept {
                                const auto& rf = wave_refs[k];
                                const auto& st_b = states[rf.basin_wave_idx];
                                return std::pair<std::string_view, std::string_view>{
                                    st_b.views[rf.u_slot], st_b.views[rf.v_slot]};
                            },
                            prof.similarity, prof.coverage, prof.cov_mode, FailSpanMode::None, nthreads,
                            nullptr, view.scalar_first, metrics ? &metrics->align : nullptr);
                    };
                    if constexpr (sizeof(IdT) == 4) {
                        if (gpu_aligner && wave_dp >= 128)
                            gpu_aligner->align_batch(wave_tasks.data(), wave_res.data(), wave_dp);
                        else cpu_align();
                    } else {
                        cpu_align();
                    }
                    for (size_t k = 0; k < wave_dp; ++k) {
                        if (wave_res[k].passed) {
                            const auto& rf = wave_refs[k];
                            states[rf.basin_wave_idx].slot_edges.push_back(VerifiedEdge{
                                rf.u_slot, rf.v_slot, pack_identity_q15(wave_res[k].identity), 0});
                        }
                    }
                }

                // Step C1: Parallel initial O(|V|+|E|) Dynamic Set-Cover + collect cross-basin residual `extra_tasks`
                if (metrics) metrics->align_s += elapsed();
                for (auto& v : th_tasks) v.clear();
                for (auto& v : th_refs) v.clear();
                std::vector<double> basin_ms(wn, 0.0);
                align::WorkerFinish covered(metrics ? nthreads : 0);

                #pragma omp parallel num_threads(nthreads) reduction(+:total_dp)
                {
                    const size_t tid = static_cast<size_t>(omp_get_thread_num());
                    std::vector<std::pair<IdT, IdT>> assignments;

                    #pragma omp for schedule(dynamic, 1) nowait
                    for (size_t wi = 0; wi < wn; ++wi) {
                        const auto tb0 = std::chrono::steady_clock::now();
                        assignments.clear();
                        const auto gst = greedy.begin_basin_set_cover_collect_residual(
                            static_cast<uint32_t>(wi), 1, th_ws[tid], states[wi],
                            th_tasks[tid], th_refs[tid], assignments);
                        total_dp += gst.banded_alignments;
                        if (!states[wi].needs_residual_pass) {
                            for (const auto& [real_member, real_rep] : assignments) {
                                const size_t dst_sub = static_cast<size_t>(lookup_sub_idx(real_member));
                                out_active_rep[dst_sub] = real_rep;
                            }
                            fc_bar.add(basins[w0 + wi].length);
                        }
                        basin_ms[wi] = std::chrono::duration<double, std::milli>(
                            std::chrono::steady_clock::now() - tb0).count();
                    }
                    if (metrics) covered.record(omp_get_thread_num());
                }
                if (metrics) {
                    metrics->cover_tail_s += covered.mean_gap();
                    metrics->cover_s += elapsed();
                }

                // Step C2: Unified Multi-GPU / 64-Core AVX-512 SIMD Residual Consolidation Batch across all 512 basins!
                size_t res_dp = 0;
                for (const auto& v : th_tasks) res_dp += v.size();
                if (res_dp > 0) {
                    std::vector<AlignTaskId> res_tasks;
                    std::vector<BasinGraphPendingRef> res_refs;
                    res_tasks.reserve(res_dp);
                    res_refs.reserve(res_dp);
                    for (size_t t = 0; t < static_cast<size_t>(nthreads); ++t) {
                        res_tasks.insert(res_tasks.end(), th_tasks[t].begin(), th_tasks[t].end());
                        res_refs.insert(res_refs.end(), th_refs[t].begin(), th_refs[t].end());
                    }

                    std::vector<AlignPairResult> res_out(res_dp);
                    const auto cpu_align = [&] {
                        align::align_banded_batch_views_simd(
                            res_tasks.data(), res_out.data(), res_dp,
                            [&](size_t k) noexcept {
                                const auto& rf = res_refs[k];
                                const auto& st_b = states[rf.basin_wave_idx];
                                return std::pair<std::string_view, std::string_view>{
                                    st_b.views[rf.u_slot], st_b.views[rf.v_slot]};
                            },
                            prof.similarity, prof.coverage, prof.cov_mode, FailSpanMode::None, nthreads,
                            nullptr, view.scalar_first, metrics ? &metrics->residual : nullptr);
                    };
                    if constexpr (sizeof(IdT) == 4) {
                        if (gpu_aligner && res_dp >= 128)
                            gpu_aligner->align_batch(res_tasks.data(), res_out.data(), res_dp);
                        else cpu_align();
                    } else {
                        cpu_align();
                    }
                    for (size_t k = 0; k < res_dp; ++k) {
                        if (res_out[k].passed) {
                            const auto& rf = res_refs[k];
                            states[rf.basin_wave_idx].slot_edges.push_back(VerifiedEdge{
                                rf.u_slot, rf.v_slot, pack_identity_q15(res_out[k].identity), 0});
                        }
                    }

                    // Step C3: Parallel second-pass Set-Cover + Best-Identity Re-Homing on residual basins
                    if (metrics) metrics->residual_s += elapsed();
                    align::WorkerFinish finished(metrics ? nthreads : 0);
                    std::vector<uint32_t> pending_wi;
                    for (size_t wi = 0; wi < wn; ++wi) {
                        if (states[wi].needs_residual_pass) pending_wi.push_back(static_cast<uint32_t>(wi));
                    }
                    #pragma omp parallel num_threads(nthreads)
                    {
                        std::vector<std::pair<IdT, IdT>> assignments;
                        #pragma omp for schedule(dynamic, 1) nowait
                        for (size_t pi = 0; pi < pending_wi.size(); ++pi) {
                            const uint32_t wi = pending_wi[pi];
                            const auto tb0 = std::chrono::steady_clock::now();
                            assignments.clear();
                            greedy.complete_basin_set_cover_after_residual(1, states[wi], assignments);
                            for (const auto& [real_member, real_rep] : assignments) {
                                const size_t dst_sub = static_cast<size_t>(lookup_sub_idx(real_member));
                                out_active_rep[dst_sub] = real_rep;
                            }
                            fc_bar.add(basins[w0 + wi].length);
                            basin_ms[wi] += std::chrono::duration<double, std::milli>(
                                std::chrono::steady_clock::now() - tb0).count();
                        }
                        if (metrics) finished.record(omp_get_thread_num());
                    }
                    if (metrics) {
                        metrics->finish_tail_s += finished.mean_gap();
                        metrics->finish_s += elapsed();
                    }
                } else if (metrics) {
                    metrics->residual_s += elapsed();
                }
                for (size_t wi = 0; wi < wn; ++wi) {
                    if (basin_ms[wi] > max_single_basin_ms) max_single_basin_ms = basin_ms[wi];
                }
                w0 = w1;
            }
            if (metrics) {
                for (const auto& worker : scan.workers) {
                    metrics->scan_chunks += worker.chunks;
                    metrics->scan_members += worker.members;
                    metrics->scan_assisted += worker.assisted;
                }
            }
        } else {
            #pragma omp parallel num_threads(nthreads) reduction(+:total_dp) reduction(max:max_single_basin_ms)
            {
                GreedyClusterWorkspaceT<IdT> gws;
                std::vector<IdT> basin_real_ids;
                std::vector<std::pair<IdT, IdT>> assignments;

                #pragma omp for schedule(dynamic, 1)
                for (size_t bi = giant_end; bi < micro_begin; ++bi) {
                    const auto tb0 = std::chrono::steady_clock::now();
                    const auto& span = basins[bi];
                    basin_real_ids.resize(span.length);
                    for (uint32_t k = 0; k < span.length; ++k) {
                        basin_real_ids[k] = map_to_seq_id(root_pairs[span.offset + k].seq_id);
                    }
                    const VerEdgeId* seed_ptr =
                        basin_edges.empty() ? nullptr : (basin_edges.data() + basin_edge_off[bi]);
                    const size_t seed_cnt =
                        basin_edges.empty() ? 0 : (basin_edge_off[bi + 1] - basin_edge_off[bi]);

                    assignments.clear();
                    const auto gst = greedy.cluster_group(
                        basin_real_ids.data(), basin_real_ids.size(), gws, assignments,
                        seed_ptr, seed_cnt, view.negatives);
                    total_dp += gst.banded_alignments;

                    for (const auto& [real_member, real_rep] : assignments) {
                        const size_t dst_sub = static_cast<size_t>(lookup_sub_idx(real_member));
                        out_active_rep[dst_sub] = real_rep;
                    }
                    fc_bar.add(span.length);
                    const double b_ms = std::chrono::duration<double, std::milli>(
                        std::chrono::steady_clock::now() - tb0).count();
                    if (b_ms > max_single_basin_ms) max_single_basin_ms = b_ms;
                }
            }
        }
    }

    if (view.profile) {
        timer.finish(total_dp);
        timer.begin(view.profile->micro);
    }
    // Tier 3 (`2..16`)
    if (micro_begin < basins.size()) {
        const size_t num_micro = basins.size() - micro_begin;
        const size_t micro_batch_sz = std::clamp<size_t>(
            num_micro / std::max<size_t>(1, static_cast<size_t>(nthreads) * 4), 32, 256);
        const size_t num_batches = (num_micro + micro_batch_sz - 1) / micro_batch_sz;
        const bool batch_micro_simd = (use_graph_set_cover && !prof.fast_mode);

        #pragma omp parallel num_threads(nthreads) reduction(+:total_dp, fast_stars) reduction(max:max_single_basin_ms)
        {
            ScratchArena batch_arena(1024ULL * 1024);
            ScratchArena micro_dp_arena(256ULL * 1024);
            std::vector<IdT> star_ids;
            std::vector<IdT> batch_ids;
            batch_ids.reserve(micro_batch_sz * 8);
            std::vector<uint32_t> batch_offs(micro_batch_sz + 1);
            std::vector<size_t> batch_chars(micro_batch_sz);
            std::vector<size_t> unresolved_bi;
            unresolved_bi.reserve(micro_batch_sz);
            std::vector<std::pair<IdT, uint32_t>> fetch_perm;
            std::vector<IdT> sorted_fetch_ids;
            std::vector<aastore::SequenceId> batch_id_sc;
            GreedyClusterWorkspaceT<IdT> gws;
            std::vector<std::pair<IdT, IdT>> assignments;
            std::vector<MicroBasinSetCoverState> micro_states;
            std::vector<AlignTaskId> micro_tasks;
            std::vector<MicroBasinPendingRef> micro_refs;
            std::vector<AlignPairResult> micro_res;
            if (batch_micro_simd) {
                micro_states.reserve(micro_batch_sz);
                micro_tasks.reserve(micro_batch_sz * 4);
                micro_refs.reserve(micro_batch_sz * 4);
            }

            #pragma omp for schedule(dynamic, 1)
            for (size_t mb = 0; mb < num_batches; ++mb) {
                const size_t b0 = micro_begin + mb * micro_batch_sz;
                const size_t b1 = std::min<size_t>(basins.size(), b0 + micro_batch_sz);
                const size_t nb = b1 - b0;

                batch_ids.clear();
                unresolved_bi.clear();
                size_t total_chars = 0;
                uint64_t fast_seqs = 0;
                batch_offs[0] = 0;

                for (size_t k = 0; k < nb; ++k) {
                    const size_t bi = b0 + k;
                    const auto& sp = basins[bi];
                    star_ids.resize(sp.length);
                    for (uint32_t j = 0; j < sp.length; ++j) {
                        star_ids[j] = map_to_seq_id(root_pairs[sp.offset + j].seq_id);
                    }
                    const VerEdgeId* seed_ptr =
                        basin_edges.empty() ? nullptr : (basin_edges.data() + basin_edge_off[bi]);
                    const size_t seed_cnt =
                        basin_edges.empty() ? 0 : (basin_edge_off[bi + 1] - basin_edge_off[bi]);

                    assignments.clear();
                    if (greedy.try_resolve_star_from_seed_edges(
                            star_ids.data(), star_ids.size(), seed_ptr, seed_cnt, assignments)) {
                        ++fast_stars;
                        fast_seqs += sp.length;
                        for (const auto& [real_member, real_rep] : assignments) {
                            const size_t dst_sub = static_cast<size_t>(lookup_sub_idx(real_member));
                            out_active_rep[dst_sub] = real_rep;
                        }
                        continue;
                    }

                    const size_t off = batch_ids.size();
                    size_t b_chars = 0;
                    for (IdT rid : star_ids) {
                        batch_ids.push_back(rid);
                        b_chars += provider.length(rid);
                    }
                    total_chars += b_chars;
                    std::sort(batch_ids.begin() + static_cast<ptrdiff_t>(off), batch_ids.end(),
                              [&](IdT a, IdT b) {
                                  const uint32_t la = provider.length(a);
                                  const uint32_t lb = provider.length(b);
                                  return (la != lb) ? (la > lb) : (a < b);
                              });
                    batch_chars[unresolved_bi.size()] = b_chars;
                    unresolved_bi.push_back(bi);
                    batch_offs[unresolved_bi.size()] = static_cast<uint32_t>(batch_ids.size());
                }

                if (!unresolved_bi.empty()) {
                    const size_t total_ids = batch_ids.size();
                    fetch_perm.resize(total_ids);
                    for (size_t idx = 0; idx < total_ids; ++idx) {
                        fetch_perm[idx] = {batch_ids[idx], static_cast<uint32_t>(idx)};
                    }
                    std::sort(fetch_perm.begin(), fetch_perm.end(),
                              [](const auto& a, const auto& b) noexcept { return a.first < b.first; });
                    sorted_fetch_ids.resize(total_ids);
                    for (size_t idx = 0; idx < total_ids; ++idx) {
                        sorted_fetch_ids[idx] = fetch_perm[idx].first;
                    }

                    batch_arena.reset();
                    batch_arena.ensure_capacity(
                        total_chars + total_ids * (sizeof(char*) + 2 * sizeof(std::string_view)) + 16384);
                    std::string_view* sorted_views = batch_arena.allocate<std::string_view>(total_ids);
                    std::string_view* batch_views  = batch_arena.allocate<std::string_view>(total_ids);
                    provider.fetch_into_arena(
                        sorted_fetch_ids.data(), total_ids, batch_arena, sorted_views, batch_id_sc, /*input_sorted=*/true);
                    for (size_t idx = 0; idx < total_ids; ++idx) {
                        batch_views[fetch_perm[idx].second] = sorted_views[idx];
                    }

                    if (batch_micro_simd) {
                        const auto tb0 = std::chrono::steady_clock::now();
                        micro_states.clear();
                        micro_tasks.clear();
                        micro_refs.clear();

                        for (size_t u = 0; u < unresolved_bi.size(); ++u) {
                            const size_t bi = unresolved_bi[u];
                            const uint32_t off = batch_offs[u];
                            const uint32_t cnt = batch_offs[u + 1] - off;
                            const VerEdgeId* seed_ptr =
                                basin_edges.empty() ? nullptr : (basin_edges.data() + basin_edge_off[bi]);
                            const size_t seed_cnt =
                                basin_edges.empty() ? 0 : (basin_edge_off[bi + 1] - basin_edge_off[bi]);

                            if (cnt <= 16 && batch_chars[u] <= 65536) {
                                const uint16_t lidx = static_cast<uint16_t>(micro_states.size());
                                micro_states.emplace_back();
                                uint64_t inline_dp = 0;
                                greedy.prepare_micro_set_cover(
                                    batch_ids.data() + off, batch_views + off, cnt, off, lidx,
                                    gws, micro_states.back(), micro_tasks, micro_refs, inline_dp,
                                    seed_ptr, seed_cnt, view.negatives);
                                total_dp += inline_dp;
                            } else {
                                assignments.clear();
                                const auto gst = greedy.cluster_predecoded(
                                    batch_ids.data() + off, batch_views + off, cnt, gws, assignments,
                                    seed_ptr, seed_cnt, view.negatives);
                                total_dp += gst.banded_alignments;
                                for (const auto& [real_member, real_rep] : assignments) {
                                    const size_t dst_sub = static_cast<size_t>(lookup_sub_idx(real_member));
                                    out_active_rep[dst_sub] = real_rep;
                                }
                            }
                        }

                        if (!micro_tasks.empty()) {
                            total_dp += micro_tasks.size();
                            micro_res.resize(micro_tasks.size());
                            align::align_banded_batch_views_simd(
                                micro_tasks.data(), micro_res.data(), micro_tasks.size(),
                                [&](size_t k) noexcept {
                                    const auto& rf = micro_refs[k];
                                    const uint32_t base = micro_states[rf.local_idx].ids_off;
                                    return std::pair<std::string_view, std::string_view>{
                                        batch_views[base + rf.j_slot], batch_views[base + rf.i_slot]};
                                },
                                prof.similarity, prof.coverage, prof.cov_mode, FailSpanMode::None,
                                /*nthreads=*/1, &micro_dp_arena);

                            for (size_t k = 0; k < micro_tasks.size(); ++k) {
                                if (micro_res[k].passed) {
                                    const auto& rf = micro_refs[k];
                                    auto& mst = micro_states[rf.local_idx];
                                    const uint16_t q = pack_identity_q15(micro_res[k].identity);
                                    mst.adj[rf.i_slot] |= static_cast<uint16_t>(1u << rf.j_slot);
                                    mst.adj[rf.j_slot] |= static_cast<uint16_t>(1u << rf.i_slot);
                                    mst.id_mat[rf.i_slot][rf.j_slot] = q;
                                    mst.id_mat[rf.j_slot][rf.i_slot] = q;
                                }
                            }
                        }

                        for (const auto& mst : micro_states) {
                            assignments.clear();
                            greedy.finalize_micro_set_cover(
                                batch_ids.data() + mst.ids_off, batch_views + mst.ids_off, mst, assignments);
                            for (const auto& [real_member, real_rep] : assignments) {
                                const size_t dst_sub = static_cast<size_t>(lookup_sub_idx(real_member));
                                out_active_rep[dst_sub] = real_rep;
                            }
                        }

                        const double avg_ms = std::chrono::duration<double, std::milli>(
                                                  std::chrono::steady_clock::now() - tb0)
                                                  .count() /
                                              static_cast<double>(std::max<size_t>(1, unresolved_bi.size()));
                        if (avg_ms > max_single_basin_ms) max_single_basin_ms = avg_ms;
                    } else {
                        for (size_t u = 0; u < unresolved_bi.size(); ++u) {
                            const size_t bi = unresolved_bi[u];
                            const uint32_t off = batch_offs[u];
                            const uint32_t cnt = batch_offs[u + 1] - off;
                            const VerEdgeId* seed_ptr =
                                basin_edges.empty() ? nullptr : (basin_edges.data() + basin_edge_off[bi]);
                            const size_t seed_cnt =
                                basin_edges.empty() ? 0 : (basin_edge_off[bi + 1] - basin_edge_off[bi]);

                            const auto tb0 = std::chrono::steady_clock::now();
                            assignments.clear();
                            const auto gst = greedy.cluster_predecoded(
                                batch_ids.data() + off, batch_views + off, cnt, gws, assignments,
                                seed_ptr, seed_cnt, view.negatives);
                            total_dp += gst.banded_alignments;
                            for (const auto& [real_member, real_rep] : assignments) {
                                const size_t dst_sub = static_cast<size_t>(lookup_sub_idx(real_member));
                                out_active_rep[dst_sub] = real_rep;
                            }
                            const double b_ms = std::chrono::duration<double, std::milli>(
                                std::chrono::steady_clock::now() - tb0).count();
                            if (b_ms > max_single_basin_ms) max_single_basin_ms = b_ms;
                        }
                    }
                }
                fc_bar.add(fast_seqs + batch_ids.size());
            }
        }
    }
    if (view.profile) timer.finish(total_dp);
    fc_bar.finish();
    return {total_dp, fast_stars, basin_edges.size(), max_single_basin_ms,
            giant_end, giant_members, giant_dp, giant_seconds};
}

namespace {

// Scale-Invariant L3-Resident Mega-Hub Re-Homing Pass:
// Indexes only the top M <= 4096 largest cluster representatives (|C_h| >= 16) in a 2 MiB L2
// presence bitset + 16 MiB 22-bit k-mer table over the 15-class BLOSUM62 spaced 6-of-8 template
// (`11010111`), then streams candidate sequences from smaller clusters in bounded 4,096-sequence
// sorted chunks. Every re-homed edge is directly verified by 1-hop AVX-512 Gotoh Banded SW, and
// multi-member representatives move ONLY when 0 dependents remain (100% 1-hop partition idempotency).
template <typename IdT>
void rehome_small_clusters_to_mega_hubs(const SeqProvider& provider,
                                        const SimilarityProfile& prof,
                                        std::vector<IdT>& inout_rep_of,
                                        const PipelineOptions& opts,
                                        uint64_t& out_dp_calls,
                                        CascadeStore<IdT>* cascade = nullptr) {
    auto* executor = opts.refinement_executor;
    const auto threads = opts.threads;
    const bool verbose = opts.verbose, show_progress = opts.show_progress;
    out_dp_calls = 0;
    if (prof.cluster_mode != ClusterMode::SetCover ||
        prof.cov_mode == CoverageMode::TargetShort ||
        prof.fast_mode ||
        prof.similarity >= 0.82f) {
        return;
    }
    const size_t total_n = cascade ? provider.num_sequences() : inout_rep_of.size();
    if (total_n < 1024 || total_n > 200000000ULL) return;
    // Disk-backed OpenMP must run the same final refinement as resident input.
    const bool centroids_only_mode = (total_n > 20000000ULL);
    if (centroids_only_mode && !opts.supports_disk_schedule() &&
        provider.storage_mode() != aastore::StorageMode::FullMemory) {
        return;
    }

    const auto t0 = std::chrono::steady_clock::now();
    const int nthreads = static_cast<int>(std::max<size_t>(1, threads));

    const uint32_t min_hub_sz = 16u;
    const uint32_t size_ratio = (prof.similarity >= 0.62f) ? 4u : 6u;
    constexpr size_t kMaxMegaHubs = 4096;
    constexpr uint32_t kMaxSourceClusterSize = 96;

    auto calc_req_hub_sz = [&](uint32_t csz) noexcept -> uint32_t {
        if (csz == 1u) return min_hub_sz;
        return std::max<uint32_t>(24u, csz * size_ratio);
    };

    struct MegaHubInfo {
        IdT rep_id;
        uint32_t sz;
        uint32_t len;
    };
    std::vector<MegaHubInfo> mega_hubs;
    std::vector<uint8_t> rep_sz;
    std::vector<uint64_t> singleton_rep_bits;
    mega_hubs.reserve(kMaxMegaHubs);

    // Count memberships in place. The smaller runs use full counts for hub
    // ranking. The centroid-only path keeps the original saturating counts.
    const auto collect_hubs = [&](auto& rep_cnt) {
        constexpr bool saturate = sizeof(rep_cnt[0]) == sizeof(uint16_t);
        scan_assignments(inout_rep_of, cascade, [&](size_t, const IdT* block, size_t n) {
            #pragma omp parallel for schedule(static) num_threads(nthreads)
            for (size_t i = 0; i < n; ++i) {
                auto& count = rep_cnt[block[i]];
                if constexpr (saturate) {
                    uint16_t cur = __atomic_load_n(&count, __ATOMIC_RELAXED);
                    while (cur < UINT16_MAX &&
                           !__atomic_compare_exchange_n(&count, &cur, static_cast<uint16_t>(cur+1),
                                                        true, __ATOMIC_RELAXED, __ATOMIC_RELAXED)) {}
                } else {
                    __atomic_fetch_add(&count, 1u, __ATOMIC_RELAXED);
                }
            }
        });
        if constexpr (saturate) singleton_rep_bits.assign((total_n+63)/64, 0ULL);
        else rep_sz.resize(total_n);
        scan_assignments(inout_rep_of, cascade, [&](size_t base, const IdT* block, size_t n) {
            // Assign whole bitset words to threads even at a window boundary.
            #pragma omp parallel num_threads(nthreads)
            {
                std::vector<MegaHubInfo> local_hubs;
                #pragma omp for schedule(static)
                for (size_t w = base/64; w < (base+n+63)/64; ++w) {
                    const size_t stop = std::min(base+n, (w+1)*64);
                    uint64_t mask = 0;
                    for (size_t u = std::max(base, w*64); u < stop; ++u) {
                        const uint32_t count = rep_cnt[u];
                        if constexpr (!saturate)
                            rep_sz[u] = static_cast<uint8_t>(std::clamp(count, 1u, 255u));
                        if (block[u-base] != u) continue;
                        if (count == 1) mask |= uint64_t{1} << (u & 63u);
                        else if (count >= min_hub_sz)
                            local_hubs.push_back({static_cast<IdT>(u), count, 0u});
                    }
                    if constexpr (saturate) singleton_rep_bits[w] |= mask;
                }
                if (!local_hubs.empty()) {
                    #pragma omp critical
                    {
                        mega_hubs.insert(mega_hubs.end(), local_hubs.begin(), local_hubs.end());
                    }
                }
            }
        });
    };
    if (centroids_only_mode) {
        std::vector<uint16_t> counts(total_n);
        collect_hubs(counts);
    } else {
        std::vector<uint32_t> counts(total_n);
        collect_hubs(counts);
    }
    if (mega_hubs.empty()) return;

    // Sort mega-hubs by descending cluster size (tie-broken by ascending rep_id).
    std::sort(mega_hubs.begin(), mega_hubs.end(),
              [](const MegaHubInfo& a, const MegaHubInfo& b) noexcept {
                  return (a.sz != b.sz) ? (a.sz > b.sz) : (a.rep_id < b.rep_id);
              });
    if (mega_hubs.size() > kMaxMegaHubs) {
        mega_hubs.resize(kMaxMegaHubs);
    }
    const size_t num_hubs = mega_hubs.size();
    for (size_t h = 0; h < num_hubs; ++h) {
        mega_hubs[h].len = provider.length(mega_hubs[h].rep_id);
    }

    // Precompute exact prefix count `end_hi_for_csz[csz]` of mega-hubs large enough for `csz in [1..96]`
    std::array<uint16_t, kMaxSourceClusterSize + 1> end_hi_for_csz{};
    for (uint32_t csz = 1; csz <= kMaxSourceClusterSize; ++csz) {
        const uint32_t req_sz = calc_req_hub_sz(csz);
        size_t hi = 0;
        while (hi < num_hubs && mega_hubs[hi].sz >= req_sz) ++hi;
        end_hi_for_csz[csz] = static_cast<uint16_t>(hi);
    }
    if (end_hi_for_csz[1] == 0) return;

    // Build 32 KiB L1 length-eligibility table `max_hub_sz_at_len` to skip impossible query lengths in O(1)
    constexpr uint32_t kLenCap = 8192;
    std::array<uint32_t, kLenCap> max_hub_sz_at_len{};
    uint32_t max_hub_sz_overflow = 0;
    for (size_t h = 0; h < num_hubs; ++h) {
        const uint32_t hl = mega_hubs[h].len;
        const uint32_t hsz = mega_hubs[h].sz;
        if (hl < 8) continue;
        uint32_t q_lo = 1;
        uint32_t q_hi = 1000000;
        if (prof.cov_mode == CoverageMode::Bidirectional && prof.coverage > 0.0f) {
            q_lo = static_cast<uint32_t>(std::max<int64_t>(
                1, static_cast<int64_t>(std::floor(static_cast<double>(hl) * prof.coverage)) - 1));
            q_hi = static_cast<uint32_t>(std::min<int64_t>(
                1000000, static_cast<int64_t>(std::ceil(static_cast<double>(hl) / prof.coverage)) + 1));
        }
        const uint32_t cap_hi = std::min<uint32_t>(q_hi, kLenCap - 1);
        for (uint32_t ql = std::min<uint32_t>(q_lo, kLenCap); ql <= cap_hi; ++ql) {
            if (hsz > max_hub_sz_at_len[ql]) max_hub_sz_at_len[ql] = hsz;
        }
        if (q_hi >= kLenCap && hsz > max_hub_sz_overflow) {
            max_hub_sz_overflow = hsz;
        }
    }

    // Decode all `num_hubs` sequence views once into `hub_arena` in ascending ID order (`input_sorted=true`)
    ScratchArena hub_arena(8ULL * 1024 * 1024);
    std::vector<std::string_view> hub_views(num_hubs);
    {
        std::vector<uint32_t> perm(num_hubs);
        std::iota(perm.begin(), perm.end(), 0u);
        std::sort(perm.begin(), perm.end(), [&](uint32_t a, uint32_t b) noexcept {
            return mega_hubs[a].rep_id < mega_hubs[b].rep_id;
        });
        std::vector<IdT> sorted_hids(num_hubs);
        size_t total_chars = 0;
        for (size_t i = 0; i < num_hubs; ++i) {
            sorted_hids[i] = mega_hubs[perm[i]].rep_id;
            total_chars += mega_hubs[perm[i]].len;
        }
        hub_arena.ensure_capacity(
            total_chars + num_hubs * (sizeof(char*) + sizeof(std::string_view)) + 65536);
        std::vector<std::string_view> tmp_views(num_hubs);
        std::vector<aastore::SequenceId> id_sc;
        provider.fetch_into_arena(
            sorted_hids.data(), num_hubs, hub_arena, tmp_views.data(),
            id_sc, /*input_sorted=*/true, std::min<size_t>(threads, 8));
        for (size_t i = 0; i < num_hubs; ++i) {
            hub_views[perm[i]] = tmp_views[i];
        }
    }

    // Entropy-balanced 15-class BLOSUM62 alphabet (max class freq <= 12.4%) + 6-of-8 template `11010111`
    uint8_t lut15[256];
    std::fill(std::begin(lut15), std::end(lut15), kInvalidResidue);
    {
        auto set15 = [&](char ch, uint8_t cls) noexcept {
            const auto u = static_cast<unsigned char>(ch);
            lut15[u] = cls;
            lut15[u + ('a' - 'A')] = cls;
        };
        set15('A', 0);
        set15('C', 1);
        set15('D', 2); set15('E', 2);
        set15('F', 3); set15('Y', 3);
        set15('G', 4);
        set15('H', 5);
        set15('I', 6); set15('V', 6);
        set15('L', 7); set15('M', 7);
        set15('K', 8); set15('R', 8);
        set15('N', 9);
        set15('Q', 10);
        set15('P', 11);
        set15('S', 12);
        set15('T', 13);
        set15('W', 14);
    }
    if (prof.similarity < 0.48f) {
        std::memcpy(lut15, prof.alphabet_lut, sizeof(lut15));
    }

    auto extract_spaced6 = [](uint32_t w) noexcept -> uint32_t {
        return (w & 0xFFFu) | (((w >> 16) & 0xFu) << 12) | (((w >> 24) & 0xFFu) << 16);
    };
    auto valid_seed24 = [](uint32_t raw24) noexcept -> bool {
        const uint32_t m =
            (1u << (raw24 & 0xFu)) | (1u << ((raw24 >> 4) & 0xFu)) |
            (1u << ((raw24 >> 8) & 0xFu)) | (1u << ((raw24 >> 12) & 0xFu)) |
            (1u << ((raw24 >> 16) & 0xFu)) | (1u << ((raw24 >> 20) & 0xFu));
        return __builtin_popcount(m) >= 3;
    };
    // Exact reversible bijection on 24-bit keys -> 2 MiB L2 presence bitset + 22-bit bucket + 2-bit fp
    auto mix_key24 = [](uint32_t k24) noexcept -> uint32_t {
        uint32_t x = k24 ^ (k24 >> 12);
        x = (x * 0x1B873593u) & 0xFFFFFFu;
        x ^= (x >> 13);
        return x;
    };

    constexpr size_t kTableBuckets = 1ULL << 22;  // 4,194,304 buckets = 16 MiB flat L3 table
    constexpr uint32_t kEndPosting = 0x00FFFFFFu;
    constexpr uint8_t kMaxBucketPostings = 64;

    struct HubPosting {
        uint16_t hub_idx;
        uint16_t pos16;
        uint32_t next_and_fp;  // bits [25:24] = fp2, bits [23:0] = next index (or kEndPosting)
    };
    static_assert(sizeof(HubPosting) == 8, "HubPosting must be 8 bytes");

    std::vector<uint64_t> present24(1ULL << 18, 0ULL);  // 2^24 bits = 2.0 MiB L2-resident filter!
    std::vector<uint32_t> head22(kTableBuckets, kEndPosting);
    std::vector<HubPosting> pool;
    {
        struct StagedSeed {
            uint32_t mixed24;
            uint16_t hub_idx;
            uint16_t pos16;
        };
        std::vector<StagedSeed> staged;
        staged.reserve(num_hubs * 240);
        std::vector<uint8_t> bucket_cnt(kTableBuckets, 0);

        // Stage largest mega-hubs FIRST (`hi = 0 .. num_hubs - 1`) so top hubs always win bucket caps!
        for (size_t hi = 0; hi < num_hubs; ++hi) {
            const std::string_view seq = hub_views[hi];
            if (seq.size() < 8) continue;
            uint32_t rw15 = 0;
            uint32_t run15 = 0;
            uint32_t recent_m[4] = {0xFFFFFFFFu, 0xFFFFFFFFu, 0xFFFFFFFFu, 0xFFFFFFFFu};

            const size_t lim = std::min<size_t>(seq.size(), 65533 + 7);
            for (size_t p = 0; p < lim; ++p) {
                const uint8_t c15 = lut15[static_cast<unsigned char>(seq[p])];
                if (c15 == kInvalidResidue) {
                    run15 = 0;
                    rw15 = 0;
                    continue;
                }
                rw15 = (rw15 << 4) | c15;
                if (++run15 < 8) continue;
                const uint16_t sp = static_cast<uint16_t>(p - 7);

                const uint32_t r0 = extract_spaced6(rw15);
                if (!valid_seed24(r0)) continue;
                const uint32_t m24 = mix_key24(r0);
                if (m24 == recent_m[0] || m24 == recent_m[1] ||
                    m24 == recent_m[2] || m24 == recent_m[3]) {
                    continue;
                }
                recent_m[sp & 3u] = m24;
                const uint32_t b22 = m24 >> 2;
                if (bucket_cnt[b22] < kMaxBucketPostings && staged.size() < (kEndPosting - 2)) {
                    ++bucket_cnt[b22];
                    present24[m24 >> 6] |= (1ULL << (m24 & 63u));
                    staged.push_back(StagedSeed{m24, static_cast<uint16_t>(hi), sp});
                }
            }
        }

        // Link in reverse so each bucket's chain is strictly ordered by ascending `hub_idx` (`sz DESC`)!
        pool.resize(staged.size());
        for (size_t idx = staged.size(); idx > 0; --idx) {
            const auto& st = staged[idx - 1];
            const uint32_t b22 = st.mixed24 >> 2;
            const uint32_t fp2 = st.mixed24 & 3u;
            const uint32_t pidx = static_cast<uint32_t>(staged.size() - idx);
            pool[pidx] = HubPosting{
                st.hub_idx,
                st.pos16,
                (fp2 << 24) | head22[b22]
            };
            head22[b22] = pidx;
        }
    }
    if (pool.empty()) return;

    struct RehomeWinner {
        IdT seq_id;
        IdT new_rep;
    };
    std::vector<RehomeWinner> rehome_winners;

    constexpr size_t kScanChunk = 4096;
    const size_t num_chunks = (total_n + kScanChunk - 1) / kScanChunk;
    std::atomic<bool> read_failed{false};
    std::exception_ptr read_error;
    const int32_t diag_tol = static_cast<int32_t>(prof.band_width);
    const uint64_t* present_ptr = present24.data();
    uint64_t total_dp = 0;

    ProgressBar mh_bar("MegaHubRehome", total_n, verbose && show_progress);

    struct QueryBest {
        double score = -1.0;
        uint16_t hi = UINT16_MAX;
    };
    auto consider_hub = [&](QueryBest& best, uint16_t hi, float identity) {
        const double margin = std::max(0.0, static_cast<double>(identity - prof.similarity));
        const double sc = static_cast<double>(mega_hubs[hi].sz) * (0.55 + 1.5 * margin);
        if (sc > best.score || (sc == best.score && hi < best.hi)) {
            best.score = sc;
            best.hi = hi;
        }
    };
    struct HubCandidate {
        IdT query;
        uint16_t hi;
        int16_t diag;
        uint16_t bw;
    };
    auto scan_chunks = [&](size_t first, size_t last, std::vector<HubCandidate>* pending) {
    // Read the wave before entering OpenMP. In centroid-only mode the
    // bitset already proves that each eligible sequence represents itself.
    const size_t base = first * kScanChunk;
    std::vector<IdT> window;
    const IdT* assignments = nullptr;
    if (!centroids_only_mode) {
        if (cascade) {
            window.resize(std::min(total_n, last * kScanChunk) - base);
            cascade->read_range(base, window.data(), window.size());
            assignments = window.data();
        } else assignments = inout_rep_of.data() + base;
    }
    #pragma omp parallel num_threads(nthreads) reduction(+:total_dp)
    {
        struct HubHitSlot {
            int16_t d0 = 0, min0 = 0, max0 = 0;
            uint16_t hits0 = 0, last_q0 = 0;
            int16_t d1 = 0, min1 = 0, max1 = 0;
            uint16_t hits1 = 0, last_q1 = 0;
            uint8_t touched = 0;
            uint8_t len_ok = 0;
        };
        struct PendingDpItem {
            uint16_t qi;
            uint16_t hi;
        };

        ScratchArena scan_arena(2ULL * 1024 * 1024);
        std::vector<IdT> cand_ids;
        cand_ids.reserve(kScanChunk);
        std::vector<uint16_t> cand_end_hi;
        cand_end_hi.reserve(kScanChunk);
        std::vector<aastore::SequenceId> id_sc;

        std::vector<HubHitSlot> hit_slots(num_hubs);
        std::vector<uint16_t> touched_hubs;
        touched_hubs.reserve(256);

        std::vector<PendingDpItem> dp_items;
        dp_items.reserve(kScanChunk * 2);
        std::vector<AlignPairTask> dp_tasks;
        dp_tasks.reserve(kScanChunk * 2);
        std::vector<AlignPairResult> dp_res;
        std::vector<QueryBest> q_best(kScanChunk);
        std::vector<RehomeWinner> local_winners;

        auto probe_bucket = [&](uint32_t m24,
                                uint16_t q_pos,
                                uint32_t lu,
                                IdT orig_r,
                                uint16_t end_hi) noexcept {
            const uint32_t b22 = m24 >> 2;
            const uint32_t fp2 = m24 & 3u;
            uint32_t pidx = head22[b22];
            while (pidx != kEndPosting) {
                const HubPosting hp = pool[pidx];
                if (hp.hub_idx >= end_hi) break;  // Chain is ordered by `hub_idx ASC` (`sz DESC`)!
                pidx = hp.next_and_fp & kEndPosting;
                if ((hp.next_and_fp >> 24) != fp2) continue;

                auto& sl = hit_slots[hp.hub_idx];
                if (!sl.touched) {
                    sl.touched = 1;
                    touched_hubs.push_back(hp.hub_idx);
                    const auto& mh = mega_hubs[hp.hub_idx];
                    sl.len_ok = (mh.rep_id != orig_r &&
                                 pass_length_gate(lu, mh.len, prof.coverage, prof.cov_mode))
                                    ? 1u
                                    : 0u;
                }
                if (!sl.len_ok) continue;

                const int16_t d = static_cast<int16_t>(
                    std::clamp<int32_t>(static_cast<int32_t>(q_pos) - static_cast<int32_t>(hp.pos16),
                                        -32767, 32767));
                if (sl.hits0 == 0) {
                    sl.d0 = sl.min0 = sl.max0 = d;
                    sl.hits0 = 1;
                    sl.last_q0 = q_pos;
                } else if (std::abs(static_cast<int32_t>(d) - static_cast<int32_t>(sl.d0)) <= diag_tol) {
                    if (q_pos >= sl.last_q0 + 2) {
                        ++sl.hits0;
                        sl.last_q0 = q_pos;
                        if (d < sl.min0) sl.min0 = d;
                        if (d > sl.max0) sl.max0 = d;
                    }
                } else if (sl.hits1 == 0) {
                    sl.d1 = sl.min1 = sl.max1 = d;
                    sl.hits1 = 1;
                    sl.last_q1 = q_pos;
                } else if (std::abs(static_cast<int32_t>(d) - static_cast<int32_t>(sl.d1)) <= diag_tol) {
                    if (q_pos >= sl.last_q1 + 2) {
                        ++sl.hits1;
                        sl.last_q1 = q_pos;
                        if (d < sl.min1) sl.min1 = d;
                        if (d > sl.max1) sl.max1 = d;
                    }
                } else if (sl.hits1 == 1) {
                    sl.d1 = sl.min1 = sl.max1 = d;
                    sl.last_q1 = q_pos;
                }
            }
        };

        #pragma omp for schedule(dynamic, 1)
        for (size_t ci = first; ci < last; ++ci) {
            if (read_failed.load(std::memory_order_relaxed)) continue;
            const size_t c0 = ci * kScanChunk;
            const size_t c1 = std::min<size_t>(total_n, c0 + kScanChunk);

            cand_ids.clear();
            cand_end_hi.clear();
            size_t total_chars = 0;

            for (size_t u = c0; u < c1; ++u) {
                const IdT uid = static_cast<IdT>(u);
                uint8_t csz = 1u;
                if (centroids_only_mode) {
                    if (((singleton_rep_bits[u >> 6] >> (u & 63u)) & 1ULL) == 0ULL) continue;
                } else {
                    const IdT orig_r = assignments[u-base];
                    csz = rep_sz[static_cast<size_t>(orig_r)];
                    if (csz == 0 || csz > kMaxSourceClusterSize) continue;
                }
                const uint16_t end_hi = end_hi_for_csz[csz];
                if (end_hi == 0) continue;

                const uint32_t lu = provider.length(uid);
                if (lu < 11) continue;
                const uint32_t avail_sz = (lu < kLenCap) ? max_hub_sz_at_len[lu] : max_hub_sz_overflow;
                if (avail_sz < calc_req_hub_sz(csz)) continue;

                cand_ids.push_back(uid);
                cand_end_hi.push_back(end_hi);
                total_chars += lu;
            }

            const size_t n_cand = cand_ids.size();
            if (n_cand == 0) {
                mh_bar.add(c1 - c0);
                continue;
            }

            scan_arena.reset();
            scan_arena.ensure_capacity(
                total_chars + n_cand * (sizeof(char*) + sizeof(std::string_view)) + 65536);
            std::string_view* cand_views = scan_arena.allocate<std::string_view>(n_cand);
            try {
                provider.fetch_into_arena(
                    cand_ids.data(), n_cand, scan_arena, cand_views, id_sc, /*input_sorted=*/true, 1);
            } catch (...) {
                // Propagate I/O errors after the OpenMP team joins and before
                // any assignments are changed.
                if (!read_failed.exchange(true)) read_error = std::current_exception();
                continue;
            }

            dp_items.clear();
            dp_tasks.clear();

            for (size_t qi = 0; qi < n_cand; ++qi) {
                q_best[qi] = QueryBest{};
                const std::string_view seq_u = cand_views[qi];
                const uint32_t lu = static_cast<uint32_t>(seq_u.size());
                if (lu < 8) continue;

                const IdT uid = cand_ids[qi];
                const IdT orig_r = centroids_only_mode ? uid : assignments[uid-base];
                const uint16_t end_hi = cand_end_hi[qi];

                uint32_t rw15 = 0;
                uint32_t run15 = 0;
                const size_t lim = std::min<size_t>(seq_u.size(), 65533 + 7);
                const bool stride2 = (lu > 200);

                for (size_t p = 0; p < lim; ++p) {
                    const uint8_t c15 = lut15[static_cast<unsigned char>(seq_u[p])];
                    if (c15 == kInvalidResidue) {
                        run15 = 0;
                        rw15 = 0;
                        continue;
                    }
                    rw15 = (rw15 << 4) | c15;
                    if (++run15 < 8) continue;
                    if (stride2 && ((p & 1u) != 0)) continue;

                    const uint32_t m24 = mix_key24(extract_spaced6(rw15));
                    // 2 MiB L2-resident presence filter rejects ~90%+ of k-mers AND all <3-class seeds!
                    if (((present_ptr[m24 >> 6] >> (m24 & 63u)) & 1ULL) == 0ULL) continue;

                    probe_bucket(m24, static_cast<uint16_t>(p - 7), lu, orig_r, end_hi);
                }

                if (touched_hubs.empty()) continue;

                struct TopCand {
                    uint16_t hits;
                    uint16_t hi;
                    int16_t mid_diag;
                    uint16_t bw;
                };
                TopCand top4[4];
                size_t n_top = 0;

                for (uint16_t hi : touched_hubs) {
                    auto& sl = hit_slots[hi];
                    const bool use0 = (sl.hits0 >= sl.hits1);
                    const uint16_t bh = use0 ? sl.hits0 : sl.hits1;
                    if (bh >= 2) {
                        const int32_t mn = use0 ? sl.min0 : sl.min1;
                        const int32_t mx = use0 ? sl.max0 : sl.max1;
                        const int16_t mid_d = static_cast<int16_t>((mn + mx) / 2);
                        const uint16_t bw = std::max<uint16_t>(
                            prof.band_width,
                            static_cast<uint16_t>(std::min<int32_t>(64, (mx - mn) + 16)));
                        const TopCand tc{bh, hi, mid_d, bw};
                        // Maintain top 4 by `(hits DESC, hi ASC)`
                        size_t ins = n_top;
                        while (ins > 0 &&
                               (tc.hits > top4[ins - 1].hits ||
                                (tc.hits == top4[ins - 1].hits && tc.hi < top4[ins - 1].hi))) {
                            if (ins < 4) top4[ins] = top4[ins - 1];
                            --ins;
                        }
                        if (ins < 4) {
                            top4[ins] = tc;
                            if (n_top < 4) ++n_top;
                        }
                    }
                    sl = HubHitSlot{};
                }
                touched_hubs.clear();

                for (size_t ti = 0; ti < n_top; ++ti) {
                    const auto& tc = top4[ti];
                    const auto de = align::evaluate_anchor_diagonal(
                        seq_u, hub_views[tc.hi], tc.mid_diag, prof);
                    if (de.decision == align::DiagDecision::Reject) continue;

                    if (pending) {
                        pending[ci - first].push_back(HubCandidate{uid, tc.hi, tc.mid_diag, tc.bw});
                        continue;
                    }
                    dp_items.push_back(PendingDpItem{static_cast<uint16_t>(qi), tc.hi});
                    dp_tasks.push_back(AlignPairTask{0, 0, tc.mid_diag, tc.bw});
                }
            }

            if (!dp_tasks.empty()) {
                const size_t n_dp = dp_tasks.size();
                dp_res.resize(n_dp);
                align::align_banded_batch_views_simd(
                    dp_tasks.data(), dp_res.data(), n_dp,
                    [&](size_t di) noexcept {
                        const auto& it = dp_items[di];
                        return std::pair<std::string_view, std::string_view>{
                            cand_views[it.qi], hub_views[it.hi]};
                    },
                    prof.similarity, prof.coverage, prof.cov_mode, FailSpanMode::None, 1);
                total_dp += n_dp;

                // Wide-band (bw = 64) retry for any candidate pair with narrower initial band
                std::vector<size_t> retry_idx;
                std::vector<AlignPairTask> retry_tasks;
                for (size_t di = 0; di < n_dp; ++di) {
                    if (!dp_res[di].passed && dp_tasks[di].band_width < 64) {
                        retry_idx.push_back(di);
                        retry_tasks.push_back(AlignPairTask{0, 0, dp_tasks[di].diag_hint, 64});
                    }
                }
                if (!retry_tasks.empty()) {
                    std::vector<AlignPairResult> retry_res(retry_tasks.size());
                    align::align_banded_batch_views_simd(
                        retry_tasks.data(), retry_res.data(), retry_tasks.size(),
                        [&](size_t ri) noexcept {
                            const auto& it = dp_items[retry_idx[ri]];
                            return std::pair<std::string_view, std::string_view>{
                                cand_views[it.qi], hub_views[it.hi]};
                        },
                        prof.similarity, prof.coverage, prof.cov_mode, FailSpanMode::None, 1);
                    total_dp += retry_tasks.size();
                    for (size_t ri = 0; ri < retry_tasks.size(); ++ri) {
                        if (retry_res[ri].passed) {
                            dp_res[retry_idx[ri]] = retry_res[ri];
                        }
                    }
                }

                for (size_t di = 0; di < n_dp; ++di) {
                    if (!dp_res[di].passed) continue;
                    const uint16_t qi = dp_items[di].qi;
                    const uint16_t hi = dp_items[di].hi;
                    consider_hub(q_best[qi], hi, dp_res[di].identity);
                }

                for (size_t qi = 0; qi < n_cand; ++qi) {
                    if (q_best[qi].hi != UINT16_MAX) {
                        local_winners.push_back(RehomeWinner{
                            cand_ids[qi], mega_hubs[q_best[qi].hi].rep_id});
                    }
                }
            }

            mh_bar.add(c1 - c0);
        }

        if (!local_winners.empty()) {
            #pragma omp critical
            {
                rehome_winners.insert(rehome_winners.end(), local_winners.begin(), local_winners.end());
            }
        }
    }
    if (read_error) std::rethrow_exception(read_error);
    };
    constexpr size_t chunks_per_wave = 128;
    if (executor) {
        // Each query occurs in exactly one chunk. Concatenate chunks in input
        // order so all of a query's candidates stay together during scoring.
        for (size_t first = 0; first < num_chunks; first += chunks_per_wave) {
            const size_t last = std::min(num_chunks, first + chunks_per_wave);
            std::vector<std::vector<HubCandidate>> pending(last - first);
            scan_chunks(first, last, pending.data());
            size_t count = 0;
            for (const auto& chunk : pending) count += chunk.size();
            std::vector<AlignPairTaskT<IdT>> tasks;
            tasks.reserve(count);
            for (const auto& chunk : pending) {
                for (const auto& c : chunk) {
                    tasks.push_back(AlignPairTaskT<IdT>{c.query, mega_hubs[c.hi].rep_id, c.diag, c.bw});
                }
            }
            std::vector<AlignPairResult> results;
            total_dp += evaluate_rehome_wave(*executor, BatchStage::MegaHub, prof, tasks, results,
                                             [](auto& retry) {
                if (retry.band_width >= 64) return false;
                retry.band_width = 64;
                return true;
            });
            size_t i = 0;
            for (const auto& chunk : pending) {
                size_t pos = 0;
                while (pos < chunk.size()) {
                    const IdT query = chunk[pos].query;
                    QueryBest best;
                    do {
                        if (results[i].passed) consider_hub(best, chunk[pos].hi, results[i].identity);
                        ++i;
                        ++pos;
                    } while (pos < chunk.size() && chunk[pos].query == query);
                    if (best.hi != UINT16_MAX)
                        rehome_winners.push_back(RehomeWinner{query, mega_hubs[best.hi].rep_id});
                }
            }
        }
    } else if (cascade) {
        for (size_t first = 0; first < num_chunks; first += chunks_per_wave)
            scan_chunks(first, std::min(num_chunks, first + chunks_per_wave), nullptr);
    } else {
        scan_chunks(0, num_chunks, nullptr);
    }
    mh_bar.finish();
    out_dp_calls = total_dp;

    if (rehome_winners.empty()) return;

    // Deterministic Orphan-Free 2-Pass Commit (guarantees 100% 1-hop partition idempotency!)
    std::sort(rehome_winners.begin(), rehome_winners.end(),
              [](const RehomeWinner& a, const RehomeWinner& b) noexcept {
                  return a.seq_id < b.seq_id;
              });

    std::unordered_map<IdT, uint32_t> moved_out_members;
    if (!centroids_only_mode) moved_out_members.reserve(rehome_winners.size() * 2 + 16);
    // Every possible destination was a root at the start. Track only those
    // roots, so a dependent decision sees earlier moves even before a flush.
    struct HubState { bool incoming = false, moved = false; };
    std::unordered_map<IdT, HubState> hubs;
    hubs.reserve(num_hubs * 2 + 16);
    for (const auto& h : mega_hubs) hubs.emplace(h.rep_id, HubState{});

    std::vector<RehomeWinner> pending_multi_reps;
    uint64_t committed = 0;
    AssignmentChanges<IdT> changes(inout_rep_of, cascade);
    constexpr size_t window = CascadeStore<IdT>::window;
    std::vector<IdT> ids, originals;

    // Pass A. Each query occurs only once. Only winners in the current
    // window need their original representative fetched from its owner.
    for (size_t base = 0; base < rehome_winners.size(); base += window) {
        const size_t count = std::min(window, rehome_winners.size()-base);
        if (cascade && !centroids_only_mode) {
            ids.resize(count);
            originals.resize(count);
            for (size_t i = 0; i < count; ++i) ids[i] = rehome_winners[base+i].seq_id;
            cascade->read(ids.data(), originals.data(), count);
        }
        for (size_t i = 0; i < count; ++i) {
            const auto& w = rehome_winners[base+i];
            const IdT orig_r = centroids_only_mode ? w.seq_id :
                               (cascade ? originals[i] : inout_rep_of[w.seq_id]);
            if (orig_r == w.new_rep) continue;
            if (orig_r != w.seq_id) ++moved_out_members[orig_r];
            else if (!centroids_only_mode && rep_sz[w.seq_id] != 1u) {
                pending_multi_reps.push_back(w);
                continue;
            }
            // A non-root or singleton cannot itself be a selected hub.
            hubs.at(w.new_rep).incoming = true;
            changes.set(w.seq_id, w.new_rep);
            ++committed;
        }
        changes.flush();
    }

    // Pass B. A root may move only after all its dependents left, when it
    // has no incoming members and the destination remains a root.
    if (!pending_multi_reps.empty()) {
        std::sort(pending_multi_reps.begin(), pending_multi_reps.end(),
                  [&](const RehomeWinner& a, const RehomeWinner& b) noexcept {
                      const uint8_t sa = rep_sz[a.seq_id], sb = rep_sz[b.seq_id];
                      return (sa != sb) ? (sa < sb) : (a.seq_id < b.seq_id);
                  });
        for (size_t base = 0; base < pending_multi_reps.size(); base += window) {
            const size_t end = std::min(pending_multi_reps.size(), base + window);
            for (size_t i = base; i < end; ++i) {
                const auto& w = pending_multi_reps[i];
                const IdT r = w.seq_id;
                const uint8_t csz = rep_sz[r];
                if (csz >= 255u) continue;
                const auto src = hubs.find(r);
                if (src != hubs.end() && src->second.incoming) continue;
                auto& dst = hubs.at(w.new_rep);
                if (dst.moved) continue;
                const auto it = moved_out_members.find(r);
                const uint32_t moved_cnt = (it != moved_out_members.end()) ? it->second : 0u;
                if (moved_cnt == static_cast<uint32_t>(csz) - 1u) {
                    dst.incoming = true;
                    if (src != hubs.end()) src->second.moved = true;
                    changes.set(r, w.new_rep);
                    ++committed;
                }
            }
            changes.flush();
        }
    }

    if (verbose) {
        const double sec = std::chrono::duration<double>(
            std::chrono::steady_clock::now() - t0).count();
        std::cerr << "  [MegaHubRehome] Indexed " << num_hubs
                  << " mega-hubs; re-homed " << committed
                  << " small-cluster homologs (banded_dp=" << total_dp
                  << ") in " << std::fixed << std::setprecision(3) << sec << " s\n";
    }
}

// Directed Containment Minimizer Short-Fragment Leaf Absorption Pass (`--cov-mode 1` / `TargetShort`):
// - During Phase A LSH, cross-length edges are intentionally blocked from symmetric Union-Find so short
//   domains can NEVER bridge unrelated multi-domain proteins (`LongA -- Frag -- LongB`).
// - Moreover, global MinHash has collision probability only `L_short / L_long` per round (`6.7%` for 80 aa vs 1200 aa!).
// - Here, surviving representatives are ordered strictly by `(length DESC, seq_id ASC)` and indexed in
//   memory-bounded CSR tiles using `W = 10`-seed sliding-window minimizers (~16 aa window), while shorter
//   candidates probe with half-window `W_q = 5` minimizers (or all seeds when `L <= 48`), mathematically
//   guaranteeing 100% hit sensitivity on ANY >=16-aa conserved block regardless of parent protein length!
template <typename IdT>
void absorb_short_fragments_into_reps(const SeqProvider& provider,
                                      const SimilarityProfile& prof,
                                      uint32_t min_seq_len,
                                      uint64_t memory_limit_bytes,
                                      std::vector<IdT>& inout_rep_of,
                                      size_t threads,
                                      bool verbose,
                                      bool show_progress,
                                      uint64_t& out_dp_calls,
                                      CascadeStore<IdT>* cascade = nullptr) {
    out_dp_calls = 0;
    if (prof.cov_mode != CoverageMode::TargetShort ||
        prof.cluster_mode == ClusterMode::ConnectedComponent) {
        return;
    }

    const uint64_t total_n = cascade ? provider.num_sequences() : inout_rep_of.size();
    if (total_n < 2) return;

    const auto t0 = std::chrono::steady_clock::now();
    const int nthreads = static_cast<int>(std::max<size_t>(1, threads));

    // 1. Collect surviving root representatives `inout_rep_of[i] == i` with `length >= min_seq_len`
    std::vector<std::vector<IdT>> th_reps(static_cast<size_t>(nthreads));
    scan_assignments(inout_rep_of, cascade, [&](size_t base, const IdT* block, size_t n) {
        #pragma omp parallel num_threads(nthreads)
        {
            auto& loc = th_reps[static_cast<size_t>(omp_get_thread_num())];
            #pragma omp for schedule(static)
            for (size_t i = 0; i < n; ++i) {
                if (block[i] == base+i && provider.length(base+i) >= min_seq_len)
                    loc.push_back(static_cast<IdT>(base+i));
            }
        }
    });
    size_t num_reps = 0;
    for (const auto& v : th_reps) num_reps += v.size();
    if (num_reps < 2) return;

    std::vector<IdT> reps;
    reps.reserve(num_reps);
    for (auto& v : th_reps) {
        reps.insert(reps.end(), v.begin(), v.end());
        std::vector<IdT>().swap(v);
    }

    // Sort `reps` strictly by `(length DESC, seq_id ASC)` (64-bit clean!)
    if (num_reps >= 16384 && nthreads > 1) {
        ips2ra::parallel::sort(
            reps.begin(), reps.end(),
            [&](IdT id) noexcept { return UINT32_MAX - provider.length(id); },
            nthreads);
        // Within equal-length runs, sort by `id ASC` for deterministic canonical tie-breaking
        std::vector<RangeSpan> eq_runs;
        size_t r_beg = 0;
        while (r_beg < num_reps) {
            const uint32_t lv = provider.length(reps[r_beg]);
            size_t r_end = r_beg + 1;
            while (r_end < num_reps && provider.length(reps[r_end]) == lv) ++r_end;
            if (r_end - r_beg > 1) {
                eq_runs.push_back(RangeSpan::checked(r_beg, r_end - r_beg));
            }
            r_beg = r_end;
        }
        #pragma omp parallel for schedule(dynamic, 16) num_threads(nthreads)
        for (size_t ri = 0; ri < eq_runs.size(); ++ri) {
            const size_t s = static_cast<size_t>(eq_runs[ri].offset);
            const size_t e = s + eq_runs[ri].length;
            std::sort(reps.begin() + static_cast<ptrdiff_t>(s),
                      reps.begin() + static_cast<ptrdiff_t>(e));
        }
    } else {
        std::sort(reps.begin(), reps.end(), [&](IdT a, IdT b) noexcept {
            const uint32_t la = provider.length(a);
            const uint32_t lb = provider.length(b);
            return (la != lb) ? (la > lb) : (a < b);
        });
    }

    // 2. Build Seed Lookup & Minimizer Extractor
    const bool use_exact_7mer = (prof.similarity >= 0.78f);
    uint8_t lut[256];
    if (use_exact_7mer) {
        std::fill(std::begin(lut), std::end(lut), kInvalidResidue);
        constexpr const char* kAA20 = "ARNDCQEGHILKMFPSTWYV";
        for (uint8_t idx = 0; idx < 20; ++idx) {
            const unsigned char up = static_cast<unsigned char>(kAA20[idx]);
            lut[up] = idx;
            lut[up + ('a' - 'A')] = idx;
        }
    } else {
        std::memcpy(lut, prof.alphabet_lut, 256);
    }

    constexpr uint32_t kHashBuckets = 1u << 22;  // 4,194,304 CSR buckets (16 MiB offset array)
    constexpr uint32_t kHashMask    = kHashBuckets - 1u;
    const uint32_t seed_span = use_exact_7mer ? 7u : 8u;

    struct MiniSeed {
        uint32_t bucket22;
        uint8_t  tag8;
        uint16_t pos16;
    };

    auto extract_minimizers = [&](std::string_view seq, uint32_t win_w, std::vector<MiniSeed>& out) noexcept {
        out.clear();
        if (seq.size() < seed_span) return;

        struct DeqElem {
            uint64_t h;
            uint32_t bucket22;
            uint8_t  tag8;
            uint16_t pos16;
            uint32_t seed_ord;
        };
        DeqElem deq[16];  // Power-of-2 ring buffer (`win_w <= 10 < 16`)
        uint32_t dq_head = 0;
        uint32_t dq_tail = 0;
        uint32_t last_emitted_ord = UINT32_MAX;

        DeqElem global_min{UINT64_MAX, 0, 0, 0, 0};
        uint64_t roll = 0;
        uint32_t valid_run = 0;
        uint32_t seed_ord = 0;

        for (size_t i = 0; i < seq.size(); ++i) {
            const uint8_t c = lut[static_cast<unsigned char>(seq[i])];
            if (c == kInvalidResidue) {
                valid_run = 0;
                roll = 0;
                continue;
            }
            uint64_t raw_key = 0;
            if (use_exact_7mer) {
                roll = ((roll << 5) | c) & ((1ULL << 35) - 1ULL);
                if (++valid_run < 7u) continue;
                raw_key = roll;
            } else {
                roll = ((roll << 4) | c) & 0xFFFFFFFFULL;
                if (++valid_run < 8u) continue;
                // Spaced 6-of-8 (`11010111`): drop slots 2 and 4 (nibbles 2 and 4)
                raw_key = (roll & 0xFFULL) |
                          (((roll >> 12) & 0xFULL) << 8) |
                          (((roll >> 20) & 0xFFFULL) << 12);
            }

            const uint64_t h = simd::murmur3_fmix64(raw_key, 0xA5B357059E3779B9ULL);
            const uint32_t b22 = static_cast<uint32_t>(h) & kHashMask;
            const uint8_t  t8  = static_cast<uint8_t>((h >> 22) & 0xFFu);
            const uint16_t p16 = static_cast<uint16_t>(
                std::min<size_t>(65534u, i + 1u - seed_span));
            const DeqElem cur{h, b22, t8, p16, seed_ord};

            if (h < global_min.h) global_min = cur;

            if (win_w <= 1u) {
                out.push_back(MiniSeed{b22, t8, p16});
            } else {
                while (dq_tail > dq_head && deq[(dq_tail - 1u) & 15u].h >= h) {
                    --dq_tail;
                }
                deq[dq_tail & 15u] = cur;
                ++dq_tail;
                while (dq_tail > dq_head &&
                       (seed_ord + 1u > win_w) &&
                       deq[dq_head & 15u].seed_ord <= seed_ord - win_w) {
                    ++dq_head;
                }
                if (seed_ord + 1u >= win_w) {
                    const DeqElem& mn = deq[dq_head & 15u];
                    if (mn.seed_ord != last_emitted_ord) {
                        last_emitted_ord = mn.seed_ord;
                        out.push_back(MiniSeed{mn.bucket22, mn.tag8, mn.pos16});
                    }
                }
            }
            ++seed_ord;
        }

        if (out.empty() && seed_ord > 0 && global_min.h != UINT64_MAX) {
            out.push_back(MiniSeed{global_min.bucket22, global_min.tag8, global_min.pos16});
        }
    };

    // 3. Track absorbed status (`0` = surviving root, `1` = absorbed into `absorbed_target[idx]`)
    std::vector<uint8_t> is_absorbed(num_reps, 0u);
    std::vector<IdT> absorbed_target(num_reps, invalid_seq_id<IdT>());

    // Memory-bounded tile sizing (`~55 postings/rep * 8B = 440B/rep`; 262,144 reps ~ 115 MiB CSR!)
    const uint64_t mem_cap_reps =
        (memory_limit_bytes > 0)
            ? std::clamp<uint64_t>(memory_limit_bytes / (4ULL * 1024ULL), 16384ULL, 524288ULL)
            : 262144ULL;
    const size_t tile_cap = static_cast<size_t>(mem_cap_reps);

    struct FragPost {
        uint32_t slot;
        uint16_t pos16;
        uint8_t  tag8;
        uint8_t  pad;
    };
    static_assert(sizeof(FragPost) == 8, "FragPost must be 8 bytes");

    struct CandVote {
        uint64_t key;   // `(uint64_t(slot) << 32) | uint32_t(uint16_t(diag_bin))`
        int32_t  diag;
        uint16_t hits;
    };

    struct VerifiedParentHit {
        uint32_t slot;
        uint16_t id_q15;
    };

    uint64_t total_dp = 0;
    ProgressBar fbar("ShortFrag Absorb", num_reps, verbose && show_progress);

    size_t cursor = 0;
    while (cursor < num_reps) {
        // Gather up to `tile_cap` unabsorbed representatives starting at `cursor`
        std::vector<size_t> tile_rep_indices;
        tile_rep_indices.reserve(std::min<size_t>(tile_cap, num_reps - cursor));
        while (cursor < num_reps && tile_rep_indices.size() < tile_cap) {
            if (!is_absorbed[cursor]) {
                tile_rep_indices.push_back(cursor);
            }
            ++cursor;
            fbar.add(1);
        }
        const size_t tile_n = tile_rep_indices.size();
        if (tile_n == 0) break;

        // Decode all `tile_n` representative sequences into a tile-scoped arena/buffer for O(1) verification!
        std::vector<IdT> tile_ids(tile_n);
        uint64_t tile_chars = 0;
        for (size_t s = 0; s < tile_n; ++s) {
            const IdT sid = reps[tile_rep_indices[s]];
            tile_ids[s] = sid;
            tile_chars += provider.length(sid);
        }

        // Sort fetch IDs for sequential I/O friendliness while mapping back to `slot` (`0 .. tile_n - 1`)
        std::vector<uint32_t> fetch_perm(tile_n);
        std::iota(fetch_perm.begin(), fetch_perm.end(), 0u);
        std::sort(fetch_perm.begin(), fetch_perm.end(), [&](uint32_t a, uint32_t b) noexcept {
            return tile_ids[a] < tile_ids[b];
        });
        std::vector<IdT> sorted_fetch_ids(tile_n);
        for (size_t k = 0; k < tile_n; ++k) sorted_fetch_ids[k] = tile_ids[fetch_perm[k]];

        ScratchArena tile_arena(static_cast<size_t>(
            tile_chars + tile_n * (sizeof(char*) + sizeof(std::string_view)) + (2ULL << 20)));
        std::vector<std::string_view> tmp_views(tile_n);
        std::vector<aastore::SequenceId> fetch_sc;
        provider.fetch_into_arena(
            sorted_fetch_ids.data(), tile_n, tile_arena, tmp_views.data(), fetch_sc,
            /*input_sorted=*/true, std::max<size_t>(1, threads));
        std::vector<std::string_view> tile_views(tile_n);
        for (size_t k = 0; k < tile_n; ++k) {
            tile_views[fetch_perm[k]] = tmp_views[k];
        }
        std::vector<std::string_view>().swap(tmp_views);
        std::vector<IdT>().swap(sorted_fetch_ids);
        std::vector<uint32_t>().swap(fetch_perm);

        // 2-Pass zero-overhead CSR construction over `tile_views[0 .. tile_n - 1]` (`W = 10` minimizers)
        std::vector<uint32_t> csr_off(kHashBuckets + 1u, 0u);
        #pragma omp parallel num_threads(nthreads)
        {
            std::vector<MiniSeed> ms;
            ms.reserve(256);
            #pragma omp for schedule(dynamic, 128)
            for (size_t s = 0; s < tile_n; ++s) {
                extract_minimizers(tile_views[s], /*win_w=*/10u, ms);
                for (const auto& m : ms) {
                    __atomic_fetch_add(&csr_off[m.bucket22 + 1u], 1u, __ATOMIC_RELAXED);
                }
            }
        }
        for (uint32_t b = 0; b < kHashBuckets; ++b) {
            csr_off[b + 1u] += csr_off[b];
        }
        std::vector<FragPost> csr_val(csr_off[kHashBuckets]);
        {
            std::vector<uint32_t> csr_wr = csr_off;
            #pragma omp parallel num_threads(nthreads)
            {
                std::vector<MiniSeed> ms;
                ms.reserve(256);
                #pragma omp for schedule(dynamic, 128)
                for (size_t s = 0; s < tile_n; ++s) {
                    extract_minimizers(tile_views[s], /*win_w=*/10u, ms);
                    for (const auto& m : ms) {
                        const uint32_t pos = __atomic_fetch_add(&csr_wr[m.bucket22], 1u, __ATOMIC_RELAXED);
                        csr_val[pos] = FragPost{static_cast<uint32_t>(s), m.pos16, m.tag8, 0u};
                    }
                }
            }
        }
        // Sort postings inside each non-trivial bucket by `slot ASC` (longest rep first!)
        #pragma omp parallel for schedule(dynamic, 4096) num_threads(nthreads)
        for (uint32_t b = 0; b < kHashBuckets; ++b) {
            const uint32_t lo = csr_off[b];
            const uint32_t hi = csr_off[b + 1u];
            if (hi - lo > 1u && hi - lo <= 2048u) {
                std::sort(csr_val.begin() + lo, csr_val.begin() + hi,
                          [](const FragPost& a, const FragPost& b_p) noexcept {
                              return a.slot < b_p.slot;
                          });
            }
        }

        // Helper: query a short sequence `q_view` against `tile_views[0 .. max_excl_slot - 1]`,
        // skipping `skip_mask[slot] != 0` when `skip_mask != nullptr`, returning up to 4 verified hits
        // ordered by `slot ASC` (longest representative first!).
        auto verify_pair_short = [&](std::string_view q_view,
                                     std::string_view r_view,
                                     int32_t diag,
                                     ScratchArena& arena,
                                     uint64_t& dp_cnt,
                                     uint16_t& out_id_q15) noexcept -> bool {
            const auto de = align::evaluate_anchor_diagonal(q_view, r_view, diag, prof);
            if (de.decision == align::DiagDecision::AcceptUngapped) {
                out_id_q15 = pack_identity_q15(de.ungapped_identity);
                return true;
            }
            if (de.decision == align::DiagDecision::Reject) {
                return false;
            }
            if (prof.fast_mode) {
                const auto fs = align::evaluate_fast_single_shift_splice(q_view, r_view, diag, prof, arena);
                if (fs.passed) {
                    out_id_q15 = pack_identity_q15(fs.identity);
                    return true;
                }
                return false;
            }
            ++dp_cnt;
            const auto sw = align::banded_smith_waterman(
                q_view, r_view, diag, prof.band_width,
                prof.similarity, prof.coverage, CoverageMode::TargetShort, arena);
            if (sw.passed) {
                out_id_q15 = pack_identity_q15(sw.identity);
                return true;
            }
            return false;
        };

        auto probe_short_query = [&](std::string_view q_view,
                                     uint32_t max_excl_slot,
                                     const uint8_t* skip_slot_mask,
                                     uint32_t max_keep_hits,
                                     std::vector<MiniSeed>& ms_buf,
                                     std::vector<CandVote>& votes_buf,
                                     ScratchArena& arena,
                                     uint64_t& dp_cnt,
                                     VerifiedParentHit* out_hits) -> uint32_t {
            if (max_excl_slot == 0 || q_view.size() < seed_span) return 0u;
            const uint32_t q_win = (q_view.size() <= 48u) ? 1u : 5u;
            extract_minimizers(q_view, q_win, ms_buf);
            if (ms_buf.empty()) return 0u;

            votes_buf.clear();
            for (const auto& m : ms_buf) {
                const uint32_t b_lo = csr_off[m.bucket22];
                const uint32_t b_hi = csr_off[m.bucket22 + 1u];
                if (b_hi - b_lo > 2048u) continue;  // Skip hyper-repetitive low-complexity bucket
                for (uint32_t p = b_lo; p < b_hi; ++p) {
                    const FragPost& fp = csr_val[p];
                    if (fp.slot >= max_excl_slot) break;  // Sorted by `slot ASC`!
                    if (fp.tag8 != m.tag8) continue;
                    if (skip_slot_mask != nullptr && skip_slot_mask[fp.slot] != 0u) continue;
                    const int32_t diag = static_cast<int32_t>(m.pos16) - static_cast<int32_t>(fp.pos16);
                    // Overhang feasibility gate: on TargetShort, `q` (shorter) must have >= `cov * |q|` inside `[0, |r|)`!
                    const int32_t qlen = static_cast<int32_t>(q_view.size());
                    const int32_t rlen = static_cast<int32_t>(tile_views[fp.slot].size());
                    const int32_t slack = static_cast<int32_t>(prof.max_indel_ratio * static_cast<float>(qlen)) + 8;
                    const int32_t ov_lo = std::max<int32_t>(0, diag);
                    const int32_t ov_hi = std::min<int32_t>(qlen, rlen + diag);
                    if (ov_hi - ov_lo + slack < static_cast<int32_t>(static_cast<float>(qlen) * prof.coverage)) {
                        continue;
                    }
                    const uint16_t dbin = static_cast<uint16_t>((diag + 4) >> 3);
                    const uint64_t vkey = (static_cast<uint64_t>(fp.slot) << 32) | static_cast<uint32_t>(dbin);
                    votes_buf.push_back(CandVote{vkey, diag, 1u});
                }
            }
            if (votes_buf.empty()) return 0u;

            std::sort(votes_buf.begin(), votes_buf.end(),
                      [](const CandVote& a, const CandVote& b_v) noexcept {
                          return a.key < b_v.key;
                      });
            size_t wr = 0;
            for (size_t i = 0; i < votes_buf.size(); ++i) {
                if (wr > 0 && votes_buf[i].key == votes_buf[wr - 1u].key) {
                    if (votes_buf[wr - 1u].hits < 65535u) ++votes_buf[wr - 1u].hits;
                } else {
                    votes_buf[wr++] = votes_buf[i];
                }
            }
            votes_buf.resize(wr);

            // Order by `(hits >= 2 ? 0 : 1, slot ASC, hits DESC)` so high-confidence & longest parents test first!
            if (votes_buf.size() > 24u) {
                std::partial_sort(
                    votes_buf.begin(), votes_buf.begin() + 24, votes_buf.end(),
                    [](const CandVote& a, const CandVote& b_v) noexcept {
                        const bool a2 = (a.hits >= 2u);
                        const bool b2 = (b_v.hits >= 2u);
                        if (a2 != b2) return a2 > b2;
                        const uint32_t sa = static_cast<uint32_t>(a.key >> 32);
                        const uint32_t sb = static_cast<uint32_t>(b_v.key >> 32);
                        if (sa != sb) return sa < sb;
                        return a.hits > b_v.hits;
                    });
                votes_buf.resize(24u);
            }
            std::sort(votes_buf.begin(), votes_buf.end(),
                      [](const CandVote& a, const CandVote& b_v) noexcept {
                          const uint32_t sa = static_cast<uint32_t>(a.key >> 32);
                          const uint32_t sb = static_cast<uint32_t>(b_v.key >> 32);
                          return (sa != sb) ? (sa < sb) : (a.hits > b_v.hits);
                      });

            uint32_t found = 0;
            uint32_t last_acc_slot = UINT32_MAX;
            for (const auto& cv : votes_buf) {
                const uint32_t c_slot = static_cast<uint32_t>(cv.key >> 32);
                if (c_slot == last_acc_slot) continue;
                arena.reset();
                uint16_t id_q15 = 0;
                if (verify_pair_short(q_view, tile_views[c_slot], cv.diag, arena, dp_cnt, id_q15)) {
                    out_hits[found++] = VerifiedParentHit{c_slot, id_q15};
                    last_acc_slot = c_slot;
                    if (found >= max_keep_hits) break;
                }
            }
            return found;
        };

        // Step A: Intra-tile longest-first resolution (`slot = 1 .. tile_n - 1` against `0 .. slot - 1`)
        std::vector<uint8_t> tile_slot_absorbed(tile_n, 0u);
        std::vector<uint32_t> tile_root_slot(tile_n);
        std::iota(tile_root_slot.begin(), tile_root_slot.end(), 0u);

        if (tile_n > 1) {
            constexpr uint32_t kMaxKeep = 4u;
            std::vector<std::array<VerifiedParentHit, kMaxKeep>> intra_hits(tile_n);
            std::vector<uint8_t> intra_cnt(tile_n, 0u);

            #pragma omp parallel num_threads(nthreads) reduction(+:total_dp)
            {
                std::vector<MiniSeed> ms_buf;
                std::vector<CandVote> votes_buf;
                ms_buf.reserve(256);
                votes_buf.reserve(512);
                ScratchArena arena(2ULL << 20);
                uint64_t loc_dp = 0;

                #pragma omp for schedule(dynamic, 64)
                for (size_t s = 1; s < tile_n; ++s) {
                    const uint32_t n_h = probe_short_query(
                        tile_views[s], static_cast<uint32_t>(s), /*skip_slot_mask=*/nullptr,
                        kMaxKeep, ms_buf, votes_buf, arena, loc_dp, intra_hits[s].data());
                    intra_cnt[s] = static_cast<uint8_t>(n_h);
                }
                total_dp += loc_dp;
            }

            // Deterministic ascending-slot commit guarantees strict 1-hop root invariant!
            ScratchArena fallback_arena(2ULL << 20);
            for (size_t s = 1; s < tile_n; ++s) {
                const uint8_t n_h = intra_cnt[s];
                if (n_h == 0u) continue;
                uint32_t chosen_root = UINT32_MAX;
                for (uint8_t k = 0; k < n_h; ++k) {
                    const uint32_t c_slot = intra_hits[s][k].slot;
                    if (tile_slot_absorbed[c_slot] == 0u) {
                        chosen_root = c_slot;
                        break;
                    }
                }
                // Rare transitive fallback: if all top-4 matched `c_slot`s were themselves absorbed into an
                // even longer `r_slot`, verify `s` directly against `r_slot` in 1 hop!
                if (chosen_root == UINT32_MAX) {
                    const uint32_t r_slot = tile_root_slot[intra_hits[s][0].slot];
                    fallback_arena.reset();
                    const int32_t d_est = align::estimate_best_diagonal(
                        tile_views[s], tile_views[r_slot], fallback_arena, lut);
                    uint16_t dummy_id = 0;
                    if (verify_pair_short(tile_views[s], tile_views[r_slot], d_est, fallback_arena, total_dp, dummy_id)) {
                        chosen_root = r_slot;
                    }
                }
                if (chosen_root != UINT32_MAX) {
                    tile_slot_absorbed[s] = 1u;
                    tile_root_slot[s] = chosen_root;
                    const size_t global_r_idx = tile_rep_indices[s];
                    is_absorbed[global_r_idx] = 1u;
                    absorbed_target[global_r_idx] = tile_ids[chosen_root];
                }
            }
        }

        // Step B: Cross-tile parallel sweep over all remaining unabsorbed shorter `reps[cursor .. num_reps - 1]`
        std::vector<size_t> rem_rep_indices;
        for (size_t r = cursor; r < num_reps; ++r) {
            if (!is_absorbed[r]) rem_rep_indices.push_back(r);
        }

        if (!rem_rep_indices.empty()) {
            constexpr size_t kQueryChunk = 4096u;
            const size_t num_q_chunks = (rem_rep_indices.size() + kQueryChunk - 1u) / kQueryChunk;

            #pragma omp parallel num_threads(nthreads) reduction(+:total_dp)
            {
                ScratchArena batch_arena(4ULL << 20);
                ScratchArena ver_arena(2ULL << 20);
                std::vector<IdT> q_ids;
                std::vector<uint32_t> q_perm;
                std::vector<IdT> sorted_q_ids;
                std::vector<std::string_view> sorted_q_views;
                std::vector<std::string_view> q_views;
                std::vector<aastore::SequenceId> q_sc;
                std::vector<MiniSeed> ms_buf;
                std::vector<CandVote> votes_buf;
                ms_buf.reserve(256);
                votes_buf.reserve(512);
                uint64_t loc_dp = 0;

                #pragma omp for schedule(dynamic, 1)
                for (size_t qc = 0; qc < num_q_chunks; ++qc) {
                    const size_t c0 = qc * kQueryChunk;
                    const size_t c1 = std::min<size_t>(rem_rep_indices.size(), c0 + kQueryChunk);
                    const size_t cnt = c1 - c0;

                    q_ids.resize(cnt);
                    size_t tot_chars = 0;
                    for (size_t k = 0; k < cnt; ++k) {
                        const IdT qid = reps[rem_rep_indices[c0 + k]];
                        q_ids[k] = qid;
                        tot_chars += provider.length(qid);
                    }
                    q_perm.resize(cnt);
                    std::iota(q_perm.begin(), q_perm.end(), 0u);
                    std::sort(q_perm.begin(), q_perm.end(), [&](uint32_t a, uint32_t b) noexcept {
                        return q_ids[a] < q_ids[b];
                    });
                    sorted_q_ids.resize(cnt);
                    for (size_t k = 0; k < cnt; ++k) sorted_q_ids[k] = q_ids[q_perm[k]];

                    batch_arena.reset();
                    batch_arena.ensure_capacity(
                        tot_chars + cnt * (sizeof(char*) + sizeof(std::string_view)) + 65536u);
                    sorted_q_views.resize(cnt);
                    provider.fetch_into_arena(
                        sorted_q_ids.data(), cnt, batch_arena, sorted_q_views.data(), q_sc,
                        /*input_sorted=*/true, /*threads=*/1);
                    q_views.resize(cnt);
                    for (size_t k = 0; k < cnt; ++k) q_views[q_perm[k]] = sorted_q_views[k];

                    for (size_t k = 0; k < cnt; ++k) {
                        VerifiedParentHit hit{};
                        const uint32_t n_h = probe_short_query(
                            q_views[k], static_cast<uint32_t>(tile_n), tile_slot_absorbed.data(),
                            /*max_keep_hits=*/1u, ms_buf, votes_buf, ver_arena, loc_dp, &hit);
                        if (n_h > 0u) {
                            const size_t g_idx = rem_rep_indices[c0 + k];
                            is_absorbed[g_idx] = 1u;
                            absorbed_target[g_idx] = tile_ids[hit.slot];
                        }
                    }
                }
                total_dp += loc_dp;
            }
        }
    }
    fbar.finish();
    out_dp_calls = total_dp;

    // 4. Commit absorbed short representatives & safely re-verify any pre-existing dependents (`1-hop` purity!)
    size_t num_cand_absorbed = 0;
    for (size_t r = 0; r < num_reps; ++r) {
        if (is_absorbed[r]) ++num_cand_absorbed;
    }
    if (num_cand_absorbed == 0) return;

    // Keep the candidate index immutable. A root that fails a dependent
    // in one window can still have successful members in later windows.
    std::vector<IdT> candidates;
    candidates.reserve(num_cand_absorbed);
    for (size_t i = 0; i < num_reps; ++i)
        if (is_absorbed[i]) candidates.push_back(static_cast<IdT>(i));
    if (candidates.size() > 1)
        ips2ra::parallel::sort(candidates.begin(), candidates.end(),
                              [&](IdT i) noexcept { return reps[i]; }, nthreads);
    const auto candidate_index = [&](IdT r) -> size_t {
        const auto it = std::lower_bound(candidates.begin(), candidates.end(), r,
            [&](IdT i, IdT id) { return reps[i] < id; });
        return it != candidates.end() && reps[*it] == r ? static_cast<size_t>(*it) : num_reps;
    };

    uint64_t committed_frags = 0;
    AssignmentChanges<IdT> changes(inout_rep_of, cascade);
    if (total_n <= 200000000ULL) {
        uint64_t extra_dep_dp = 0;
        scan_assignments(inout_rep_of, cascade, [&](size_t base, const IdT* block, size_t n) {
            // A member belongs to exactly one window. Store just that
            // window's dependents and give each affected root to one thread.
            std::vector<std::pair<IdT, IdT>> dep_pairs;
            for (size_t i = 0; i < n; ++i) {
                if (block[i] != base+i)
                    dep_pairs.emplace_back(block[i], static_cast<IdT>(base+i));
            }
            if (dep_pairs.empty()) return;
            std::sort(dep_pairs.begin(), dep_pairs.end());
            std::vector<size_t> starts;
            for (size_t i = 0; i < dep_pairs.size(); ++i)
                if (!i || dep_pairs[i].first != dep_pairs[i-1].first) starts.push_back(i);
            starts.push_back(dep_pairs.size());

            #pragma omp parallel num_threads(nthreads) reduction(+:committed_frags, extra_dep_dp)
            {
                ScratchArena arena(2ULL << 20);
                std::vector<aastore::SequenceId> sc;
                uint64_t loc_dp = 0;

                #pragma omp for schedule(dynamic, 64)
                for (size_t group = 0; group < starts.size()-1; ++group) {
                    const size_t start = starts[group];
                    const size_t r_idx = candidate_index(dep_pairs[start].first);
                    if (r_idx == num_reps) continue;
                    const IdT p_id = absorbed_target[r_idx];
                    const size_t dep_cnt = starts[group+1] - start;
                    std::vector<IdT> fids(dep_cnt + 1u);
                    fids[0] = p_id;
                    size_t chars = provider.length(p_id);
                    for (size_t d = 0; d < dep_cnt; ++d) {
                        fids[d + 1u] = dep_pairs[start+d].second;
                        chars += provider.length(fids[d + 1u]);
                    }
                    arena.reset();
                    arena.ensure_capacity(chars + fids.size() * (sizeof(char*) + sizeof(std::string_view)) + 65536u);
                    std::string_view* views = arena.template allocate<std::string_view>(fids.size());
                    provider.fetch_into_arena(fids.data(), fids.size(), arena, views, sc, /*input_sorted=*/false, 1);

                    const size_t cp = arena.checkpoint();
                    bool all_deps_ok = true;
                    std::vector<uint8_t> dep_ok(dep_cnt, 0u);
                    for (size_t d = 0; d < dep_cnt; ++d) {
                        arena.rewind(cp);
                        const int32_t d_est = align::estimate_best_diagonal(views[d + 1u], views[0], arena, lut);
                        const auto de = align::evaluate_anchor_diagonal(views[d + 1u], views[0], d_est, prof);
                        bool ok = (de.decision == align::DiagDecision::AcceptUngapped);
                        if (!ok && de.decision != align::DiagDecision::Reject) {
                            if (prof.fast_mode) {
                                ok = align::evaluate_fast_single_shift_splice(views[d + 1u], views[0], d_est, prof, arena).passed;
                            } else {
                                ++loc_dp;
                                ok = align::banded_smith_waterman(
                                    views[d + 1u], views[0], d_est, prof.band_width,
                                    prof.similarity, prof.coverage, CoverageMode::TargetShort, arena).passed;
                            }
                        }
                        dep_ok[d] = ok ? 1u : 0u;
                        if (!ok) all_deps_ok = false;
                    }
                    for (size_t d = 0; d < dep_cnt; ++d) {
                        if (dep_ok[d]) {
                            changes.set(fids[d + 1u], p_id);
                            ++committed_frags;
                        }
                    }
                    if (!all_deps_ok) is_absorbed[r_idx] = 0;
                }
                extra_dep_dp += loc_dp;
            }
            changes.flush();
        });
        out_dp_calls += extra_dep_dp;
    } else {
        // Above 200M the existing rule allows only roots with no dependents.
        scan_assignments(inout_rep_of, cascade, [&](size_t base, const IdT* block, size_t n) {
            #pragma omp parallel for schedule(static) num_threads(nthreads)
            for (size_t i = 0; i < n; ++i) {
                if (block[i] == base+i) continue;
                const size_t r_idx = candidate_index(block[i]);
                if (r_idx != num_reps)
                    __atomic_store_n(&is_absorbed[r_idx], uint8_t{0}, __ATOMIC_RELAXED);
            }
        });
    }

    // No root is committed before its last dependent has been examined.
    const size_t window = cascade ? CascadeStore<IdT>::window : candidates.size();
    for (size_t base = 0; base < candidates.size(); base += window) {
        const size_t end = std::min(candidates.size(), base + window);
        #pragma omp parallel for schedule(static) num_threads(nthreads) reduction(+:committed_frags)
        for (size_t i = base; i < end; ++i) {
            const IdT r_idx = candidates[i];
            if (!is_absorbed[r_idx]) continue;
            changes.set(reps[r_idx], absorbed_target[r_idx]);
            ++committed_frags;
        }
        changes.flush();
    }

    if (verbose) {
        const double sec = std::chrono::duration<double>(
            std::chrono::steady_clock::now() - t0).count();
        std::cerr << "  [ShortFragAbsorb] Absorbed " << committed_frags
                  << " shorter fragments into full-length representatives (banded_dp="
                  << out_dp_calls << ") in " << std::fixed << std::setprecision(3) << sec << " s\n";
    }
}


template <typename IdT>
void summarize_final_clusters(const std::vector<IdT>& rep_of,
                              size_t threads,
                              PipelineStats& stats) {
    const uint64_t n = rep_of.size();
    stats.total_sequences = n;
    if (n == 0) return;

    const int nthreads = static_cast<int>(std::max<size_t>(1, threads));

    // At ultra-scale (`> 250M` .. `30B`, where copying `rep_of` would allocate up to 240 GiB!),
    // sweep exact range-sliced atomic histograms (`1 GiB` for <2B, `4 GiB` for 2B..30B+):
    if (n > 250000000ULL) {
        const uint64_t slice_cap = (n >= 2000000000ULL) ? (1ULL << 30) : (1ULL << 28);
        std::vector<uint32_t> hist(static_cast<size_t>(std::min<uint64_t>(n, slice_cap)), 0u);
        std::unordered_map<uint64_t, uint64_t> overflow_hi;

        uint64_t clusters = 0;
        uint64_t singletons = 0;
        uint64_t max_sz = 0;

        for (uint64_t s0 = 0; s0 < n; s0 += slice_cap) {
            const uint64_t s1 = std::min<uint64_t>(n, s0 + slice_cap);
            const size_t slen = static_cast<size_t>(s1 - s0);
            #pragma omp parallel for schedule(static) num_threads(nthreads)
            for (size_t k = 0; k < slen; ++k) hist[k] = 0u;
            overflow_hi.clear();

            #pragma omp parallel for schedule(static) num_threads(nthreads)
            for (uint64_t i = 0; i < n; ++i) {
                const uint64_t r = static_cast<uint64_t>(rep_of[static_cast<size_t>(i)]);
                if (r >= s0 && r < s1) {
                    const uint32_t old = __atomic_fetch_add(
                        &hist[static_cast<size_t>(r - s0)], 1u, __ATOMIC_RELAXED);
                    if (__builtin_expect(old == UINT32_MAX, 0)) {
                        #pragma omp critical(yclust_hist_overflow)
                        {
                            overflow_hi[r] += (1ULL << 32);
                        }
                    }
                }
            }

            const bool has_ovf = !overflow_hi.empty();
            #pragma omp parallel for schedule(static) num_threads(nthreads) \
                reduction(+:clusters, singletons) reduction(max:max_sz)
            for (size_t k = 0; k < slen; ++k) {
                uint64_t sz = hist[k];
                if (__builtin_expect(has_ovf, 0)) {
                    const auto it = overflow_hi.find(s0 + k);
                    if (it != overflow_hi.end()) sz += it->second;
                }
                if (sz > 0) {
                    ++clusters;
                    if (sz == 1ULL) ++singletons;
                    if (sz > max_sz) max_sz = sz;
                }
            }
        }

        stats.total_clusters = clusters;
        stats.singleton_clusters = singletons;
        stats.largest_cluster_size = max_sz;
        return;
    }

    std::vector<IdT> sorted_reps = rep_of;
    ips2ra::parallel::sort(
        sorted_reps.begin(),
        sorted_reps.end(),
        [](IdT x) noexcept { return x; },
        nthreads);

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

bool should_use_streaming_sketch(uint64_t n_seqs, uint32_t eff_m, const PipelineOptions& opts) noexcept {
    if (opts.stream_sketch_rows) return true;
    if ((n_seqs >= 20000000ULL && eff_m > 16u) || (n_seqs >= 100000000ULL && eff_m > 8u)) return true;
    if (opts.memory_limit_bytes > 0) {
        const uint64_t sketch_ram_budget = sketch_resident_budget(opts.memory_limit_bytes);
        if (n_seqs > sketch_ram_budget / 72) return true;
        if (n_seqs * static_cast<uint64_t>(std::max<uint32_t>(1u, eff_m)) * sizeof(PackedSketch) >
            sketch_ram_budget) {
            return true;
        }
    }
    return false;
}

template <typename IdT>
PipelineStats run_from_sketch_file_impl(
    const SeqProvider& provider,
    const std::filesystem::path& sketch_path,
    const PipelineOptions& opts,
    std::vector<IdT>& out_rep_of) {
    const auto t0 = std::chrono::steady_clock::now();
    const SketchFileHeader hdr = SketchStoreIO::read_header(sketch_path);
    if (hdr.num_sequences != provider.num_sequences()) {
        throw std::runtime_error("Sequence count mismatch between .aastore DB and .sketch file");
    }

    if (opts.fast_mode && opts.similarity < 0.80f) {
        std::cerr << "[WARN] --fast is designed for high similarity (s >= 0.85); at s="
                  << std::fixed << std::setprecision(2) << opts.similarity
                  << " (< 0.80), skipping banded SW DP reduces recall on multi-indel homologs.\n";
    }

    SimilarityProfile prof = SimilarityProfile::from_similarity(
        opts.similarity, opts.coverage, opts.cov_mode, opts.cluster_mode);
    prof.fast_mode = opts.fast_mode;
    DiskSketchSource disk_src(sketch_path, hdr);

    PipelineStats stats{};
    stats.used_64bit_ids = (sizeof(IdT) == 8);
    execute_single_pass<IdT>(
        provider, disk_src, prof, opts, /*active_ids=*/nullptr, out_rep_of, stats);
    if (opts.enable_final_clustering) {
        const auto t_mh0 = std::chrono::steady_clock::now();
        uint64_t mh_dp = 0;
        rehome_small_clusters_to_mega_hubs<IdT>(
            provider, prof, out_rep_of, opts, mh_dp);
        uint64_t frag_dp = 0;
        absorb_short_fragments_into_reps<IdT>(
            provider, prof, opts.min_seq_len, opts.memory_limit_bytes,
            out_rep_of, opts.threads, opts.verbose, opts.show_progress, frag_dp);
        const double mh_sec = std::chrono::duration<double>(
            std::chrono::steady_clock::now() - t_mh0).count();
        stats.intra_basin_greedy_seconds += mh_sec;
        stats.final_cluster_seconds += mh_sec;
        stats.greedy_banded_dp_calls += mh_dp + frag_dp;
    }
    summarize_final_clusters<IdT>(out_rep_of, opts.threads, stats);
    stats.total_seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    return stats;
}

// Wake round workers before building the sketch. Each rank uses its own
// node's read-only sequences and the coordinator's exact pass parameters.
template<class IdT>
void start_round_workers(const PipelineOptions& opts, const SimilarityProfile& profile,
                         uint64_t n, const std::vector<IdT>* active, bool last, bool streamed) {
    if (!opts.round_executor || !n) return;
    opts.basin_executor->parents(IdT{}).reset(n);
    opts.round_executor->channel(IdT{}).start(
        {profile, n, opts.max_rounds_override, active != nullptr, streamed, last}, active);
}

template <typename IdT>
PipelineStats run_end_to_end_impl(
    const SeqProvider& provider,
    const PipelineOptions& opts,
    std::vector<IdT>& out_rep_of) {
    const auto t0 = std::chrono::steady_clock::now();
    if (opts.fast_mode && opts.similarity < 0.80f) {
        std::cerr << "[WARN] --fast is designed for high similarity (s >= 0.85); at s="
                  << std::fixed << std::setprecision(2) << opts.similarity
                  << " (< 0.80), skipping banded SW DP reduces recall on multi-indel homologs.\n";
    }

    SimilarityProfile target_prof = SimilarityProfile::from_similarity(
        opts.similarity, opts.coverage, opts.cov_mode, opts.cluster_mode);
    target_prof.fast_mode = opts.fast_mode;
    if (opts.kmer_weight_override > 0 || opts.alphabet_override > 0) {
        target_prof.apply_seed_override(opts.kmer_weight_override, opts.alphabet_override);
    }

    PipelineStats stats{};
    stats.used_64bit_ids = (sizeof(IdT) == 8);
    const uint64_t total_n = provider.num_sequences();
    if (total_n == 0) {
        out_rep_of.clear();
        return stats;
    }

    const bool do_cascade = opts.allow_micro_core_cascade && target_prof.enable_micro_core_prepass;
    auto* cascade = opts.cascade_executor ? &opts.cascade_executor->cascade(IdT{}) : nullptr;

    std::unique_ptr<IBatchAligner> shared_gpu;
#ifdef YCLUST_HAS_CUDA
    if constexpr (sizeof(IdT) == 4) {
        if (opts.use_gpu && !opts.fast_mode && CudaBatchAligner::available_gpu_count() > 0) {
            shared_gpu = std::make_unique<CudaBatchAligner>(
                provider, target_prof.similarity, target_prof.coverage, CoverageMode::Bidirectional,
                /*max_gpus=*/0, /*force_streaming=*/(target_prof.similarity >= 0.85f));
            if (opts.verbose) {
                std::cerr << "  [GPU] Initialized shared " << shared_gpu->backend_name()
                          << " across pipeline stages\n";
            }
        }
    }
#endif

    if (!do_cascade) {
        if (opts.kmer_weight_override == 0 && opts.alphabet_override == 0) {
            const double h2 = sample_renyi_collision_entropy<IdT>(provider, nullptr, target_prof);
            target_prof.configure_adaptive_schedule(total_n, h2, opts.enable_length_pos_keying);
            if (opts.verbose) {
                std::cerr << "[AdaptiveProfile] Measured H2=" << std::fixed << std::setprecision(3) << h2
                          << " bits/aa -> selected k/w=" << static_cast<int>(target_prof.seed_weight)
                          << " (alpha=" << static_cast<int>(target_prof.alphabet_size) << ")\n";
            }
        }
        KmerBlacklist bl;
        if (!opts.bucket_executor && !opts.blacklist_path.empty()) {
            bl.load_from_file(opts.blacklist_path, target_prof);
        }
        SketchBuildOptions sb_opts{};
        sb_opts.min_seq_len = opts.min_seq_len;
        sb_opts.num_hashes_override = opts.max_rounds_override;
        sb_opts.threads = opts.threads;
        sb_opts.blacklist = bl.empty() ? nullptr : &bl;
        sb_opts.show_progress = opts.verbose && opts.show_progress;
        sb_opts.progress_label = "Sketch";

        const uint32_t eff_m0 = (opts.max_rounds_override > 0) ? opts.max_rounds_override : target_prof.num_hashes;
        PipelineOptions pass_opts = opts;
        pass_opts.max_rounds_override = eff_m0;
        const bool stream_sk0 = should_use_streaming_sketch(total_n, eff_m0, pass_opts);
        start_round_workers<IdT>(pass_opts, target_prof, total_n, nullptr, true, stream_sk0);
        if (stream_sk0 || opts.bucket_executor) {
            StreamingBlockSketchSource<IdT> stream_src(provider, nullptr, target_prof, sb_opts, &stats.sketch_seconds, stream_sk0);
            execute_single_pass<IdT>(
                provider, stream_src, target_prof, pass_opts, /*active_ids=*/nullptr, out_rep_of, stats,
                /*is_final_pass=*/true, "", shared_gpu.get());
        } else {
            KHFSketcher sketcher(target_prof, sb_opts);
            SketchMatrix mat;
            const auto sk_stats = sketcher.build_all(provider, mat);
            stats.sketch_seconds += sk_stats.elapsed_seconds;

            MemorySketchSource mem_src(mat);
            execute_single_pass<IdT>(
                provider, mem_src, target_prof, pass_opts, /*active_ids=*/nullptr, out_rep_of, stats,
                /*is_final_pass=*/true, "", shared_gpu.get());
        }
    } else {
        // ---- Multi-Stage Geometric Dimensionality-Reduction Cascade ----
        // For large datasets at twilight similarity (s < 0.62, N >= 200k), run a 3-stage geometric
        // ladder `0.88 -> 0.68 -> target_sim` so species & subfamily clusters are collapsed in
        // tiny, high-specificity buckets BEFORE ever entering twilight LSH!
        struct CascadeStage {
            float sim;
            float cov;
            CoverageMode mode;
            uint32_t max_rounds;
        };
        std::vector<CascadeStage> stages;
        // Smoothly decouple pre-condensation density: keep `total_n <= 15M` unchanged for sparse subgraphs,
        // and smoothly ramp across `(15M, 20M]` so dense `>= 20M` evolutionary graphs condense 35%-45%
        // near-identical redundancy in fast 20-AA Pass 1 before entering 15-AA spaced-seed LSH!
        const double cascade_dense_t =
            (total_n <= 15000000ULL)
                ? 0.0
                : std::clamp((static_cast<double>(total_n) - 15000000.0) / 5000000.0, 0.0, 1.0);
        if (opts.similarity < 0.48f && total_n >= 200000) {
            // 4-stage geometric cascade (`0.92 -> 0.72 -> 0.54 -> target_sim`) for deep twilight (`s < 0.48f`):
            // Bounds inter-stage identity jumps (`<= 20%` per step) so species, subfamily, and family centroids
            // condense cleanly before entering `12-AA` fold/superfamily LSH!
            const float p1_sim = 0.92f;
            const float p1_cov = std::max(opts.coverage, 0.92f);
            const uint32_t p1_rounds = (cascade_dense_t >= 0.5) ? 14u : 16u;
            const float p2_sim = 0.72f;
            const float p2_cov = std::max(opts.coverage, 0.90f);
            const uint32_t p2_rounds = (cascade_dense_t >= 0.5) ? 18u : 20u;
            const float p3_sim = 0.54f;
            const float p3_cov = std::max(opts.coverage, 0.88f);
            const uint32_t p3_rounds = 24u;
            const uint32_t p4_rounds = opts.max_rounds_override;
            stages.push_back(CascadeStage{p1_sim, p1_cov, CoverageMode::Bidirectional, p1_rounds});
            stages.push_back(CascadeStage{p2_sim, p2_cov, CoverageMode::Bidirectional, p2_rounds});
            stages.push_back(CascadeStage{p3_sim, p3_cov, CoverageMode::Bidirectional, p3_rounds});
            stages.push_back(CascadeStage{opts.similarity, opts.coverage, opts.cov_mode, p4_rounds});
        } else if (opts.similarity < 0.62f && total_n >= 200000) {
            const float p1_sim = static_cast<float>(0.95 - 0.03 * cascade_dense_t);
            const float p1_cov = std::max(opts.coverage, static_cast<float>(0.97 - 0.05 * cascade_dense_t));
            const uint32_t p1_rounds = (cascade_dense_t >= 0.5) ? 14u : 16u;
            const float p2_sim = static_cast<float>(0.72 - 0.04 * cascade_dense_t);
            const float p2_cov = std::max(opts.coverage, static_cast<float>(0.95 - 0.05 * cascade_dense_t));
            const uint32_t p2_rounds = (cascade_dense_t >= 0.5) ? 18u : 20u;
            const uint32_t p3_rounds = opts.max_rounds_override;
            stages.push_back(CascadeStage{p1_sim, p1_cov, CoverageMode::Bidirectional, p1_rounds});
            stages.push_back(CascadeStage{p2_sim, p2_cov, CoverageMode::Bidirectional, p2_rounds});
            stages.push_back(CascadeStage{opts.similarity, opts.coverage, opts.cov_mode, p3_rounds});
        } else {
            const float p1_sim = static_cast<float>(0.98 - 0.045 * cascade_dense_t);
            const float p1_cov = std::max(opts.coverage, static_cast<float>(0.99 - 0.06 * cascade_dense_t));
            stages.push_back(CascadeStage{p1_sim, p1_cov, CoverageMode::Bidirectional, 12});
            stages.push_back(CascadeStage{opts.similarity, opts.coverage, opts.cov_mode, opts.max_rounds_override});
        }

        const int nthreads = static_cast<int>(std::max<size_t>(1, opts.threads));
        // Stage zero supplies every entry. No identity copy is needed while
        // its sketch and LSH work buffers are live.
        std::vector<IdT> direct_parent;

        std::vector<IdT> active_reps;  // empty on stage 0 -> full [0..total_n)

        for (size_t si = 0; si < stages.size(); ++si) {
            const bool is_last = (si + 1 == stages.size());
            const auto& stg = stages[si];
            const uint64_t cur_n = cascade ? cascade->active_count() : (si == 0 ? total_n : active_reps.size());

            SimilarityProfile stg_prof =
                is_last ? target_prof
                        : SimilarityProfile::from_similarity(stg.sim, stg.cov, stg.mode, opts.cluster_mode);
            stg_prof.fast_mode = opts.fast_mode;
            const auto sampled = si && cascade ? cascade->sample() : std::vector<IdT>{};
            const double h2_stg = sample_renyi_collision_entropy<IdT>(
                provider, si == 0 ? nullptr : (cascade ? &sampled : &active_reps), stg_prof);
            if (!is_last || (opts.kmer_weight_override == 0 && opts.alphabet_override == 0)) {
                stg_prof.configure_adaptive_schedule(cur_n, h2_stg, opts.enable_length_pos_keying);
            }

            if (opts.verbose) {
                std::cerr << "[Cascade Pass " << (si + 1) << "/" << stages.size() << "] ";
                if (si == 0) {
                    std::cerr << "Condensing >= " << std::fixed << std::setprecision(2) << stg_prof.similarity
                              << " across " << total_n << " sequences (k/w="
                              << static_cast<int>(stg_prof.seed_weight)
                              << ", alpha=" << static_cast<int>(stg_prof.alphabet_size) << ")...\n";
                } else {
                    std::cerr << "Condensed -> " << cur_n << " centroids ("
                              << std::fixed << std::setprecision(1) << (100.0 * cur_n / total_n)
                              << "%); s=" << std::setprecision(2) << stg_prof.similarity
                              << ", H2=" << std::setprecision(3) << h2_stg
                              << " -> k/w=" << static_cast<int>(stg_prof.seed_weight)
                              << " (alpha=" << static_cast<int>(stg_prof.alphabet_size)
                              << ", M=" << (stg.max_rounds > 0 ? stg.max_rounds : stg_prof.num_hashes) << ")...\n";
                }
            }

            const uint32_t eff_m = (stg.max_rounds > 0) ? stg.max_rounds : stg_prof.num_hashes;
            PipelineOptions stg_opts = opts;
            stg_opts.similarity = stg_prof.similarity;
            stg_opts.coverage = stg_prof.coverage;
            stg_opts.cov_mode = stg_prof.cov_mode;
            stg_opts.max_rounds_override = eff_m;
            if (!is_last) stg_opts.enable_rep_consolidation = false;

            KmerBlacklist stg_bl;
            if (!opts.bucket_executor && is_last && !opts.blacklist_path.empty()) {
                stg_bl.load_from_file(opts.blacklist_path, stg_prof);
            }

            const std::string pass_tag =
                "Pass " + std::to_string(si + 1) + "/" + std::to_string(stages.size());

            std::vector<IdT> stg_rep_sub;
            start_round_workers<IdT>(stg_opts, stg_prof, cur_n, si ? &active_reps : nullptr,
                                     is_last, should_use_streaming_sketch(cur_n, eff_m, stg_opts));
            if (cascade) {
                // The bucket executor sketches the local subset. No subset
                // matrix, dense inverse or pass-wide output is needed here.
                SketchBuildOptions sb{};
                sb.min_seq_len = opts.min_seq_len;
                sb.num_hashes_override = eff_m;
                sb.threads = opts.threads;
                StreamingBlockSketchSource<IdT> src(provider, cascade->active(), stg_prof, sb,
                    &stats.sketch_seconds, should_use_streaming_sketch(cur_n, eff_m, stg_opts));
                execute_single_pass<IdT>(provider, src, stg_prof, stg_opts, cascade->active(),
                                         stg_rep_sub, stats, is_last, pass_tag, shared_gpu.get());
                if (!is_last)
                    cascade->advance(stg_opts.enable_final_clustering && stg_prof.cluster_mode == ClusterMode::SetCover);
                continue;
            }
            if (si == 0) {
                SketchBuildOptions sb{};
                sb.min_seq_len = opts.min_seq_len;
                sb.num_hashes_override = eff_m;
                sb.threads = opts.threads;
                sb.show_progress = opts.verbose && opts.show_progress;
                sb.progress_label = "Sketch " + pass_tag;
                const bool stream_sk = should_use_streaming_sketch(total_n, eff_m, stg_opts);
                if (stream_sk || opts.bucket_executor) {
                    StreamingBlockSketchSource<IdT> src(provider, nullptr, stg_prof, sb, &stats.sketch_seconds, stream_sk);
                    execute_single_pass<IdT>(
                        provider, src, stg_prof, stg_opts, nullptr, stg_rep_sub, stats,
                        is_last, pass_tag, shared_gpu.get());
                } else {
                    KHFSketcher sketcher(stg_prof, sb);
                    SketchMatrix mat;
                    const auto sk = sketcher.build_all(provider, mat);
                    stats.sketch_seconds += sk.elapsed_seconds;

                    MemorySketchSource src(mat);
                    execute_single_pass<IdT>(
                        provider, src, stg_prof, stg_opts, nullptr, stg_rep_sub, stats,
                        is_last, pass_tag, shared_gpu.get());
                }
                direct_parent = std::move(stg_rep_sub);
            } else {
                // Active representatives still point to themselves. Once all
                // subtree metadata has been read, the MPI owners can return
                // only non-singletons directly into the original-ID table.
                const bool scatter_in_place = stg_opts.basin_executor && stg_opts.enable_final_clustering &&
                                              cluster_mode_runs_final(stg_prof.cluster_mode);
                auto& assignments = scatter_in_place ? direct_parent : stg_rep_sub;
                // Build exact subtree weight & [min_len, max_len] bounds for active centroids (`8 B/entry`);
                // at ultra-scale (`total_n >= 200M`), index compactly over `active_reps[0..cur_n)` instead of `total_n`!
                const bool compact_sub_meta = (total_n >= 200000000ULL);
                std::vector<CentroidSubtreeMeta> cur_sub_meta;
                if (!scatter_in_place && stg_prof.cluster_mode == ClusterMode::SetCover && cur_n > 0) {
                    const size_t meta_sz = static_cast<size_t>(compact_sub_meta ? cur_n : total_n);
                    cur_sub_meta.resize(meta_sz);
                    #pragma omp parallel for schedule(static) num_threads(nthreads)
                    for (size_t i = 0; i < meta_sz; ++i) {
                        cur_sub_meta[i] = CentroidSubtreeMeta{0u, UINT16_MAX, 0u};
                    }
                    #pragma omp parallel for schedule(static) num_threads(nthreads)
                    for (uint64_t i = 0; i < total_n; ++i) {
                        IdT r = direct_parent[static_cast<size_t>(i)];
                        while (direct_parent[static_cast<size_t>(r)] != r) {
                            r = direct_parent[static_cast<size_t>(r)];
                        }
                        size_t dst_slot = static_cast<size_t>(r);
                        if (compact_sub_meta) {
                            const auto it = std::lower_bound(active_reps.begin(), active_reps.end(), r);
                            dst_slot = static_cast<size_t>(it - active_reps.begin());
                            if (dst_slot >= cur_sub_meta.size() || active_reps[dst_slot] != r) continue;
                        }
                        const uint16_t len16 = static_cast<uint16_t>(
                            std::min<uint32_t>(provider.length(i), 65535u));
                        auto& m = cur_sub_meta[dst_slot];
                        __atomic_fetch_add(&m.weight, 1u, __ATOMIC_RELAXED);
                        uint16_t cur_lo = __atomic_load_n(&m.min_len, __ATOMIC_RELAXED);
                        while (len16 < cur_lo &&
                               !__atomic_compare_exchange_n(&m.min_len, &cur_lo, len16, true,
                                                            __ATOMIC_RELAXED, __ATOMIC_RELAXED)) {}
                        uint16_t cur_hi = __atomic_load_n(&m.max_len, __ATOMIC_RELAXED);
                        while (len16 > cur_hi &&
                               !__atomic_compare_exchange_n(&m.max_len, &cur_hi, len16, true,
                                                            __ATOMIC_RELAXED, __ATOMIC_RELAXED)) {}
                    }
                }

                const CentroidSubtreeMeta* sub_meta_ptr = cur_sub_meta.empty() ? nullptr : cur_sub_meta.data();
                const IdT* sub_sorted_ptr =
                    (compact_sub_meta && !cur_sub_meta.empty()) ? active_reps.data() : nullptr;
                const size_t sub_sorted_cnt =
                    (compact_sub_meta && !cur_sub_meta.empty()) ? active_reps.size() : 0;

                const bool stream_sk = should_use_streaming_sketch(cur_n, eff_m, stg_opts);
                if (stream_sk || opts.bucket_executor) {
                    SketchBuildOptions sb{};
                    sb.min_seq_len = opts.min_seq_len;
                    sb.num_hashes_override = eff_m;
                    sb.threads = opts.threads;
                    sb.blacklist = stg_bl.empty() ? nullptr : &stg_bl;
                    sb.show_progress = opts.verbose && opts.show_progress;
                    sb.progress_label = "Sketch " + pass_tag;
                    StreamingBlockSketchSource<IdT> src(
                        provider, &active_reps, stg_prof, sb, &stats.sketch_seconds, stream_sk);
                    execute_single_pass<IdT>(
                        provider, src, stg_prof, stg_opts, &active_reps, assignments, stats,
                        is_last, pass_tag, shared_gpu.get(), sub_meta_ptr, sub_sorted_ptr, sub_sorted_cnt);
                } else {
                    double sk_sec = 0.0;
                    SketchMatrix mat = build_subset_sketch_matrix<IdT>(
                        provider, active_reps, stg_prof, opts.min_seq_len, eff_m,
                        stg_bl.empty() ? nullptr : &stg_bl, opts.threads,
                        opts.verbose && opts.show_progress, "Sketch " + pass_tag, sk_sec);
                    stats.sketch_seconds += sk_sec;

                    {
                        MemorySketchSource src(mat);
                        execute_single_pass<IdT>(
                            provider, src, stg_prof, stg_opts, &active_reps, assignments, stats,
                            is_last, pass_tag, shared_gpu.get(), sub_meta_ptr, sub_sorted_ptr, sub_sorted_cnt);
                    }
                }
                if (!scatter_in_place) {
                    #pragma omp parallel for schedule(static) num_threads(nthreads)
                    for (size_t idx = 0; idx < active_reps.size(); ++idx)
                        direct_parent[static_cast<size_t>(active_reps[idx])] = stg_rep_sub[idx];
                }
            }

            if (!is_last) {
                if (si == 0) {
                    active_reps.reserve(static_cast<size_t>(cur_n));
                    for (uint64_t i = 0; i < total_n; ++i) {
                        if (direct_parent[static_cast<size_t>(i)] == static_cast<IdT>(i)) {
                            active_reps.push_back(static_cast<IdT>(i));
                        }
                    }
                } else {
                    active_reps.erase(std::remove_if(active_reps.begin(), active_reps.end(),
                        [&](IdT id) { return direct_parent[id] != id; }), active_reps.end());
                }
            }
        }
        std::vector<IdT>().swap(active_reps);

        // Identify >=2-hop members (`id != p1 && direct_parent[p1] != p1`) BEFORE in-place path compression,
        // then flatten `direct_parent` in-place and move into `out_rep_of` (saves `8 B * N = 240 GiB` at 30B!)
        std::vector<IdT> multi_hop_members;
        size_t multi_count;
        if (cascade) {
            multi_count = cascade->flatten(opts.enable_final_clustering && opts.enable_boundary_check &&
                                           cluster_mode_runs_final(target_prof.cluster_mode));
        } else {
            #pragma omp parallel num_threads(nthreads)
            {
                std::vector<IdT> local_mh;
                #pragma omp for schedule(static)
                for (uint64_t i = 0; i < total_n; ++i) {
                    const IdT id = static_cast<IdT>(i);
                    const IdT p1 = direct_parent[static_cast<size_t>(i)];
                    if (id != p1 && direct_parent[static_cast<size_t>(p1)] != p1) {
                        local_mh.push_back(id);
                    }
                }
                if (!local_mh.empty()) {
                    #pragma omp critical
                    {
                        multi_hop_members.insert(multi_hop_members.end(), local_mh.begin(), local_mh.end());
                    }
                }
            }

            #pragma omp parallel for schedule(static) num_threads(nthreads)
            for (uint64_t i = 0; i < total_n; ++i) {
                IdT cur = __atomic_load_n(&direct_parent[static_cast<size_t>(i)], __ATOMIC_RELAXED);
                for (;;) {
                    const IdT nxt = __atomic_load_n(&direct_parent[static_cast<size_t>(cur)], __ATOMIC_RELAXED);
                    if (nxt == cur) break;
                    cur = nxt;
                }
                __atomic_store_n(&direct_parent[static_cast<size_t>(i)], cur, __ATOMIC_RELAXED);
            }
            out_rep_of = std::move(direct_parent);
            multi_count = multi_hop_members.size();
        }

        // ---- End-to-End Multi-Hop Cascade Boundary Re-Verification ----
        if (opts.enable_final_clustering && cluster_mode_runs_final(target_prof.cluster_mode) &&
            opts.enable_boundary_check && multi_count != 0) {
            const auto t_bv0 = std::chrono::steady_clock::now();
            struct BoundaryTriple {
                uint64_t sort_key;  // For 32-bit: (uint64_t(fr) << 32) | m_id; for 64-bit: fr
                IdT fr;
                IdT m_id;
            };

            std::vector<std::pair<IdT, IdT>> drifted;  // (fr, member_i)
            std::vector<BoundaryTriple> verify_pairs;
            if (!cascade) verify_pairs.reserve(multi_count);
            std::vector<IdT> boundary_roots;
            // Stage only the current interval of multi-hop members on the coordinator.
            const size_t step = cascade ? CascadeStore<IdT>::window : multi_count;
            for (size_t base = 0; base < multi_count; base += step) {
                const size_t n = std::min(step, multi_count-base);
                if (cascade) {
                    multi_hop_members.resize(n);
                    boundary_roots.resize(n);
                    cascade->boundary_range(base, multi_hop_members.data(), boundary_roots.data(), n);
                }
                // Step 1: Zero-I/O length gate pre-filter in parallel across `nthreads`
                #pragma omp parallel num_threads(nthreads)
                {
                    std::vector<std::pair<IdT, IdT>> local_drifted;
                    std::vector<BoundaryTriple> local_verify;

                    #pragma omp for schedule(static)
                    for (size_t k = 0; k < n; ++k) {
                        const IdT m_id = multi_hop_members[k];
                        const IdT fr = cascade ? boundary_roots[k] : out_rep_of[static_cast<size_t>(m_id)];
                        const uint32_t lm = provider.length(m_id);
                        const uint32_t lfr = provider.length(fr);
                        if (!pass_length_gate(lm, lfr, target_prof.coverage, target_prof.cov_mode)) {
                            local_drifted.emplace_back(fr, m_id);
                        } else {
                            uint64_t sk = 0;
                            if constexpr (sizeof(IdT) == 4) {
                                sk = (static_cast<uint64_t>(fr) << 32) | static_cast<uint64_t>(m_id);
                            } else {
                                sk = static_cast<uint64_t>(fr);
                            }
                            local_verify.push_back(BoundaryTriple{sk, fr, m_id});
                        }
                    }
                    #pragma omp critical
                    {
                        if (!local_drifted.empty()) {
                            drifted.insert(drifted.end(), local_drifted.begin(), local_drifted.end());
                        }
                        if (!local_verify.empty()) {
                            verify_pairs.insert(verify_pairs.end(), local_verify.begin(), local_verify.end());
                        }
                    }
                }
            }
            std::vector<IdT>().swap(multi_hop_members);
            std::vector<IdT>().swap(boundary_roots);

            // Sort surviving pairs by `(fr, m_id)` so every final representative `fr` is decoded ONCE!
            if (verify_pairs.size() > 1) {
                ips2ra::parallel::sort(
                    verify_pairs.begin(), verify_pairs.end(),
                    [](const BoundaryTriple& b) noexcept { return b.sort_key; }, nthreads);
                if constexpr (sizeof(IdT) == 8) {
                    size_t vs = 0;
                    while (vs < verify_pairs.size()) {
                        size_t ve = vs + 1;
                        while (ve < verify_pairs.size() && verify_pairs[ve].fr == verify_pairs[vs].fr) ++ve;
                        if (ve - vs >= 4096) {
                            ips2ra::parallel::sort(
                                verify_pairs.begin() + static_cast<ptrdiff_t>(vs),
                                verify_pairs.begin() + static_cast<ptrdiff_t>(ve),
                                [](const BoundaryTriple& b) noexcept { return b.m_id; }, nthreads);
                        } else if (ve - vs > 1) {
                            std::sort(verify_pairs.begin() + static_cast<ptrdiff_t>(vs),
                                      verify_pairs.begin() + static_cast<ptrdiff_t>(ve),
                                      [](const BoundaryTriple& a, const BoundaryTriple& b) noexcept {
                                          return a.m_id < b.m_id;
                                      });
                        }
                        vs = ve;
                    }
                }
            }

            ProgressBar bv_bar("BoundaryCheck", multi_count, opts.verbose && opts.show_progress);
            bv_bar.add(multi_count - verify_pairs.size());
            bool gpu_screened = false;

#ifdef YCLUST_HAS_CUDA
            // Step 2: Multi-GPU Wave Screen (32-bit ID path)
            if constexpr (sizeof(IdT) == 4) {
                if (shared_gpu != nullptr && verify_pairs.size() >= 4096) {
                    gpu_screened = true;
                    auto* bv_gpu = static_cast<CudaBatchAligner*>(shared_gpu.get());
                    bv_gpu->set_criteria(target_prof.similarity, target_prof.coverage, target_prof.cov_mode);
                    bv_gpu->set_fail_span_mode(0u);
                    constexpr size_t kBvWave = 2097152;
                    std::vector<AlignPairTask> wave_tasks;
                    std::vector<AlignPairResult> wave_res;
                    std::vector<BoundaryTriple> cpu_recheck;
                    cpu_recheck.reserve(verify_pairs.size() / 4 + 1024);

                    for (size_t w0 = 0; w0 < verify_pairs.size(); w0 += kBvWave) {
                        const size_t wn = std::min<size_t>(kBvWave, verify_pairs.size() - w0);
                        wave_tasks.resize(wn);
                        wave_res.resize(wn);

                        #pragma omp parallel for schedule(static) num_threads(nthreads)
                        for (size_t k = 0; k < wn; ++k) {
                            const auto& bp = verify_pairs[w0 + k];
                            const int32_t lm = static_cast<int32_t>(provider.length(bp.m_id));
                            const int32_t lfr = static_cast<int32_t>(provider.length(bp.fr));
                            const int16_t d_hint = static_cast<int16_t>(
                                std::clamp((lm - lfr) / 2, -32767, 32767));
                            wave_tasks[k] = AlignPairTask{bp.m_id, bp.fr, d_hint, 64};
                        }

                        bv_gpu->align_batch(wave_tasks.data(), wave_res.data(), wn);

                        size_t wave_passed = 0;
                        for (size_t k = 0; k < wn; ++k) {
                            if (wave_res[k].passed) {
                                ++wave_passed;
                            } else {
                                cpu_recheck.push_back(verify_pairs[w0 + k]);
                            }
                        }
                        bv_bar.add(wave_passed);
                    }
                    verify_pairs = std::move(cpu_recheck);
                }
            }
#endif

            // Step 3: Batched zero-malloc CPU verification (sorted-ID bulk waves when out-of-core on 707M..30B!)
            if (!verify_pairs.empty()) {
                constexpr size_t kBvChunk = 256;
                if (provider.storage_mode() != aastore::StorageMode::FullMemory && verify_pairs.size() >= 16384) {
                    // Keep the reference 256-pair SIMD groups intact. Sort
                    // their I/O requests together to reuse shared disk pages.
                    const auto before_boundary = aastore::direct_io::snapshot();
                    uint64_t loaded_ids = 0, loaded_aa = 0, reads = 0;
                    ScratchArena wave_arena(128ULL * 1024 * 1024);
                    std::vector<IdT> uniq_ids;
                    std::vector<aastore::SequenceId> wave_id_sc;
                    std::vector<uint32_t> pair_m_slot;
                    std::vector<uint32_t> pair_fr_slot_w;

                    for (size_t w0 = 0, w1 = 0; w0 < verify_pairs.size(); w0 = w1) {
                        if (!provider.disk_schedule()) {
                            w1 = std::min<size_t>(verify_pairs.size(), w0 + 262144);
                        } else {
                            // Pairs are ordered by representative. Count
                            // each such sequence once, plus each member.
                            size_t chars = 0;
                            IdT prev = invalid_seq_id<IdT>();
                            const size_t last = std::min(verify_pairs.size(), w0 + (size_t{1} << 24));
                            while (w1 < last) {
                                const size_t end = std::min(last, w1 + kBvChunk);
                                for (size_t k = w1; k < end; ++k) {
                                    const auto& v = verify_pairs[k];
                                    chars += provider.length(v.m_id);
                                    if (prev != v.fr) chars += provider.length(v.fr);
                                    prev = v.fr;
                                }
                                if (w1 != w0 && chars > provider.final_buffer_bytes()) break;
                                w1 = end;
                            }
                        }
                        const size_t wn = w1 - w0;
                        uniq_ids.resize(wn * 2);
                        #pragma omp parallel for schedule(static) num_threads(nthreads)
                        for (size_t k = 0; k < wn; ++k) {
                            uniq_ids[2 * k]     = verify_pairs[w0 + k].fr;
                            uniq_ids[2 * k + 1] = verify_pairs[w0 + k].m_id;
                        }
                        ips2ra::parallel::sort(
                            uniq_ids.begin(), uniq_ids.end(), [](IdT x) noexcept { return x; }, nthreads);
                        uniq_ids.erase(std::unique(uniq_ids.begin(), uniq_ids.end()), uniq_ids.end());

                        size_t wave_chars = 0;
                        for (IdT id : uniq_ids) wave_chars += provider.length(id);
                        loaded_ids += uniq_ids.size();
                        loaded_aa += wave_chars;
                        ++reads;
                        wave_arena.reset();
                        wave_arena.ensure_capacity(
                            wave_chars + uniq_ids.size() * (sizeof(char*) + sizeof(std::string_view)) +
                            (4ULL * 1024 * 1024));
                        std::string_view* wave_views = wave_arena.allocate<std::string_view>(uniq_ids.size());
                        provider.fetch_into_arena(
                            uniq_ids.data(), uniq_ids.size(), wave_arena, wave_views, wave_id_sc,
                            /*input_sorted=*/true, static_cast<size_t>(nthreads));

                        pair_m_slot.resize(wn);
                        pair_fr_slot_w.resize(wn);
                        #pragma omp parallel for schedule(static) num_threads(nthreads)
                        for (size_t k = 0; k < wn; ++k) {
                            const auto it_fr = std::lower_bound(uniq_ids.begin(), uniq_ids.end(), verify_pairs[w0 + k].fr);
                            const auto it_m  = std::lower_bound(uniq_ids.begin(), uniq_ids.end(), verify_pairs[w0 + k].m_id);
                            pair_fr_slot_w[k] = static_cast<uint32_t>(it_fr - uniq_ids.begin());
                            pair_m_slot[k]    = static_cast<uint32_t>(it_m - uniq_ids.begin());
                        }

                        const size_t num_w_chunks = (wn + kBvChunk - 1) / kBvChunk;
                        #pragma omp parallel num_threads(nthreads)
                        {
                            ScratchArena th_arena(512ULL * 1024);
                            std::vector<std::pair<IdT, IdT>> local_drifted;
                            #pragma omp for schedule(dynamic, 1)
                            for (size_t ci = 0; ci < num_w_chunks; ++ci) {
                                const size_t c0 = ci * kBvChunk;
                                const size_t cnt = std::min<size_t>(kBvChunk, wn - c0);
                                AlignPairTask sub_tasks[kBvChunk];
                                AlignPairResult sub_res[kBvChunk];
                                uint16_t sub_orig[kBvChunk];
                                size_t n_sub = 0;

                                for (size_t k = 0; k < cnt; ++k) {
                                    th_arena.reset();
                                    const std::string_view v_m  = wave_views[pair_m_slot[c0 + k]];
                                    const std::string_view v_fr = wave_views[pair_fr_slot_w[c0 + k]];
                                    const int32_t diag = align::estimate_best_diagonal(
                                        v_m, v_fr, th_arena, target_prof.alphabet_lut);
                                    const auto de = align::evaluate_anchor_diagonal(v_m, v_fr, diag, target_prof);
                                    if (de.decision == align::DiagDecision::AcceptUngapped) continue;
                                    if (target_prof.fast_mode) {
                                        const auto fs = align::evaluate_fast_single_shift_splice(
                                            v_m, v_fr, diag, target_prof, th_arena);
                                        if (!fs.passed) {
                                            local_drifted.emplace_back(verify_pairs[w0 + c0 + k].fr, verify_pairs[w0 + c0 + k].m_id);
                                        }
                                        continue;
                                    }
                                    sub_orig[n_sub] = static_cast<uint16_t>(k);
                                    sub_tasks[n_sub] = AlignPairTask{
                                        0, 0, static_cast<int16_t>(std::clamp(diag, -32767, 32767)), target_prof.band_width};
                                    ++n_sub;
                                }

                                if (n_sub > 0) {
                                    align::align_banded_batch_views_simd(
                                        sub_tasks, sub_res, n_sub,
                                        [&](size_t si) noexcept {
                                            const uint16_t k = sub_orig[si];
                                            return std::pair<std::string_view, std::string_view>{
                                                wave_views[pair_m_slot[c0 + k]], wave_views[pair_fr_slot_w[c0 + k]]};
                                        },
                                        target_prof.similarity, target_prof.coverage, target_prof.cov_mode,
                                        FailSpanMode::None, 1);

                                    if (!gpu_screened) {
                                        AlignPairTask wide_tasks[kBvChunk];
                                        AlignPairResult wide_res[kBvChunk];
                                        uint16_t wide_si[kBvChunk];
                                        size_t n_wide = 0;
                                        for (size_t si = 0; si < n_sub; ++si) {
                                            if (sub_res[si].passed) continue;
                                            const uint16_t k = sub_orig[si];
                                            const int32_t lm  = static_cast<int32_t>(wave_views[pair_m_slot[c0 + k]].size());
                                            const int32_t lfr = static_cast<int32_t>(wave_views[pair_fr_slot_w[c0 + k]].size());
                                            wide_si[n_wide] = static_cast<uint16_t>(si);
                                            wide_tasks[n_wide] = AlignPairTask{
                                                0, 0, static_cast<int16_t>(std::clamp((lm - lfr) / 2, -32767, 32767)), 64};
                                            ++n_wide;
                                        }
                                        if (n_wide > 0) {
                                            align::align_banded_batch_views_simd(
                                                wide_tasks, wide_res, n_wide,
                                                [&](size_t wi) noexcept {
                                                    const uint16_t k = sub_orig[wide_si[wi]];
                                                    return std::pair<std::string_view, std::string_view>{
                                                        wave_views[pair_m_slot[c0 + k]], wave_views[pair_fr_slot_w[c0 + k]]};
                                                },
                                                target_prof.similarity, target_prof.coverage, target_prof.cov_mode,
                                                FailSpanMode::None, 1);
                                            for (size_t wi = 0; wi < n_wide; ++wi) {
                                                if (wide_res[wi].passed) sub_res[wide_si[wi]].passed = true;
                                            }
                                        }
                                    }

                                    for (size_t si = 0; si < n_sub; ++si) {
                                        if (!sub_res[si].passed) {
                                            const uint16_t k = sub_orig[si];
                                            local_drifted.emplace_back(
                                                verify_pairs[w0 + c0 + k].fr, verify_pairs[w0 + c0 + k].m_id);
                                        }
                                    }
                                }
                                bv_bar.add(cnt);
                            }
                            if (!local_drifted.empty()) {
                                #pragma omp critical
                                {
                                    drifted.insert(drifted.end(), local_drifted.begin(), local_drifted.end());
                                }
                            }
                        }
                    }
                    if (provider.disk_schedule()) {
                        const auto bytes = aastore::direct_io::snapshot().bytes - before_boundary.bytes;
                        std::fprintf(stderr, "[AA boundary] pairs=%zu batches=%llu ids=%llu residues=%llu bytes=%llu\n",
                            verify_pairs.size(), (unsigned long long)reads, (unsigned long long)loaded_ids,
                            (unsigned long long)loaded_aa, (unsigned long long)bytes);
                    }
                } else {
                    const size_t num_chunks = (verify_pairs.size() + kBvChunk - 1) / kBvChunk;
                    // A non-null buffer defers the two SW passes to the main
                    // thread. Ungapped hits retain their invalid query sentinel.
                    auto verify_chunks = [&](size_t first, size_t last, AlignPairTaskT<IdT>* pending) {

                #pragma omp parallel num_threads(nthreads)
                {
                    ScratchArena arena(4ULL * 1024 * 1024);
                    std::vector<IdT> fetch_ids;
                    fetch_ids.reserve(kBvChunk * 2);
                    std::vector<uint32_t> pair_fr_slot(kBvChunk);
                    std::vector<aastore::SequenceId> id_sc;
                    std::vector<std::pair<IdT, IdT>> local_drifted;

                    #pragma omp for schedule(dynamic, 1)
                    for (size_t ci = first; ci < last; ++ci) {
                        const size_t c0 = ci * kBvChunk;
                        const size_t c1 = std::min<size_t>(verify_pairs.size(), c0 + kBvChunk);
                        const size_t cnt = c1 - c0;

                        fetch_ids.clear();
                        size_t total_chars = 0;
                        // Deduplicate `fr` across sorted `[c0 .. c1)` so shared reps decode ONCE!
                        IdT prev_fr = invalid_seq_id<IdT>();
                        uint32_t cur_fr_slot = 0;
                        for (size_t k = 0; k < cnt; ++k) {
                            const IdT fr = verify_pairs[c0 + k].fr;
                            if (fr != prev_fr) {
                                cur_fr_slot = static_cast<uint32_t>(fetch_ids.size());
                                fetch_ids.push_back(fr);
                                total_chars += provider.length(fr);
                                prev_fr = fr;
                            }
                            pair_fr_slot[k] = cur_fr_slot;
                        }
                        const size_t m_base = fetch_ids.size();
                        for (size_t k = 0; k < cnt; ++k) {
                            const IdT mid = verify_pairs[c0 + k].m_id;
                            fetch_ids.push_back(mid);
                            total_chars += provider.length(mid);
                        }

                        const size_t n_fetch = fetch_ids.size();
                        arena.reset();
                        arena.ensure_capacity(
                            total_chars + n_fetch * (sizeof(char*) + sizeof(std::string_view)) +
                            (2ULL * 1024 * 1024));
                        std::string_view* views = arena.allocate<std::string_view>(n_fetch);
                        provider.fetch_into_arena(
                            fetch_ids.data(), n_fetch, arena, views, id_sc, /*input_sorted=*/false);

                        const size_t sw_cp = arena.checkpoint();
                        if (target_prof.fast_mode) {
                            for (size_t k = 0; k < cnt; ++k) {
                                arena.rewind(sw_cp);
                                const std::string_view v_m = views[m_base + k];
                                const std::string_view v_fr = views[pair_fr_slot[k]];
                                const int32_t diag = align::estimate_best_diagonal(
                                    v_m, v_fr, arena, target_prof.alphabet_lut);
                                const auto de = align::evaluate_anchor_diagonal(v_m, v_fr, diag, target_prof);
                                if (de.decision == align::DiagDecision::AcceptUngapped) continue;
                                const auto fs = align::evaluate_fast_single_shift_splice(
                                    v_m, v_fr, diag, target_prof, arena);
                                if (!fs.passed) {
                                    local_drifted.emplace_back(verify_pairs[c0 + k].fr, verify_pairs[c0 + k].m_id);
                                }
                            }
                        } else {
                            AlignPairTask sub_tasks[kBvChunk];
                            AlignPairResult sub_res[kBvChunk];
                            uint16_t sub_orig[kBvChunk];
                            size_t n_sub = 0;

                            for (size_t k = 0; k < cnt; ++k) {
                                arena.rewind(sw_cp);
                                const std::string_view v_m = views[m_base + k];
                                const std::string_view v_fr = views[pair_fr_slot[k]];
                                const int32_t diag = align::estimate_best_diagonal(
                                    v_m, v_fr, arena, target_prof.alphabet_lut);
                                const auto de = align::evaluate_anchor_diagonal(v_m, v_fr, diag, target_prof);
                                if (de.decision == align::DiagDecision::AcceptUngapped) continue;
                                if (pending) {
                                    const auto& pair = verify_pairs[c0 + k];
                                    pending[c0 + k - first * kBvChunk] = AlignPairTaskT<IdT>{
                                        pair.m_id, pair.fr, static_cast<int16_t>(std::clamp(diag, -32767, 32767)),
                                        target_prof.band_width};
                                    continue;
                                }
                                sub_orig[n_sub] = static_cast<uint16_t>(k);
                                sub_tasks[n_sub] = AlignPairTask{
                                    0, 0, static_cast<int16_t>(std::clamp(diag, -32767, 32767)), target_prof.band_width};
                                ++n_sub;
                            }

                            if (n_sub > 0) {
                                align::align_banded_batch_views_simd(
                                    sub_tasks, sub_res, n_sub,
                                    [&](size_t si) noexcept {
                                        const uint16_t k = sub_orig[si];
                                        return std::pair<std::string_view, std::string_view>{
                                            views[m_base + k], views[pair_fr_slot[k]]};
                                    },
                                    target_prof.similarity, target_prof.coverage, target_prof.cov_mode,
                                    FailSpanMode::None, 1);

                                if (!gpu_screened) {
                                    AlignPairTask wide_tasks[kBvChunk];
                                    AlignPairResult wide_res[kBvChunk];
                                    uint16_t wide_si[kBvChunk];
                                    size_t n_wide = 0;
                                    for (size_t si = 0; si < n_sub; ++si) {
                                        if (sub_res[si].passed) continue;
                                        const uint16_t k = sub_orig[si];
                                        const int32_t lm = static_cast<int32_t>(views[m_base + k].size());
                                        const int32_t lfr = static_cast<int32_t>(views[pair_fr_slot[k]].size());
                                        wide_si[n_wide] = static_cast<uint16_t>(si);
                                        wide_tasks[n_wide] = AlignPairTask{
                                            0, 0, static_cast<int16_t>(std::clamp((lm - lfr) / 2, -32767, 32767)), 64};
                                        ++n_wide;
                                    }
                                    if (n_wide > 0) {
                                        align::align_banded_batch_views_simd(
                                            wide_tasks, wide_res, n_wide,
                                            [&](size_t wi) noexcept {
                                                const uint16_t k = sub_orig[wide_si[wi]];
                                                return std::pair<std::string_view, std::string_view>{
                                                    views[m_base + k], views[pair_fr_slot[k]]};
                                            },
                                            target_prof.similarity, target_prof.coverage, target_prof.cov_mode,
                                            FailSpanMode::None, 1);
                                        for (size_t wi = 0; wi < n_wide; ++wi) {
                                            if (wide_res[wi].passed) sub_res[wide_si[wi]].passed = true;
                                        }
                                    }
                                }

                                for (size_t si = 0; si < n_sub; ++si) {
                                    if (!sub_res[si].passed) {
                                        const uint16_t k = sub_orig[si];
                                        local_drifted.emplace_back(verify_pairs[c0 + k].fr, verify_pairs[c0 + k].m_id);
                                    }
                                }
                            }
                        }
                        bv_bar.add(cnt);
                    }

                    if (!local_drifted.empty()) {
                        #pragma omp critical
                        {
                            drifted.insert(drifted.end(), local_drifted.begin(), local_drifted.end());
                        }
                    }
                }
                    };
                    if (opts.refinement_executor && !gpu_screened && !target_prof.fast_mode) {
                        constexpr size_t chunks_per_wave = 262144 / kBvChunk;
                        for (size_t first = 0; first < num_chunks; first += chunks_per_wave) {
                            const size_t last = std::min(num_chunks, first + chunks_per_wave);
                            const size_t n = std::min(last * kBvChunk, verify_pairs.size()) - first * kBvChunk;
                            std::vector<AlignPairTaskT<IdT>> tasks(n);
                            verify_chunks(first, last, tasks.data());
                            tasks.erase(std::remove_if(tasks.begin(), tasks.end(), [](const auto& t) {
                                return t.query_id == invalid_seq_id<IdT>();
                            }), tasks.end());
                            std::vector<AlignPairResult> results;
                            evaluate_rehome_wave(*opts.refinement_executor, BatchStage::Boundary, target_prof,
                                                 tasks, results, [&](auto& retry) {
                                const auto lm = static_cast<int32_t>(provider.length(retry.query_id));
                                const auto lr = static_cast<int32_t>(provider.length(retry.target_id));
                                retry.diag_hint = static_cast<int16_t>(std::clamp((lm - lr) / 2, -32767, 32767));
                                retry.band_width = 64;
                                return true;
                            });
                            for (size_t i = 0; i < tasks.size(); ++i) {
                                if (!results[i].passed)
                                    drifted.emplace_back(tasks[i].target_id, tasks[i].query_id);
                            }
                        }
                    } else {
                        verify_chunks(0, num_chunks, nullptr);
                    }
                }
            }
            bv_bar.finish();
            std::vector<BoundaryTriple>().swap(verify_pairs);

            if (!drifted.empty()) {
                // Sort drifted members by `(fr, m_id)` (64-bit clean!)
                if (drifted.size() >= 4096) {
                    if constexpr (sizeof(IdT) == 4) {
                        ips2ra::parallel::sort(
                            drifted.begin(), drifted.end(),
                            [](const std::pair<IdT, IdT>& kv) noexcept {
                                return (static_cast<uint64_t>(kv.first) << 32) | static_cast<uint64_t>(kv.second);
                            },
                            nthreads);
                    } else {
                        ips2ra::parallel::sort(
                            drifted.begin(), drifted.end(),
                            [](const std::pair<IdT, IdT>& kv) noexcept { return kv.first; },
                            nthreads);
                        size_t ds = 0;
                        while (ds < drifted.size()) {
                            size_t de = ds + 1;
                            while (de < drifted.size() && drifted[de].first == drifted[ds].first) ++de;
                            if (de - ds >= 4096) {
                                ips2ra::parallel::sort(
                                    drifted.begin() + static_cast<ptrdiff_t>(ds),
                                    drifted.begin() + static_cast<ptrdiff_t>(de),
                                    [](const std::pair<IdT, IdT>& kv) noexcept { return kv.second; },
                                    nthreads);
                            } else if (de - ds > 1) {
                                std::sort(drifted.begin() + static_cast<ptrdiff_t>(ds),
                                          drifted.begin() + static_cast<ptrdiff_t>(de),
                                          [](const auto& a, const auto& b) noexcept {
                                              return a.second < b.second;
                                          });
                            }
                            ds = de;
                        }
                    }
                } else {
                    std::sort(drifted.begin(), drifted.end());
                }

                std::vector<RangeSpan> d_groups;
                collect_runs_ge2(drifted, [](const auto& kv) noexcept { return kv.first; }, d_groups);
                sort_range_spans_desc_deterministic(d_groups, drifted.size(), nthreads);

                AssignmentChanges<IdT> changes(out_rep_of, cascade);
                // Reset all drifted members to self first (disjoint by `m_id`), then greedily
                // re-cluster each multi-member sibling group so partition idempotency & SW purity are 100%!
                #pragma omp parallel for schedule(static) num_threads(nthreads)
                for (size_t i = 0; i < drifted.size(); ++i) {
                    const IdT m_id = drifted[i].second;
                    changes.set(m_id, m_id);
                }
                changes.flush();

                size_t dg_micro = 0;
                while (dg_micro < d_groups.size() &&
                       d_groups[dg_micro].length > LocalGreedyClustererT<IdT>::kMicroGroupThreshold) {
                    ++dg_micro;
                }

                LocalGreedyClustererT<IdT> sub_greedy(target_prof, provider);
                if (dg_micro > 0) {
                    #pragma omp parallel num_threads(nthreads)
                    {
                        GreedyClusterWorkspaceT<IdT> gws;
                        std::vector<IdT> grp_ids;
                        std::vector<std::pair<IdT, IdT>> grp_assign;

                        #pragma omp for schedule(dynamic, 1)
                        for (size_t gi = 0; gi < dg_micro; ++gi) {
                            const auto& sp = d_groups[gi];
                            grp_ids.resize(sp.length);
                            for (uint32_t k = 0; k < sp.length; ++k) {
                                grp_ids[k] = drifted[sp.offset + k].second;
                            }
                            grp_assign.clear();
                            sub_greedy.cluster_group(grp_ids.data(), grp_ids.size(), gws, grp_assign);
                            for (const auto& [mem, rep] : grp_assign) {
                                changes.set(mem, rep);
                            }
                        }
                    }
                }
                if (dg_micro < d_groups.size()) {
                    constexpr size_t kDgBatch = 256;
                    const size_t num_dg_b = (d_groups.size() - dg_micro + kDgBatch - 1) / kDgBatch;
                    #pragma omp parallel num_threads(nthreads)
                    {
                        ScratchArena batch_arena(4ULL * 1024 * 1024);
                        std::vector<IdT> batch_ids;
                        std::vector<uint32_t> batch_offs(kDgBatch + 1);
                        std::vector<aastore::SequenceId> batch_sc;
                        GreedyClusterWorkspaceT<IdT> gws;
                        std::vector<std::pair<IdT, IdT>> grp_assign;

                        #pragma omp for schedule(dynamic, 1)
                        for (size_t mb = 0; mb < num_dg_b; ++mb) {
                            const size_t g0 = dg_micro + mb * kDgBatch;
                            const size_t g1 = std::min<size_t>(d_groups.size(), g0 + kDgBatch);
                            const size_t ng = g1 - g0;
                            batch_ids.clear();
                            size_t total_chars = 0;
                            batch_offs[0] = 0;
                            for (size_t k = 0; k < ng; ++k) {
                                const auto& sp = d_groups[g0 + k];
                                const size_t off = batch_ids.size();
                                for (uint32_t j = 0; j < sp.length; ++j) {
                                    const IdT mid = drifted[sp.offset + j].second;
                                    batch_ids.push_back(mid);
                                    total_chars += provider.length(mid);
                                }
                                std::sort(batch_ids.begin() + static_cast<ptrdiff_t>(off), batch_ids.end(),
                                          [&](IdT a, IdT b) {
                                              const uint32_t la = provider.length(a);
                                              const uint32_t lb = provider.length(b);
                                              return (la != lb) ? (la > lb) : (a < b);
                                          });
                                batch_offs[k + 1] = static_cast<uint32_t>(batch_ids.size());
                            }
                            const size_t tot = batch_ids.size();
                            batch_arena.reset();
                            batch_arena.ensure_capacity(
                                total_chars + tot * (sizeof(char*) + sizeof(std::string_view)) + 65536);
                            std::string_view* bviews = batch_arena.allocate<std::string_view>(tot);
                            provider.fetch_into_arena(batch_ids.data(), tot, batch_arena, bviews, batch_sc, false);

                            for (size_t k = 0; k < ng; ++k) {
                                const uint32_t off = batch_offs[k];
                                const uint32_t cnt = batch_offs[k + 1] - off;
                                grp_assign.clear();
                                sub_greedy.cluster_predecoded(
                                    batch_ids.data() + off, bviews + off, cnt, gws, grp_assign);
                                for (const auto& [mem, rep] : grp_assign) {
                                    changes.set(mem, rep);
                                }
                            }
                        }
                    }
                }
                changes.flush();
            }

            const double bv_sec = std::chrono::duration<double>(
                std::chrono::steady_clock::now() - t_bv0).count();
            stats.boundary_check_seconds += bv_sec;
            stats.final_cluster_seconds += bv_sec;
            stats.boundary_checked_members = multi_count;
            stats.boundary_drifted_members = drifted.size();
            if (opts.verbose) {
                const double drift_pct = multi_count == 0
                                             ? 0.0
                                             : (100.0 * static_cast<double>(drifted.size()) /
                                                static_cast<double>(multi_count));
                std::cerr << "  [BoundaryCheck] Verified " << multi_count
                          << " multi-hop cascade members; re-homed " << drifted.size()
                          << " (" << std::fixed << std::setprecision(2) << drift_pct
                          << "%) boundary-drifted sequences in " << std::setprecision(3)
                          << bv_sec << " s\n";
            }
        }

        // Post-BoundaryCheck Sliding-Window Consolidation: rescues isolated twilight doublets
        // (and in mode 1 merges surviving twilight connected components without 2-hop boundary eviction)!
        if (opts.enable_rep_consolidation ||
            (opts.enable_final_clustering && target_prof.similarity < 0.62f && total_n <= 5000000ULL)) {
            const auto t_sc0 = std::chrono::steady_clock::now();
            consolidate_surviving_reps_sliding_window<IdT>(
                provider, target_prof, /*active_ids=*/nullptr, out_rep_of,
                /*subtree_meta=*/nullptr, /*subtree_sorted_ids=*/nullptr, /*subtree_sorted_cnt=*/0,
                shared_gpu.get(), opts.refinement_executor, opts.threads, opts.verbose, cascade);
            const double sc_sec = std::chrono::duration<double>(
                std::chrono::steady_clock::now() - t_sc0).count();
            stats.intra_basin_greedy_seconds += sc_sec;
            stats.final_cluster_seconds += sc_sec;
        }
    }

    if (opts.enable_final_clustering) {
        const auto t_mh0 = std::chrono::steady_clock::now();
        uint64_t mh_dp = 0;
        rehome_small_clusters_to_mega_hubs<IdT>(
            provider, target_prof, out_rep_of, opts, mh_dp, cascade);
        uint64_t frag_dp = 0;
        absorb_short_fragments_into_reps<IdT>(
            provider, target_prof, opts.min_seq_len, opts.memory_limit_bytes,
            out_rep_of, opts.threads, opts.verbose, opts.show_progress, frag_dp, cascade);
        const double mh_sec = std::chrono::duration<double>(
            std::chrono::steady_clock::now() - t_mh0).count();
        stats.intra_basin_greedy_seconds += mh_sec;
        stats.final_cluster_seconds += mh_sec;
        stats.greedy_banded_dp_calls += mh_dp + frag_dp;
    }

    if (cascade) cascade->summarize(stats);
    else summarize_final_clusters<IdT>(out_rep_of, opts.threads, stats);
    stats.total_seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    return stats;
}

template <typename IdT>
double write_cluster_tsv_impl(
    const SeqProvider& provider,
    const std::vector<IdT>& rep_of,
    const std::filesystem::path& output_path,
    OutputFormat fmt,
    size_t threads,
    bool show_progress) {
    const auto t0 = std::chrono::steady_clock::now();
    const uint64_t n = rep_of.size();

    FILE* fp = std::fopen(output_path.c_str(), "wb");
    if (!fp) {
        throw std::runtime_error("Failed to open output cluster file: " + output_path.string());
    }
    std::vector<char> io_buf(16 * 1024 * 1024);
    std::setvbuf(fp, io_buf.data(), _IOFBF, io_buf.size());

    ProgressBar wbar("Write TSV", n, show_progress);
    const aastore::Store& store = provider.raw_store();
    if (!store.has_names()) {
        // Fallback: output 0-based numeric IDs (64-bit clean for 10B..30B+!)
        std::string buf;
        buf.reserve(8 * 1024 * 1024);
        char line[64];
        for (uint64_t i = 0; i < n; ++i) {
            const unsigned long long r = static_cast<unsigned long long>(rep_of[static_cast<size_t>(i)]);
            const unsigned long long m = static_cast<unsigned long long>(i);
            const unsigned long long a = (fmt == OutputFormat::MmseqsRepMember) ? r : m;
            const unsigned long long b = (fmt == OutputFormat::MmseqsRepMember) ? m : r;
            const int len = std::snprintf(line, sizeof(line), "%llu\t%llu\n", a, b);
            buf.append(line, static_cast<size_t>(len));
            if (buf.size() >= 8 * 1024 * 1024) {
                std::fwrite(buf.data(), 1, buf.size(), fp);
                buf.clear();
            }
            if ((i & 65535ULL) == 65535ULL) wbar.add(65536ULL);
        }
        if ((n & 65535ULL) != 0) wbar.add(n & 65535ULL);
        if (!buf.empty()) std::fwrite(buf.data(), 1, buf.size(), fp);
        std::fclose(fp);
        wbar.finish();
        return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    }

    const int nthreads = static_cast<int>(std::max<size_t>(1, threads));
    aastore::ReadOptions ro{};
    ro.threads = std::max<size_t>(1, threads);
    ro.input_sorted = true;

    // Ultra-scale bounded-RAM wave writer (`n > 50M` -> `707M .. 30B+`):
    // Streams 4M member rows per wave (`<= 8M` sorted unique name fetches, `< 200 MiB` peak RAM vs 1.17 TB at 30B!),
    // flushing `thread_bufs[0 .. nthreads-1]` sequentially per wave to preserve 100% ascending sequence order!
    if (n > 50000000ULL) {
        constexpr uint64_t kNameWave = 4194304ULL;
        std::vector<aastore::SequenceId> wave_ids;
        std::vector<std::string> thread_bufs(static_cast<size_t>(nthreads));

        for (uint64_t w0 = 0; w0 < n; w0 += kNameWave) {
            const uint64_t w1 = std::min<uint64_t>(n, w0 + kNameWave);
            const size_t wn = static_cast<size_t>(w1 - w0);

            wave_ids.resize(wn * 2);
            #pragma omp parallel for schedule(static) num_threads(nthreads)
            for (size_t k = 0; k < wn; ++k) {
                wave_ids[2 * k]     = static_cast<aastore::SequenceId>(w0 + k);
                wave_ids[2 * k + 1] = static_cast<aastore::SequenceId>(rep_of[static_cast<size_t>(w0 + k)]);
            }
            ips2ra::parallel::sort(
                wave_ids.begin(), wave_ids.end(),
                [](aastore::SequenceId x) noexcept { return x; }, nthreads);
            wave_ids.erase(std::unique(wave_ids.begin(), wave_ids.end()), wave_ids.end());

            const aastore::RecordBatch wave_names =
                store.batch_get_records(wave_ids, aastore::RecordFields::Name, ro);

            #pragma omp parallel num_threads(nthreads)
            {
                const int tid = omp_get_thread_num();
                std::string& local_buf = thread_bufs[static_cast<size_t>(tid)];
                local_buf.clear();

                const size_t k_beg = (wn * static_cast<size_t>(tid)) / static_cast<size_t>(nthreads);
                const size_t k_end = (wn * static_cast<size_t>(tid + 1)) / static_cast<size_t>(nthreads);
                const size_t est_bytes = (k_end - k_beg) * 36u + 4096u;
                if (local_buf.capacity() < est_bytes) local_buf.reserve(est_bytes);

                size_t m_slot = (k_beg < k_end)
                                    ? static_cast<size_t>(std::lower_bound(
                                                              wave_ids.begin(), wave_ids.end(),
                                                              static_cast<aastore::SequenceId>(w0 + k_beg)) -
                                                          wave_ids.begin())
                                    : 0;

                for (size_t k = k_beg; k < k_end; ++k) {
                    const aastore::SequenceId mid = static_cast<aastore::SequenceId>(w0 + k);
                    const aastore::SequenceId rid =
                        static_cast<aastore::SequenceId>(rep_of[static_cast<size_t>(w0 + k)]);
                    while (wave_ids[m_slot] < mid) ++m_slot;
                    const size_t r_slot =
                        (rid == mid)
                            ? m_slot
                            : static_cast<size_t>(
                                  std::lower_bound(wave_ids.begin(), wave_ids.end(), rid) - wave_ids.begin());

                    const std::string_view mem_name = wave_names.name_view(m_slot);
                    const std::string_view rep_name = wave_names.name_view(r_slot);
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
                }
            }

            for (int t = 0; t < nthreads; ++t) {
                auto& lb = thread_bufs[static_cast<size_t>(t)];
                if (!lb.empty()) {
                    if (std::fwrite(lb.data(), 1, lb.size(), fp) != lb.size()) {
                        std::fclose(fp);
                        throw std::runtime_error("Disk write failed while writing cluster TSV: " +
                                                 output_path.string());
                    }
                    lb.clear();
                }
            }
            wbar.add(wn);
        }

        std::fclose(fp);
        wbar.finish();
        return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    }

    // Fast single-batch name fetch + strictly ordered 2M-row parallel formatting waves for <= 50M sequences:
    // Zero `#pragma omp critical` contention AND 100% ascending `seq_id = 0 .. n-1` byte-exactness across all `-t`!
    std::vector<aastore::SequenceId> all_ids(static_cast<size_t>(n));
    #pragma omp parallel for schedule(static) num_threads(nthreads)
    for (uint64_t i = 0; i < n; ++i) {
        all_ids[static_cast<size_t>(i)] = i;
    }

    const aastore::RecordBatch name_batch = store.batch_get_records(all_ids, aastore::RecordFields::Name, ro);

    constexpr uint64_t kFmtWave = 2097152ULL;
    std::vector<std::string> thread_bufs(static_cast<size_t>(nthreads));
    for (uint64_t w0 = 0; w0 < n; w0 += kFmtWave) {
        const uint64_t w1 = std::min<uint64_t>(n, w0 + kFmtWave);
        const uint64_t wn = w1 - w0;

        #pragma omp parallel num_threads(nthreads)
        {
            const int tid = omp_get_thread_num();
            std::string& local_buf = thread_bufs[static_cast<size_t>(tid)];
            local_buf.clear();

            const uint64_t i_beg = w0 + (wn * static_cast<uint64_t>(tid)) / static_cast<uint64_t>(nthreads);
            const uint64_t i_end = w0 + (wn * static_cast<uint64_t>(tid + 1)) / static_cast<uint64_t>(nthreads);
            const size_t est_bytes = static_cast<size_t>(i_end - i_beg) * 36u + 4096u;
            if (local_buf.capacity() < est_bytes) local_buf.reserve(est_bytes);

            for (uint64_t i = i_beg; i < i_end; ++i) {
                const std::string_view mem_name = name_batch.name_view(static_cast<size_t>(i));
                const std::string_view rep_name =
                    name_batch.name_view(static_cast<size_t>(rep_of[static_cast<size_t>(i)]));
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
            }
        }

        for (int t = 0; t < nthreads; ++t) {
            auto& lb = thread_bufs[static_cast<size_t>(t)];
            if (!lb.empty()) {
                if (std::fwrite(lb.data(), 1, lb.size(), fp) != lb.size()) {
                    std::fclose(fp);
                    throw std::runtime_error("Disk write failed while writing cluster TSV: " +
                                             output_path.string());
                }
                lb.clear();
            }
        }
        wbar.add(wn);
    }
    std::fclose(fp);
    wbar.finish();
    return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
}

template <typename IdT>
double write_rep_fasta_impl(const SeqProvider& provider,
                            const std::vector<IdT>& rep_of,
                            const std::filesystem::path& fasta_output_path,
                            size_t threads,
                            bool show_progress) {
    const auto t0 = std::chrono::steady_clock::now();
    const uint64_t n = rep_of.size();
    const int nthreads = static_cast<int>(std::max<size_t>(1, threads));

    if (!fasta_output_path.parent_path().empty()) {
        std::filesystem::create_directories(fasta_output_path.parent_path());
    }

    FILE* fp = std::fopen(fasta_output_path.c_str(), "wb");
    if (!fp) {
        throw std::runtime_error("Failed to open output representative FASTA file: " + fasta_output_path.string());
    }
    std::vector<char> io_buf(16 * 1024 * 1024);
    std::setvbuf(fp, io_buf.data(), _IOFBF, io_buf.size());

    if (n == 0) {
        std::fclose(fp);
        return 0.0;
    }

    ProgressBar fbar("Write Rep FASTA", n, show_progress);
    const aastore::Store& store = provider.raw_store();
    const bool has_names = store.has_names();
    const bool has_descs = store.has_descriptions();

    aastore::RecordFields fields = aastore::RecordFields::Sequence;
    if (has_names) fields = fields | aastore::RecordFields::Name;
    if (has_descs) fields = fields | aastore::RecordFields::Description;

    aastore::ReadOptions ro{};
    ro.threads = std::max<size_t>(1, threads);
    ro.input_sorted = true;

    constexpr uint64_t kScanWave   = 4ULL << 20;   // 4M sequence IDs per scan wave
    constexpr size_t   kFastaSlice = 32768u;       // 32K reps per decoded batch (~11 MiB sequence text)

    std::vector<std::vector<aastore::SequenceId>> th_reps(static_cast<size_t>(nthreads));
    std::vector<aastore::SequenceId> wave_reps;
    std::vector<aastore::SequenceId> slice_ids;
    std::vector<std::string> thread_bufs(static_cast<size_t>(nthreads));

    for (uint64_t w0 = 0; w0 < n; w0 += kScanWave) {
        const uint64_t w1 = std::min<uint64_t>(n, w0 + kScanWave);
        for (auto& v : th_reps) v.clear();

        // Collect surviving representatives `rep_of[i] == i` in deterministic ascending ID order
        #pragma omp parallel num_threads(nthreads)
        {
            const int tid = omp_get_thread_num();
            auto& loc = th_reps[static_cast<size_t>(tid)];
            #pragma omp for schedule(static)
            for (uint64_t i = w0; i < w1; ++i) {
                if (rep_of[static_cast<size_t>(i)] == static_cast<IdT>(i)) {
                    loc.push_back(i);
                }
            }
        }

        size_t total_wave_reps = 0;
        for (const auto& v : th_reps) total_wave_reps += v.size();
        wave_reps.clear();
        wave_reps.reserve(total_wave_reps);
        for (const auto& v : th_reps) {
            wave_reps.insert(wave_reps.end(), v.begin(), v.end());
        }

        for (size_t s0 = 0; s0 < wave_reps.size(); s0 += kFastaSlice) {
            const size_t cnt = std::min<size_t>(kFastaSlice, wave_reps.size() - s0);
            slice_ids.assign(wave_reps.begin() + static_cast<ptrdiff_t>(s0),
                             wave_reps.begin() + static_cast<ptrdiff_t>(s0 + cnt));
            const aastore::RecordBatch rec = store.batch_get_records(slice_ids, fields, ro);

            #pragma omp parallel num_threads(nthreads)
            {
                const int tid = omp_get_thread_num();
                std::string& lb = thread_bufs[static_cast<size_t>(tid)];
                lb.clear();

                // Static chunk assignment (`tid = 0 .. nthreads-1`) preserves exact ascending sequence order!
                const size_t c_beg = (cnt * static_cast<size_t>(tid)) / static_cast<size_t>(nthreads);
                const size_t c_end = (cnt * static_cast<size_t>(tid + 1)) / static_cast<size_t>(nthreads);
                size_t est_bytes = 0;
                for (size_t k = c_beg; k < c_end; ++k) {
                    est_bytes += rec.sequence_view(k).size() + 48u;
                }
                if (lb.capacity() < est_bytes) lb.reserve(est_bytes + 4096u);

                for (size_t k = c_beg; k < c_end; ++k) {
                    lb.push_back('>');
                    if (has_names) {
                        lb.append(rec.name_view(k));
                    } else {
                        lb.append(std::to_string(slice_ids[k]));
                    }
                    if (has_descs) {
                        const std::string_view dv = rec.description_view(k);
                        if (!dv.empty()) {
                            lb.push_back(' ');
                            lb.append(dv);
                        }
                    }
                    lb.push_back('\n');
                    lb.append(rec.sequence_view(k));
                    lb.push_back('\n');
                }
            }

            for (int t = 0; t < nthreads; ++t) {
                const auto& lb = thread_bufs[static_cast<size_t>(t)];
                if (!lb.empty()) {
                    if (std::fwrite(lb.data(), 1, lb.size(), fp) != lb.size()) {
                        std::fclose(fp);
                        throw std::runtime_error("Disk write failed while writing representative FASTA: " +
                                                 fasta_output_path.string());
                    }
                }
            }
        }
        fbar.add(w1 - w0);
    }

    std::fclose(fp);
    fbar.finish();
    return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
}

}  // namespace

template<class IdT>
void execute_round_worker(const SeqProvider& provider, const PipelineOptions& config,
                          const RoundPlan& plan, const std::vector<IdT>* active) {
    auto opts = config;
    opts.similarity = plan.profile.similarity;
    opts.coverage = plan.profile.coverage;
    opts.cov_mode = plan.profile.cov_mode;
    opts.max_rounds_override = plan.columns;
    opts.verbose = opts.show_progress = false;
    PipelineStats stats{};
    std::vector<IdT> unused;
    KmerBlacklist blacklist;
    if (plan.last && !opts.blacklist_path.empty())
        blacklist.load_from_file(opts.blacklist_path, plan.profile);
    SketchBuildOptions sb{};
    sb.min_seq_len = opts.min_seq_len;
    sb.num_hashes_override = plan.columns;
    sb.threads = opts.threads;
    sb.show_progress = false;
    sb.blacklist = blacklist.empty() ? nullptr : &blacklist;
    if (plan.streamed) {
        StreamingBlockSketchSource<IdT> src(provider, active, plan.profile, sb, &stats.sketch_seconds);
        execute_single_pass<IdT>(provider, src, plan.profile, opts, active, unused, stats, plan.last);
    } else {
        SketchMatrix matrix;
        if (active)
            matrix = build_subset_sketch_matrix<IdT>(provider, *active, plan.profile, opts.min_seq_len,
                plan.columns, sb.blacklist, opts.threads, false, "", stats.sketch_seconds);
        else
            KHFSketcher(plan.profile, sb).build_all(provider, matrix);
        MemorySketchSource src(matrix);
        execute_single_pass<IdT>(provider, src, plan.profile, opts, active, unused, stats, plan.last);
    }
}

template void execute_round_worker<uint32_t>(const SeqProvider&, const PipelineOptions&,
    const RoundPlan&, const std::vector<uint32_t>*);
template void execute_round_worker<uint64_t>(const SeqProvider&, const PipelineOptions&,
    const RoundPlan&, const std::vector<uint64_t>*);

PipelineStats ClusteringPipeline::run_from_sketch_file(
    const SeqProvider& provider,
    const std::filesystem::path& sketch_path,
    const PipelineOptions& opts,
    std::vector<LocalSeqId>& out_rep_of) {
    if (provider.num_sequences() >= static_cast<uint64_t>(kInvalidLocalId)) {
        throw std::runtime_error(
            "Dataset has >= 2^32-1 sequences; use SeqId64 or DualWidthIdBuffer overload of run_from_sketch_file");
    }
    return run_from_sketch_file_impl<LocalSeqId>(provider, sketch_path, opts, out_rep_of);
}

PipelineStats ClusteringPipeline::run_from_sketch_file(
    const SeqProvider& provider,
    const std::filesystem::path& sketch_path,
    const PipelineOptions& opts,
    std::vector<SeqId64>& out_rep_of) {
    return run_from_sketch_file_impl<SeqId64>(provider, sketch_path, opts, out_rep_of);
}

PipelineStats ClusteringPipeline::run_from_sketch_file(
    const SeqProvider& provider,
    const std::filesystem::path& sketch_path,
    const PipelineOptions& opts,
    DualWidthIdBuffer& out_rep_of) {
    const bool need64 =
        opts.force_64bit_ids || (provider.num_sequences() >= static_cast<uint64_t>(kInvalidLocalId));
    if (need64) {
        out_rep_of.init_u64();
        return run_from_sketch_file_impl<SeqId64>(provider, sketch_path, opts, out_rep_of.u64());
    }
    out_rep_of.init_u32();
    return run_from_sketch_file_impl<LocalSeqId>(provider, sketch_path, opts, out_rep_of.u32());
}

PipelineStats ClusteringPipeline::run_end_to_end(
    const SeqProvider& provider,
    const PipelineOptions& opts,
    std::vector<LocalSeqId>& out_rep_of) {
    if (provider.num_sequences() >= static_cast<uint64_t>(kInvalidLocalId)) {
        throw std::runtime_error(
            "Dataset has >= 2^32-1 sequences; use SeqId64 or DualWidthIdBuffer overload of run_end_to_end");
    }
    return run_end_to_end_impl<LocalSeqId>(provider, opts, out_rep_of);
}

PipelineStats ClusteringPipeline::run_end_to_end(
    const SeqProvider& provider,
    const PipelineOptions& opts,
    std::vector<SeqId64>& out_rep_of) {
    return run_end_to_end_impl<SeqId64>(provider, opts, out_rep_of);
}

PipelineStats ClusteringPipeline::run_end_to_end(
    const SeqProvider& provider,
    const PipelineOptions& opts,
    DualWidthIdBuffer& out_rep_of) {
    const bool need64 =
        opts.force_64bit_ids || (provider.num_sequences() >= static_cast<uint64_t>(kInvalidLocalId));
    if (need64) {
        out_rep_of.init_u64();
        return run_end_to_end_impl<SeqId64>(provider, opts, out_rep_of.u64());
    }
    out_rep_of.init_u32();
    return run_end_to_end_impl<LocalSeqId>(provider, opts, out_rep_of.u32());
}

double ClusteringPipeline::write_cluster_tsv(
    const SeqProvider& provider,
    const std::vector<LocalSeqId>& rep_of,
    const std::filesystem::path& output_path,
    OutputFormat fmt,
    size_t threads,
    bool show_progress) {
    return write_cluster_tsv_impl<LocalSeqId>(
        provider, rep_of, output_path, fmt, threads, show_progress);
}

double ClusteringPipeline::write_cluster_tsv(
    const SeqProvider& provider,
    const std::vector<SeqId64>& rep_of,
    const std::filesystem::path& output_path,
    OutputFormat fmt,
    size_t threads,
    bool show_progress) {
    return write_cluster_tsv_impl<SeqId64>(
        provider, rep_of, output_path, fmt, threads, show_progress);
}

double ClusteringPipeline::write_cluster_tsv(
    const SeqProvider& provider,
    const DualWidthIdBuffer& rep_of,
    const std::filesystem::path& output_path,
    OutputFormat fmt,
    size_t threads,
    bool show_progress) {
    if (rep_of.is_64bit()) {
        return write_cluster_tsv_impl<SeqId64>(
            provider, rep_of.u64(), output_path, fmt, threads, show_progress);
    }
    return write_cluster_tsv_impl<LocalSeqId>(
        provider, rep_of.u32(), output_path, fmt, threads, show_progress);
}

double ClusteringPipeline::write_rep_fasta(
    const SeqProvider& provider,
    const std::vector<LocalSeqId>& rep_of,
    const std::filesystem::path& fasta_output_path,
    size_t threads,
    bool show_progress) {
    return write_rep_fasta_impl<LocalSeqId>(
        provider, rep_of, fasta_output_path, threads, show_progress);
}

double ClusteringPipeline::write_rep_fasta(
    const SeqProvider& provider,
    const std::vector<SeqId64>& rep_of,
    const std::filesystem::path& fasta_output_path,
    size_t threads,
    bool show_progress) {
    return write_rep_fasta_impl<SeqId64>(
        provider, rep_of, fasta_output_path, threads, show_progress);
}

double ClusteringPipeline::write_rep_fasta(
    const SeqProvider& provider,
    const DualWidthIdBuffer& rep_of,
    const std::filesystem::path& fasta_output_path,
    size_t threads,
    bool show_progress) {
    if (rep_of.is_64bit()) {
        return write_rep_fasta_impl<SeqId64>(
            provider, rep_of.u64(), fasta_output_path, threads, show_progress);
    }
    return write_rep_fasta_impl<LocalSeqId>(
        provider, rep_of.u32(), fasta_output_path, threads, show_progress);
}

}  // namespace yclust
