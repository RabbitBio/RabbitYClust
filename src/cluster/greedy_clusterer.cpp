#include "yclust/cluster/greedy_clusterer.hpp"
#include "ips2ra.hpp"
#include "yclust/align/banded_align.hpp"
#include "yclust/align/diag_filter.hpp"
#include "yclust/align/simd_banded_sw.hpp"

#include <omp.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstring>

namespace yclust {

namespace {

// After canopy selection, index lists are immutable and in increasing hub
// order. Each (key, tier, hub) appears at most once. Keep that order while
// intersecting a whole word with the query's length gate. Positions remain
// in list order so rank within the word gives the original diagonal.
struct PackedHubLists {
    static constexpr uint32_t tag = uint32_t(1) << 31;
    static constexpr size_t max_hubs = 1024;
    static constexpr size_t min_list_length = 8;
    static constexpr size_t word_limit = 1u << 18;
    static constexpr size_t position_limit = 1u << 21;
    struct Word {
        uint64_t bits;
        uint32_t offset;
        uint16_t block, last;
    };
    std::vector<Word> words;
    std::vector<uint16_t> positions;
    using Node = GreedyClusterWorkspace::PostingNode;
    void compact(uint32_t& head, const std::vector<Node>& nodes) {
        // Short lists keep their original representation. Limit the extra
        // storage per currently executing group even on very long proteins.
        if (head == UINT32_MAX || words.size() > word_limit - max_hubs / 64 ||
            positions.size() > position_limit - max_hubs)
            return;
        auto j = head;
        for (size_t i = 1; i < min_list_length; ++i) {
            j = nodes[j].next;
            if (j == UINT32_MAX) return;
        }
        const auto begin = words.size(), pos = positions.size();
        uint32_t prev = 0;
        for (j = head; j != UINT32_MAX; j = nodes[j].next) {
            const auto& node = nodes[j];
            const uint32_t h = node.rep_idx;
            if (h >= max_hubs || (j != head && h <= prev)) {
                words.resize(begin);
                positions.resize(pos);
                return;
            }
            if (j == head || h / 64 != prev / 64)
                words.push_back({0, static_cast<uint32_t>(positions.size()), uint16_t(h / 64), 0});
            words.back().bits |= uint64_t(1) << (h % 64);
            positions.push_back(node.pos16);
            prev = h;
        }
        words.back().last = 1;
        head = tag | uint32_t(begin);
    }
};

inline AlignPairResult eval_gapped_or_fast(std::string_view seq_q,
                                           std::string_view seq_t,
                                           int32_t diag,
                                           const SimilarityProfile& prof,
                                           ScratchArena& arena,
                                           uint64_t& dp_counter) noexcept {
    if (prof.fast_mode) {
        return align::evaluate_fast_single_shift_splice(seq_q, seq_t, diag, prof, arena);
    }
    ++dp_counter;
    return align::banded_smith_waterman(
        seq_q, seq_t, diag, prof.band_width,
        prof.similarity, prof.coverage, prof.cov_mode, arena);
}

// Compute a 128-bit (2 x 64-bit) 3-mer Bloom signature using the active profile's alphabet
inline void compute_sig128(std::string_view seq,
                           const uint8_t* lut,
                           uint64_t& out_lo,
                           uint64_t& out_hi) noexcept {
    out_lo = 0;
    out_hi = 0;
    if (seq.size() < 3) return;
    uint32_t win = 0;
    uint32_t run = 0;
    for (char ch : seq) {
        const uint8_t c = lut[static_cast<unsigned char>(ch)];
        if (c == kInvalidResidue) {
            run = 0;
            win = 0;
            continue;
        }
        win = ((win << 5) | c) & 0x7FFFu;
        if (++run >= 3) {
            const uint32_t h = (win * 2654435761u) >> 25;  // 0..127
            if (h < 64) {
                out_lo |= (1ULL << h);
            } else {
                out_hi |= (1ULL << (h - 64));
            }
        }
    }
}

template <typename IdT>
struct CompactIdMap {
    static constexpr IdT kInv = invalid_seq_id<IdT>();
    std::vector<IdT> keys;
    std::vector<uint32_t> vals;
    size_t mask = 0;

    static size_t hash_key(IdT id, size_t m) noexcept {
        if constexpr (sizeof(IdT) == 4) {
            return static_cast<size_t>((static_cast<uint64_t>(id) * 11400714819323198485ULL) >> 32) & m;
        } else {
            return static_cast<size_t>(mix_seq_id64(static_cast<uint64_t>(id))) & m;
        }
    }

    void build(const IdT* ids, size_t n) {
        size_t cap = 16;
        while (cap < n * 2 + 8) cap <<= 1;
        mask = cap - 1;
        keys.assign(cap, kInv);
        vals.resize(cap);
        for (size_t i = 0; i < n; ++i) {
            const IdT id = ids[i];
            size_t h = hash_key(id, mask);
            while (keys[h] != kInv && keys[h] != id) {
                h = (h + 1) & mask;
            }
            keys[h] = id;
            vals[h] = static_cast<uint32_t>(i);
        }
    }

    uint32_t find(IdT id) const noexcept {
        if (keys.empty()) return UINT32_MAX;
        size_t h = hash_key(id, mask);
        while (keys[h] != kInv) {
            if (keys[h] == id) return vals[h];
            h = (h + 1) & mask;
        }
        return UINT32_MAX;
    }
};

template <typename IdT>
void sort_ids_desc_length(const SeqProvider& provider,
                          const IdT* member_ids,
                          size_t count,
                          std::vector<IdT>& out_ids,
                          int nthreads,
                          size_t parallel_threshold) {
    if (nthreads > 1 && count >= parallel_threshold) {
        struct LenIdKey {
            uint64_t sort_key;
            IdT id;
            uint32_t len;
        };
        std::vector<LenIdKey> keyed(count);
        #pragma omp parallel for schedule(static) num_threads(nthreads)
        for (size_t i = 0; i < count; ++i) {
            const IdT id = member_ids[i];
            const uint32_t len = provider.length(id);
            uint64_t sk = 0;
            if constexpr (sizeof(IdT) == 4) {
                sk = (static_cast<uint64_t>(UINT32_MAX - len) << 32) | static_cast<uint64_t>(id);
            } else {
                const uint64_t inv_l16 = static_cast<uint64_t>(0xFFFFu - std::min<uint32_t>(len, 0xFFFFu));
                sk = (inv_l16 << 48) | (static_cast<uint64_t>(id) & 0x0000FFFFFFFFFFFFULL);
            }
            keyed[i] = LenIdKey{sk, id, len};
        }
        ips2ra::parallel::sort(
            keyed.begin(), keyed.end(),
            [](const LenIdKey& k) noexcept { return k.sort_key; }, nthreads);
        if constexpr (sizeof(IdT) == 8) {
            // Exact tie-break fixup for rare proteins >= 65535 aa or IDs >= 2^48 (281T)
            size_t i = 0;
            while (i < count) {
                if (keyed[i].len < 0xFFFFu && (static_cast<uint64_t>(keyed[i].id) >> 48) == 0ULL) {
                    ++i;
                    continue;
                }
                const uint64_t top16 = keyed[i].sort_key >> 48;
                size_t j = i + 1;
                while (j < count && (keyed[j].sort_key >> 48) == top16) ++j;
                if (j - i > 1) {
                    std::sort(keyed.begin() + static_cast<ptrdiff_t>(i),
                              keyed.begin() + static_cast<ptrdiff_t>(j),
                              [](const LenIdKey& a, const LenIdKey& b) noexcept {
                                  return (a.len != b.len) ? (a.len > b.len) : (a.id < b.id);
                              });
                }
                i = j;
            }
        }
        out_ids.resize(count);
        #pragma omp parallel for schedule(static) num_threads(nthreads)
        for (size_t i = 0; i < count; ++i) {
            out_ids[i] = keyed[i].id;
        }
    } else {
        out_ids.assign(member_ids, member_ids + count);
        std::sort(out_ids.begin(), out_ids.end(), [&](IdT a, IdT b) {
            const uint32_t la = provider.length(a);
            const uint32_t lb = provider.length(b);
            return (la != lb) ? (la > lb) : (a < b);
        });
    }
}

struct FlatPairSet {
    std::vector<uint64_t> keys;
    size_t mask = 0;

    void build(const std::vector<VerifiedEdge>& slot_edges, size_t extra_reserve = 0) {
        const size_t target = (slot_edges.size() + extra_reserve) * 2 + 32;
        size_t cap = 32;
        while (cap < target) cap <<= 1;
        mask = cap - 1;
        keys.assign(cap, UINT64_MAX);
        for (const auto& e : slot_edges) {
            insert(e.u, e.v);
        }
    }

    bool contains(uint32_t u, uint32_t v) const noexcept {
        if (keys.empty()) return false;
        const uint64_t lo = std::min(u, v);
        const uint64_t hi = std::max(u, v);
        const uint64_t k = (lo << 32) | hi;
        size_t h = (simd::murmur3_fmix64(k, 0x9E3779B97F4A7C15ULL)) & mask;
        while (keys[h] != UINT64_MAX) {
            if (keys[h] == k) return true;
            h = (h + 1) & mask;
        }
        return false;
    }

    void insert(uint32_t u, uint32_t v) noexcept {
        const uint64_t lo = std::min(u, v);
        const uint64_t hi = std::max(u, v);
        const uint64_t k = (lo << 32) | hi;
        size_t h = (simd::murmur3_fmix64(k, 0x9E3779B97F4A7C15ULL)) & mask;
        while (keys[h] != UINT64_MAX && keys[h] != k) {
            h = (h + 1) & mask;
        }
        keys[h] = k;
    }
};

inline void canonicalize_and_dedup_edges(std::vector<VerifiedEdge>& edges, int nthreads = 1) {
    if (edges.empty()) return;
    for (auto& e : edges) {
        if (e.u > e.v) std::swap(e.u, e.v);
    }
    auto key_fn = [](const VerifiedEdge& e) noexcept -> uint64_t {
        return (static_cast<uint64_t>(e.u) << 32) | e.v;
    };
    if (nthreads > 1 && edges.size() >= 16384) {
        ips2ra::parallel::sort(edges.begin(), edges.end(), key_fn, nthreads);
    } else {
        std::sort(edges.begin(), edges.end(), [&](const VerifiedEdge& a, const VerifiedEdge& b) {
            if (a.u != b.u) return a.u < b.u;
            if (a.v != b.v) return a.v < b.v;
            return a.id_q15 > b.id_q15;
        });
    }
    size_t wr = 0;
    for (size_t i = 0; i < edges.size(); ++i) {
        if (edges[i].u == edges[i].v) continue;
        if (wr > 0 && edges[wr - 1].u == edges[i].u && edges[wr - 1].v == edges[i].v) {
            if (edges[i].id_q15 > edges[wr - 1].id_q15) {
                edges[wr - 1].id_q15 = edges[i].id_q15;
            }
        } else {
            edges[wr++] = edges[i];
        }
    }
    edges.resize(wr);
}

}  // namespace

template <typename IdT>
bool LocalGreedyClustererT<IdT>::try_resolve_star_from_seed_edges(
    const IdT* member_ids,
    size_t count,
    const VerifiedEdgeT<IdT>* seed_edges,
    size_t num_seed_edges,
    std::vector<std::pair<IdT, IdT>>& out_assignments) const {
    return try_resolve_star_from_predecoded(
        member_ids, nullptr, count, seed_edges, num_seed_edges, out_assignments);
}

template <typename IdT>
bool LocalGreedyClustererT<IdT>::try_resolve_star_from_predecoded(
    const IdT* member_ids,
    const std::string_view* views,
    size_t count,
    const VerifiedEdgeT<IdT>* seed_edges,
    size_t num_seed_edges,
    std::vector<std::pair<IdT, IdT>>& out_assignments) const {
    if (count < 2 || seed_edges == nullptr || num_seed_edges < count - 1) return false;
    if (count > 4096) return false;  // Keep stack/map tiny; giant basins run full centrality graph
    if (views == nullptr && provider_ == nullptr) return false;

    auto len_at = [&](size_t slot) noexcept -> uint32_t {
        return (views != nullptr)
                   ? static_cast<uint32_t>(views[slot].size())
                   : provider_->length(member_ids[slot]);
    };

    const bool use_set_cover = (profile_.cluster_mode == ClusterMode::SetCover &&
                                profile_.cov_mode != CoverageMode::TargetShort);

    if (count == 2) {
        const IdT a = member_ids[0];
        const IdT b = member_ids[1];
        bool connected = false;
        for (size_t k = 0; k < num_seed_edges; ++k) {
            const IdT u = seed_edges[k].u;
            const IdT v = seed_edges[k].v;
            if ((u == a && v == b) || (u == b && v == a)) {
                connected = true;
                break;
            }
        }
        if (!connected) return false;

        const uint32_t la = len_at(0);
        const uint32_t lb = len_at(1);
        const bool a_cov_b = pass_length_gate(lb, la, profile_.coverage, profile_.cov_mode);
        const bool b_cov_a = pass_length_gate(la, lb, profile_.coverage, profile_.cov_mode);
        if (!a_cov_b && !b_cov_a) return false;

        IdT rep = a;
        if (!use_set_cover || subtree_meta_ == nullptr) {
            const bool a_longer = (la != lb) ? (la > lb) : (a < b);
            if (a_longer && a_cov_b) rep = a;
            else if (!a_longer && b_cov_a) rep = b;
            else rep = a_cov_b ? a : b;
        } else {
            auto pair_score = [&](IdT r, uint32_t lr, IdT m, bool cov_ok) -> int64_t {
                if (!cov_ok) return -1;
                const uint32_t wr = std::max<uint32_t>(1u, get_subtree_meta(r).weight);
                const auto mm = get_subtree_meta(m);
                const uint32_t wm = std::max<uint32_t>(1u, mm.weight);
                int64_t sc = static_cast<int64_t>(wr) * 1024LL + static_cast<int64_t>(wr - 1u);
                if (wm == 1u ||
                    (pass_length_gate(mm.min_len, lr, profile_.coverage, profile_.cov_mode) &&
                     pass_length_gate(mm.max_len, lr, profile_.coverage, profile_.cov_mode))) {
                    sc += static_cast<int64_t>(wm) * 1024LL;
                } else {
                    sc += 1024LL;
                }
                return sc;
            };
            const int64_t sa = pair_score(a, la, b, a_cov_b);
            const int64_t sb = pair_score(b, lb, a, b_cov_a);
            if (sa != sb) rep = (sa > sb) ? a : b;
            else rep = ((la != lb) ? (la > lb) : (a < b)) ? a : b;
        }

        out_assignments.emplace_back(a, rep);
        out_assignments.emplace_back(b, rep);
        return true;
    }

    CompactIdMap<IdT> id_map;
    id_map.build(member_ids, count);

    std::vector<VerifiedEdge> edges;
    edges.reserve(num_seed_edges);
    for (size_t k = 0; k < num_seed_edges; ++k) {
        const uint32_t su = id_map.find(seed_edges[k].u);
        const uint32_t sv = id_map.find(seed_edges[k].v);
        if (su != UINT32_MAX && sv != UINT32_MAX && su != sv) {
            edges.push_back(VerifiedEdge{su, sv, seed_edges[k].id_q15, 0});
        }
    }
    canonicalize_and_dedup_edges(edges);
    if (edges.size() < count - 1) return false;

    std::vector<uint32_t> lens(count);
    uint32_t longest_slot = 0;
    for (size_t i = 0; i < count; ++i) {
        lens[i] = len_at(i);
        if (i > 0) {
            if (lens[i] > lens[longest_slot] ||
                (lens[i] == lens[longest_slot] && member_ids[i] < member_ids[longest_slot])) {
                longest_slot = static_cast<uint32_t>(i);
            }
        }
    }

    std::vector<uint32_t> cov_cnt(count, 0);
    std::vector<uint64_t> sum_id(count, 0);
    for (const auto& e : edges) {
        const uint32_t u = e.u;
        const uint32_t v = e.v;
        auto can_safely_cover = [&](uint32_t r, uint32_t m) noexcept -> bool {
            if (!pass_length_gate(lens[m], lens[r], profile_.coverage, profile_.cov_mode)) return false;
            if (subtree_meta_ != nullptr) {
                const auto mm = get_subtree_meta(member_ids[m]);
                if (mm.weight > 1u &&
                    (!pass_length_gate(mm.min_len, lens[r], profile_.coverage, profile_.cov_mode) ||
                     !pass_length_gate(mm.max_len, lens[r], profile_.coverage, profile_.cov_mode))) {
                    return false;
                }
            }
            return true;
        };
        if (can_safely_cover(u, v)) {
            ++cov_cnt[u];
            sum_id[u] += e.id_q15;
        }
        if (can_safely_cover(v, u)) {
            ++cov_cnt[v];
            sum_id[v] += e.id_q15;
        }
    }

    uint32_t best_slot = UINT32_MAX;
    if (!use_set_cover) {
        if (cov_cnt[longest_slot] == count - 1) best_slot = longest_slot;
    } else {
        uint32_t best_w = 0;
        uint64_t best_id_sum = 0;
        uint32_t best_len = 0;
        for (uint32_t i = 0; i < count; ++i) {
            if (cov_cnt[i] != count - 1) continue;
            const uint32_t wi = (subtree_meta_ != nullptr)
                                    ? std::max<uint32_t>(1u, get_subtree_meta(member_ids[i]).weight)
                                    : 1u;
            if (best_slot == UINT32_MAX ||
                wi > best_w ||
                (wi == best_w && sum_id[i] > best_id_sum) ||
                (wi == best_w && sum_id[i] == best_id_sum && lens[i] > best_len) ||
                (wi == best_w && sum_id[i] == best_id_sum && lens[i] == best_len &&
                 member_ids[i] < member_ids[best_slot])) {
                best_slot = i;
                best_w = wi;
                best_id_sum = sum_id[i];
                best_len = lens[i];
            }
        }
    }

    if (best_slot == UINT32_MAX) return false;
    const IdT rep_id = member_ids[best_slot];
    for (size_t i = 0; i < count; ++i) {
        out_assignments.emplace_back(member_ids[i], rep_id);
    }
    return true;
}

template <typename IdT>
GreedyClusterStats LocalGreedyClustererT<IdT>::cluster_group(
    const IdT* member_ids,
    size_t count,
    GreedyClusterWorkspaceT<IdT>& ws,
    std::vector<std::pair<IdT, IdT>>& out_assignments,
    const VerifiedEdgeT<IdT>* seed_edges,
    size_t num_seed_edges,
    const NegativePairCache* neg_cache) const {
    GreedyClusterStats st{};
    if (count == 0) return st;
    if (count == 1) {
        out_assignments.emplace_back(member_ids[0], member_ids[0]);
        st.groups_clustered = 1;
        st.sequences_clustered = 1;
        st.output_clusters = 1;
        return st;
    }

    if (try_resolve_star_from_seed_edges(member_ids, count, seed_edges, num_seed_edges, out_assignments)) {
        st.groups_clustered = 1;
        st.sequences_clustered = count;
        st.output_clusters = 1;
        return st;
    }

    ws.sorted_ids.assign(member_ids, member_ids + count);
    std::sort(ws.sorted_ids.begin(), ws.sorted_ids.end(), [&](IdT a, IdT b) {
        const uint32_t la = provider_->length(a);
        const uint32_t lb = provider_->length(b);
        return (la != lb) ? (la > lb) : (a < b);
    });

    ws.arena.reset();
    size_t total_chars = 0;
    for (size_t i = 0; i < count; ++i) {
        total_chars += provider_->length(ws.sorted_ids[i]);
    }
    ws.arena.ensure_capacity(total_chars + count * sizeof(char*) + count * sizeof(std::string_view) +
                             (8ULL * 1024 * 1024));

    std::string_view* views = ws.arena.template allocate<std::string_view>(count);
    provider_->fetch_into_arena(
        ws.sorted_ids.data(), count, ws.arena, views, ws.aastore_id_scratch, /*input_sorted=*/false);

    st.groups_clustered = 1;
    st.sequences_clustered = count;
    const bool use_set_cover = (profile_.cluster_mode == ClusterMode::SetCover &&
                                profile_.cov_mode != CoverageMode::TargetShort);

    if (use_set_cover && count <= 64 && total_chars <= 65536) {
        cluster_micro_set_cover(
            ws.sorted_ids.data(), views, count, ws, st, out_assignments, seed_edges, num_seed_edges, neg_cache);
    } else if (count <= kMicroGroupThreshold && total_chars <= kMicroMaxResidues) {
        cluster_micro_group(ws.sorted_ids.data(), views, count, ws, st, out_assignments);
    } else {
        if (use_set_cover) {
            reorder_by_centrality(ws.sorted_ids.data(), views, count, 1, ws);
        }
        cluster_macro_group(ws.sorted_ids.data(), views, count, ws, st, out_assignments);
    }

    return st;
}

template <typename IdT>
GreedyClusterStats LocalGreedyClustererT<IdT>::cluster_predecoded(
    const IdT* sorted_ids,
    const std::string_view* views,
    size_t count,
    GreedyClusterWorkspaceT<IdT>& ws,
    std::vector<std::pair<IdT, IdT>>& out_assignments,
    const VerifiedEdgeT<IdT>* seed_edges,
    size_t num_seed_edges,
    const NegativePairCache* neg_cache) const {
    GreedyClusterStats st{};
    if (count == 0) return st;
    if (count == 1) {
        out_assignments.emplace_back(sorted_ids[0], sorted_ids[0]);
        st.groups_clustered = 1;
        st.sequences_clustered = 1;
        st.output_clusters = 1;
        return st;
    }

    ws.arena.reset();
    st.groups_clustered = 1;
    st.sequences_clustered = count;
    const bool use_set_cover = (profile_.cluster_mode == ClusterMode::SetCover &&
                                profile_.cov_mode != CoverageMode::TargetShort);

    size_t total_chars = 0;
    if (count <= 64) {
        for (size_t i = 0; i < count; ++i) total_chars += views[i].size();
    }

    if (use_set_cover && count <= 64 && total_chars <= 65536) {
        cluster_micro_set_cover(
            sorted_ids, views, count, ws, st, out_assignments, seed_edges, num_seed_edges, neg_cache);
    } else if (count <= kMicroGroupThreshold && total_chars <= kMicroMaxResidues) {
        cluster_micro_group(sorted_ids, views, count, ws, st, out_assignments);
    } else if (use_set_cover) {
        // Fix: preserve centrality reordering even when long sequences in a predecoded batch
        // exceed 65,536 total residues and fall back to macro clustering!
        ws.sorted_ids.assign(sorted_ids, sorted_ids + count);
        ws.reordered_views.assign(views, views + count);
        reorder_by_centrality(ws.sorted_ids.data(), ws.reordered_views.data(), count, 1, ws);
        cluster_macro_group(ws.sorted_ids.data(), ws.reordered_views.data(), count, ws, st, out_assignments);
    } else {
        cluster_macro_group(sorted_ids, views, count, ws, st, out_assignments);
    }
    return st;
}

template <typename IdT>
void LocalGreedyClustererT<IdT>::cluster_micro_group(
    const IdT* sorted_ids,
    const std::string_view* views,
    size_t count,
    GreedyClusterWorkspaceT<IdT>& ws,
    GreedyClusterStats& st,
    std::vector<std::pair<IdT, IdT>>& out_assignments) const {
    constexpr IdT kInvId = invalid_seq_id<IdT>();
    ws.sig_lo.resize(count);
    ws.sig_hi.resize(count);
    ws.rep_indices.clear();

    for (size_t i = 0; i < count; ++i) {
        compute_sig128(views[i], profile_.alphabet_lut, ws.sig_lo[i], ws.sig_hi[i]);
    }

    const float min_sig_ratio =
        (profile_.similarity >= 0.85f) ? 0.25f : ((profile_.similarity < 0.48f) ? 0.06f : 0.10f);

    for (size_t i = 0; i < count; ++i) {
        const std::string_view seq_i = views[i];
        const uint32_t len_i = static_cast<uint32_t>(seq_i.size());
        const int bits_i = __builtin_popcountll(ws.sig_lo[i]) + __builtin_popcountll(ws.sig_hi[i]);

        IdT assigned_rep = kInvId;

        for (uint32_t r_idx : ws.rep_indices) {
            const std::string_view seq_r = views[r_idx];
            const uint32_t len_r = static_cast<uint32_t>(seq_r.size());
            if (!pass_length_gate(len_i, len_r, profile_.coverage, profile_.cov_mode)) {
                continue;
            }

            if (bits_i >= 8) {
                const int inter = __builtin_popcountll(ws.sig_lo[i] & ws.sig_lo[r_idx]) +
                                  __builtin_popcountll(ws.sig_hi[i] & ws.sig_hi[r_idx]);
                if (static_cast<float>(inter) < min_sig_ratio * static_cast<float>(bits_i)) {
                    continue;
                }
            }

            const size_t cp = ws.arena.checkpoint();
            const int32_t diag = align::estimate_best_diagonal(seq_i, seq_r, ws.arena, profile_.alphabet_lut);
            const auto diag_eval = align::evaluate_anchor_diagonal(seq_i, seq_r, diag, profile_);
            if (diag_eval.decision == align::DiagDecision::AcceptUngapped) {
                ws.arena.rewind(cp);
                assigned_rep = sorted_ids[r_idx];
                break;
            }
            if (diag_eval.decision == align::DiagDecision::NeedBandedDp) {
                const auto sw = eval_gapped_or_fast(
                    seq_i, seq_r, diag, profile_, ws.arena, st.banded_alignments);
                ws.arena.rewind(cp);
                if (sw.passed) {
                    assigned_rep = sorted_ids[r_idx];
                    break;
                }
            }
            ws.arena.rewind(cp);
        }

        if (assigned_rep == kInvId) {
            ws.rep_indices.push_back(static_cast<uint32_t>(i));
            assigned_rep = sorted_ids[i];
            ++st.output_clusters;
        }
        out_assignments.emplace_back(sorted_ids[i], assigned_rep);
    }
}

template <typename IdT>
void LocalGreedyClustererT<IdT>::cluster_micro_set_cover(
    const IdT* sorted_ids,
    const std::string_view* views,
    size_t count,
    GreedyClusterWorkspaceT<IdT>& ws,
    GreedyClusterStats& st,
    std::vector<std::pair<IdT, IdT>>& out_assignments,
    const VerifiedEdgeT<IdT>* seed_edges,
    size_t num_seed_edges,
    const NegativePairCache* neg_cache) const {
    ws.sig_lo.resize(count);
    ws.sig_hi.resize(count);
    for (size_t i = 0; i < count; ++i) {
        compute_sig128(views[i], profile_.alphabet_lut, ws.sig_lo[i], ws.sig_hi[i]);
    }

    const float min_sig_ratio =
        (profile_.similarity >= 0.85f) ? 0.25f : ((profile_.similarity < 0.48f) ? 0.06f : 0.10f);
    uint64_t adj[64] = {};
    uint16_t id_mat[64][64] = {};
    for (size_t i = 0; i < count; ++i) {
        adj[i] = (1ULL << i);
        id_mat[i][i] = 32767u;
    }

    // Inherit pre-verified LSH edges (zero redundant DP!)
    if (seed_edges != nullptr && num_seed_edges > 0) {
        auto find_slot = [&](IdT id) noexcept -> size_t {
            for (size_t s = 0; s < count; ++s) {
                if (sorted_ids[s] == id) return s;
            }
            return count;
        };
        for (size_t k = 0; k < num_seed_edges; ++k) {
            const size_t su = find_slot(seed_edges[k].u);
            const size_t sv = find_slot(seed_edges[k].v);
            if (su < count && sv < count && su != sv) {
                const uint32_t lu = static_cast<uint32_t>(views[su].size());
                const uint32_t lv = static_cast<uint32_t>(views[sv].size());
                if (pass_length_gate(lu, lv, profile_.coverage, profile_.cov_mode) ||
                    pass_length_gate(lv, lu, profile_.coverage, profile_.cov_mode)) {
                    adj[su] |= (1ULL << sv);
                    adj[sv] |= (1ULL << su);
                    const uint16_t q = std::max<uint16_t>(1u, seed_edges[k].id_q15);
                    if (q > id_mat[su][sv]) {
                        id_mat[su][sv] = q;
                        id_mat[sv][su] = q;
                    }
                }
            }
        }
    }

    const bool use_neg_cache = (neg_cache != nullptr && profile_.cov_mode == CoverageMode::Bidirectional);

    for (size_t i = 0; i < count; ++i) {
        const std::string_view seq_i = views[i];
        const uint32_t len_i = static_cast<uint32_t>(seq_i.size());
        const int bits_i = __builtin_popcountll(ws.sig_lo[i]) + __builtin_popcountll(ws.sig_hi[i]);

        for (size_t j = i + 1; j < count; ++j) {
            if ((adj[i] & (1ULL << j)) != 0) continue;  // Already proven in LSH!

            const std::string_view seq_j = views[j];
            const uint32_t len_j = static_cast<uint32_t>(seq_j.size());
            if (!pass_length_gate(len_j, len_i, profile_.coverage, profile_.cov_mode)) {
                if (profile_.cov_mode == CoverageMode::Bidirectional) break;
                continue;
            }
            const int bits_j = __builtin_popcountll(ws.sig_lo[j]) + __builtin_popcountll(ws.sig_hi[j]);
            const int min_bits = std::min(bits_i, bits_j);
            if (min_bits >= 8) {
                const int inter = __builtin_popcountll(ws.sig_lo[i] & ws.sig_lo[j]) +
                                  __builtin_popcountll(ws.sig_hi[i] & ws.sig_hi[j]);
                if (static_cast<float>(inter) < min_sig_ratio * static_cast<float>(min_bits)) {
                    continue;
                }
            }

            const size_t cp = ws.arena.checkpoint();
            const int32_t diag = align::estimate_best_diagonal(seq_j, seq_i, ws.arena, profile_.alphabet_lut);
            if (use_neg_cache && neg_cache->contains(sorted_ids[j], sorted_ids[i], diag)) {
                ws.arena.rewind(cp);
                continue;
            }
            const auto de = align::evaluate_anchor_diagonal(seq_j, seq_i, diag, profile_);
            bool ok = false;
            uint16_t id_q15 = 0;
            if (de.decision == align::DiagDecision::AcceptUngapped) {
                ok = true;
                id_q15 = pack_identity_q15(de.ungapped_identity);
            } else if (de.decision == align::DiagDecision::NeedBandedDp) {
                const auto sw = eval_gapped_or_fast(
                    seq_j, seq_i, diag, profile_, ws.arena, st.banded_alignments);
                if (sw.passed) {
                    ok = true;
                    id_q15 = pack_identity_q15(sw.identity);
                }
            }
            ws.arena.rewind(cp);

            if (ok) {
                adj[i] |= (1ULL << j);
                adj[j] |= (1ULL << i);
                id_mat[i][j] = id_q15;
                id_mat[j][i] = id_q15;
            }
        }
    }

    auto valid_cover_mask = [&](size_t r) noexcept -> uint64_t {
        if (profile_.cov_mode == CoverageMode::Bidirectional) return adj[r];
        uint64_t mask = (1ULL << r);
        uint64_t nb = adj[r] & ~(1ULL << r);
        const uint32_t len_r = static_cast<uint32_t>(views[r].size());
        while (nb != 0) {
            const size_t m = static_cast<size_t>(__builtin_ctzll(nb));
            nb &= (nb - 1ULL);
            if (pass_length_gate(static_cast<uint32_t>(views[m].size()), len_r, profile_.coverage, profile_.cov_mode)) {
                mask |= (1ULL << m);
            }
        }
        return mask;
    };

    uint64_t uncovered = (count == 64) ? ~0ULL : ((1ULL << count) - 1ULL);
    uint64_t rep_mask = 0;
    size_t assigned_slot[64] = {};

    while (uncovered != 0) {
        size_t best_r = 0;
        int64_t best_score = -1;
        uint64_t rem = uncovered;
        while (rem != 0) {
            const size_t r = static_cast<size_t>(__builtin_ctzll(rem));
            rem &= (rem - 1ULL);
            const uint64_t cov_mask = valid_cover_mask(r) & uncovered;
            int64_t score = 0;
            if (subtree_meta_ == nullptr) {
                score = static_cast<int64_t>(__builtin_popcountll(cov_mask));
            } else {
                const uint32_t len_r = static_cast<uint32_t>(views[r].size());
                const uint32_t self_w = std::max<uint32_t>(1u, get_subtree_meta(sorted_ids[r]).weight);
                uint64_t cm = cov_mask;
                while (cm != 0) {
                    const size_t m = static_cast<size_t>(__builtin_ctzll(cm));
                    cm &= (cm - 1ULL);
                    if (m == r) {
                        score += static_cast<int64_t>(self_w) * 1024LL + static_cast<int64_t>(self_w - 1u);
                    } else {
                        const auto meta_m = get_subtree_meta(sorted_ids[m]);
                        const uint32_t wm = std::max<uint32_t>(1u, meta_m.weight);
                        if (wm == 1u ||
                            (pass_length_gate(meta_m.min_len, len_r, profile_.coverage, profile_.cov_mode) &&
                             pass_length_gate(meta_m.max_len, len_r, profile_.coverage, profile_.cov_mode))) {
                            score += static_cast<int64_t>(wm) * 1024LL;
                        } else {
                            score += 1024LL;
                        }
                    }
                }
            }
            if (score > best_score) {
                best_score = score;
                best_r = r;
            }
        }
        rep_mask |= (1ULL << best_r);
        const uint64_t cov_now = valid_cover_mask(best_r) & uncovered;
        uint64_t m_bits = cov_now;
        while (m_bits != 0) {
            const size_t m = static_cast<size_t>(__builtin_ctzll(m_bits));
            m_bits &= (m_bits - 1ULL);
            assigned_slot[m] = best_r;
        }
        uncovered &= ~cov_now;
        ++st.output_clusters;
    }

    // Mass-Preserving Best-Identity (`(safe, rep_weight, id_q15)`) Re-Homing when >=2 reps were selected:
    // Guarantees monotonic non-decrease of intra-cluster pairs `sum C(|C_r|, 2)` while maximizing `id_q15`!
    if (st.output_clusters >= 2) {
        uint64_t rep_w[64] = {};
        for (size_t m = 0; m < count; ++m) {
            const uint32_t wm = (subtree_meta_ != nullptr)
                                    ? std::max<uint32_t>(1u, get_subtree_meta(sorted_ids[m]).weight)
                                    : 1u;
            rep_w[assigned_slot[m]] += wm;
        }
        for (size_t m = 0; m < count; ++m) {
            if ((rep_mask & (1ULL << m)) != 0) continue;
            uint64_t cand_reps = adj[m] & rep_mask;
            if ((cand_reps & (cand_reps - 1ULL)) == 0) continue;

            const size_t cur_r = assigned_slot[m];
            const uint32_t wm = (subtree_meta_ != nullptr)
                                    ? std::max<uint32_t>(1u, get_subtree_meta(sorted_ids[m]).weight)
                                    : 1u;
            size_t best_r = cur_r;
            int best_safe = -1;
            uint64_t best_rw = 0;
            uint16_t best_q = 0;
            const uint32_t len_m = static_cast<uint32_t>(views[m].size());
            while (cand_reps != 0) {
                const size_t r = static_cast<size_t>(__builtin_ctzll(cand_reps));
                cand_reps &= (cand_reps - 1ULL);
                const uint32_t len_r = static_cast<uint32_t>(views[r].size());
                if (!pass_length_gate(len_m, len_r, profile_.coverage, profile_.cov_mode)) continue;
                int safe = 1;
                if (subtree_meta_ != nullptr) {
                    const auto mm = get_subtree_meta(sorted_ids[m]);
                    if (mm.weight > 1u &&
                        (!pass_length_gate(mm.min_len, len_r, profile_.coverage, profile_.cov_mode) ||
                         !pass_length_gate(mm.max_len, len_r, profile_.coverage, profile_.cov_mode))) {
                        safe = 0;
                    }
                }
                // Effective cluster weight if `m` belongs to `r` (so `r == cur_r` vs `r != cur_r` is exact!)
                const uint64_t eff_rw = (r == cur_r) ? rep_w[r] : (rep_w[r] + wm);
                const uint16_t q = id_mat[m][r];
                if (safe > best_safe ||
                    (safe == best_safe && eff_rw > best_rw) ||
                    (safe == best_safe && eff_rw == best_rw && q > best_q)) {
                    best_safe = safe;
                    best_rw = eff_rw;
                    best_q = q;
                    best_r = r;
                }
            }
            if (best_r != cur_r) {
                rep_w[cur_r] -= wm;
                rep_w[best_r] += wm;
                assigned_slot[m] = best_r;
            }
        }
    }

    for (size_t i = 0; i < count; ++i) {
        out_assignments.emplace_back(sorted_ids[i], sorted_ids[assigned_slot[i]]);
    }
}

template <typename IdT>
void LocalGreedyClustererT<IdT>::prepare_micro_set_cover(
    const IdT* sorted_ids,
    const std::string_view* views,
    size_t count,
    uint32_t ids_off,
    uint16_t local_idx,
    GreedyClusterWorkspaceT<IdT>& ws,
    MicroBasinSetCoverState& state,
    std::vector<AlignPairTaskT<IdT>>& out_tasks,
    std::vector<MicroBasinPendingRef>& out_refs,
    uint64_t& inline_dp_calls,
    const VerifiedEdgeT<IdT>* seed_edges,
    size_t num_seed_edges,
    const NegativePairCache* neg_cache) const {
    state.ids_off = ids_off;
    state.count = static_cast<uint16_t>(count);
    std::memset(state.adj, 0, sizeof(state.adj));
    std::memset(state.id_mat, 0, sizeof(state.id_mat));
    for (size_t i = 0; i < count; ++i) {
        state.adj[i] = static_cast<uint16_t>(1u << i);
        state.id_mat[i][i] = 32767u;
    }

    ws.sig_lo.resize(count);
    ws.sig_hi.resize(count);
    for (size_t i = 0; i < count; ++i) {
        compute_sig128(views[i], profile_.alphabet_lut, ws.sig_lo[i], ws.sig_hi[i]);
    }

    if (seed_edges != nullptr && num_seed_edges > 0) {
        auto find_slot = [&](IdT id) noexcept -> size_t {
            for (size_t s = 0; s < count; ++s) {
                if (sorted_ids[s] == id) return s;
            }
            return count;
        };
        for (size_t k = 0; k < num_seed_edges; ++k) {
            const size_t su = find_slot(seed_edges[k].u);
            const size_t sv = find_slot(seed_edges[k].v);
            if (su < count && sv < count && su != sv) {
                const uint32_t lu = static_cast<uint32_t>(views[su].size());
                const uint32_t lv = static_cast<uint32_t>(views[sv].size());
                if (pass_length_gate(lu, lv, profile_.coverage, profile_.cov_mode) ||
                    pass_length_gate(lv, lu, profile_.coverage, profile_.cov_mode)) {
                    state.adj[su] |= static_cast<uint16_t>(1u << sv);
                    state.adj[sv] |= static_cast<uint16_t>(1u << su);
                    const uint16_t q = std::max<uint16_t>(1u, seed_edges[k].id_q15);
                    if (q > state.id_mat[su][sv]) {
                        state.id_mat[su][sv] = q;
                        state.id_mat[sv][su] = q;
                    }
                }
            }
        }
    }

    const float min_sig_ratio =
        (profile_.similarity >= 0.85f) ? 0.25f : ((profile_.similarity < 0.48f) ? 0.06f : 0.10f);
    const bool use_neg_cache = (neg_cache != nullptr && profile_.cov_mode == CoverageMode::Bidirectional);
    ws.arena.reset();

    for (size_t i = 0; i < count; ++i) {
        const std::string_view seq_i = views[i];
        const uint32_t len_i = static_cast<uint32_t>(seq_i.size());
        const int bits_i = __builtin_popcountll(ws.sig_lo[i]) + __builtin_popcountll(ws.sig_hi[i]);

        for (size_t j = i + 1; j < count; ++j) {
            if ((state.adj[i] & static_cast<uint16_t>(1u << j)) != 0) continue;

            const std::string_view seq_j = views[j];
            const uint32_t len_j = static_cast<uint32_t>(seq_j.size());
            if (!pass_length_gate(len_j, len_i, profile_.coverage, profile_.cov_mode)) {
                if (profile_.cov_mode == CoverageMode::Bidirectional) break;
                continue;
            }
            const int bits_j = __builtin_popcountll(ws.sig_lo[j]) + __builtin_popcountll(ws.sig_hi[j]);
            const int min_bits = std::min(bits_i, bits_j);
            if (min_bits >= 8) {
                const int inter = __builtin_popcountll(ws.sig_lo[i] & ws.sig_lo[j]) +
                                  __builtin_popcountll(ws.sig_hi[i] & ws.sig_hi[j]);
                if (static_cast<float>(inter) < min_sig_ratio * static_cast<float>(min_bits)) {
                    continue;
                }
            }

            const size_t cp = ws.arena.checkpoint();
            const int32_t diag = align::estimate_best_diagonal(seq_j, seq_i, ws.arena, profile_.alphabet_lut);
            ws.arena.rewind(cp);
            if (use_neg_cache && neg_cache->contains(sorted_ids[j], sorted_ids[i], diag)) {
                continue;
            }
            const auto de = align::evaluate_anchor_diagonal(seq_j, seq_i, diag, profile_);
            if (de.decision == align::DiagDecision::AcceptUngapped) {
                const uint16_t id_q15 = pack_identity_q15(de.ungapped_identity);
                state.adj[i] |= static_cast<uint16_t>(1u << j);
                state.adj[j] |= static_cast<uint16_t>(1u << i);
                state.id_mat[i][j] = id_q15;
                state.id_mat[j][i] = id_q15;
            } else if (de.decision == align::DiagDecision::NeedBandedDp) {
                if (!profile_.fast_mode && diag >= -32767 && diag <= 32767) {
                    out_tasks.push_back(AlignPairTaskT<IdT>{
                        sorted_ids[j], sorted_ids[i], static_cast<int16_t>(diag), profile_.band_width});
                    out_refs.push_back(MicroBasinPendingRef{
                        local_idx, static_cast<uint8_t>(i), static_cast<uint8_t>(j)});
                } else {
                    const size_t cp2 = ws.arena.checkpoint();
                    const auto sw = eval_gapped_or_fast(
                        seq_j, seq_i, diag, profile_, ws.arena, inline_dp_calls);
                    ws.arena.rewind(cp2);
                    if (sw.passed) {
                        const uint16_t id_q15 = pack_identity_q15(sw.identity);
                        state.adj[i] |= static_cast<uint16_t>(1u << j);
                        state.adj[j] |= static_cast<uint16_t>(1u << i);
                        state.id_mat[i][j] = id_q15;
                        state.id_mat[j][i] = id_q15;
                    }
                }
            }
        }
    }
}

template <typename IdT>
GreedyClusterStats LocalGreedyClustererT<IdT>::finalize_micro_set_cover(
    const IdT* sorted_ids,
    const std::string_view* views,
    const MicroBasinSetCoverState& state,
    std::vector<std::pair<IdT, IdT>>& out_assignments) const {
    const size_t count = state.count;
    GreedyClusterStats st{};
    st.groups_clustered = 1;
    st.sequences_clustered = count;

    auto valid_cover_mask = [&](size_t r) noexcept -> uint64_t {
        const uint64_t adj_r = state.adj[r];
        if (profile_.cov_mode == CoverageMode::Bidirectional) return adj_r;
        uint64_t mask = (1ULL << r);
        uint64_t nb = adj_r & ~(1ULL << r);
        const uint32_t len_r = static_cast<uint32_t>(views[r].size());
        while (nb != 0) {
            const size_t m = static_cast<size_t>(__builtin_ctzll(nb));
            nb &= (nb - 1ULL);
            if (pass_length_gate(static_cast<uint32_t>(views[m].size()), len_r, profile_.coverage, profile_.cov_mode)) {
                mask |= (1ULL << m);
            }
        }
        return mask;
    };

    uint64_t uncovered = (1ULL << count) - 1ULL;
    uint64_t rep_mask = 0;
    size_t assigned_slot[16] = {};

    while (uncovered != 0) {
        size_t best_r = 0;
        int64_t best_score = -1;
        uint64_t rem = uncovered;
        while (rem != 0) {
            const size_t r = static_cast<size_t>(__builtin_ctzll(rem));
            rem &= (rem - 1ULL);
            const uint64_t cov_mask = valid_cover_mask(r) & uncovered;
            int64_t score = 0;
            if (subtree_meta_ == nullptr) {
                score = static_cast<int64_t>(__builtin_popcountll(cov_mask));
            } else {
                const uint32_t len_r = static_cast<uint32_t>(views[r].size());
                const uint32_t self_w = std::max<uint32_t>(1u, get_subtree_meta(sorted_ids[r]).weight);
                uint64_t cm = cov_mask;
                while (cm != 0) {
                    const size_t m = static_cast<size_t>(__builtin_ctzll(cm));
                    cm &= (cm - 1ULL);
                    if (m == r) {
                        score += static_cast<int64_t>(self_w) * 1024LL + static_cast<int64_t>(self_w - 1u);
                    } else {
                        const auto meta_m = get_subtree_meta(sorted_ids[m]);
                        const uint32_t wm = std::max<uint32_t>(1u, meta_m.weight);
                        if (wm == 1u ||
                            (pass_length_gate(meta_m.min_len, len_r, profile_.coverage, profile_.cov_mode) &&
                             pass_length_gate(meta_m.max_len, len_r, profile_.coverage, profile_.cov_mode))) {
                            score += static_cast<int64_t>(wm) * 1024LL;
                        } else {
                            score += 1024LL;
                        }
                    }
                }
            }
            if (score > best_score) {
                best_score = score;
                best_r = r;
            }
        }
        rep_mask |= (1ULL << best_r);
        const uint64_t cov_now = valid_cover_mask(best_r) & uncovered;
        uint64_t m_bits = cov_now;
        while (m_bits != 0) {
            const size_t m = static_cast<size_t>(__builtin_ctzll(m_bits));
            m_bits &= (m_bits - 1ULL);
            assigned_slot[m] = best_r;
        }
        uncovered &= ~cov_now;
        ++st.output_clusters;
    }

    if (st.output_clusters >= 2) {
        uint64_t rep_w[16] = {};
        for (size_t m = 0; m < count; ++m) {
            const uint32_t wm = (subtree_meta_ != nullptr)
                                    ? std::max<uint32_t>(1u, get_subtree_meta(sorted_ids[m]).weight)
                                    : 1u;
            rep_w[assigned_slot[m]] += wm;
        }
        for (size_t m = 0; m < count; ++m) {
            if ((rep_mask & (1ULL << m)) != 0) continue;
            uint64_t cand_reps = static_cast<uint64_t>(state.adj[m]) & rep_mask;
            if ((cand_reps & (cand_reps - 1ULL)) == 0) continue;

            const size_t cur_r = assigned_slot[m];
            const uint32_t wm = (subtree_meta_ != nullptr)
                                    ? std::max<uint32_t>(1u, get_subtree_meta(sorted_ids[m]).weight)
                                    : 1u;
            size_t best_r = cur_r;
            int best_safe = -1;
            uint64_t best_rw = 0;
            uint16_t best_q = 0;
            const uint32_t len_m = static_cast<uint32_t>(views[m].size());
            while (cand_reps != 0) {
                const size_t r = static_cast<size_t>(__builtin_ctzll(cand_reps));
                cand_reps &= (cand_reps - 1ULL);
                const uint32_t len_r = static_cast<uint32_t>(views[r].size());
                if (!pass_length_gate(len_m, len_r, profile_.coverage, profile_.cov_mode)) continue;
                int safe = 1;
                if (subtree_meta_ != nullptr) {
                    const auto mm = get_subtree_meta(sorted_ids[m]);
                    if (mm.weight > 1u &&
                        (!pass_length_gate(mm.min_len, len_r, profile_.coverage, profile_.cov_mode) ||
                         !pass_length_gate(mm.max_len, len_r, profile_.coverage, profile_.cov_mode))) {
                        safe = 0;
                    }
                }
                const uint64_t eff_rw = (r == cur_r) ? rep_w[r] : (rep_w[r] + wm);
                const uint16_t q = state.id_mat[m][r];
                if (safe > best_safe ||
                    (safe == best_safe && eff_rw > best_rw) ||
                    (safe == best_safe && eff_rw == best_rw && q > best_q)) {
                    best_safe = safe;
                    best_rw = eff_rw;
                    best_q = q;
                    best_r = r;
                }
            }
            if (best_r != cur_r) {
                rep_w[cur_r] -= wm;
                rep_w[best_r] += wm;
                assigned_slot[m] = best_r;
            }
        }
    }

    for (size_t i = 0; i < count; ++i) {
        out_assignments.emplace_back(sorted_ids[i], sorted_ids[assigned_slot[i]]);
    }
    return st;
}

template <typename IdT>
void LocalGreedyClustererT<IdT>::reorder_by_centrality(
    IdT* ids,
    std::string_view* views,
    size_t count,
    int nthreads,
    GreedyClusterWorkspaceT<IdT>& ws) const {
    if (count <= 2) {
        ws.basin_len_deg.assign(count, 1ULL);
        return;
    }

    std::vector<uint64_t> prefix_w(count + 1, 0);
    for (size_t i = 0; i < count; ++i) {
        const uint32_t wi = (subtree_meta_ != nullptr)
                                ? std::max<uint32_t>(1u, get_subtree_meta(ids[i]).weight)
                                : 1u;
        prefix_w[i + 1] = prefix_w[i] + wi;
    }
    const uint64_t total_w = std::max<uint64_t>(1ULL, prefix_w[count]);
    std::vector<uint64_t> len_deg(count, total_w);
    if (profile_.cov_mode == CoverageMode::Bidirectional) {
        size_t left = 0;
        size_t right = 0;
        for (size_t i = 0; i < count; ++i) {
            const uint32_t li = static_cast<uint32_t>(views[i].size());
            while (left < i && !pass_length_gate(li, static_cast<uint32_t>(views[left].size()),
                                                 profile_.coverage, CoverageMode::Bidirectional)) {
                ++left;
            }
            if (right <= i) right = i + 1;
            while (right < count && pass_length_gate(li, static_cast<uint32_t>(views[right].size()),
                                                     profile_.coverage, CoverageMode::Bidirectional)) {
                ++right;
            }
            len_deg[i] = prefix_w[right] - prefix_w[left];
        }
    }

    constexpr size_t kFreqTab = 65536;
    ws.centrality_freq.assign(kFreqTab, 0);

    const bool use_spaced5 = (profile_.similarity < 0.48f);
    const bool use_spaced6 = !use_spaced5 && (profile_.alphabet_size <= 16);
    const uint8_t index_span = use_spaced5 ? 7 : (use_spaced6 ? 8 : 5);
    const uint8_t bits_per_aa = (use_spaced5 || use_spaced6) ? 4 : 5;
    const uint64_t win_mask = (1ULL << (index_span * bits_per_aa)) - 1ULL;
    const uint8_t* lut = profile_.alphabet_lut;

    auto extract_key = [&](uint64_t w) noexcept -> uint32_t {
        if (use_spaced5) {
            return static_cast<uint32_t>(
                (w & 0xFFu) | (((w >> 12) & 0xFu) << 8) | (((w >> 20) & 0xFFu) << 12));
        }
        if (!use_spaced6) return static_cast<uint32_t>(w);
        return static_cast<uint32_t>(
            (w & 0xFFFu) | (((w >> 16) & 0xFu) << 12) | (((w >> 24) & 0xFFu) << 16));
    };

    if (nthreads > 1 && count >= 1024) {
        #pragma omp parallel for schedule(static) num_threads(nthreads)
        for (size_t i = 0; i < count; ++i) {
            const std::string_view seq = views[i];
            if (seq.size() < index_span) continue;
            const uint32_t mult = (subtree_meta_ != nullptr)
                                      ? std::min<uint32_t>(32u, std::max<uint32_t>(1u, get_subtree_meta(ids[i]).weight))
                                      : 1u;
            const size_t step = std::max<size_t>(1, (seq.size() - index_span + 1) / 64);
            size_t next_emit = 0;
            uint64_t raw_win = 0;
            uint32_t run = 0;
            for (size_t p = 0; p < seq.size(); ++p) {
                const uint8_t c = lut[static_cast<unsigned char>(seq[p])];
                if (c == kInvalidResidue) { run = 0; raw_win = 0; continue; }
                raw_win = ((raw_win << bits_per_aa) | c) & win_mask;
                if (++run >= index_span) {
                    const size_t sp = p + 1 - index_span;
                    if (sp >= next_emit) {
                        next_emit = sp + step;
                        const uint32_t h16 = static_cast<uint32_t>(
                            (static_cast<uint64_t>(extract_key(raw_win)) * 11400714819323198485ULL) >> 48);
                        __atomic_fetch_add(&ws.centrality_freq[h16], mult, __ATOMIC_RELAXED);
                    }
                }
            }
        }
    } else {
        for (size_t i = 0; i < count; ++i) {
            const std::string_view seq = views[i];
            if (seq.size() < index_span) continue;
            const uint32_t mult = (subtree_meta_ != nullptr)
                                      ? std::min<uint32_t>(32u, std::max<uint32_t>(1u, get_subtree_meta(ids[i]).weight))
                                      : 1u;
            const size_t step = std::max<size_t>(1, (seq.size() - index_span + 1) / 64);
            size_t next_emit = 0;
            uint64_t raw_win = 0;
            uint32_t run = 0;
            for (size_t p = 0; p < seq.size(); ++p) {
                const uint8_t c = lut[static_cast<unsigned char>(seq[p])];
                if (c == kInvalidResidue) { run = 0; raw_win = 0; continue; }
                raw_win = ((raw_win << bits_per_aa) | c) & win_mask;
                if (++run >= index_span) {
                    const size_t sp = p + 1 - index_span;
                    if (sp >= next_emit) {
                        next_emit = sp + step;
                        const uint32_t h16 = static_cast<uint32_t>(
                            (static_cast<uint64_t>(extract_key(raw_win)) * 11400714819323198485ULL) >> 48);
                        ws.centrality_freq[h16] += mult;
                    }
                }
            }
        }
    }

    struct CentralityItem {
        uint64_t desc_score_key;
        uint32_t orig_idx;
        uint32_t pad;
    };
    std::vector<CentralityItem> ranked(count);
    uint64_t max_len_deg = 1ULL;
    for (uint64_t ld : len_deg) {
        if (ld > max_len_deg) max_len_deg = ld;
    }
    const double inv_cnt = 1.0 / static_cast<double>(total_w);
    const double inv_max_ld = 1.0 / static_cast<double>(max_len_deg);

    auto compute_item = [&](size_t i) noexcept -> CentralityItem {
        const std::string_view seq = views[i];
        const uint32_t self_mult = (subtree_meta_ != nullptr)
                                       ? std::min<uint32_t>(32u, std::max<uint32_t>(1u, get_subtree_meta(ids[i]).weight))
                                       : 1u;
        uint64_t sum_f = 0;
        uint32_t cnt_f = 0;
        if (seq.size() >= index_span) {
            const size_t step = std::max<size_t>(1, (seq.size() - index_span + 1) / 64);
            size_t next_emit = 0;
            uint64_t raw_win = 0;
            uint32_t run = 0;
            for (size_t p = 0; p < seq.size(); ++p) {
                const uint8_t c = lut[static_cast<unsigned char>(seq[p])];
                if (c == kInvalidResidue) { run = 0; raw_win = 0; continue; }
                raw_win = ((raw_win << bits_per_aa) | c) & win_mask;
                if (++run >= index_span) {
                    const size_t sp = p + 1 - index_span;
                    if (sp >= next_emit) {
                        next_emit = sp + step;
                        const uint32_t h16 = static_cast<uint32_t>(
                            (static_cast<uint64_t>(extract_key(raw_win)) * 11400714819323198485ULL) >> 48);
                        const uint32_t fv = ws.centrality_freq[h16];
                        if (fv > self_mult) sum_f += (fv - self_mult);
                        ++cnt_f;
                    }
                }
            }
        }
        const double avg_f = (cnt_f > 0) ? (static_cast<double>(sum_f) / static_cast<double>(cnt_f)) : 0.0;
        const double deg_ratio = static_cast<double>(len_deg[i]) * inv_cnt;
        const double deg_rel = static_cast<double>(len_deg[i]) * inv_max_ld;
        const double deg_weight = deg_ratio * deg_rel * deg_rel;
        const uint32_t full_w = (subtree_meta_ != nullptr)
                                    ? std::max<uint32_t>(1u, get_subtree_meta(ids[i]).weight)
                                    : 1u;
        const double hub_boost = (full_w > 1u) ? (1.0 + 0.08 * std::log2(static_cast<double>(full_w))) : 1.0;
        const uint32_t qscore = static_cast<uint32_t>(
            std::min<double>(4294967294.0, (avg_f * deg_weight * 1024.0 + deg_weight * 64.0) * hub_boost));
        const uint64_t key = (static_cast<uint64_t>(UINT32_MAX - qscore) << 32) | static_cast<uint32_t>(i);
        return CentralityItem{key, static_cast<uint32_t>(i), 0};
    };

    if (nthreads > 1 && count >= 1024) {
        #pragma omp parallel for schedule(static) num_threads(nthreads)
        for (size_t i = 0; i < count; ++i) ranked[i] = compute_item(i);
        ips2ra::parallel::sort(
            ranked.begin(), ranked.end(),
            [](const CentralityItem& it) noexcept { return it.desc_score_key; }, nthreads);
    } else {
        for (size_t i = 0; i < count; ++i) ranked[i] = compute_item(i);
        std::sort(ranked.begin(), ranked.end(), [](const CentralityItem& a, const CentralityItem& b) {
            return a.desc_score_key < b.desc_score_key;
        });
    }

    std::vector<IdT> new_ids(count);
    std::vector<std::string_view> new_views(count);
    ws.basin_len_deg.resize(count);
    for (size_t i = 0; i < count; ++i) {
        const uint32_t src = ranked[i].orig_idx;
        new_ids[i] = ids[src];
        new_views[i] = views[src];
        ws.basin_len_deg[i] = len_deg[src];
    }
    std::copy(new_ids.begin(), new_ids.end(), ids);
    std::copy(new_views.begin(), new_views.end(), views);
}

template <typename IdT>
void LocalGreedyClustererT<IdT>::prepare_basin_graph(
    const IdT* member_ids,
    size_t count,
    const VerifiedEdgeT<IdT>* seed_edges,
    size_t num_seed_edges,
    uint32_t basin_wave_idx,
    size_t threads,
    const NegativePairCache* neg_cache,
    GreedyClusterWorkspaceT<IdT>& ws,
    BasinGraphStateT<IdT>& state,
    std::vector<AlignPairTaskT<IdT>>& out_tasks,
    std::vector<BasinGraphPendingRef>& out_refs,
    BasinScanTeam* scan_team) const {
    state.resolved_fast = false;
    state.needs_residual_pass = false;
    state.slot_edges.clear();
    state.fast_assignments.clear();
    state.local_dp_calls = 0;

    if (count == 0) {
        state.resolved_fast = true;
        return;
    }
    if (count == 1) {
        state.fast_assignments.emplace_back(member_ids[0], member_ids[0]);
        state.resolved_fast = true;
        return;
    }
    if (try_resolve_star_from_seed_edges(
            member_ids, count, seed_edges, num_seed_edges, state.fast_assignments)) {
        state.resolved_fast = true;
        return;
    }

    const int nthreads = static_cast<int>(std::max<size_t>(1, threads));

    // 1. Sort strictly by descending sequence length (tie-broken by ascending SeqId, 64-bit clean)
    sort_ids_desc_length(*provider_, member_ids, count, state.ids, nthreads, 1024);

    // 2. Decode basin sequences into `state.arena` and order slots by consensus k-mer centrality!
    state.arena.reset();
    size_t total_chars = 0;
    for (size_t i = 0; i < count; ++i) total_chars += provider_->length(state.ids[i]);
    state.arena.ensure_capacity(
        total_chars + count * (sizeof(char*) + sizeof(std::string_view)) + 4096);
    state.views = state.arena.template allocate<std::string_view>(count);
    provider_->fetch_into_arena(
        state.ids.data(), count, state.arena, state.views, ws.aastore_id_scratch,
        /*input_sorted=*/false, (nthreads > 1 && count >= 1024) ? static_cast<size_t>(nthreads) : size_t{1});

    prepare_basin_graph_from_predecoded_state(
        count, seed_edges, num_seed_edges, basin_wave_idx, threads, neg_cache, ws, state, out_tasks, out_refs,
        scan_team);
}

template <typename IdT>
void LocalGreedyClustererT<IdT>::prepare_predecoded_basin_graph(
    const IdT* sorted_ids,
    const std::string_view* views,
    size_t count,
    const VerifiedEdgeT<IdT>* seed_edges,
    size_t num_seed_edges,
    uint32_t basin_wave_idx,
    size_t threads,
    const NegativePairCache* neg_cache,
    GreedyClusterWorkspaceT<IdT>& ws,
    BasinGraphStateT<IdT>& state,
    std::vector<AlignPairTaskT<IdT>>& out_tasks,
    std::vector<BasinGraphPendingRef>& out_refs) const {
    state.resolved_fast = false;
    state.needs_residual_pass = false;
    state.slot_edges.clear();
    state.fast_assignments.clear();
    state.local_dp_calls = 0;

    if (count == 0) {
        state.resolved_fast = true;
        return;
    }
    if (count == 1) {
        state.fast_assignments.emplace_back(sorted_ids[0], sorted_ids[0]);
        state.resolved_fast = true;
        return;
    }
    if (try_resolve_star_from_predecoded(
            sorted_ids, views, count, seed_edges, num_seed_edges, state.fast_assignments)) {
        state.resolved_fast = true;
        return;
    }

    state.ids.assign(sorted_ids, sorted_ids + count);
    state.arena.reset();
    size_t total_chars = 0;
    for (size_t i = 0; i < count; ++i) total_chars += views[i].size() + 1u;
    state.arena.ensure_capacity(total_chars + count * sizeof(std::string_view) + 16384u);
    state.views = state.arena.template allocate<std::string_view>(count);
    char* char_cur = state.arena.template allocate<char>(total_chars + 64u);
    for (size_t i = 0; i < count; ++i) {
        const size_t sl = views[i].size();
        if (sl > 0) std::memcpy(char_cur, views[i].data(), sl);
        char_cur[sl] = '\0';
        state.views[i] = std::string_view(char_cur, sl);
        char_cur += sl + 1u;
    }

    prepare_basin_graph_from_predecoded_state(
        count, seed_edges, num_seed_edges, basin_wave_idx, threads, neg_cache, ws, state, out_tasks, out_refs);
}

template <typename IdT>
void LocalGreedyClustererT<IdT>::prepare_basin_graph_from_predecoded_state(
    size_t count,
    const VerifiedEdgeT<IdT>* seed_edges,
    size_t num_seed_edges,
    uint32_t basin_wave_idx,
    size_t threads,
    const NegativePairCache* neg_cache,
    GreedyClusterWorkspaceT<IdT>& ws,
    BasinGraphStateT<IdT>& state,
    std::vector<AlignPairTaskT<IdT>>& out_tasks,
    std::vector<BasinGraphPendingRef>& out_refs,
    BasinScanTeam* scan_team) const {
    const int nthreads = static_cast<int>(std::max<size_t>(1, threads));
    size_t total_chars = 0;
    for (size_t i = 0; i < count; ++i) total_chars += state.views[i].size();

    reorder_by_centrality(state.ids.data(), state.views, count, nthreads, ws);

    // 3. Map `seed_edges` into centrality-ordered slots `0..count-1` and build O(1) `seen_pairs`
    CompactIdMap<IdT> id_map;
    id_map.build(state.ids.data(), count);
    if (seed_edges != nullptr && num_seed_edges > 0) {
        state.slot_edges.reserve(num_seed_edges);
        for (size_t k = 0; k < num_seed_edges; ++k) {
            const uint32_t su = id_map.find(seed_edges[k].u);
            const uint32_t sv = id_map.find(seed_edges[k].v);
            if (su != UINT32_MAX && sv != UINT32_MAX && su != sv) {
                const uint32_t lu = static_cast<uint32_t>(state.views[su].size());
                const uint32_t lv = static_cast<uint32_t>(state.views[sv].size());
                if (pass_length_gate(lu, lv, profile_.coverage, profile_.cov_mode) ||
                    pass_length_gate(lv, lu, profile_.coverage, profile_.cov_mode)) {
                    state.slot_edges.push_back(VerifiedEdge{
                        su, sv, std::max<uint16_t>(1u, seed_edges[k].id_q15), 0});
                }
            }
        }
        canonicalize_and_dedup_edges(state.slot_edges, nthreads);
    }

    FlatPairSet seen_pairs;
    seen_pairs.build(state.slot_edges, count * 2);

    // 4 & 5. Select Canopy-Diverse Centrality Hubs `hub_slots` (`canopy_sim = min(0.97, s + 0.04)`)
    //        and build the 3-tier inverted k-mer index WITHOUT 128-copy sibling k-NN shadowing!
    const bool use_spaced5 = (profile_.similarity < 0.48f);
    const bool use_spaced6 = !use_spaced5 && (profile_.alphabet_size <= 16);
    const uint8_t index_span = use_spaced5 ? 7 : (use_spaced6 ? 8 : 5);
    const uint8_t bits_per_aa = (use_spaced5 || use_spaced6) ? 4 : 5;
    const uint64_t win_mask = (1ULL << (index_span * bits_per_aa)) - 1ULL;
    const int32_t colinear_tol = std::max<int32_t>(16, profile_.band_width);
    const uint8_t* lut = profile_.alphabet_lut;

    auto extract_index_key = [&](uint64_t w) noexcept -> uint32_t {
        if (use_spaced5) {
            return static_cast<uint32_t>(
                (w & 0xFFu) | (((w >> 12) & 0xFu) << 8) | (((w >> 20) & 0xFFu) << 12));
        }
        if (!use_spaced6) return static_cast<uint32_t>(w);
        return static_cast<uint32_t>(
            (w & 0xFFFu) | (((w >> 16) & 0xFu) << 12) | (((w >> 24) & 0xFFu) << 16));
    };
    auto pass_window_complexity = [&](uint64_t w) noexcept -> bool {
        if (use_spaced5) {
            uint32_t m = 0;
            for (int s = 0; s < 7; ++s) m |= (1u << ((w >> (s * 4)) & 0xFu));
            return __builtin_popcount(m) >= 3;
        }
        if (!use_spaced6) return true;
        uint32_t m = 0;
        for (int s = 0; s < 8; ++s) m |= (1u << ((w >> (s * 4)) & 0xFu));
        return __builtin_popcount(m) >= 4;
    };
    auto kmer_sample_bits = [](uint32_t win) noexcept -> uint32_t {
        return static_cast<uint32_t>((static_cast<uint64_t>(win) * 0x9E3779B97F4A7C15ULL) >> 62);
    };

    // Smooth giant-basin (`count >= 16,384`) Canopy relaxation ramp `giant_t in [0, 1]`:
    // Keeps `count <= 4,096` (and up to `12,288`) 100% bit-identical to preserve small/medium basin recall,
    // while smoothly relaxing canopy proxy radius, length subsumption, and hub caps across `16k -> 131k+`!
    const float giant_t =
        (count <= 12288)
            ? 0.0f
            : static_cast<float>(std::clamp(
                  (std::log2(static_cast<double>(count)) - std::log2(12288.0)) /
                      (std::log2(131072.0) - std::log2(12288.0)),
                  0.0, 1.0));
    const size_t max_hubs_cap = static_cast<size_t>(std::llround(1024.0 - 512.0 * static_cast<double>(giant_t)));
    const size_t max_hubs = std::min<size_t>(count, max_hubs_cap);
    size_t avg_len = std::max<size_t>(64, total_chars / std::max<size_t>(1, count));
    const size_t init_target = std::min<size_t>(
        1ULL << 22, std::max<size_t>(4096, std::min<size_t>(count, 256) * avg_len * 2));
    size_t tab_cap = 4096;
    while (tab_cap < init_target) tab_cap <<= 1;
    size_t tab_mask = tab_cap - 1;

    if (ws.index_table.size() < tab_cap) {
        ws.index_table.assign(tab_cap, GreedyClusterWorkspace::HashBucket{});
    } else {
        for (uint32_t sl : ws.dirty_slots) ws.index_table[sl] = GreedyClusterWorkspace::HashBucket{};
    }
    ws.dirty_slots.clear();
    ws.posting_nodes.clear();
    ws.rep_tier.assign(std::max<size_t>(1, max_hubs), 0);

    auto rehash_double = [&]() {
        std::vector<GreedyClusterWorkspace::HashBucket> saved;
        saved.reserve(ws.dirty_slots.size());
        for (uint32_t slot : ws.dirty_slots) {
            saved.push_back(ws.index_table[slot]);
            ws.index_table[slot] = GreedyClusterWorkspace::HashBucket{};
        }
        ws.dirty_slots.clear();
        tab_cap <<= 1;
        tab_mask = tab_cap - 1;
        if (ws.index_table.size() < tab_cap) {
            ws.index_table.resize(tab_cap, GreedyClusterWorkspace::HashBucket{});
        }
        for (const auto& entry : saved) {
            size_t rh = ((static_cast<uint64_t>(entry.kmer_key) * 11400714819323198485ULL) >> 32) & tab_mask;
            while (ws.index_table[rh].kmer_key != UINT32_MAX) rh = (rh + 1) & tab_mask;
            ws.index_table[rh] = entry;
            ws.dirty_slots.push_back(static_cast<uint32_t>(rh));
        }
    };

    const auto hub_stride = [](size_t len) -> uint16_t { return (len > 4096) ? 4u : ((len > 1024) ? 2u : 1u); };
    auto insert_hub_into_index = [&](uint32_t h_idx, uint32_t hs, uint8_t tier) {
        const uint8_t eff_tier = enable_hub_tiers_ ? tier : 0;
        ws.rep_tier[h_idx] = eff_tier;
        const std::string_view seq = state.views[hs];
        const uint16_t rep_stride = hub_stride(seq.size());
        const uint32_t sample_mask = rep_stride - 1u;
        uint64_t raw_win = 0;
        uint32_t run = 0;
        for (size_t p = 0; p < seq.size(); ++p) {
            const uint8_t c = lut[static_cast<unsigned char>(seq[p])];
            if (c == kInvalidResidue) { run = 0; raw_win = 0; continue; }
            raw_win = ((raw_win << bits_per_aa) | c) & win_mask;
            if (++run >= index_span) {
                if (!pass_window_complexity(raw_win)) continue;
                const uint32_t win = extract_index_key(raw_win);
                if ((kmer_sample_bits(win) & sample_mask) != 0) continue;
                const size_t start_pos = p + 1 - index_span;

                size_t h = ((static_cast<uint64_t>(win) * 11400714819323198485ULL) >> 32) & tab_mask;
                while (ws.index_table[h].kmer_key != UINT32_MAX && ws.index_table[h].kmer_key != win) {
                    h = (h + 1) & tab_mask;
                }
                if (ws.index_table[h].kmer_key == UINT32_MAX) {
                    if ((ws.dirty_slots.size() + 1) * 2 >= tab_cap) {
                        rehash_double();
                        h = ((static_cast<uint64_t>(win) * 11400714819323198485ULL) >> 32) & tab_mask;
                        while (ws.index_table[h].kmer_key != UINT32_MAX) h = (h + 1) & tab_mask;
                    }
                    ws.index_table[h].kmer_key = win;
                    ws.dirty_slots.push_back(static_cast<uint32_t>(h));
                }
                auto& bkt = ws.index_table[h];
                uint32_t& head_ref = (eff_tier == 2) ? bkt.mega_head
                                                     : ((eff_tier == 1) ? bkt.hub_head : bkt.recent_head);
                if (head_ref != UINT32_MAX && ws.posting_nodes[head_ref].rep_idx == h_idx) continue;
                const uint32_t node_id = static_cast<uint32_t>(ws.posting_nodes.size());
                ws.posting_nodes.push_back(GreedyClusterWorkspace::PostingNode{
                    h_idx, static_cast<uint16_t>(std::min<size_t>(65534, start_pos)), rep_stride, head_ref});
                head_ref = node_id;
            }
        }
    };

    // Build light CSR over inherited `state.slot_edges` so nodes already strongly connected (`>= canopy_sim`)
    // to a chosen canopy hub are skipped in O(1) (`1 ns`) during canopy hub selection!
    // Keeps strict half-radius `canopy_sim` & `cov >= 0.97` for `count <= 4096` (`giant_t == 0`), while
    // smoothly relaxing proxy similarity & length tolerance across `count >= 16,384` giant superfamily basins!
    const float base_canopy_sim = (profile_.similarity >= 0.85f)
                                      ? std::min(0.97f, profile_.similarity + 0.04f)
                                      : std::min(0.97f, 1.0f - 0.45f * (1.0f - profile_.similarity));
    const float relax_canopy_sim = (profile_.similarity >= 0.85f)
                                       ? std::min(0.96f, profile_.similarity + 0.015f)
                                       : std::min(0.95f, 1.0f - 0.72f * (1.0f - profile_.similarity));
    const float canopy_sim = base_canopy_sim + (relax_canopy_sim - base_canopy_sim) * giant_t;
    const float canopy_bidir_cov = std::max(profile_.coverage, 0.97f - 0.07f * giant_t);
    const double canopy_deg_slack = 1.0 + 0.15 * static_cast<double>(giant_t);
    const uint16_t canopy_q15 = pack_identity_q15(canopy_sim);

    std::vector<uint32_t> seed_off(count + 1, 0);
    for (const auto& e : state.slot_edges) {
        ++seed_off[e.u + 1];
        ++seed_off[e.v + 1];
    }
    for (size_t i = 0; i < count; ++i) seed_off[i + 1] += seed_off[i];
    struct SeedNb { uint32_t v; uint16_t q; };
    std::vector<SeedNb> seed_nb(seed_off[count]);
    {
        std::vector<uint32_t> cur = seed_off;
        for (const auto& e : state.slot_edges) {
            seed_nb[cur[e.u]++] = SeedNb{e.v, e.id_q15};
            seed_nb[cur[e.v]++] = SeedNb{e.u, e.id_q15};
        }
    }

    std::vector<uint8_t> canopy_covered(count, 0);
    std::vector<uint32_t> hub_slots;
    hub_slots.reserve(std::min<size_t>(count, 256));

    auto canopy_len_subsumes = [&](uint32_t cand_slot, uint32_t hub_slot) noexcept -> bool {
        if (profile_.cov_mode != CoverageMode::Bidirectional) {
            return pass_length_gate(
                static_cast<uint32_t>(state.views[cand_slot].size()),
                static_cast<uint32_t>(state.views[hub_slot].size()),
                profile_.coverage, profile_.cov_mode);
        }
        if (cand_slot < ws.basin_len_deg.size() && hub_slot < ws.basin_len_deg.size()) {
            const uint64_t hub_allow = (giant_t > 0.0f)
                                           ? static_cast<uint64_t>(static_cast<double>(ws.basin_len_deg[hub_slot]) * canopy_deg_slack)
                                           : ws.basin_len_deg[hub_slot];
            if (ws.basin_len_deg[cand_slot] > hub_allow) {
                return false;
            }
        }
        return pass_length_gate(
            static_cast<uint32_t>(state.views[cand_slot].size()),
            static_cast<uint32_t>(state.views[hub_slot].size()),
            canopy_bidir_cov, CoverageMode::Bidirectional);
    };

    auto add_canopy_hub = [&](uint32_t hs) {
        const uint32_t h_idx = static_cast<uint32_t>(hub_slots.size());
        const uint8_t tier = (h_idx < 32u) ? 2 : ((h_idx < 256u) ? 1 : 0);
        hub_slots.push_back(hs);
        insert_hub_into_index(h_idx, hs, tier);
        canopy_covered[hs] = 1;
        for (uint32_t p = seed_off[hs]; p < seed_off[hs + 1]; ++p) {
            const uint32_t v = seed_nb[p].v;
            if (seed_nb[p].q >= canopy_q15 && canopy_len_subsumes(v, hs)) {
                canopy_covered[v] = 1;
            }
        }
    };

    if (ws.par_threads.empty()) ws.par_threads.resize(1);
    ws.par_threads[0].ensure_size(std::max<size_t>(1, max_hubs));
    ws.arena.reset();
    auto& ctw = ws.par_threads[0];
    const size_t canopy_scan_limit = (count <= 4096) ? count : 4096;
    const size_t tail_stride = (count > 4096) ? std::max<size_t>(1, (count - 4096) / 1024) : 1;
    const bool gate_cache = distributed_worker_ && max_hubs <= PackedHubLists::max_hubs;
    std::array<uint8_t, PackedHubLists::max_hubs> canopy_allowed;

    for (size_t i = 0; i < count && hub_slots.size() < max_hubs;) {
        if (canopy_covered[i]) {
            i += (i < canopy_scan_limit) ? 1 : tail_stride;
            continue;
        }
        if (hub_slots.empty()) {
            add_canopy_hub(static_cast<uint32_t>(i));
            ++i;
            continue;
        }

        const std::string_view seq_i = state.views[i];
        const uint32_t len_i = static_cast<uint32_t>(seq_i.size());
        bool covered_in_canopy = false;

        if (len_i >= index_span) {
            ctw.touched.clear();
            const uint16_t q_stride = (len_i > 4096) ? 4u : ((len_i > 2048) ? 2u : 1u);
            const uint32_t q_sample_mask = q_stride - 1u;
            uint64_t raw_win = 0;
            uint32_t run = 0;

            if (gate_cache) {
                for (size_t h = 0; h < hub_slots.size(); ++h) {
                    canopy_allowed[h] =
                        pass_length_gate(len_i, static_cast<uint32_t>(state.views[hub_slots[h]].size()),
                                         profile_.coverage, profile_.cov_mode);
                }
            }
            auto accum_canopy = [&](uint32_t head_idx, uint8_t expected_tier, int max_steps, int32_t q_pos) {
                uint32_t node_idx = head_idx;
                int steps = 0;
                while (node_idx != UINT32_MAX && steps < max_steps) {
                    const auto& nd = ws.posting_nodes[node_idx];
                    const uint32_t h_idx = nd.rep_idx;
                    if (ws.rep_tier[h_idx] == expected_tier) {
                        if (gate_cache
                                ? bool(canopy_allowed[h_idx])
                                : pass_length_gate(len_i, static_cast<uint32_t>(state.views[hub_slots[h_idx]].size()),
                                                   profile_.coverage, profile_.cov_mode)) {
                            const uint16_t eff_w = std::max<uint16_t>(nd.weight, q_stride);
                            const int32_t d = q_pos - static_cast<int32_t>(nd.pos16);
                            if (ctw.hit_counts[h_idx] == 0) {
                                ctw.touched.push_back(h_idx);
                                ctw.anchor_diag[h_idx] = d;
                                ctw.diag_votes[h_idx] = 1;
                                ctw.hit_counts[h_idx] = eff_w;
                            } else if (std::abs(d - ctw.anchor_diag[h_idx]) <= colinear_tol) {
                                if (ctw.diag_votes[h_idx] < 65535) ++ctw.diag_votes[h_idx];
                                ctw.hit_counts[h_idx] = static_cast<uint16_t>(
                                    std::min<uint32_t>(65535u, static_cast<uint32_t>(ctw.hit_counts[h_idx]) + eff_w));
                            } else if (ctw.diag_votes[h_idx] <= 1) {
                                ctw.anchor_diag[h_idx] = d;
                                ctw.diag_votes[h_idx] = 1;
                            } else {
                                --ctw.diag_votes[h_idx];
                            }
                        }
                    }
                    node_idx = nd.next;
                    ++steps;
                }
            };

            for (size_t p = 0; p < seq_i.size(); ++p) {
                const uint8_t c = lut[static_cast<unsigned char>(seq_i[p])];
                if (c == kInvalidResidue) { run = 0; raw_win = 0; continue; }
                raw_win = ((raw_win << bits_per_aa) | c) & win_mask;
                if (++run >= index_span) {
                    if (!pass_window_complexity(raw_win)) continue;
                    const uint32_t win = extract_index_key(raw_win);
                    if ((kmer_sample_bits(win) & q_sample_mask) != 0) continue;
                    const int32_t q_pos = static_cast<int32_t>(p + 1 - index_span);
                    size_t h = ((static_cast<uint64_t>(win) * 11400714819323198485ULL) >> 32) & tab_mask;
                    while (ws.index_table[h].kmer_key != UINT32_MAX) {
                        if (ws.index_table[h].kmer_key == win) {
                            const auto& bkt = ws.index_table[h];
                            if (enable_hub_tiers_) {
                                accum_canopy(bkt.mega_head, 2, 64, q_pos);
                                accum_canopy(bkt.hub_head, 1, 64, q_pos);
                            }
                            accum_canopy(bkt.recent_head, 0, 64, q_pos);
                            break;
                        }
                        h = (h + 1) & tab_mask;
                    }
                }
            }

            ctw.cands.clear();
            for (uint32_t h_idx : ctw.touched) {
                const uint16_t hits = ctw.hit_counts[h_idx];
                ctw.hit_counts[h_idx] = 0;
                ctw.diag_votes[h_idx] = 0;
                if (hits >= 2) {
                    ctw.cands.push_back(GreedyClusterWorkspace::CandHit{
                        hub_slots[h_idx], hits,
                        static_cast<int16_t>(std::clamp(ctw.anchor_diag[h_idx], -32767, 32767))});
                }
            }
            if (!ctw.cands.empty()) {
                const size_t kTry = std::min<size_t>(ctw.cands.size(), 3);
                if (ctw.cands.size() > kTry) {
                    std::partial_sort(ctw.cands.begin(), ctw.cands.begin() + kTry, ctw.cands.end(),
                                      [](const auto& a, const auto& b) {
                                          return (a.hits != b.hits) ? (a.hits > b.hits) : (a.rep_idx < b.rep_idx);
                                      });
                } else {
                    std::sort(ctw.cands.begin(), ctw.cands.end(),
                              [](const auto& a, const auto& b) {
                                  return (a.hits != b.hits) ? (a.hits > b.hits) : (a.rep_idx < b.rep_idx);
                              });
                }
                for (size_t ci = 0; ci < kTry; ++ci) {
                    const uint32_t r_slot = ctw.cands[ci].rep_idx;
                    const int32_t diag = ctw.cands[ci].diag_sum_last;
                    const auto de = align::evaluate_anchor_diagonal(seq_i, state.views[r_slot], diag, profile_);
                    if (de.decision == align::DiagDecision::AcceptUngapped) {
                        state.slot_edges.push_back(VerifiedEdge{
                            static_cast<uint32_t>(i), r_slot, pack_identity_q15(de.ungapped_identity), 0});
                        if (de.ungapped_identity >= canopy_sim &&
                            canopy_len_subsumes(static_cast<uint32_t>(i), r_slot)) {
                            covered_in_canopy = true;
                            break;
                        }
                    } else if (ci == 0 && de.decision != align::DiagDecision::Reject && count <= 8192) {
                        const size_t cp = ws.arena.checkpoint();
                        const auto sw = eval_gapped_or_fast(
                            seq_i, state.views[r_slot], diag, profile_, ws.arena, state.local_dp_calls);
                        ws.arena.rewind(cp);
                        if (sw.passed) {
                            state.slot_edges.push_back(VerifiedEdge{
                                static_cast<uint32_t>(i), r_slot, pack_identity_q15(sw.identity), 0});
                            if (sw.identity >= canopy_sim &&
                                canopy_len_subsumes(static_cast<uint32_t>(i), r_slot)) {
                                covered_in_canopy = true;
                                break;
                            }
                        }
                    }
                }
            }
        }

        if (!covered_in_canopy) {
            add_canopy_hub(static_cast<uint32_t>(i));
        } else {
            canopy_covered[i] = 1;
        }
        i += (i < canopy_scan_limit) ? 1 : tail_stride;
    }

    // Rebuild index cleanly in reverse order (`hub_slots.back() .. 0`) so #1 centrality hubs sit at list heads,
    // and refresh `seen_pairs` with any edges already verified during canopy construction!
    for (uint32_t sl : ws.dirty_slots) ws.index_table[sl] = GreedyClusterWorkspace::HashBucket{};
    ws.dirty_slots.clear();
    ws.posting_nodes.clear();
    for (size_t rev = hub_slots.size(); rev > 0; --rev) {
        const uint32_t h_idx = static_cast<uint32_t>(rev - 1);
        const uint32_t hs = hub_slots[h_idx];
        const uint8_t tier = (h_idx < 32u) ? 2 : ((h_idx < 256u) ? 1 : 0);
        insert_hub_into_index(h_idx, hs, tier);
    }
    // The index was just rebuilt in one tier per hub. A tagged head
    // refers to packed.words only during the read-only scan. The next
    // basin resets every dirty slot before using the workspace again.
    const bool pack_lists = gate_cache && ws.posting_nodes.size() < PackedHubLists::tag &&
                            hub_slots.size() >= PackedHubLists::min_list_length && count >= 64;
    PackedHubLists packed;
    if (pack_lists) {
        for (uint32_t slot : ws.dirty_slots) {
            auto& b = ws.index_table[slot];
            packed.compact(b.mega_head, ws.posting_nodes);
            packed.compact(b.hub_head, ws.posting_nodes);
            packed.compact(b.recent_head, ws.posting_nodes);
        }
    }
    canonicalize_and_dedup_edges(state.slot_edges, nthreads);
    seen_pairs.build(state.slot_edges, count * 2);

    // 6. Query all basin nodes `0..count-1` against `hub_slots` to discover missing star edges!
    struct PendingLocalTask {
        uint64_t pair_key;
        uint32_t q_slot;
        uint32_t t_slot;
        int16_t diag_hint;
    };
    const bool use_neg_cache = (neg_cache != nullptr && profile_.cov_mode == CoverageMode::Bidirectional);
    constexpr int kMaxMegaSteps   = 256;
    constexpr int kMaxHubSteps    = 128;
    constexpr int kMaxRecentSteps = 64;
    const size_t eff_max_hub_cands =
        static_cast<size_t>(std::llround(16.0 - 8.0 * static_cast<double>(giant_t)));
    uint32_t pin_hubs[6] = {UINT32_MAX, UINT32_MAX, UINT32_MAX, UINT32_MAX, UINT32_MAX, UINT32_MAX};
    size_t num_pin_hubs = 0;
    for (size_t pk = 0; pk < std::min<size_t>(4, hub_slots.size()); ++pk) {
        pin_hubs[num_pin_hubs++] = hub_slots[pk];
    }
    if (profile_.cov_mode == CoverageMode::Bidirectional && hub_slots.size() > num_pin_hubs &&
        !ws.basin_len_deg.empty()) {
        for (int pass = 0; pass < 2; ++pass) {
            uint32_t best_hs = UINT32_MAX;
            uint64_t best_ld = 0;
            for (uint32_t hs : hub_slots) {
                bool dup = false;
                for (size_t k = 0; k < num_pin_hubs; ++k) {
                    if (pin_hubs[k] == hs) { dup = true; break; }
                }
                if (!dup && hs < ws.basin_len_deg.size() && ws.basin_len_deg[hs] > best_ld) {
                    best_ld = ws.basin_len_deg[hs];
                    best_hs = hs;
                }
            }
            if (best_hs != UINT32_MAX && num_pin_hubs < 6) {
                pin_hubs[num_pin_hubs++] = best_hs;
            }
        }
    }
    auto is_pinned_hub = [&](uint32_t s) noexcept -> bool {
        for (size_t k = 0; k < num_pin_hubs; ++k) {
            if (pin_hubs[k] == s) return true;
        }
        return false;
    };

    auto scan_one_node = [&](size_t i,
                             GreedyClusterWorkspace::ParallelThreadScratch& tw,
                             std::vector<VerifiedEdge>& local_ungapped,
                             std::vector<PendingLocalTask>& local_dp) {
        const std::string_view seq_i = state.views[i];
        const uint32_t len_i = static_cast<uint32_t>(seq_i.size());
        if (len_i < index_span) return;

        tw.touched.clear();
        const uint16_t q_stride = (len_i > 4096) ? 4u : ((len_i > 2048) ? 2u : 1u);
        const uint32_t q_sample_mask = q_stride - 1u;
        uint64_t raw_win = 0;
        uint32_t run = 0;

        // Apply both directions of the scan gate once per (query, hub).
        // A zero weight marks a skipped hit, so it does not consume a step.
        std::array<uint64_t, PackedHubLists::max_hubs / 64> permitted;
        std::array<uint8_t, PackedHubLists::max_hubs> weights;
        if (gate_cache) {
            for (size_t first = 0; first < hub_slots.size(); first += 64) {
                uint64_t mask = 0;
                const auto last = std::min(first + 64, hub_slots.size());
                for (size_t h = first; h < last; ++h) {
                    const uint32_t slot = hub_slots[h];
                    const auto length = state.views[slot].size();
                    const auto len_r = static_cast<uint32_t>(length);
                    const bool eligible =
                        slot != i && (pass_length_gate(len_i, len_r, profile_.coverage, profile_.cov_mode) ||
                                      pass_length_gate(len_r, len_i, profile_.coverage, profile_.cov_mode));
                    mask |= uint64_t(eligible) << (h - first);
                    weights[h] = eligible ? uint8_t(std::max(hub_stride(length), q_stride)) : 0;
                }
                permitted[first / 64] = mask;
            }
        }
        const auto vote = [&](uint32_t h_idx, uint16_t eff_w, int32_t d) {
            if (tw.hit_counts[h_idx] == 0) {
                tw.touched.push_back(h_idx);
                tw.anchor_diag[h_idx] = d;
                tw.diag_votes[h_idx] = 1;
                tw.hit_counts[h_idx] = eff_w;
            } else if (std::abs(d - tw.anchor_diag[h_idx]) <= colinear_tol) {
                if (tw.diag_votes[h_idx] < 65535) ++tw.diag_votes[h_idx];
                tw.hit_counts[h_idx] = static_cast<uint16_t>(
                    std::min<uint32_t>(65535u, static_cast<uint32_t>(tw.hit_counts[h_idx]) + eff_w));
            } else if (tw.diag_votes[h_idx] <= 1) {
                tw.anchor_diag[h_idx] = d;
                tw.diag_votes[h_idx] = 1;
            } else {
                --tw.diag_votes[h_idx];
            }
        };
        auto accum_list = [&](uint32_t head_idx, uint8_t expected_tier, int max_steps, int32_t q_pos) {
            if (head_idx == UINT32_MAX || max_steps <= 0) return;
            if (pack_lists && (head_idx & PackedHubLists::tag)) {
                auto k = head_idx ^ PackedHubLists::tag;
                for (;;) {
                    const auto word = packed.words[k++];
                    auto hits = permitted[word.block] & word.bits;
                    while (hits) {
                        const auto bit = __builtin_ctzll(hits);
                        const auto h = uint32_t(word.block) * 64 + bit;
                        const auto before = __builtin_popcountll(word.bits & ((uint64_t(1) << bit) - 1));
                        vote(h, weights[h], q_pos - int32_t(packed.positions[word.offset + before]));
                        if (!--max_steps) return;
                        hits &= hits - 1;
                    }
                    if (word.last) return;
                }
            }
            for (uint32_t node_idx = head_idx; node_idx != UINT32_MAX && max_steps;) {
                const auto& nd = ws.posting_nodes[node_idx];
                node_idx = nd.next;
                const uint32_t h_idx = nd.rep_idx;
                if (gate_cache) {
                    if (!weights[h_idx]) continue;
                    vote(h_idx, weights[h_idx], q_pos - int32_t(nd.pos16));
                } else {
                    const uint32_t r_slot = hub_slots[h_idx];
                    if (r_slot == i || ws.rep_tier[h_idx] != expected_tier) continue;
                    const uint32_t len_r = static_cast<uint32_t>(state.views[r_slot].size());
                    if (!pass_length_gate(len_i, len_r, profile_.coverage, profile_.cov_mode) &&
                        !pass_length_gate(len_r, len_i, profile_.coverage, profile_.cov_mode))
                        continue;
                    vote(h_idx, std::max<uint16_t>(nd.weight, q_stride), q_pos - int32_t(nd.pos16));
                }
                --max_steps;
            }
        };

        for (size_t p = 0; p < seq_i.size(); ++p) {
            const uint8_t c = lut[static_cast<unsigned char>(seq_i[p])];
            if (c == kInvalidResidue) { run = 0; raw_win = 0; continue; }
            raw_win = ((raw_win << bits_per_aa) | c) & win_mask;
            if (++run >= index_span) {
                if (!pass_window_complexity(raw_win)) continue;
                const uint32_t win = extract_index_key(raw_win);
                if ((kmer_sample_bits(win) & q_sample_mask) != 0) continue;
                const int32_t q_pos = static_cast<int32_t>(p + 1 - index_span);
                size_t h = ((static_cast<uint64_t>(win) * 11400714819323198485ULL) >> 32) & tab_mask;
                while (ws.index_table[h].kmer_key != UINT32_MAX) {
                    if (ws.index_table[h].kmer_key == win) {
                        const auto& bkt = ws.index_table[h];
                        if (enable_hub_tiers_) {
                            accum_list(bkt.mega_head, 2, kMaxMegaSteps, q_pos);
                            accum_list(bkt.hub_head, 1, kMaxHubSteps, q_pos);
                        }
                        accum_list(bkt.recent_head, 0, enable_hub_tiers_ ? kMaxRecentSteps : 96, q_pos);
                        break;
                    }
                    h = (h + 1) & tab_mask;
                }
            }
        }

        const uint16_t min_hits = (profile_.similarity >= 0.85f)
                                      ? static_cast<uint16_t>(std::clamp<int>(static_cast<int>(len_i) / 50, 1, 10))
                                      : ((count >= 32768) ? uint16_t{2} : uint16_t{1});
        tw.cands.clear();
        for (uint32_t h_idx : tw.touched) {
            const uint16_t hits = tw.hit_counts[h_idx];
            tw.hit_counts[h_idx] = 0;
            tw.diag_votes[h_idx] = 0;
            const uint32_t r_slot = hub_slots[h_idx];
            if (hits >= min_hits && !seen_pairs.contains(static_cast<uint32_t>(i), r_slot)) {
                tw.cands.push_back(GreedyClusterWorkspace::CandHit{
                    r_slot, hits, static_cast<int16_t>(std::clamp(tw.anchor_diag[h_idx], -32767, 32767))});
            }
        }
        if (tw.cands.size() > eff_max_hub_cands) {
            std::partial_sort(tw.cands.begin(), tw.cands.begin() + eff_max_hub_cands, tw.cands.end(),
                              [&](const auto& a, const auto& b) noexcept {
                                  const bool pa = is_pinned_hub(a.rep_idx);
                                  const bool pb = is_pinned_hub(b.rep_idx);
                                  if (pa != pb) return pa;
                                  return (a.hits != b.hits) ? (a.hits > b.hits) : (a.rep_idx < b.rep_idx);
                              });
            tw.cands.resize(eff_max_hub_cands);
        }

        // Guarantee Top-4 Consensus Mega-Hubs (`hub_slots[0..3]`) are never missed on medium basins,
        // while on giant superfamily basins (`count >= 16,384`) only probe `pin_hubs` if k-mer index found 0 hits!
        if (profile_.similarity < 0.85f && hub_slots.size() > eff_max_hub_cands &&
            (count < 16384 || tw.cands.empty())) {
            for (size_t pk = 0; pk < num_pin_hubs; ++pk) {
                const uint32_t hs = pin_hubs[pk];
                if (hs == static_cast<uint32_t>(i) || seen_pairs.contains(static_cast<uint32_t>(i), hs)) continue;
                bool already = false;
                for (const auto& ch : tw.cands) {
                    if (ch.rep_idx == hs) { already = true; break; }
                }
                if (already) continue;
                const uint32_t len_h = static_cast<uint32_t>(state.views[hs].size());
                if (!pass_length_gate(len_i, len_h, profile_.coverage, profile_.cov_mode) &&
                    !pass_length_gate(len_h, len_i, profile_.coverage, profile_.cov_mode)) {
                    continue;
                }
                const size_t cp = tw.arena.checkpoint();
                const int32_t d_est = align::estimate_best_diagonal(seq_i, state.views[hs], tw.arena, lut);
                tw.arena.rewind(cp);
                tw.cands.push_back(GreedyClusterWorkspace::CandHit{
                    hs, uint16_t{1}, static_cast<int16_t>(std::clamp(d_est, -32767, 32767))});
            }
        }
        if (tw.cands.empty()) return;

        for (const auto& ch : tw.cands) {
            const uint32_t r_slot = ch.rep_idx;
            const int32_t diag = ch.diag_sum_last;
            if (use_neg_cache && neg_cache->contains(state.ids[i], state.ids[r_slot], diag)) {
                continue;
            }
            const auto de = align::evaluate_anchor_diagonal(seq_i, state.views[r_slot], diag, profile_);
            if (de.decision == align::DiagDecision::AcceptUngapped) {
                local_ungapped.push_back(VerifiedEdge{
                    static_cast<uint32_t>(i), r_slot, pack_identity_q15(de.ungapped_identity), 0});
                continue;
            }
            if (de.decision == align::DiagDecision::Reject &&
                ch.hits < std::max<uint32_t>(5u, len_i / 100u)) {
                continue;
            }
            if (profile_.fast_mode) {
                const auto fs = align::evaluate_fast_single_shift_splice(
                    seq_i, state.views[r_slot], diag, profile_, tw.arena);
                if (fs.passed) {
                    local_ungapped.push_back(VerifiedEdge{
                        static_cast<uint32_t>(i), r_slot, pack_identity_q15(fs.identity), 0});
                }
                continue;
            }
            const uint64_t lo = std::min<uint32_t>(static_cast<uint32_t>(i), r_slot);
            const uint64_t hi = std::max<uint32_t>(static_cast<uint32_t>(i), r_slot);
            local_dp.push_back(PendingLocalTask{
                (lo << 32) | hi, static_cast<uint32_t>(i), r_slot, ch.diag_sum_last});
        }
    };

    const size_t hub_scratch_sz = std::max<size_t>(1, hub_slots.size());
    std::vector<PendingLocalTask> all_pending;
    // Medium basins are prepared by one worker each. The hub index and
    // accepted seeds are now immutable, so spare workers from the same
    // team can query disjoint contiguous ranges. Avoid nested teams and
    // bound the number of result buffers even for very long sequences.
    const size_t blocks = scan_team && nthreads == 1 && omp_get_num_threads() > 1
        ? std::min({count / 8, total_chars / 8192, size_t(2) * omp_get_num_threads()}) : 0;
    if (blocks > 1) {
        struct Results {
            std::vector<VerifiedEdge> edges;
            std::vector<PendingLocalTask> pending;
        };
        std::vector<Results> results(blocks);
        const int owner = omp_get_thread_num();
        #pragma omp taskgroup
        {
            for (size_t block = 0; block < blocks; ++block) {
                const size_t begin = count * block / blocks, end = count * (block + 1) / blocks;
                #pragma omp task shared(results, scan_one_node) firstprivate(scan_team, block, begin, end, hub_scratch_sz, owner)
                {
                    const int tid = omp_get_thread_num();
                    auto& worker = scan_team->workers[tid];
                    if (!worker.scratch)
                        worker.scratch = std::make_unique<GreedyClusterWorkspace::ParallelThreadScratch>();
                    auto& scratch = *worker.scratch;
                    scratch.ensure_size(hub_scratch_sz);
                    auto& r = results[block];
                    for (size_t i = begin; i < end; ++i)
                        scan_one_node(i, scratch, r.edges, r.pending);
                    if (scan_team->finish) {
                        ++worker.chunks;
                        worker.members += end - begin;
                        if (tid != owner) worker.assisted += end - begin;
                        scan_team->finish->record(tid);
                    }
                }
            }
        }
        // Use exactly the serial traversal order, independent of which
        // worker ran each task or when it finished.
        for (const auto& r : results) {
            state.slot_edges.insert(state.slot_edges.end(), r.edges.begin(), r.edges.end());
            all_pending.insert(all_pending.end(), r.pending.begin(), r.pending.end());
        }
    } else if (nthreads > 1 && (count >= 1024 || (profile_.fast_mode && count >= 128))) {
        if (ws.par_threads.size() < static_cast<size_t>(nthreads)) {
            ws.par_threads.resize(static_cast<size_t>(nthreads));
        }
        std::vector<std::vector<VerifiedEdge>> th_ungapped(static_cast<size_t>(nthreads));
        std::vector<std::vector<PendingLocalTask>> th_dp(static_cast<size_t>(nthreads));
        #pragma omp parallel num_threads(nthreads)
        {
            const size_t tid = static_cast<size_t>(omp_get_thread_num());
            ws.par_threads[tid].ensure_size(hub_scratch_sz);
            #pragma omp for schedule(dynamic, 16)
            for (size_t i = 0; i < count; ++i) {
                scan_one_node(i, ws.par_threads[tid], th_ungapped[tid], th_dp[tid]);
            }
        }
        for (size_t t = 0; t < static_cast<size_t>(nthreads); ++t) {
            state.slot_edges.insert(state.slot_edges.end(), th_ungapped[t].begin(), th_ungapped[t].end());
            all_pending.insert(all_pending.end(), th_dp[t].begin(), th_dp[t].end());
        }
    } else {
        if (ws.par_threads.empty()) ws.par_threads.resize(1);
        ws.par_threads[0].ensure_size(hub_scratch_sz);
        std::vector<VerifiedEdge> local_u;
        scan_one_node(0, ws.par_threads[0], local_u, all_pending);
        for (size_t i = 1; i < count; ++i) {
            scan_one_node(i, ws.par_threads[0], local_u, all_pending);
        }
        state.slot_edges.insert(state.slot_edges.end(), local_u.begin(), local_u.end());
    }

    if (!all_pending.empty()) {
        auto pend_less = [](const PendingLocalTask& a, const PendingLocalTask& b) noexcept {
            return (a.pair_key != b.pair_key) ? (a.pair_key < b.pair_key) : (a.q_slot < b.q_slot);
        };
        if (nthreads > 1 && all_pending.size() >= 16384) {
            ips2ra::parallel::sort(
                all_pending.begin(), all_pending.end(),
                [](const PendingLocalTask& p) noexcept { return p.pair_key; }, nthreads);
            // Stabilize any equal-`pair_key` bidirectional twin pairs `(u,v)` vs `(v,u)` deterministically by `q_slot`!
            size_t s = 0;
            while (s < all_pending.size()) {
                size_t e = s + 1;
                while (e < all_pending.size() && all_pending[e].pair_key == all_pending[s].pair_key) ++e;
                if (e - s > 1) {
                    std::sort(all_pending.begin() + static_cast<ptrdiff_t>(s),
                              all_pending.begin() + static_cast<ptrdiff_t>(e),
                              pend_less);
                }
                s = e;
            }
        } else {
            std::sort(all_pending.begin(), all_pending.end(), pend_less);
        }
        for (size_t k = 0; k < all_pending.size(); ++k) {
            if (k > 0 && all_pending[k].pair_key == all_pending[k - 1].pair_key) continue;
            const auto& pt = all_pending[k];
            out_tasks.push_back(AlignPairTaskT<IdT>{
                state.ids[pt.q_slot], state.ids[pt.t_slot], pt.diag_hint, profile_.band_width});
            out_refs.push_back(BasinGraphPendingRef{basin_wave_idx, pt.q_slot, pt.t_slot});
        }
    }
}

template <typename IdT>
GreedyClusterStats LocalGreedyClustererT<IdT>::begin_basin_set_cover_collect_residual(
    uint32_t basin_wave_idx,
    size_t threads,
    GreedyClusterWorkspaceT<IdT>& ws,
    BasinGraphStateT<IdT>& state,
    std::vector<AlignPairTaskT<IdT>>& out_extra_tasks,
    std::vector<BasinGraphPendingRef>& out_extra_refs,
    std::vector<std::pair<IdT, IdT>>& out_assignments) const {
    GreedyClusterStats st{};
    st.groups_clustered = 1;
    state.needs_residual_pass = false;
    if (state.resolved_fast) {
        st.sequences_clustered = state.fast_assignments.size();
        st.output_clusters = state.fast_assignments.empty() ? 0 : 1;
        out_assignments.insert(
            out_assignments.end(), state.fast_assignments.begin(), state.fast_assignments.end());
        return st;
    }

    const size_t count = state.ids.size();
    st.sequences_clustered = count;
    st.banded_alignments = state.local_dp_calls;
    const int nthreads = static_cast<int>(std::max<size_t>(1, threads));

    auto subtree_mostly_fits = [&](const CentroidSubtreeMeta& mm, uint32_t len_m, uint32_t len_r,
                                   uint64_t& out_ov, uint64_t& out_span) noexcept -> bool {
        out_ov = 1;
        out_span = 1;
        if (mm.weight <= 1u || profile_.cov_mode != CoverageMode::Bidirectional || profile_.coverage <= 0.0f) {
            return true;
        }
        if (pass_length_gate(mm.min_len, len_r, profile_.coverage, profile_.cov_mode) &&
            pass_length_gate(mm.max_len, len_r, profile_.coverage, profile_.cov_mode)) {
            return true;
        }
        const uint32_t r_lo = static_cast<uint32_t>(std::ceil(static_cast<float>(len_r) * profile_.coverage));
        const uint32_t r_hi = static_cast<uint32_t>(static_cast<float>(len_r) / profile_.coverage);
        const uint32_t sub_lo = std::min<uint32_t>(mm.min_len, len_m);
        const uint32_t sub_hi = std::max<uint32_t>(mm.max_len, len_m);
        const uint32_t ov_lo = std::max(sub_lo, r_lo);
        const uint32_t ov_hi = std::min(sub_hi, r_hi);
        if (ov_hi < ov_lo) return false;
        out_span = static_cast<uint64_t>(sub_hi - sub_lo) + 1ULL;
        out_ov   = static_cast<uint64_t>(ov_hi - ov_lo) + 1ULL;
        return (out_ov * 4ULL >= out_span * 3ULL);
    };

    auto edge_cov_gain = [&](uint32_t r, uint32_t m) noexcept -> int64_t {
        const uint32_t len_r = static_cast<uint32_t>(state.views[r].size());
        const uint32_t len_m = static_cast<uint32_t>(state.views[m].size());
        if (!pass_length_gate(len_m, len_r, profile_.coverage, profile_.cov_mode)) return 0;
        if (subtree_meta_ == nullptr) return 1024LL;
        const auto mm = get_subtree_meta(state.ids[m]);
        const uint32_t wm = std::max<uint32_t>(1u, mm.weight);
        uint64_t ov = 1;
        uint64_t span = 1;
        if (subtree_mostly_fits(mm, len_m, len_r, ov, span)) {
            return std::max<int64_t>(
                1024LL, static_cast<int64_t>((static_cast<uint64_t>(wm) * 1024ULL * ov) / span));
        }
        return 1024LL;
    };

    auto self_cov_gain = [&](uint32_t r) noexcept -> int64_t {
        if (subtree_meta_ == nullptr) return 1024LL;
        const uint32_t wr = std::max<uint32_t>(1u, get_subtree_meta(state.ids[r]).weight);
        return static_cast<int64_t>(wr) * 1024LL + static_cast<int64_t>(wr - 1u);
    };

    struct CsrAdj {
        uint32_t v;
        uint16_t id_q15;
        uint16_t pad;
    };
    std::vector<uint64_t> csr_off;
    std::vector<CsrAdj> csr_nbrs;

    auto build_csr = [&]() {
        canonicalize_and_dedup_edges(state.slot_edges, nthreads);
        csr_off.assign(count + 1, 0);
        for (const auto& e : state.slot_edges) {
            ++csr_off[e.u + 1];
            ++csr_off[e.v + 1];
        }
        for (size_t i = 0; i < count; ++i) csr_off[i + 1] += csr_off[i];
        csr_nbrs.resize(csr_off[count]);
        std::vector<uint64_t> cur = csr_off;
        for (const auto& e : state.slot_edges) {
            csr_nbrs[cur[e.u]++] = CsrAdj{e.v, e.id_q15, 0};
            csr_nbrs[cur[e.v]++] = CsrAdj{e.u, e.id_q15, 0};
        }
    };

    struct HeapItem {
        int64_t gain;
        uint32_t r;
        bool operator<(const HeapItem& o) const noexcept {
            return (gain != o.gain) ? (gain < o.gain) : (r > o.r);
        }
    };

    std::vector<uint8_t> covered(count, 0);
    std::vector<uint8_t> is_rep(count, 0);
    std::vector<uint32_t> assigned(count, 0);
    std::vector<int64_t> uncov_gain(count, 0);
    std::vector<uint32_t> rep_slots;
    std::vector<uint32_t> newly_cov;
    std::vector<HeapItem> heap;

    auto run_lazy_dynamic_set_cover = [&]() {
        std::fill(covered.begin(), covered.end(), 0);
        std::fill(is_rep.begin(), is_rep.end(), 0);
        rep_slots.clear();
        heap.resize(count);

        for (uint32_t r = 0; r < count; ++r) {
            int64_t g = self_cov_gain(r);
            for (uint64_t p = csr_off[r]; p < csr_off[r + 1]; ++p) {
                g += edge_cov_gain(r, csr_nbrs[p].v);
            }
            uncov_gain[r] = g;
            heap[r] = HeapItem{g, r};
        }
        std::make_heap(heap.begin(), heap.end());

        while (!heap.empty()) {
            std::pop_heap(heap.begin(), heap.end());
            const HeapItem top = heap.back();
            heap.pop_back();
            if (covered[top.r]) continue;

            const int64_t cur_g = uncov_gain[top.r];
            const HeapItem fresh{cur_g, top.r};
            if (!heap.empty() && fresh < heap.front()) {
                heap.push_back(fresh);
                std::push_heap(heap.begin(), heap.end());
                continue;
            }

            const uint32_t r = top.r;
            is_rep[r] = 1;
            rep_slots.push_back(r);

            newly_cov.clear();
            newly_cov.push_back(r);
            covered[r] = 1;
            assigned[r] = r;

            for (uint64_t p = csr_off[r]; p < csr_off[r + 1]; ++p) {
                const uint32_t m = csr_nbrs[p].v;
                if (!covered[m] && edge_cov_gain(r, m) > 0) {
                    covered[m] = 1;
                    assigned[m] = r;
                    newly_cov.push_back(m);
                }
            }

            for (uint32_t c : newly_cov) {
                for (uint64_t p = csr_off[c]; p < csr_off[c + 1]; ++p) {
                    const uint32_t x = csr_nbrs[p].v;
                    if (!covered[x]) {
                        uncov_gain[x] -= edge_cov_gain(x, c);
                    }
                }
            }
        }
    };

    build_csr();
    run_lazy_dynamic_set_cover();

    if (rep_slots.size() >= 2) {
        std::vector<IdT> r_ids(rep_slots.size());
        std::vector<std::string_view> r_views(rep_slots.size());
        for (size_t k = 0; k < rep_slots.size(); ++k) {
            r_ids[k] = state.ids[rep_slots[k]];
            r_views[k] = state.views[rep_slots[k]];
        }
        std::vector<std::pair<IdT, IdT>> r_assign;
        GreedyClusterStats rst{};
        if (count >= 16384 && rep_slots.size() >= 512 && !profile_.fast_mode) {
            // Sort already-decoded `(r_ids, r_views)` in memory by descending length (zero disk I/O on 707M!)
            // and run 32-lane AVX-512 `cluster_predecoded_simd_tiled`!
            std::vector<uint32_t> ord(rep_slots.size());
            std::iota(ord.begin(), ord.end(), 0u);
            std::sort(ord.begin(), ord.end(), [&](uint32_t a, uint32_t b) noexcept {
                const size_t la = r_views[a].size();
                const size_t lb = r_views[b].size();
                return (la != lb) ? (la > lb) : (r_ids[a] < r_ids[b]);
            });
            std::vector<IdT> ord_ids(rep_slots.size());
            std::vector<std::string_view> ord_views(rep_slots.size());
            for (size_t k = 0; k < rep_slots.size(); ++k) {
                ord_ids[k]   = r_ids[ord[k]];
                ord_views[k] = r_views[ord[k]];
            }
            cluster_predecoded_simd_tiled(
                ord_ids.data(), ord_views.data(), ord_ids.size(), threads, ws, rst, r_assign);
        } else if (count >= 16384 && rep_slots.size() >= 512) {
            rst = cluster_group_parallel(r_ids.data(), r_ids.size(), threads, ws, r_assign);
        } else if (rep_slots.size() >= 64 && !profile_.fast_mode) {
            cluster_macro_group_exact_simd(
                r_ids.data(), r_views.data(), r_ids.size(), threads, ws, rst, r_assign);
        } else {
            cluster_macro_group(r_ids.data(), r_views.data(), r_ids.size(), ws, rst, r_assign);
        }
        st.banded_alignments += rst.banded_alignments;

        if (rst.output_clusters < rep_slots.size()) {
            CompactIdMap<IdT> slot_lookup;
            slot_lookup.build(state.ids.data(), count);

            std::vector<uint32_t> member_head(count, UINT32_MAX);
            std::vector<uint32_t> member_next(count, UINT32_MAX);
            for (uint32_t u = 0; u < count; ++u) {
                const uint32_t r = assigned[u];
                member_next[u] = member_head[r];
                member_head[r] = u;
            }

            struct DemotedPair {
                uint32_t u;
                uint32_t keep_r;
            };
            std::vector<DemotedPair> demoted_pairs;
            for (const auto& [mem_id, tgt_rep_id] : r_assign) {
                if (mem_id == tgt_rep_id) continue;
                const uint32_t demoted_r = slot_lookup.find(mem_id);
                const uint32_t keep_r = slot_lookup.find(tgt_rep_id);
                if (demoted_r == UINT32_MAX || keep_r == UINT32_MAX) continue;

                for (uint32_t u = member_head[demoted_r]; u != UINT32_MAX; u = member_next[u]) {
                    const uint32_t lu = static_cast<uint32_t>(state.views[u].size());
                    const uint32_t lk = static_cast<uint32_t>(state.views[keep_r].size());
                    if (!pass_length_gate(lu, lk, profile_.coverage, profile_.cov_mode)) continue;
                    demoted_pairs.push_back(DemotedPair{u, keep_r});
                }
            }

            size_t added_ungapped = 0;
            size_t added_extra_dp = 0;
            if (!demoted_pairs.empty()) {
                if (nthreads > 1 && !omp_in_parallel() && demoted_pairs.size() >= 128) {
                    struct DemotedEval {
                        uint8_t kind = 0;  // 0 = none, 1 = ungapped_edge, 2 = need_dp
                        uint16_t id_q15 = 0;
                        int16_t diag16 = 0;
                    };
                    std::vector<DemotedEval> evals(demoted_pairs.size());
                    #pragma omp parallel num_threads(nthreads)
                    {
                        ScratchArena local_arena(128ULL * 1024);
                        #pragma omp for schedule(dynamic, 16)
                        for (size_t idx = 0; idx < demoted_pairs.size(); ++idx) {
                            const uint32_t u = demoted_pairs[idx].u;
                            const uint32_t keep_r = demoted_pairs[idx].keep_r;
                            local_arena.reset();
                            const int32_t diag = align::estimate_best_diagonal(
                                state.views[u], state.views[keep_r], local_arena, profile_.alphabet_lut);
                            const auto de = align::evaluate_anchor_diagonal(
                                state.views[u], state.views[keep_r], diag, profile_);
                            if (de.decision == align::DiagDecision::AcceptUngapped) {
                                evals[idx] = DemotedEval{1, pack_identity_q15(de.ungapped_identity), 0};
                            } else if (profile_.fast_mode) {
                                const auto fs = align::evaluate_fast_single_shift_splice(
                                    state.views[u], state.views[keep_r], diag, profile_, local_arena);
                                if (fs.passed) {
                                    evals[idx] = DemotedEval{1, pack_identity_q15(fs.identity), 0};
                                }
                            } else {
                                evals[idx] = DemotedEval{
                                    2, 0, static_cast<int16_t>(std::clamp(diag, -32767, 32767))};
                            }
                        }
                    }
                    for (size_t idx = 0; idx < demoted_pairs.size(); ++idx) {
                        const auto& ev = evals[idx];
                        if (ev.kind == 1) {
                            state.slot_edges.push_back(VerifiedEdge{
                                demoted_pairs[idx].u, demoted_pairs[idx].keep_r, ev.id_q15, 0});
                            ++added_ungapped;
                        } else if (ev.kind == 2) {
                            const uint32_t u = demoted_pairs[idx].u;
                            const uint32_t keep_r = demoted_pairs[idx].keep_r;
                            out_extra_tasks.push_back(AlignPairTaskT<IdT>{
                                state.ids[u], state.ids[keep_r], ev.diag16, profile_.band_width});
                            out_extra_refs.push_back(BasinGraphPendingRef{basin_wave_idx, u, keep_r});
                            ++added_extra_dp;
                        }
                    }
                } else {
                    ws.arena.reset();
                    for (const auto& dp : demoted_pairs) {
                        const uint32_t u = dp.u;
                        const uint32_t keep_r = dp.keep_r;
                        const size_t cp = ws.arena.checkpoint();
                        const int32_t diag = align::estimate_best_diagonal(
                            state.views[u], state.views[keep_r], ws.arena, profile_.alphabet_lut);
                        const auto de = align::evaluate_anchor_diagonal(
                            state.views[u], state.views[keep_r], diag, profile_);
                        if (de.decision == align::DiagDecision::AcceptUngapped) {
                            ws.arena.rewind(cp);
                            state.slot_edges.push_back(VerifiedEdge{
                                u, keep_r, pack_identity_q15(de.ungapped_identity), 0});
                            ++added_ungapped;
                        } else if (profile_.fast_mode) {
                            const auto fs = align::evaluate_fast_single_shift_splice(
                                state.views[u], state.views[keep_r], diag, profile_, ws.arena);
                            ws.arena.rewind(cp);
                            if (fs.passed) {
                                state.slot_edges.push_back(VerifiedEdge{
                                    u, keep_r, pack_identity_q15(fs.identity), 0});
                                ++added_ungapped;
                            }
                        } else {
                            ws.arena.rewind(cp);
                            out_extra_tasks.push_back(AlignPairTaskT<IdT>{
                                state.ids[u], state.ids[keep_r],
                                static_cast<int16_t>(std::clamp(diag, -32767, 32767)),
                                profile_.band_width});
                            out_extra_refs.push_back(BasinGraphPendingRef{basin_wave_idx, u, keep_r});
                            ++added_extra_dp;
                        }
                    }
                }
            }

            if (added_extra_dp > 0) {
                st.banded_alignments += added_extra_dp;
                state.needs_residual_pass = true;
                return st;
            }
            if (added_ungapped > 0) {
                build_csr();
                run_lazy_dynamic_set_cover();
            }
        }
    }

    st.output_clusters = rep_slots.size();

    if (rep_slots.size() >= 2) {
        std::vector<uint64_t> rep_weight(count, 0);
        for (uint32_t u = 0; u < count; ++u) {
            const uint32_t w = (subtree_meta_ != nullptr)
                                   ? std::max<uint32_t>(1u, get_subtree_meta(state.ids[u]).weight)
                                   : 1u;
            rep_weight[assigned[u]] += w;
        }
        for (uint32_t u = 0; u < count; ++u) {
            if (is_rep[u]) continue;
            const uint32_t cur_r = assigned[u];
            const uint32_t wu = (subtree_meta_ != nullptr)
                                    ? std::max<uint32_t>(1u, get_subtree_meta(state.ids[u]).weight)
                                    : 1u;
            uint32_t best_r = cur_r;
            int best_safe = -1;
            uint16_t best_q = 0;
            uint64_t best_rw = 0;
            const uint32_t len_u = static_cast<uint32_t>(state.views[u].size());

            for (uint64_t p = csr_off[u]; p < csr_off[u + 1]; ++p) {
                const uint32_t r = csr_nbrs[p].v;
                if (!is_rep[r]) continue;
                const uint32_t len_r = static_cast<uint32_t>(state.views[r].size());
                if (!pass_length_gate(len_u, len_r, profile_.coverage, profile_.cov_mode)) continue;
                int safe = 1;
                if (subtree_meta_ != nullptr) {
                    const auto mu = get_subtree_meta(state.ids[u]);
                    uint64_t ov = 1;
                    uint64_t span = 1;
                    if (!subtree_mostly_fits(mu, len_u, len_r, ov, span)) {
                        safe = 0;
                    }
                }
                const uint16_t q = csr_nbrs[p].id_q15;
                const uint64_t eff_rw = (r == cur_r) ? rep_weight[r] : (rep_weight[r] + wu);
                if (safe > best_safe ||
                    (safe == best_safe && eff_rw > best_rw) ||
                    (safe == best_safe && eff_rw == best_rw && q > best_q)) {
                    best_safe = safe;
                    best_rw = eff_rw;
                    best_q = q;
                    best_r = r;
                }
            }
            if (best_r != cur_r) {
                rep_weight[cur_r] -= wu;
                rep_weight[best_r] += wu;
                assigned[u] = best_r;
            }
        }
    }

    out_assignments.reserve(out_assignments.size() + count);
    for (uint32_t u = 0; u < count; ++u) {
        out_assignments.emplace_back(state.ids[u], state.ids[assigned[u]]);
    }
    return st;
}

template <typename IdT>
GreedyClusterStats LocalGreedyClustererT<IdT>::complete_basin_set_cover_after_residual(
    size_t threads,
    BasinGraphStateT<IdT>& state,
    std::vector<std::pair<IdT, IdT>>& out_assignments) const {
    GreedyClusterStats st{};
    const size_t count = state.ids.size();
    const int nthreads = static_cast<int>(std::max<size_t>(1, threads));
    state.needs_residual_pass = false;

    auto subtree_mostly_fits = [&](const CentroidSubtreeMeta& mm, uint32_t len_m, uint32_t len_r,
                                   uint64_t& out_ov, uint64_t& out_span) noexcept -> bool {
        out_ov = 1;
        out_span = 1;
        if (mm.weight <= 1u || profile_.cov_mode != CoverageMode::Bidirectional || profile_.coverage <= 0.0f) {
            return true;
        }
        if (pass_length_gate(mm.min_len, len_r, profile_.coverage, profile_.cov_mode) &&
            pass_length_gate(mm.max_len, len_r, profile_.coverage, profile_.cov_mode)) {
            return true;
        }
        const uint32_t r_lo = static_cast<uint32_t>(std::ceil(static_cast<float>(len_r) * profile_.coverage));
        const uint32_t r_hi = static_cast<uint32_t>(static_cast<float>(len_r) / profile_.coverage);
        const uint32_t sub_lo = std::min<uint32_t>(mm.min_len, len_m);
        const uint32_t sub_hi = std::max<uint32_t>(mm.max_len, len_m);
        const uint32_t ov_lo = std::max(sub_lo, r_lo);
        const uint32_t ov_hi = std::min(sub_hi, r_hi);
        if (ov_hi < ov_lo) return false;
        out_span = static_cast<uint64_t>(sub_hi - sub_lo) + 1ULL;
        out_ov   = static_cast<uint64_t>(ov_hi - ov_lo) + 1ULL;
        return (out_ov * 4ULL >= out_span * 3ULL);
    };

    auto edge_cov_gain = [&](uint32_t r, uint32_t m) noexcept -> int64_t {
        const uint32_t len_r = static_cast<uint32_t>(state.views[r].size());
        const uint32_t len_m = static_cast<uint32_t>(state.views[m].size());
        if (!pass_length_gate(len_m, len_r, profile_.coverage, profile_.cov_mode)) return 0;
        if (subtree_meta_ == nullptr) return 1024LL;
        const auto mm = get_subtree_meta(state.ids[m]);
        const uint32_t wm = std::max<uint32_t>(1u, mm.weight);
        uint64_t ov = 1;
        uint64_t span = 1;
        if (subtree_mostly_fits(mm, len_m, len_r, ov, span)) {
            return std::max<int64_t>(
                1024LL, static_cast<int64_t>((static_cast<uint64_t>(wm) * 1024ULL * ov) / span));
        }
        return 1024LL;
    };

    auto self_cov_gain = [&](uint32_t r) noexcept -> int64_t {
        if (subtree_meta_ == nullptr) return 1024LL;
        const uint32_t wr = std::max<uint32_t>(1u, get_subtree_meta(state.ids[r]).weight);
        return static_cast<int64_t>(wr) * 1024LL + static_cast<int64_t>(wr - 1u);
    };

    struct CsrAdj {
        uint32_t v;
        uint16_t id_q15;
        uint16_t pad;
    };
    canonicalize_and_dedup_edges(state.slot_edges, nthreads);
    std::vector<uint64_t> csr_off(count + 1, 0);
    for (const auto& e : state.slot_edges) {
        ++csr_off[e.u + 1];
        ++csr_off[e.v + 1];
    }
    for (size_t i = 0; i < count; ++i) csr_off[i + 1] += csr_off[i];
    std::vector<CsrAdj> csr_nbrs(csr_off[count]);
    {
        std::vector<uint64_t> cur = csr_off;
        for (const auto& e : state.slot_edges) {
            csr_nbrs[cur[e.u]++] = CsrAdj{e.v, e.id_q15, 0};
            csr_nbrs[cur[e.v]++] = CsrAdj{e.u, e.id_q15, 0};
        }
    }

    struct HeapItem {
        int64_t gain;
        uint32_t r;
        bool operator<(const HeapItem& o) const noexcept {
            return (gain != o.gain) ? (gain < o.gain) : (r > o.r);
        }
    };

    std::vector<uint8_t> covered(count, 0);
    std::vector<uint8_t> is_rep(count, 0);
    std::vector<uint32_t> assigned(count, 0);
    std::vector<int64_t> uncov_gain(count, 0);
    std::vector<uint32_t> rep_slots;
    std::vector<uint32_t> newly_cov;
    std::vector<HeapItem> heap(count);

    for (uint32_t r = 0; r < count; ++r) {
        int64_t g = self_cov_gain(r);
        for (uint64_t p = csr_off[r]; p < csr_off[r + 1]; ++p) {
            g += edge_cov_gain(r, csr_nbrs[p].v);
        }
        uncov_gain[r] = g;
        heap[r] = HeapItem{g, r};
    }
    std::make_heap(heap.begin(), heap.end());

    while (!heap.empty()) {
        std::pop_heap(heap.begin(), heap.end());
        const HeapItem top = heap.back();
        heap.pop_back();
        if (covered[top.r]) continue;

        const int64_t cur_g = uncov_gain[top.r];
        const HeapItem fresh{cur_g, top.r};
        if (!heap.empty() && fresh < heap.front()) {
            heap.push_back(fresh);
            std::push_heap(heap.begin(), heap.end());
            continue;
        }

        const uint32_t r = top.r;
        is_rep[r] = 1;
        rep_slots.push_back(r);

        newly_cov.clear();
        newly_cov.push_back(r);
        covered[r] = 1;
        assigned[r] = r;

        for (uint64_t p = csr_off[r]; p < csr_off[r + 1]; ++p) {
            const uint32_t m = csr_nbrs[p].v;
            if (!covered[m] && edge_cov_gain(r, m) > 0) {
                covered[m] = 1;
                assigned[m] = r;
                newly_cov.push_back(m);
            }
        }

        for (uint32_t c : newly_cov) {
            for (uint64_t p = csr_off[c]; p < csr_off[c + 1]; ++p) {
                const uint32_t x = csr_nbrs[p].v;
                if (!covered[x]) {
                    uncov_gain[x] -= edge_cov_gain(x, c);
                }
            }
        }
    }

    st.output_clusters = rep_slots.size();

    if (rep_slots.size() >= 2) {
        std::vector<uint64_t> rep_weight(count, 0);
        for (uint32_t u = 0; u < count; ++u) {
            const uint32_t w = (subtree_meta_ != nullptr)
                                   ? std::max<uint32_t>(1u, get_subtree_meta(state.ids[u]).weight)
                                   : 1u;
            rep_weight[assigned[u]] += w;
        }
        for (uint32_t u = 0; u < count; ++u) {
            if (is_rep[u]) continue;
            const uint32_t cur_r = assigned[u];
            const uint32_t wu = (subtree_meta_ != nullptr)
                                    ? std::max<uint32_t>(1u, get_subtree_meta(state.ids[u]).weight)
                                    : 1u;
            uint32_t best_r = cur_r;
            int best_safe = -1;
            uint16_t best_q = 0;
            uint64_t best_rw = 0;
            const uint32_t len_u = static_cast<uint32_t>(state.views[u].size());

            for (uint64_t p = csr_off[u]; p < csr_off[u + 1]; ++p) {
                const uint32_t r = csr_nbrs[p].v;
                if (!is_rep[r]) continue;
                const uint32_t len_r = static_cast<uint32_t>(state.views[r].size());
                if (!pass_length_gate(len_u, len_r, profile_.coverage, profile_.cov_mode)) continue;
                int safe = 1;
                if (subtree_meta_ != nullptr) {
                    const auto mu = get_subtree_meta(state.ids[u]);
                    uint64_t ov = 1;
                    uint64_t span = 1;
                    if (!subtree_mostly_fits(mu, len_u, len_r, ov, span)) {
                        safe = 0;
                    }
                }
                const uint16_t q = csr_nbrs[p].id_q15;
                const uint64_t eff_rw = (r == cur_r) ? rep_weight[r] : (rep_weight[r] + wu);
                if (safe > best_safe ||
                    (safe == best_safe && eff_rw > best_rw) ||
                    (safe == best_safe && eff_rw == best_rw && q > best_q)) {
                    best_safe = safe;
                    best_rw = eff_rw;
                    best_q = q;
                    best_r = r;
                }
            }
            if (best_r != cur_r) {
                rep_weight[cur_r] -= wu;
                rep_weight[best_r] += wu;
                assigned[u] = best_r;
            }
        }
    }

    out_assignments.reserve(out_assignments.size() + count);
    for (uint32_t u = 0; u < count; ++u) {
        out_assignments.emplace_back(state.ids[u], state.ids[assigned[u]]);
    }
    return st;
}

template <typename IdT>
GreedyClusterStats LocalGreedyClustererT<IdT>::finalize_basin_graph_set_cover(
    size_t threads,
    IBatchAligner* batch_aligner,
    GreedyClusterWorkspaceT<IdT>& ws,
    BasinGraphStateT<IdT>& state,
    std::vector<std::pair<IdT, IdT>>& out_assignments) const {
    std::vector<AlignPairTaskT<IdT>> extra_tasks;
    std::vector<BasinGraphPendingRef> extra_refs;
    GreedyClusterStats st = begin_basin_set_cover_collect_residual(
        0, threads, ws, state, extra_tasks, extra_refs, out_assignments);
    if (!state.needs_residual_pass) {
        return st;
    }

    const int nthreads = static_cast<int>(std::max<size_t>(1, threads));
    std::vector<AlignPairResult> eres(extra_tasks.size());
    if constexpr (sizeof(IdT) == 4) {
        if (batch_aligner != nullptr && extra_tasks.size() >= 64) {
            batch_aligner->align_batch(extra_tasks.data(), eres.data(), extra_tasks.size());
        } else {
            align::align_banded_batch_views_simd(
                extra_tasks.data(), eres.data(), extra_tasks.size(),
                [&](size_t k) noexcept {
                    return std::pair<std::string_view, std::string_view>{
                        state.views[extra_refs[k].u_slot], state.views[extra_refs[k].v_slot]};
                },
                profile_.similarity, profile_.coverage, profile_.cov_mode, FailSpanMode::None, nthreads);
        }
    } else {
        (void)batch_aligner;
        align::align_banded_batch_views_simd(
            extra_tasks.data(), eres.data(), extra_tasks.size(),
            [&](size_t k) noexcept {
                return std::pair<std::string_view, std::string_view>{
                    state.views[extra_refs[k].u_slot], state.views[extra_refs[k].v_slot]};
            },
            profile_.similarity, profile_.coverage, profile_.cov_mode, FailSpanMode::None, nthreads);
    }
    for (size_t k = 0; k < extra_tasks.size(); ++k) {
        if (eres[k].passed) {
            state.slot_edges.push_back(VerifiedEdge{
                extra_refs[k].u_slot, extra_refs[k].v_slot, pack_identity_q15(eres[k].identity), 0});
        }
    }

    const auto st2 = complete_basin_set_cover_after_residual(threads, state, out_assignments);
    st.output_clusters = st2.output_clusters;
    return st;
}

template <typename IdT>
GreedyClusterStats LocalGreedyClustererT<IdT>::cluster_basin_graph_set_cover(
    const IdT* member_ids,
    size_t count,
    const VerifiedEdgeT<IdT>* seed_edges,
    size_t num_seed_edges,
    size_t threads,
    IBatchAligner* batch_aligner,
    const NegativePairCache* neg_cache,
    GreedyClusterWorkspaceT<IdT>& ws,
    std::vector<std::pair<IdT, IdT>>& out_assignments,
    ProgressBar* progress) const {
    BasinGraphStateT<IdT> state;
    std::vector<AlignPairTaskT<IdT>> tasks;
    std::vector<BasinGraphPendingRef> refs;
    prepare_basin_graph(
        member_ids, count, seed_edges, num_seed_edges, 0, threads, neg_cache, ws, state, tasks, refs);

    if (!state.resolved_fast && !tasks.empty()) {
        state.local_dp_calls += tasks.size();
        const int nthreads = static_cast<int>(std::max<size_t>(1, threads));
        std::vector<AlignPairResult> res(tasks.size());
        if constexpr (sizeof(IdT) == 4) {
            if (batch_aligner != nullptr && tasks.size() >= 64) {
                batch_aligner->align_batch(tasks.data(), res.data(), tasks.size());
            } else {
                align::align_banded_batch_views_simd(
                    tasks.data(), res.data(), tasks.size(),
                    [&](size_t k) noexcept {
                        return std::pair<std::string_view, std::string_view>{
                            state.views[refs[k].u_slot], state.views[refs[k].v_slot]};
                    },
                    profile_.similarity, profile_.coverage, profile_.cov_mode, FailSpanMode::None, nthreads);
            }
        } else {
            (void)batch_aligner;
            align::align_banded_batch_views_simd(
                tasks.data(), res.data(), tasks.size(),
                [&](size_t k) noexcept {
                    return std::pair<std::string_view, std::string_view>{
                        state.views[refs[k].u_slot], state.views[refs[k].v_slot]};
                },
                profile_.similarity, profile_.coverage, profile_.cov_mode, FailSpanMode::None, nthreads);
        }
        for (size_t k = 0; k < tasks.size(); ++k) {
            if (res[k].passed) {
                state.slot_edges.push_back(VerifiedEdge{
                    refs[k].u_slot, refs[k].v_slot, pack_identity_q15(res[k].identity), 0});
            }
        }
    }

    const auto st = finalize_basin_graph_set_cover(threads, batch_aligner, ws, state, out_assignments);
    if (progress != nullptr) progress->add(count);
    return st;
}

template <typename IdT>
GreedyClusterStats LocalGreedyClustererT<IdT>::cluster_predecoded_basin_graph_set_cover(
    const IdT* sorted_ids,
    const std::string_view* views,
    size_t count,
    const VerifiedEdgeT<IdT>* seed_edges,
    size_t num_seed_edges,
    size_t threads,
    const NegativePairCache* neg_cache,
    GreedyClusterWorkspaceT<IdT>& ws,
    std::vector<std::pair<IdT, IdT>>& out_assignments) const {
    GreedyClusterStats st{};
    if (count == 0) return st;
    if (count == 1) {
        out_assignments.emplace_back(sorted_ids[0], sorted_ids[0]);
        st.groups_clustered = 1;
        st.sequences_clustered = 1;
        st.output_clusters = 1;
        return st;
    }

    if (try_resolve_star_from_predecoded(
            sorted_ids, views, count, seed_edges, num_seed_edges, out_assignments)) {
        st.groups_clustered = 1;
        st.sequences_clustered = count;
        st.output_clusters = 1;
        return st;
    }

    if (count <= kMicroGroupThreshold) {
        size_t total_chars = 0;
        for (size_t i = 0; i < count; ++i) total_chars += views[i].size();
        if (total_chars <= 65536) {
            return cluster_predecoded(
                sorted_ids, views, count, ws, out_assignments, seed_edges, num_seed_edges, neg_cache);
        }
    }

    BasinGraphStateT<IdT> state;
    state.ids.assign(sorted_ids, sorted_ids + count);
    state.arena.reset();
    state.arena.ensure_capacity(count * sizeof(std::string_view) + 4096);
    state.views = state.arena.template allocate<std::string_view>(count);
    for (size_t i = 0; i < count; ++i) state.views[i] = views[i];

    std::vector<AlignPairTaskT<IdT>> tasks;
    std::vector<BasinGraphPendingRef> refs;
    prepare_basin_graph_from_predecoded_state(
        count, seed_edges, num_seed_edges, 0, threads, neg_cache, ws, state, tasks, refs);

    if (!state.resolved_fast && !tasks.empty()) {
        state.local_dp_calls += tasks.size();
        const int nthreads = static_cast<int>(std::max<size_t>(1, threads));
        std::vector<AlignPairResult> res(tasks.size());
        align::align_banded_batch_views_simd(
            tasks.data(), res.data(), tasks.size(),
            [&](size_t k) noexcept {
                return std::pair<std::string_view, std::string_view>{
                    state.views[refs[k].u_slot], state.views[refs[k].v_slot]};
            },
            profile_.similarity, profile_.coverage, profile_.cov_mode, FailSpanMode::None, nthreads);
        for (size_t k = 0; k < tasks.size(); ++k) {
            if (res[k].passed) {
                state.slot_edges.push_back(VerifiedEdge{
                    refs[k].u_slot, refs[k].v_slot, pack_identity_q15(res[k].identity), 0});
            }
        }
    }

    return finalize_basin_graph_set_cover(threads, /*batch_aligner=*/nullptr, ws, state, out_assignments);
}

template <typename IdT>
GreedyClusterStats LocalGreedyClustererT<IdT>::cluster_predecoded_parallel(
    const IdT* sorted_ids,
    const std::string_view* views,
    size_t count,
    size_t threads,
    GreedyClusterWorkspaceT<IdT>& ws,
    std::vector<std::pair<IdT, IdT>>& out_assignments,
    const VerifiedEdgeT<IdT>* seed_edges,
    size_t num_seed_edges,
    const NegativePairCache* neg_cache) const {
    if (try_resolve_star_from_predecoded(
            sorted_ids, views, count, seed_edges, num_seed_edges, out_assignments)) {
        GreedyClusterStats st{};
        st.groups_clustered = 1;
        st.sequences_clustered = count;
        st.output_clusters = 1;
        return st;
    }
    if (count < 256 || threads <= 1 || profile_.fast_mode) {
        return cluster_predecoded(
            sorted_ids, views, count, ws, out_assignments, seed_edges, num_seed_edges, neg_cache);
    }
    GreedyClusterStats st{};
    st.groups_clustered = 1;
    st.sequences_clustered = count;
    const int nthreads = static_cast<int>(threads);
    const bool is_set_cover = (profile_.cluster_mode == ClusterMode::SetCover &&
                               profile_.cov_mode != CoverageMode::TargetShort);
    if (is_set_cover) {
        ws.sorted_ids.assign(sorted_ids, sorted_ids + count);
        ws.reordered_views.assign(views, views + count);
        reorder_by_centrality(ws.sorted_ids.data(), ws.reordered_views.data(), count, nthreads, ws);
        cluster_predecoded_simd_tiled(
            ws.sorted_ids.data(), ws.reordered_views.data(), count, threads, ws, st, out_assignments);
    } else {
        cluster_predecoded_simd_tiled(sorted_ids, views, count, threads, ws, st, out_assignments);
    }
    return st;
}

template <typename IdT>
void LocalGreedyClustererT<IdT>::cluster_macro_group(
    const IdT* sorted_ids,
    const std::string_view* views,
    size_t count,
    GreedyClusterWorkspaceT<IdT>& ws,
    GreedyClusterStats& st,
    std::vector<std::pair<IdT, IdT>>& out_assignments) const {
    size_t total_est_kmers = 0;
    for (size_t i = 0; i < count; ++i) {
        const size_t L = views[i].size();
        if (L > 4096) total_est_kmers += L / 4;
        else if (L > 1024) total_est_kmers += L / 2;
        else total_est_kmers += L;
    }
    const size_t init_target = std::min<size_t>(
        1ULL << 21,
        std::max<size_t>(4096, (profile_.similarity < 0.75f) ? (total_est_kmers * 2) : (total_est_kmers / 2)));
    size_t tab_cap = 4096;
    while (tab_cap < init_target) tab_cap <<= 1;
    size_t tab_mask = tab_cap - 1;

    if (ws.index_table.size() < tab_cap) {
        ws.index_table.assign(tab_cap, GreedyClusterWorkspace::HashBucket{});
    } else {
        for (uint32_t slot : ws.dirty_slots) {
            ws.index_table[slot] = GreedyClusterWorkspace::HashBucket{};
        }
    }
    ws.dirty_slots.clear();
    ws.posting_nodes.clear();
    ws.rep_indices.clear();
    ws.rep_member_counts.assign(count, 0);
    ws.rep_tier.assign(count, 0);
    ws.rep_hit_counts.assign(count, 0);
    ws.rep_diag_votes.assign(count, 0);
    ws.rep_anchor_diag.assign(count, 0);

    constexpr uint32_t kHubPromoteMembers  = 4;
    constexpr uint32_t kMegaPromoteMembers = 64;
    constexpr int kMaxMegaSteps   = 512;
    constexpr int kMaxHubSteps    = 128;
    constexpr int kMaxRecentSteps = 64;

    const bool use_spaced5 = (profile_.similarity < 0.48f);
    const bool use_spaced6 = !use_spaced5 && (profile_.alphabet_size <= 16);
    const uint8_t index_span = use_spaced5 ? 7 : (use_spaced6 ? 8 : 5);
    const uint8_t bits_per_aa = (use_spaced5 || use_spaced6) ? 4 : 5;
    const uint64_t win_mask = (1ULL << (index_span * bits_per_aa)) - 1ULL;
    const int32_t colinear_tol = std::max<int32_t>(16, profile_.band_width);
    const uint8_t* lut = profile_.alphabet_lut;

    auto extract_index_key = [&](uint64_t w) noexcept -> uint32_t {
        if (use_spaced5) {
            return static_cast<uint32_t>(
                (w & 0xFFu) | (((w >> 12) & 0xFu) << 8) | (((w >> 20) & 0xFFu) << 12));
        }
        if (!use_spaced6) return static_cast<uint32_t>(w);
        return static_cast<uint32_t>(
            (w & 0xFFFu) |
            (((w >> 16) & 0xFu) << 12) |
            (((w >> 24) & 0xFFu) << 16));
    };
    auto pass_window_complexity = [&](uint64_t w) noexcept -> bool {
        if (use_spaced5) {
            uint32_t m = 0;
            for (int s = 0; s < 7; ++s) m |= (1u << ((w >> (s * 4)) & 0xFu));
            return __builtin_popcount(m) >= 3;
        }
        if (!use_spaced6) return true;
        uint32_t m = 0;
        for (int s = 0; s < 8; ++s) m |= (1u << ((w >> (s * 4)) & 0xFu));
        return __builtin_popcount(m) >= 4;
    };
    auto kmer_sample_bits = [](uint32_t win) noexcept -> uint32_t {
        return static_cast<uint32_t>((static_cast<uint64_t>(win) * 0x9E3779B97F4A7C15ULL) >> 62);
    };

    auto rehash_double = [&]() {
        std::vector<GreedyClusterWorkspace::HashBucket> saved;
        saved.reserve(ws.dirty_slots.size());
        for (uint32_t slot : ws.dirty_slots) {
            saved.push_back(ws.index_table[slot]);
            ws.index_table[slot] = GreedyClusterWorkspace::HashBucket{};
        }
        ws.dirty_slots.clear();

        tab_cap <<= 1;
        tab_mask = tab_cap - 1;
        if (ws.index_table.size() < tab_cap) {
            ws.index_table.resize(tab_cap, GreedyClusterWorkspace::HashBucket{});
        }

        for (const auto& entry : saved) {
            size_t rh = ((static_cast<uint64_t>(entry.kmer_key) * 11400714819323198485ULL) >> 32) & tab_mask;
            while (ws.index_table[rh].kmer_key != UINT32_MAX) {
                rh = (rh + 1) & tab_mask;
            }
            ws.index_table[rh] = entry;
            ws.dirty_slots.push_back(static_cast<uint32_t>(rh));
        }
    };

    auto insert_into_tier = [&](uint32_t rep_slot_idx, std::string_view seq, uint8_t tier) {
        const uint8_t eff_tier = enable_hub_tiers_ ? tier : 0;
        ws.rep_tier[rep_slot_idx] = eff_tier;
        const uint16_t rep_stride = (seq.size() > 4096) ? 4u : ((seq.size() > 1024) ? 2u : 1u);
        const uint32_t sample_mask = rep_stride - 1u;
        uint64_t raw_win = 0;
        uint32_t run = 0;
        for (size_t p = 0; p < seq.size(); ++p) {
            const uint8_t c = lut[static_cast<unsigned char>(seq[p])];
            if (c == kInvalidResidue) {
                run = 0;
                raw_win = 0;
                continue;
            }
            raw_win = ((raw_win << bits_per_aa) | c) & win_mask;
            if (++run >= index_span) {
                if (!pass_window_complexity(raw_win)) continue;
                const uint32_t win = extract_index_key(raw_win);
                if ((kmer_sample_bits(win) & sample_mask) != 0) continue;
                const size_t start_pos = p + 1 - index_span;

                size_t h = ((static_cast<uint64_t>(win) * 11400714819323198485ULL) >> 32) & tab_mask;
                while (ws.index_table[h].kmer_key != UINT32_MAX &&
                       ws.index_table[h].kmer_key != win) {
                    h = (h + 1) & tab_mask;
                }
                if (ws.index_table[h].kmer_key == UINT32_MAX) {
                    if ((ws.dirty_slots.size() + 1) * 2 >= tab_cap) {
                        rehash_double();
                        h = ((static_cast<uint64_t>(win) * 11400714819323198485ULL) >> 32) & tab_mask;
                        while (ws.index_table[h].kmer_key != UINT32_MAX) {
                            h = (h + 1) & tab_mask;
                        }
                    }
                    ws.index_table[h].kmer_key = win;
                    ws.dirty_slots.push_back(static_cast<uint32_t>(h));
                }
                auto& bkt = ws.index_table[h];
                uint32_t& head_ref = (eff_tier == 2) ? bkt.mega_head
                                                     : ((eff_tier == 1) ? bkt.hub_head : bkt.recent_head);
                if (head_ref != UINT32_MAX && ws.posting_nodes[head_ref].rep_idx == rep_slot_idx) {
                    continue;
                }
                const uint32_t node_id = static_cast<uint32_t>(ws.posting_nodes.size());
                ws.posting_nodes.push_back(GreedyClusterWorkspace::PostingNode{
                    rep_slot_idx,
                    static_cast<uint16_t>(std::min<size_t>(65534, start_pos)),
                    rep_stride,
                    head_ref});
                head_ref = node_id;
            }
        }
    };

    const bool is_set_cover = (profile_.cluster_mode == ClusterMode::SetCover &&
                               profile_.cov_mode != CoverageMode::TargetShort);

    for (size_t i = 0; i < count; ++i) {
        const std::string_view seq_i = views[i];
        const uint32_t len_i = static_cast<uint32_t>(seq_i.size());
        uint32_t assigned_r_slot = UINT32_MAX;

        if (!ws.rep_indices.empty() && len_i >= index_span) {
            ws.touched_reps.clear();
            const uint16_t q_stride = (len_i > 4096) ? 4u : ((len_i > 2048) ? 2u : 1u);
            const uint32_t q_sample_mask = q_stride - 1u;
            uint64_t raw_win = 0;
            uint32_t run = 0;

            auto accumulate_tier_list = [&](uint32_t head_idx,
                                            uint8_t expected_tier,
                                            int max_steps,
                                            int32_t q_pos) {
                uint32_t node_idx = head_idx;
                int steps = 0;
                while (node_idx != UINT32_MAX && steps < max_steps) {
                    const auto& nd = ws.posting_nodes[node_idx];
                    const uint32_t r_slot = nd.rep_idx;
                    if (ws.rep_tier[r_slot] != expected_tier) {
                        node_idx = nd.next;
                        continue;
                    }
                    const uint32_t len_r = static_cast<uint32_t>(views[r_slot].size());
                    if (!pass_length_gate(len_i, len_r, profile_.coverage, profile_.cov_mode)) {
                        if (!is_set_cover && profile_.cov_mode != CoverageMode::TargetShort) {
                            if (expected_tier == 0 ||
                                !pass_length_gate(len_i,
                                                  static_cast<uint32_t>(static_cast<float>(len_r) * profile_.coverage),
                                                  profile_.coverage, profile_.cov_mode)) {
                                break;
                            }
                        }
                        node_idx = nd.next;
                        continue;
                    }
                    const uint16_t eff_w = std::max<uint16_t>(nd.weight, q_stride);
                    const int32_t d = q_pos - static_cast<int32_t>(nd.pos16);
                    if (ws.rep_hit_counts[r_slot] == 0) {
                        ws.touched_reps.push_back(r_slot);
                        ws.rep_anchor_diag[r_slot] = d;
                        ws.rep_diag_votes[r_slot] = 1;
                        ws.rep_hit_counts[r_slot] = eff_w;
                    } else if (std::abs(d - ws.rep_anchor_diag[r_slot]) <= colinear_tol) {
                        if (ws.rep_diag_votes[r_slot] < 65535) ++ws.rep_diag_votes[r_slot];
                        ws.rep_hit_counts[r_slot] = static_cast<uint16_t>(
                            std::min<uint32_t>(65535u, static_cast<uint32_t>(ws.rep_hit_counts[r_slot]) + eff_w));
                    } else if (ws.rep_diag_votes[r_slot] <= 1) {
                        ws.rep_anchor_diag[r_slot] = d;
                        ws.rep_diag_votes[r_slot] = 1;
                    } else {
                        --ws.rep_diag_votes[r_slot];
                    }
                    node_idx = nd.next;
                    ++steps;
                }
            };

            for (size_t p = 0; p < seq_i.size(); ++p) {
                const uint8_t c = lut[static_cast<unsigned char>(seq_i[p])];
                if (c == kInvalidResidue) {
                    run = 0;
                    raw_win = 0;
                    continue;
                }
                raw_win = ((raw_win << bits_per_aa) | c) & win_mask;
                if (++run >= index_span) {
                    if (!pass_window_complexity(raw_win)) continue;
                    const uint32_t win = extract_index_key(raw_win);
                    if ((kmer_sample_bits(win) & q_sample_mask) != 0) continue;
                    const int32_t q_pos = static_cast<int32_t>(p + 1 - index_span);

                    size_t h = ((static_cast<uint64_t>(win) * 11400714819323198485ULL) >> 32) & tab_mask;
                    while (ws.index_table[h].kmer_key != UINT32_MAX) {
                        if (ws.index_table[h].kmer_key == win) {
                            const auto& bkt = ws.index_table[h];
                            if (enable_hub_tiers_) {
                                accumulate_tier_list(bkt.mega_head, 2, kMaxMegaSteps, q_pos);
                                accumulate_tier_list(bkt.hub_head, 1, kMaxHubSteps, q_pos);
                            }
                            accumulate_tier_list(
                                bkt.recent_head, 0, enable_hub_tiers_ ? kMaxRecentSteps : 96, q_pos);
                            break;
                        }
                        h = (h + 1) & tab_mask;
                    }
                }
            }

            const uint16_t min_hits = (profile_.similarity >= 0.85f)
                                          ? static_cast<uint16_t>(std::clamp<int>(static_cast<int>(len_i) / 60, 1, 8))
                                          : uint16_t{1};

            ws.candidates.clear();
            for (uint32_t r_slot : ws.touched_reps) {
                const uint16_t hits = ws.rep_hit_counts[r_slot];
                ws.rep_hit_counts[r_slot] = 0;
                ws.rep_diag_votes[r_slot] = 0;
                if (hits >= min_hits) {
                    ws.candidates.push_back(GreedyClusterWorkspace::CandHit{
                        r_slot, hits, static_cast<int16_t>(std::clamp(ws.rep_anchor_diag[r_slot], -32767, 32767))});
                }
            }

            if (!ws.candidates.empty()) {
                constexpr size_t kMaxCands = 8;
                if (ws.candidates.size() > kMaxCands) {
                    std::partial_sort(ws.candidates.begin(), ws.candidates.begin() + kMaxCands, ws.candidates.end(),
                                      [](const GreedyClusterWorkspace::CandHit& a,
                                         const GreedyClusterWorkspace::CandHit& b) {
                                          return (a.hits != b.hits) ? (a.hits > b.hits) : (a.rep_idx < b.rep_idx);
                                      });
                    ws.candidates.resize(kMaxCands);
                } else {
                    std::sort(ws.candidates.begin(), ws.candidates.end(),
                              [](const GreedyClusterWorkspace::CandHit& a,
                                 const GreedyClusterWorkspace::CandHit& b) {
                                  return (a.hits != b.hits) ? (a.hits > b.hits) : (a.rep_idx < b.rep_idx);
                              });
                }
                const uint32_t best_hits = ws.candidates[0].hits;
                auto is_strong_cand = [&](const GreedyClusterWorkspace::CandHit& c) noexcept -> bool {
                    return (static_cast<uint32_t>(c.hits) * 4u >= best_hits * 3u) ||
                           (ws.rep_tier[c.rep_idx] == 2 && static_cast<uint32_t>(c.hits) * 2u >= best_hits);
                };
                std::sort(ws.candidates.begin(), ws.candidates.end(),
                          [&](const GreedyClusterWorkspace::CandHit& a,
                             const GreedyClusterWorkspace::CandHit& b) {
                              const bool sa = is_strong_cand(a);
                              const bool sb = is_strong_cand(b);
                              if (sa != sb) return sa;
                              if (sa) return a.rep_idx < b.rep_idx;
                              return (a.hits != b.hits) ? (a.hits > b.hits) : (a.rep_idx < b.rep_idx);
                          });

                for (const auto& ch : ws.candidates) {
                    const uint32_t r_slot = ch.rep_idx;
                    const std::string_view seq_r = views[r_slot];
                    const int32_t diag = ws.rep_anchor_diag[r_slot];

                    const auto diag_eval = align::evaluate_anchor_diagonal(seq_i, seq_r, diag, profile_);
                    if (diag_eval.decision == align::DiagDecision::AcceptUngapped) {
                        assigned_r_slot = r_slot;
                        break;
                    }
                    if (diag_eval.decision == align::DiagDecision::Reject &&
                        ch.hits < std::max<uint32_t>(5u, len_i / 100u)) {
                        continue;
                    }
                    const size_t cp = ws.arena.checkpoint();
                    const auto sw = eval_gapped_or_fast(
                        seq_i, seq_r, diag, profile_, ws.arena, st.banded_alignments);
                    ws.arena.rewind(cp);
                    if (sw.passed) {
                        assigned_r_slot = r_slot;
                        break;
                    }
                }
            }
        }

        if (assigned_r_slot == UINT32_MAX) {
            const uint32_t my_slot = static_cast<uint32_t>(i);
            ws.rep_indices.push_back(my_slot);
            ws.rep_member_counts[my_slot] = 1;
            insert_into_tier(my_slot, seq_i, 0);
            assigned_r_slot = my_slot;
            ++st.output_clusters;
        } else {
            const uint32_t mc = ++ws.rep_member_counts[assigned_r_slot];
            if (enable_hub_tiers_) {
                if (mc >= kMegaPromoteMembers && ws.rep_tier[assigned_r_slot] < 2) {
                    insert_into_tier(assigned_r_slot, views[assigned_r_slot], 2);
                } else if (mc >= kHubPromoteMembers && ws.rep_tier[assigned_r_slot] < 1) {
                    insert_into_tier(assigned_r_slot, views[assigned_r_slot], 1);
                }
            }
        }
        out_assignments.emplace_back(sorted_ids[i], sorted_ids[assigned_r_slot]);
    }
}

template <typename IdT>
GreedyClusterStats LocalGreedyClustererT<IdT>::cluster_group_parallel(
    const IdT* member_ids,
    size_t count,
    size_t threads,
    GreedyClusterWorkspaceT<IdT>& ws,
    std::vector<std::pair<IdT, IdT>>& out_assignments,
    ProgressBar* progress) const {
    if (count < 256 || threads <= 1) {
        const auto st = cluster_group(member_ids, count, ws, out_assignments);
        if (progress != nullptr) progress->add(count);
        return st;
    }

    GreedyClusterStats st{};
    st.groups_clustered = 1;
    st.sequences_clustered = count;
    const int nthreads = static_cast<int>(threads);

    sort_ids_desc_length(*provider_, member_ids, count, ws.sorted_ids, nthreads, 4096);

    ws.arena.reset();
    size_t total_chars = 0;
    for (size_t i = 0; i < count; ++i) {
        total_chars += provider_->length(ws.sorted_ids[i]);
    }
    ws.arena.ensure_capacity(total_chars + count * sizeof(char*) + count * sizeof(std::string_view) +
                             (4ULL * 1024 * 1024));
    std::string_view* views = ws.arena.template allocate<std::string_view>(count);
    provider_->fetch_into_arena(
        ws.sorted_ids.data(), count, ws.arena, views, ws.aastore_id_scratch, /*input_sorted=*/false, threads);

    const bool is_set_cover = (profile_.cluster_mode == ClusterMode::SetCover &&
                               profile_.cov_mode != CoverageMode::TargetShort);
    if (is_set_cover) {
        reorder_by_centrality(ws.sorted_ids.data(), views, count, nthreads, ws);
    }

    if (!profile_.fast_mode) {
        cluster_predecoded_simd_tiled(
            ws.sorted_ids.data(), views, count, threads, ws, st, out_assignments, progress);
        return st;
    }

    ws.sig_lo.resize(count);
    ws.sig_hi.resize(count);
    #pragma omp parallel for schedule(static) num_threads(nthreads)
    for (size_t i = 0; i < count; ++i) {
        compute_sig128(views[i], profile_.alphabet_lut, ws.sig_lo[i], ws.sig_hi[i]);
    }

    size_t total_est_kmers = 0;
    for (size_t i = 0; i < count; ++i) {
        const size_t L = views[i].size();
        if (L > 4096) total_est_kmers += L / 4;
        else if (L > 1024) total_est_kmers += L / 2;
        else total_est_kmers += L;
    }
    const size_t init_target = std::min<size_t>(
        1ULL << 24,
        std::max<size_t>(4096, (profile_.similarity < 0.75f) ? (total_est_kmers * 2) : (total_est_kmers / 2)));
    size_t tab_cap = 4096;
    while (tab_cap < init_target) tab_cap <<= 1;
    size_t tab_mask = tab_cap - 1;

    if (ws.index_table.size() < tab_cap) {
        ws.index_table.assign(tab_cap, GreedyClusterWorkspace::HashBucket{});
    } else if (ws.dirty_slots.size() >= 16384) {
        #pragma omp parallel for schedule(static) num_threads(nthreads)
        for (size_t k = 0; k < ws.dirty_slots.size(); ++k) {
            ws.index_table[ws.dirty_slots[k]] = GreedyClusterWorkspace::HashBucket{};
        }
    } else {
        for (uint32_t slot : ws.dirty_slots) {
            ws.index_table[slot] = GreedyClusterWorkspace::HashBucket{};
        }
    }
    ws.dirty_slots.clear();
    ws.posting_nodes.clear();
    ws.rep_indices.clear();
    ws.rep_member_counts.assign(count, 0);
    ws.rep_tier.assign(count, 0);

    constexpr uint32_t kHubPromoteMembers  = 4;
    constexpr uint32_t kMegaPromoteMembers = 64;
    constexpr int kMaxMegaSteps   = 512;
    constexpr int kMaxHubSteps    = 128;
    constexpr int kMaxRecentSteps = 64;

    const bool use_spaced5 = (profile_.similarity < 0.48f);
    const bool use_spaced6 = !use_spaced5 && (profile_.alphabet_size <= 16);
    const uint8_t index_span = use_spaced5 ? 7 : (use_spaced6 ? 8 : 5);
    const uint8_t bits_per_aa = (use_spaced5 || use_spaced6) ? 4 : 5;
    const uint64_t win_mask = (1ULL << (index_span * bits_per_aa)) - 1ULL;
    const int32_t colinear_tol = std::max<int32_t>(16, profile_.band_width);
    const uint8_t* lut = profile_.alphabet_lut;
    const float min_sig_ratio =
        (profile_.similarity >= 0.85f) ? 0.45f : ((profile_.similarity < 0.48f) ? 0.12f : 0.20f);

    auto extract_index_key = [&](uint64_t w) noexcept -> uint32_t {
        if (use_spaced5) {
            return static_cast<uint32_t>(
                (w & 0xFFu) | (((w >> 12) & 0xFu) << 8) | (((w >> 20) & 0xFFu) << 12));
        }
        if (!use_spaced6) return static_cast<uint32_t>(w);
        return static_cast<uint32_t>(
            (w & 0xFFFu) | (((w >> 16) & 0xFu) << 12) | (((w >> 24) & 0xFFu) << 16));
    };
    auto pass_window_complexity = [&](uint64_t w) noexcept -> bool {
        if (use_spaced5) {
            uint32_t m = 0;
            for (int s = 0; s < 7; ++s) m |= (1u << ((w >> (s * 4)) & 0xFu));
            return __builtin_popcount(m) >= 3;
        }
        if (!use_spaced6) return true;
        uint32_t m = 0;
        for (int s = 0; s < 8; ++s) m |= (1u << ((w >> (s * 4)) & 0xFu));
        return __builtin_popcount(m) >= 4;
    };

    auto kmer_sample_bits = [](uint32_t win) noexcept -> uint32_t {
        return static_cast<uint32_t>((static_cast<uint64_t>(win) * 0x9E3779B97F4A7C15ULL) >> 62);
    };

    auto rehash_double = [&]() {
        std::vector<GreedyClusterWorkspace::HashBucket> saved;
        saved.reserve(ws.dirty_slots.size());
        for (uint32_t slot : ws.dirty_slots) {
            saved.push_back(ws.index_table[slot]);
            ws.index_table[slot] = GreedyClusterWorkspace::HashBucket{};
        }
        ws.dirty_slots.clear();
        tab_cap <<= 1;
        tab_mask = tab_cap - 1;
        if (ws.index_table.size() < tab_cap) {
            ws.index_table.resize(tab_cap, GreedyClusterWorkspace::HashBucket{});
        }
        for (const auto& entry : saved) {
            size_t rh = ((static_cast<uint64_t>(entry.kmer_key) * 11400714819323198485ULL) >> 32) & tab_mask;
            while (ws.index_table[rh].kmer_key != UINT32_MAX) rh = (rh + 1) & tab_mask;
            ws.index_table[rh] = entry;
            ws.dirty_slots.push_back(static_cast<uint32_t>(rh));
        }
    };

    auto insert_into_tier = [&](uint32_t rep_slot_idx, std::string_view seq, uint8_t tier) {
        const uint8_t eff_tier = enable_hub_tiers_ ? tier : 0;
        ws.rep_tier[rep_slot_idx] = eff_tier;
        const uint16_t rep_stride = (seq.size() > 4096) ? 4u : ((seq.size() > 1024) ? 2u : 1u);
        const uint32_t sample_mask = rep_stride - 1u;
        uint64_t raw_win = 0;
        uint32_t run = 0;
        for (size_t p = 0; p < seq.size(); ++p) {
            const uint8_t c = lut[static_cast<unsigned char>(seq[p])];
            if (c == kInvalidResidue) { run = 0; raw_win = 0; continue; }
            raw_win = ((raw_win << bits_per_aa) | c) & win_mask;
            if (++run >= index_span) {
                if (!pass_window_complexity(raw_win)) continue;
                const uint32_t win = extract_index_key(raw_win);
                if ((kmer_sample_bits(win) & sample_mask) != 0) continue;
                const size_t start_pos = p + 1 - index_span;

                size_t h = ((static_cast<uint64_t>(win) * 11400714819323198485ULL) >> 32) & tab_mask;
                while (ws.index_table[h].kmer_key != UINT32_MAX && ws.index_table[h].kmer_key != win) {
                    h = (h + 1) & tab_mask;
                }
                if (ws.index_table[h].kmer_key == UINT32_MAX) {
                    if ((ws.dirty_slots.size() + 1) * 2 >= tab_cap) {
                        rehash_double();
                        h = ((static_cast<uint64_t>(win) * 11400714819323198485ULL) >> 32) & tab_mask;
                        while (ws.index_table[h].kmer_key != UINT32_MAX) h = (h + 1) & tab_mask;
                    }
                    ws.index_table[h].kmer_key = win;
                    ws.dirty_slots.push_back(static_cast<uint32_t>(h));
                }
                auto& bkt = ws.index_table[h];
                uint32_t& head_ref = (eff_tier == 2) ? bkt.mega_head
                                                     : ((eff_tier == 1) ? bkt.hub_head : bkt.recent_head);
                if (head_ref != UINT32_MAX && ws.posting_nodes[head_ref].rep_idx == rep_slot_idx) continue;
                const uint32_t node_id = static_cast<uint32_t>(ws.posting_nodes.size());
                ws.posting_nodes.push_back(GreedyClusterWorkspace::PostingNode{
                    rep_slot_idx,
                    static_cast<uint16_t>(std::min<size_t>(65534, start_pos)),
                    rep_stride,
                    head_ref});
                head_ref = node_id;
            }
        }
    };

    auto match_pair_direct = [&](uint32_t qi, uint32_t r_slot, ScratchArena& arena, uint64_t& dp_cnt) -> bool {
        const std::string_view seq_i = views[qi];
        const std::string_view seq_r = views[r_slot];
        if (!pass_length_gate(static_cast<uint32_t>(seq_i.size()),
                              static_cast<uint32_t>(seq_r.size()),
                              profile_.coverage, profile_.cov_mode)) {
            return false;
        }
        const int bits_i = __builtin_popcountll(ws.sig_lo[qi]) + __builtin_popcountll(ws.sig_hi[qi]);
        const int bits_r = __builtin_popcountll(ws.sig_lo[r_slot]) + __builtin_popcountll(ws.sig_hi[r_slot]);
        const int min_bits = std::min(bits_i, bits_r);
        if (min_bits >= 8) {
            const int inter = __builtin_popcountll(ws.sig_lo[qi] & ws.sig_lo[r_slot]) +
                              __builtin_popcountll(ws.sig_hi[qi] & ws.sig_hi[r_slot]);
            if (static_cast<float>(inter) < min_sig_ratio * static_cast<float>(min_bits)) return false;
        }
        const size_t cp = arena.checkpoint();
        const int32_t diag = align::estimate_best_diagonal(seq_i, seq_r, arena, lut);
        const auto de = align::evaluate_anchor_diagonal(seq_i, seq_r, diag, profile_);
        if (de.decision == align::DiagDecision::AcceptUngapped) {
            arena.rewind(cp);
            return true;
        }
        if (de.decision == align::DiagDecision::NeedBandedDp) {
            const auto sw = eval_gapped_or_fast(
                seq_i, seq_r, diag, profile_, arena, dp_cnt);
            arena.rewind(cp);
            return sw.passed;
        }
        arena.rewind(cp);
        return false;
    };

    if (ws.par_threads.size() < static_cast<size_t>(nthreads)) {
        ws.par_threads.resize(static_cast<size_t>(nthreads));
    }
    #pragma omp parallel num_threads(nthreads)
    {
        ws.par_threads[static_cast<size_t>(omp_get_thread_num())].ensure_size(count);
    }

    std::vector<uint32_t> assigned_slot(count, UINT32_MAX);
    std::vector<uint32_t> survivors;
    survivors.reserve(1024);
    std::vector<uint32_t> first_intra_hit;
    std::vector<uint8_t> intra_is_rep;
    ScratchArena fallback_arena(512ULL * 1024);

    constexpr size_t kSurvTabSize = 8192;
    struct SurvNode {
        uint16_t sj;
        uint16_t pos16;
        uint32_t kmer_key;
        uint32_t next;
    };
    std::vector<uint32_t> surv_head(kSurvTabSize, UINT32_MAX);
    std::vector<uint32_t> surv_dirty;
    surv_dirty.reserve(kSurvTabSize);
    std::vector<SurvNode> surv_nodes;
    surv_nodes.reserve(65536);

    const size_t tile_size = (count >= 16384) ? 512 : 256;
    uint64_t total_dp = 0;

    for (size_t b_start = 0; b_start < count; b_start += tile_size) {
        const size_t b_end = std::min<size_t>(count, b_start + tile_size);
        const size_t tile_n = b_end - b_start;

        if (!ws.rep_indices.empty()) {
            #pragma omp parallel num_threads(nthreads) reduction(+:total_dp)
            {
                auto& tw = ws.par_threads[static_cast<size_t>(omp_get_thread_num())];
                #pragma omp for schedule(dynamic, 4)
                for (size_t k = 0; k < tile_n; ++k) {
                    const size_t i = b_start + k;
                    const std::string_view seq_i = views[i];
                    const uint32_t len_i = static_cast<uint32_t>(seq_i.size());
                    if (len_i < index_span) continue;

                    tw.touched.clear();
                    const uint16_t q_stride = (len_i > 4096) ? 4u : ((len_i > 2048) ? 2u : 1u);
                    const uint32_t q_sample_mask = q_stride - 1u;
                    uint64_t raw_win = 0;
                    uint32_t run = 0;

                    auto accumulate_tier_list = [&](uint32_t head_idx,
                                                    uint8_t expected_tier,
                                                    int max_steps,
                                                    int32_t q_pos) {
                        uint32_t node_idx = head_idx;
                        int steps = 0;
                        while (node_idx != UINT32_MAX && steps < max_steps) {
                            const auto& nd = ws.posting_nodes[node_idx];
                            const uint32_t r_slot = nd.rep_idx;
                            if (ws.rep_tier[r_slot] != expected_tier) {
                                node_idx = nd.next;
                                continue;
                            }
                            const uint32_t len_r = static_cast<uint32_t>(views[r_slot].size());
                            if (!pass_length_gate(len_i, len_r, profile_.coverage, profile_.cov_mode)) {
                                if (!is_set_cover && profile_.cov_mode != CoverageMode::TargetShort) {
                                    if (expected_tier == 0 ||
                                        !pass_length_gate(
                                            len_i,
                                            static_cast<uint32_t>(static_cast<float>(len_r) * profile_.coverage),
                                            profile_.coverage, profile_.cov_mode)) {
                                        break;
                                    }
                                }
                                node_idx = nd.next;
                                continue;
                            }
                            const uint16_t eff_w = std::max<uint16_t>(nd.weight, q_stride);
                            const int32_t d = q_pos - static_cast<int32_t>(nd.pos16);
                            if (tw.hit_counts[r_slot] == 0) {
                                tw.touched.push_back(r_slot);
                                tw.anchor_diag[r_slot] = d;
                                tw.diag_votes[r_slot] = 1;
                                tw.hit_counts[r_slot] = eff_w;
                            } else if (std::abs(d - tw.anchor_diag[r_slot]) <= colinear_tol) {
                                if (tw.diag_votes[r_slot] < 65535) ++tw.diag_votes[r_slot];
                                tw.hit_counts[r_slot] = static_cast<uint16_t>(
                                    std::min<uint32_t>(65535u, static_cast<uint32_t>(tw.hit_counts[r_slot]) + eff_w));
                            } else if (tw.diag_votes[r_slot] <= 1) {
                                tw.anchor_diag[r_slot] = d;
                                tw.diag_votes[r_slot] = 1;
                            } else {
                                --tw.diag_votes[r_slot];
                            }
                            node_idx = nd.next;
                            ++steps;
                        }
                    };

                    for (size_t p = 0; p < seq_i.size(); ++p) {
                        const uint8_t c = lut[static_cast<unsigned char>(seq_i[p])];
                        if (c == kInvalidResidue) { run = 0; raw_win = 0; continue; }
                        raw_win = ((raw_win << bits_per_aa) | c) & win_mask;
                        if (++run >= index_span) {
                            if (!pass_window_complexity(raw_win)) continue;
                            const uint32_t win = extract_index_key(raw_win);
                            if ((kmer_sample_bits(win) & q_sample_mask) != 0) continue;
                            const int32_t q_pos = static_cast<int32_t>(p + 1 - index_span);

                            size_t h = ((static_cast<uint64_t>(win) * 11400714819323198485ULL) >> 32) & tab_mask;
                            while (ws.index_table[h].kmer_key != UINT32_MAX) {
                                if (ws.index_table[h].kmer_key == win) {
                                    const auto& bkt = ws.index_table[h];
                                    if (enable_hub_tiers_) {
                                        accumulate_tier_list(bkt.mega_head, 2, kMaxMegaSteps, q_pos);
                                        accumulate_tier_list(bkt.hub_head, 1, kMaxHubSteps, q_pos);
                                    }
                                    accumulate_tier_list(
                                        bkt.recent_head, 0, enable_hub_tiers_ ? kMaxRecentSteps : 96, q_pos);
                                    break;
                                }
                                h = (h + 1) & tab_mask;
                            }
                        }
                    }

                    const uint16_t min_hits = (profile_.similarity >= 0.85f)
                                                  ? static_cast<uint16_t>(std::clamp<int>(static_cast<int>(len_i) / 35, 1, 16))
                                                  : uint16_t{2};
                    tw.cands.clear();
                    for (uint32_t r_slot : tw.touched) {
                        const uint16_t hits = tw.hit_counts[r_slot];
                        tw.hit_counts[r_slot] = 0;
                        tw.diag_votes[r_slot] = 0;
                        if (hits >= min_hits) {
                            tw.cands.push_back(GreedyClusterWorkspace::CandHit{
                                r_slot, hits, static_cast<int16_t>(std::clamp(tw.anchor_diag[r_slot], -32767, 32767))});
                        }
                    }
                    if (tw.cands.empty()) continue;

                    constexpr size_t kMaxCands = 8;
                    if (tw.cands.size() > kMaxCands) {
                        std::partial_sort(tw.cands.begin(), tw.cands.begin() + kMaxCands, tw.cands.end(),
                                          [](const GreedyClusterWorkspace::CandHit& a,
                                             const GreedyClusterWorkspace::CandHit& b) {
                                              return (a.hits != b.hits) ? (a.hits > b.hits) : (a.rep_idx < b.rep_idx);
                                          });
                        tw.cands.resize(kMaxCands);
                    } else {
                        std::sort(tw.cands.begin(), tw.cands.end(),
                                  [](const GreedyClusterWorkspace::CandHit& a,
                                     const GreedyClusterWorkspace::CandHit& b) {
                                      return (a.hits != b.hits) ? (a.hits > b.hits) : (a.rep_idx < b.rep_idx);
                                  });
                    }
                    const uint32_t best_hits = tw.cands[0].hits;
                    auto is_strong_cand = [&](const GreedyClusterWorkspace::CandHit& c) noexcept -> bool {
                        return (static_cast<uint32_t>(c.hits) * 4u >= best_hits * 3u) ||
                               (ws.rep_tier[c.rep_idx] == 2 && static_cast<uint32_t>(c.hits) * 2u >= best_hits);
                    };
                    std::sort(tw.cands.begin(), tw.cands.end(),
                              [&](const GreedyClusterWorkspace::CandHit& a,
                                 const GreedyClusterWorkspace::CandHit& b) {
                                  const bool sa = is_strong_cand(a);
                                  const bool sb = is_strong_cand(b);
                                  if (sa != sb) return sa;
                                  if (sa) return a.rep_idx < b.rep_idx;
                                  return (a.hits != b.hits) ? (a.hits > b.hits) : (a.rep_idx < b.rep_idx);
                              });

                    for (const auto& ch : tw.cands) {
                        const uint32_t r_slot = ch.rep_idx;
                        const std::string_view seq_r = views[r_slot];
                        const int32_t diag = tw.anchor_diag[r_slot];
                        const auto de = align::evaluate_anchor_diagonal(seq_i, seq_r, diag, profile_);
                        if (de.decision == align::DiagDecision::AcceptUngapped) {
                            assigned_slot[i] = r_slot;
                            break;
                        }
                        if (de.decision == align::DiagDecision::Reject &&
                            ch.hits < std::max<uint32_t>(5u, len_i / 100u)) {
                            continue;
                        }
                        uint64_t loc_dp = 0;
                        const size_t cp = tw.arena.checkpoint();
                        const auto sw = eval_gapped_or_fast(
                            seq_i, seq_r, diag, profile_, tw.arena, loc_dp);
                        tw.arena.rewind(cp);
                        total_dp += loc_dp;
                        if (sw.passed) {
                            assigned_slot[i] = r_slot;
                            break;
                        }
                    }
                }
            }
        }

        survivors.clear();
        for (size_t i = b_start; i < b_end; ++i) {
            const uint32_t r_slot = assigned_slot[i];
            if (r_slot == UINT32_MAX) {
                survivors.push_back(static_cast<uint32_t>(i));
            } else {
                const uint32_t mc = ++ws.rep_member_counts[r_slot];
                if (enable_hub_tiers_) {
                    if (mc >= kMegaPromoteMembers && ws.rep_tier[r_slot] < 2) {
                        insert_into_tier(r_slot, views[r_slot], 2);
                    } else if (mc >= kHubPromoteMembers && ws.rep_tier[r_slot] < 1) {
                        insert_into_tier(r_slot, views[r_slot], 1);
                    }
                }
            }
        }
        const size_t num_surv = survivors.size();
        if (num_surv == 0) {
            if (progress != nullptr) progress->add(tile_n);
            continue;
        }

        first_intra_hit.assign(num_surv, UINT32_MAX);
        intra_is_rep.assign(num_surv, 0);

        if (num_surv > 1 && num_surv <= 16) {
            #pragma omp parallel num_threads(nthreads) reduction(+:total_dp)
            {
                auto& tw = ws.par_threads[static_cast<size_t>(omp_get_thread_num())];
                #pragma omp for schedule(dynamic, 1)
                for (size_t si = 1; si < num_surv; ++si) {
                    const uint32_t qi = survivors[si];
                    uint64_t local_dp = 0;
                    for (size_t sj = 0; sj < si; ++sj) {
                        if (match_pair_direct(qi, survivors[sj], tw.arena, local_dp)) {
                            first_intra_hit[si] = static_cast<uint32_t>(sj);
                            break;
                        }
                    }
                    total_dp += local_dp;
                }
            }
        } else if (num_surv > 16) {
            for (uint32_t sl : surv_dirty) surv_head[sl] = UINT32_MAX;
            surv_dirty.clear();
            surv_nodes.clear();

            for (size_t rev = num_surv - 1; rev > 0; --rev) {
                const uint16_t sj = static_cast<uint16_t>(rev - 1);
                const std::string_view seq_s = views[survivors[sj]];
                const uint32_t s_sample_mask = (seq_s.size() > 4096) ? 3u : ((seq_s.size() > 1024) ? 1u : 0u);
                uint64_t raw_win = 0;
                uint32_t run = 0;
                for (size_t p = 0; p < seq_s.size(); ++p) {
                    const uint8_t c = lut[static_cast<unsigned char>(seq_s[p])];
                    if (c == kInvalidResidue) { run = 0; raw_win = 0; continue; }
                    raw_win = ((raw_win << bits_per_aa) | c) & win_mask;
                    if (++run >= index_span) {
                        if (!pass_window_complexity(raw_win)) continue;
                        const uint32_t win = extract_index_key(raw_win);
                        if ((kmer_sample_bits(win) & s_sample_mask) != 0) continue;
                        const size_t sp = p + 1 - index_span;
                        const size_t h = ((static_cast<uint64_t>(win) * 11400714819323198485ULL) >> 32) &
                                         (kSurvTabSize - 1);
                        const uint32_t cur_h = surv_head[h];
                        if (cur_h == UINT32_MAX) surv_dirty.push_back(static_cast<uint32_t>(h));
                        if (cur_h != UINT32_MAX &&
                            surv_nodes[cur_h].sj == sj &&
                            surv_nodes[cur_h].kmer_key == win) {
                            continue;
                        }
                        const uint32_t nid = static_cast<uint32_t>(surv_nodes.size());
                        surv_nodes.push_back(SurvNode{
                            sj, static_cast<uint16_t>(std::min<size_t>(65534, sp)), win, cur_h});
                        surv_head[h] = nid;
                    }
                }
            }

            #pragma omp parallel num_threads(nthreads) reduction(+:total_dp)
            {
                auto& tw = ws.par_threads[static_cast<size_t>(omp_get_thread_num())];
                #pragma omp for schedule(dynamic, 2)
                for (size_t si = 1; si < num_surv; ++si) {
                    const uint32_t qi = survivors[si];
                    const std::string_view seq_i = views[qi];
                    const uint32_t len_i = static_cast<uint32_t>(seq_i.size());
                    if (len_i < index_span) {
                        uint64_t local_dp = 0;
                        for (size_t sj = 0; sj < si; ++sj) {
                            if (match_pair_direct(qi, survivors[sj], tw.arena, local_dp)) {
                                first_intra_hit[si] = static_cast<uint32_t>(sj);
                                break;
                            }
                        }
                        total_dp += local_dp;
                        continue;
                    }

                    tw.touched.clear();
                    const uint32_t q_sample_mask = (len_i > 4096) ? 3u : ((len_i > 2048) ? 1u : 0u);
                    uint64_t raw_win = 0;
                    uint32_t run = 0;
                    for (size_t p = 0; p < seq_i.size(); ++p) {
                        const uint8_t c = lut[static_cast<unsigned char>(seq_i[p])];
                        if (c == kInvalidResidue) { run = 0; raw_win = 0; continue; }
                        raw_win = ((raw_win << bits_per_aa) | c) & win_mask;
                        if (++run >= index_span) {
                            if (!pass_window_complexity(raw_win)) continue;
                            const uint32_t win = extract_index_key(raw_win);
                            if ((kmer_sample_bits(win) & q_sample_mask) != 0) continue;
                            const int32_t q_pos = static_cast<int32_t>(p + 1 - index_span);
                            const size_t h = ((static_cast<uint64_t>(win) * 11400714819323198485ULL) >> 32) &
                                             (kSurvTabSize - 1);

                            uint32_t nid = surv_head[h];
                            int steps = 0;
                            while (nid != UINT32_MAX && steps < 128) {
                                const SurvNode& nd = surv_nodes[nid];
                                if (nd.sj >= si) break;
                                if (nd.kmer_key == win) {
                                    const uint32_t r_slot = survivors[nd.sj];
                                    const uint32_t len_r = static_cast<uint32_t>(views[r_slot].size());
                                    if (pass_length_gate(len_i, len_r, profile_.coverage, profile_.cov_mode)) {
                                        const uint16_t w = (len_r > 4096) ? 4u : ((len_r > 1024) ? 2u : 1u);
                                        const int32_t d = q_pos - static_cast<int32_t>(nd.pos16);
                                        if (tw.hit_counts[nd.sj] == 0) {
                                            tw.touched.push_back(nd.sj);
                                            tw.anchor_diag[nd.sj] = d;
                                            tw.diag_votes[nd.sj] = 1;
                                            tw.hit_counts[nd.sj] = w;
                                        } else if (std::abs(d - tw.anchor_diag[nd.sj]) <= colinear_tol) {
                                            if (tw.diag_votes[nd.sj] < 65535) ++tw.diag_votes[nd.sj];
                                            tw.hit_counts[nd.sj] = static_cast<uint16_t>(
                                                std::min<uint32_t>(65535u, static_cast<uint32_t>(tw.hit_counts[nd.sj]) + w));
                                        } else if (tw.diag_votes[nd.sj] <= 1) {
                                            tw.anchor_diag[nd.sj] = d;
                                            tw.diag_votes[nd.sj] = 1;
                                        } else {
                                            --tw.diag_votes[nd.sj];
                                        }
                                    }
                                }
                                nid = nd.next;
                                ++steps;
                            }
                        }
                    }

                    const uint16_t min_hits = (profile_.similarity >= 0.85f)
                                                  ? static_cast<uint16_t>(std::clamp<int>(static_cast<int>(len_i) / 35, 1, 16))
                                                  : uint16_t{2};
                    tw.cands.clear();
                    for (uint32_t sj : tw.touched) {
                        const uint16_t hits = tw.hit_counts[sj];
                        tw.hit_counts[sj] = 0;
                        tw.diag_votes[sj] = 0;
                        if (hits >= min_hits) {
                            tw.cands.push_back(GreedyClusterWorkspace::CandHit{
                                sj, hits, static_cast<int16_t>(std::clamp(tw.anchor_diag[sj], -32767, 32767))});
                        }
                    }
                    if (tw.cands.empty()) continue;

                    if (tw.cands.size() > 8) {
                        std::partial_sort(tw.cands.begin(), tw.cands.begin() + 8, tw.cands.end(),
                                          [](const GreedyClusterWorkspace::CandHit& a,
                                             const GreedyClusterWorkspace::CandHit& b) {
                                              return (a.hits != b.hits) ? (a.hits > b.hits) : (a.rep_idx < b.rep_idx);
                                          });
                        tw.cands.resize(8);
                    }
                    std::sort(tw.cands.begin(), tw.cands.end(),
                              [](const GreedyClusterWorkspace::CandHit& a,
                                 const GreedyClusterWorkspace::CandHit& b) {
                                  return a.rep_idx < b.rep_idx;
                              });

                    for (const auto& ch : tw.cands) {
                        const uint32_t sj = ch.rep_idx;
                        const std::string_view seq_r = views[survivors[sj]];
                        const int32_t diag = tw.anchor_diag[sj];
                        const auto de = align::evaluate_anchor_diagonal(seq_i, seq_r, diag, profile_);
                        if (de.decision == align::DiagDecision::AcceptUngapped) {
                            first_intra_hit[si] = sj;
                            break;
                        }
                        if (de.decision == align::DiagDecision::Reject && ch.hits < 5) continue;
                        uint64_t loc_dp = 0;
                        const size_t cp = tw.arena.checkpoint();
                        const auto sw = eval_gapped_or_fast(
                            seq_i, seq_r, diag, profile_, tw.arena, loc_dp);
                        tw.arena.rewind(cp);
                        total_dp += loc_dp;
                        if (sw.passed) {
                            first_intra_hit[si] = sj;
                            break;
                        }
                    }
                }
            }
        }

        for (size_t si = 0; si < num_surv; ++si) {
            const uint32_t qi = survivors[si];
            const uint32_t hit_sj = first_intra_hit[si];
            uint32_t chosen_slot = UINT32_MAX;

            if (hit_sj != UINT32_MAX) {
                if (intra_is_rep[hit_sj]) {
                    chosen_slot = survivors[hit_sj];
                } else {
                    for (size_t rk = 0; rk < si; ++rk) {
                        if (intra_is_rep[rk] &&
                            match_pair_direct(qi, survivors[rk], fallback_arena, total_dp)) {
                            chosen_slot = survivors[rk];
                            break;
                        }
                    }
                }
            }

            if (chosen_slot == UINT32_MAX) {
                intra_is_rep[si] = 1;
                chosen_slot = qi;
                ws.rep_member_counts[qi] = 1;
                ++st.output_clusters;
            } else {
                ++ws.rep_member_counts[chosen_slot];
            }
            assigned_slot[qi] = chosen_slot;
        }

        for (size_t si = 0; si < num_surv; ++si) {
            if (intra_is_rep[si]) {
                const uint32_t qi = survivors[si];
                const uint32_t mc = ws.rep_member_counts[qi];
                const uint8_t init_tier = enable_hub_tiers_
                                              ? ((mc >= kMegaPromoteMembers) ? 2 : ((mc >= kHubPromoteMembers) ? 1 : 0))
                                              : 0;
                ws.rep_indices.push_back(qi);
                insert_into_tier(qi, views[qi], init_tier);
            }
        }

        if (progress != nullptr) progress->add(tile_n);
    }

    st.banded_alignments = total_dp;
    out_assignments.reserve(out_assignments.size() + count);
    for (size_t i = 0; i < count; ++i) {
        out_assignments.emplace_back(ws.sorted_ids[i], ws.sorted_ids[assigned_slot[i]]);
    }
    return st;
}

template <typename IdT>
void LocalGreedyClustererT<IdT>::cluster_predecoded_simd_tiled(
    const IdT* ordered_ids,
    const std::string_view* views,
    size_t count,
    size_t threads,
    GreedyClusterWorkspaceT<IdT>& ws,
    GreedyClusterStats& st,
    std::vector<std::pair<IdT, IdT>>& out_assignments,
    ProgressBar* progress) const {
    st.groups_clustered = 1;
    st.sequences_clustered = count;
    st.output_clusters = 0;
    st.banded_alignments = 0;
    if (count == 0) return;

    const int nthreads = (!omp_in_parallel() && threads > 1) ? static_cast<int>(threads) : 1;

    ws.sig_lo.resize(count);
    ws.sig_hi.resize(count);
    if (nthreads > 1 && count >= 512) {
        #pragma omp parallel for schedule(static) num_threads(nthreads)
        for (size_t i = 0; i < count; ++i) {
            compute_sig128(views[i], profile_.alphabet_lut, ws.sig_lo[i], ws.sig_hi[i]);
        }
    } else {
        for (size_t i = 0; i < count; ++i) {
            compute_sig128(views[i], profile_.alphabet_lut, ws.sig_lo[i], ws.sig_hi[i]);
        }
    }

    size_t total_est_kmers = 0;
    for (size_t i = 0; i < count; ++i) {
        const size_t L = views[i].size();
        if (L > 4096) total_est_kmers += L / 4;
        else if (L > 1024) total_est_kmers += L / 2;
        else total_est_kmers += L;
    }
    const size_t init_target = std::min<size_t>(
        1ULL << 24,
        std::max<size_t>(4096, (profile_.similarity < 0.75f) ? (total_est_kmers * 2) : (total_est_kmers / 2)));
    size_t tab_cap = 4096;
    while (tab_cap < init_target) tab_cap <<= 1;
    size_t tab_mask = tab_cap - 1;

    if (ws.index_table.size() < tab_cap) {
        ws.index_table.assign(tab_cap, GreedyClusterWorkspace::HashBucket{});
    } else if (nthreads > 1 && ws.dirty_slots.size() >= 16384) {
        #pragma omp parallel for schedule(static) num_threads(nthreads)
        for (size_t k = 0; k < ws.dirty_slots.size(); ++k) {
            ws.index_table[ws.dirty_slots[k]] = GreedyClusterWorkspace::HashBucket{};
        }
    } else {
        for (uint32_t slot : ws.dirty_slots) {
            ws.index_table[slot] = GreedyClusterWorkspace::HashBucket{};
        }
    }
    ws.dirty_slots.clear();
    ws.posting_nodes.clear();
    ws.rep_indices.clear();
    ws.rep_member_counts.assign(count, 0);
    ws.rep_tier.assign(count, 0);

    constexpr uint32_t kHubPromoteMembers  = 4;
    constexpr uint32_t kMegaPromoteMembers = 64;
    constexpr int kMaxMegaSteps   = 512;
    constexpr int kMaxHubSteps    = 128;
    constexpr int kMaxRecentSteps = 64;

    const bool use_spaced5 = (profile_.similarity < 0.48f);
    const bool use_spaced6 = !use_spaced5 && (profile_.alphabet_size <= 16);
    const uint8_t index_span = use_spaced5 ? 7 : (use_spaced6 ? 8 : 5);
    const uint8_t bits_per_aa = (use_spaced5 || use_spaced6) ? 4 : 5;
    const uint64_t win_mask = (1ULL << (index_span * bits_per_aa)) - 1ULL;
    const int32_t colinear_tol = std::max<int32_t>(16, profile_.band_width);
    const uint8_t* lut = profile_.alphabet_lut;
    const float min_sig_ratio =
        (profile_.similarity >= 0.85f) ? 0.45f : ((profile_.similarity < 0.48f) ? 0.12f : 0.20f);
    const bool is_set_cover = (profile_.cluster_mode == ClusterMode::SetCover &&
                               profile_.cov_mode != CoverageMode::TargetShort);

    auto extract_index_key = [&](uint64_t w) noexcept -> uint32_t {
        if (use_spaced5) {
            return static_cast<uint32_t>(
                (w & 0xFFu) | (((w >> 12) & 0xFu) << 8) | (((w >> 20) & 0xFFu) << 12));
        }
        if (!use_spaced6) return static_cast<uint32_t>(w);
        return static_cast<uint32_t>(
            (w & 0xFFFu) | (((w >> 16) & 0xFu) << 12) | (((w >> 24) & 0xFFu) << 16));
    };
    auto pass_window_complexity = [&](uint64_t w) noexcept -> bool {
        if (use_spaced5) {
            uint32_t m = 0;
            for (int s = 0; s < 7; ++s) m |= (1u << ((w >> (s * 4)) & 0xFu));
            return __builtin_popcount(m) >= 3;
        }
        if (!use_spaced6) return true;
        uint32_t m = 0;
        for (int s = 0; s < 8; ++s) m |= (1u << ((w >> (s * 4)) & 0xFu));
        return __builtin_popcount(m) >= 4;
    };
    auto kmer_sample_bits = [](uint32_t win) noexcept -> uint32_t {
        return static_cast<uint32_t>((static_cast<uint64_t>(win) * 0x9E3779B97F4A7C15ULL) >> 62);
    };

    auto rehash_double = [&]() {
        std::vector<GreedyClusterWorkspace::HashBucket> saved;
        saved.reserve(ws.dirty_slots.size());
        for (uint32_t slot : ws.dirty_slots) {
            saved.push_back(ws.index_table[slot]);
            ws.index_table[slot] = GreedyClusterWorkspace::HashBucket{};
        }
        ws.dirty_slots.clear();
        tab_cap <<= 1;
        tab_mask = tab_cap - 1;
        if (ws.index_table.size() < tab_cap) {
            ws.index_table.resize(tab_cap, GreedyClusterWorkspace::HashBucket{});
        }
        for (const auto& entry : saved) {
            size_t rh = ((static_cast<uint64_t>(entry.kmer_key) * 11400714819323198485ULL) >> 32) & tab_mask;
            while (ws.index_table[rh].kmer_key != UINT32_MAX) rh = (rh + 1) & tab_mask;
            ws.index_table[rh] = entry;
            ws.dirty_slots.push_back(static_cast<uint32_t>(rh));
        }
    };

    auto insert_into_tier = [&](uint32_t rep_slot_idx, std::string_view seq, uint8_t tier) {
        const uint8_t eff_tier = enable_hub_tiers_ ? tier : 0;
        ws.rep_tier[rep_slot_idx] = eff_tier;
        const uint16_t rep_stride = (seq.size() > 4096) ? 4u : ((seq.size() > 1024) ? 2u : 1u);
        const uint32_t sample_mask = rep_stride - 1u;
        uint64_t raw_win = 0;
        uint32_t run = 0;
        for (size_t p = 0; p < seq.size(); ++p) {
            const uint8_t c = lut[static_cast<unsigned char>(seq[p])];
            if (c == kInvalidResidue) { run = 0; raw_win = 0; continue; }
            raw_win = ((raw_win << bits_per_aa) | c) & win_mask;
            if (++run >= index_span) {
                if (!pass_window_complexity(raw_win)) continue;
                const uint32_t win = extract_index_key(raw_win);
                if ((kmer_sample_bits(win) & sample_mask) != 0) continue;
                const size_t start_pos = p + 1 - index_span;

                size_t h = ((static_cast<uint64_t>(win) * 11400714819323198485ULL) >> 32) & tab_mask;
                while (ws.index_table[h].kmer_key != UINT32_MAX && ws.index_table[h].kmer_key != win) {
                    h = (h + 1) & tab_mask;
                }
                if (ws.index_table[h].kmer_key == UINT32_MAX) {
                    if ((ws.dirty_slots.size() + 1) * 2 >= tab_cap) {
                        rehash_double();
                        h = ((static_cast<uint64_t>(win) * 11400714819323198485ULL) >> 32) & tab_mask;
                        while (ws.index_table[h].kmer_key != UINT32_MAX) h = (h + 1) & tab_mask;
                    }
                    ws.index_table[h].kmer_key = win;
                    ws.dirty_slots.push_back(static_cast<uint32_t>(h));
                }
                auto& bkt = ws.index_table[h];
                uint32_t& head_ref = (eff_tier == 2) ? bkt.mega_head
                                                     : ((eff_tier == 1) ? bkt.hub_head : bkt.recent_head);
                if (head_ref != UINT32_MAX && ws.posting_nodes[head_ref].rep_idx == rep_slot_idx) continue;
                const uint32_t node_id = static_cast<uint32_t>(ws.posting_nodes.size());
                ws.posting_nodes.push_back(GreedyClusterWorkspace::PostingNode{
                    rep_slot_idx,
                    static_cast<uint16_t>(std::min<size_t>(65534, start_pos)),
                    rep_stride,
                    head_ref});
                head_ref = node_id;
            }
        }
    };

    auto match_pair_direct = [&](uint32_t qi, uint32_t r_slot, ScratchArena& arena, uint64_t& dp_cnt) -> bool {
        const std::string_view seq_i = views[qi];
        const std::string_view seq_r = views[r_slot];
        if (!pass_length_gate(static_cast<uint32_t>(seq_i.size()),
                              static_cast<uint32_t>(seq_r.size()),
                              profile_.coverage, profile_.cov_mode)) {
            return false;
        }
        const int bits_i = __builtin_popcountll(ws.sig_lo[qi]) + __builtin_popcountll(ws.sig_hi[qi]);
        const int bits_r = __builtin_popcountll(ws.sig_lo[r_slot]) + __builtin_popcountll(ws.sig_hi[r_slot]);
        const int min_bits = std::min(bits_i, bits_r);
        if (min_bits >= 8) {
            const int inter = __builtin_popcountll(ws.sig_lo[qi] & ws.sig_lo[r_slot]) +
                              __builtin_popcountll(ws.sig_hi[qi] & ws.sig_hi[r_slot]);
            if (static_cast<float>(inter) < min_sig_ratio * static_cast<float>(min_bits)) return false;
        }
        const size_t cp = arena.checkpoint();
        const int32_t diag = align::estimate_best_diagonal(seq_i, seq_r, arena, lut);
        const auto de = align::evaluate_anchor_diagonal(seq_i, seq_r, diag, profile_);
        if (de.decision == align::DiagDecision::AcceptUngapped) {
            arena.rewind(cp);
            return true;
        }
        if (de.decision == align::DiagDecision::NeedBandedDp) {
            const auto sw = eval_gapped_or_fast(seq_i, seq_r, diag, profile_, arena, dp_cnt);
            arena.rewind(cp);
            return sw.passed;
        }
        arena.rewind(cp);
        return false;
    };

    if (ws.par_threads.size() < static_cast<size_t>(nthreads)) {
        ws.par_threads.resize(static_cast<size_t>(nthreads));
    }
    if (nthreads > 1) {
        #pragma omp parallel num_threads(nthreads)
        {
            ws.par_threads[static_cast<size_t>(omp_get_thread_num())].ensure_size(count);
        }
    } else {
        ws.par_threads[0].ensure_size(count);
    }

    struct TileDpRef {
        uint32_t local_k;
        uint32_t cand_id;
    };

    std::vector<uint32_t> assigned_slot(count, UINT32_MAX);
    std::vector<uint32_t> survivors;
    survivors.reserve(512);
    std::vector<uint32_t> first_intra_hit;
    std::vector<uint8_t> intra_is_rep;
    ScratchArena fallback_arena(256ULL * 1024);
    ScratchArena simd_arena((nthreads == 1) ? (256ULL * 1024) : 0);

    constexpr size_t kSurvTabSize = 8192;
    struct SurvNode {
        uint16_t sj;
        uint16_t pos16;
        uint32_t kmer_key;
        uint32_t next;
    };
    std::vector<uint32_t> surv_head(kSurvTabSize, UINT32_MAX);
    std::vector<uint32_t> surv_dirty;
    surv_dirty.reserve(kSurvTabSize);
    std::vector<SurvNode> surv_nodes;
    surv_nodes.reserve(32768);

    const size_t tile_size = (count >= 16384) ? 512 : 256;
    std::vector<uint32_t> tile_ungapped_fb(tile_size, UINT32_MAX);
    std::vector<uint8_t> tile_dp_settled(tile_size, 0);
    std::vector<std::vector<AlignPairTask>> th_tasks(static_cast<size_t>(nthreads));
    std::vector<std::vector<TileDpRef>> th_refs(static_cast<size_t>(nthreads));
    std::vector<AlignPairTask> flat_tasks;
    std::vector<TileDpRef> flat_refs;
    std::vector<AlignPairResult> flat_res;

    uint64_t total_dp = 0;

    for (size_t b_start = 0; b_start < count; b_start += tile_size) {
        const size_t b_end = std::min<size_t>(count, b_start + tile_size);
        const size_t tile_n = b_end - b_start;

        // Phase 1: Query `b_start..b_end-1` against existing 3-tier index + 32-lane AVX-512 batch DP
        if (!ws.rep_indices.empty()) {
            std::fill(tile_ungapped_fb.begin(), tile_ungapped_fb.begin() + static_cast<ptrdiff_t>(tile_n), UINT32_MAX);
            for (int t = 0; t < nthreads; ++t) {
                th_tasks[static_cast<size_t>(t)].clear();
                th_refs[static_cast<size_t>(t)].clear();
            }

            auto scan_tile_item = [&](size_t k, int tid) {
                auto& tw = ws.par_threads[static_cast<size_t>(tid)];
                auto& out_t = th_tasks[static_cast<size_t>(tid)];
                auto& out_r = th_refs[static_cast<size_t>(tid)];
                const size_t i = b_start + k;
                const std::string_view seq_i = views[i];
                const uint32_t len_i = static_cast<uint32_t>(seq_i.size());
                if (len_i < index_span) return;

                tw.touched.clear();
                const uint16_t q_stride = (len_i > 4096) ? 4u : ((len_i > 2048) ? 2u : 1u);
                const uint32_t q_sample_mask = q_stride - 1u;
                uint64_t raw_win = 0;
                uint32_t run = 0;

                auto accumulate_tier_list = [&](uint32_t head_idx,
                                                uint8_t expected_tier,
                                                int max_steps,
                                                int32_t q_pos) {
                    uint32_t node_idx = head_idx;
                    int steps = 0;
                    while (node_idx != UINT32_MAX && steps < max_steps) {
                        const auto& nd = ws.posting_nodes[node_idx];
                        const uint32_t r_slot = nd.rep_idx;
                        if (ws.rep_tier[r_slot] != expected_tier) {
                            node_idx = nd.next;
                            continue;
                        }
                        const uint32_t len_r = static_cast<uint32_t>(views[r_slot].size());
                        if (!pass_length_gate(len_i, len_r, profile_.coverage, profile_.cov_mode)) {
                            if (!is_set_cover && profile_.cov_mode != CoverageMode::TargetShort) {
                                if (expected_tier == 0 ||
                                    !pass_length_gate(
                                        len_i,
                                        static_cast<uint32_t>(static_cast<float>(len_r) * profile_.coverage),
                                        profile_.coverage, profile_.cov_mode)) {
                                    break;
                                }
                            }
                            node_idx = nd.next;
                            continue;
                        }
                        const uint16_t eff_w = std::max<uint16_t>(nd.weight, q_stride);
                        const int32_t d = q_pos - static_cast<int32_t>(nd.pos16);
                        if (tw.hit_counts[r_slot] == 0) {
                            tw.touched.push_back(r_slot);
                            tw.anchor_diag[r_slot] = d;
                            tw.diag_votes[r_slot] = 1;
                            tw.hit_counts[r_slot] = eff_w;
                        } else if (std::abs(d - tw.anchor_diag[r_slot]) <= colinear_tol) {
                            if (tw.diag_votes[r_slot] < 65535) ++tw.diag_votes[r_slot];
                            tw.hit_counts[r_slot] = static_cast<uint16_t>(
                                std::min<uint32_t>(65535u, static_cast<uint32_t>(tw.hit_counts[r_slot]) + eff_w));
                        } else if (tw.diag_votes[r_slot] <= 1) {
                            tw.anchor_diag[r_slot] = d;
                            tw.diag_votes[r_slot] = 1;
                        } else {
                            --tw.diag_votes[r_slot];
                        }
                        node_idx = nd.next;
                        ++steps;
                    }
                };

                for (size_t p = 0; p < seq_i.size(); ++p) {
                    const uint8_t c = lut[static_cast<unsigned char>(seq_i[p])];
                    if (c == kInvalidResidue) { run = 0; raw_win = 0; continue; }
                    raw_win = ((raw_win << bits_per_aa) | c) & win_mask;
                    if (++run >= index_span) {
                        if (!pass_window_complexity(raw_win)) continue;
                        const uint32_t win = extract_index_key(raw_win);
                        if ((kmer_sample_bits(win) & q_sample_mask) != 0) continue;
                        const int32_t q_pos = static_cast<int32_t>(p + 1 - index_span);

                        size_t h = ((static_cast<uint64_t>(win) * 11400714819323198485ULL) >> 32) & tab_mask;
                        while (ws.index_table[h].kmer_key != UINT32_MAX) {
                            if (ws.index_table[h].kmer_key == win) {
                                const auto& bkt = ws.index_table[h];
                                if (enable_hub_tiers_) {
                                    accumulate_tier_list(bkt.mega_head, 2, kMaxMegaSteps, q_pos);
                                    accumulate_tier_list(bkt.hub_head, 1, kMaxHubSteps, q_pos);
                                }
                                accumulate_tier_list(
                                    bkt.recent_head, 0, enable_hub_tiers_ ? kMaxRecentSteps : 96, q_pos);
                                break;
                            }
                            h = (h + 1) & tab_mask;
                        }
                    }
                }

                const uint16_t min_hits = (profile_.similarity >= 0.85f)
                                              ? static_cast<uint16_t>(std::clamp<int>(static_cast<int>(len_i) / 35, 1, 16))
                                              : uint16_t{2};
                tw.cands.clear();
                for (uint32_t r_slot : tw.touched) {
                    const uint16_t hits = tw.hit_counts[r_slot];
                    tw.hit_counts[r_slot] = 0;
                    tw.diag_votes[r_slot] = 0;
                    if (hits >= min_hits) {
                        tw.cands.push_back(GreedyClusterWorkspace::CandHit{
                            r_slot, hits, static_cast<int16_t>(std::clamp(tw.anchor_diag[r_slot], -32767, 32767))});
                    }
                }
                if (tw.cands.empty()) return;

                constexpr size_t kMaxCands = 8;
                if (tw.cands.size() > kMaxCands) {
                    std::partial_sort(tw.cands.begin(), tw.cands.begin() + kMaxCands, tw.cands.end(),
                                      [](const GreedyClusterWorkspace::CandHit& a,
                                         const GreedyClusterWorkspace::CandHit& b) {
                                          return (a.hits != b.hits) ? (a.hits > b.hits) : (a.rep_idx < b.rep_idx);
                                      });
                    tw.cands.resize(kMaxCands);
                } else {
                    std::sort(tw.cands.begin(), tw.cands.end(),
                              [](const GreedyClusterWorkspace::CandHit& a,
                                 const GreedyClusterWorkspace::CandHit& b) {
                                  return (a.hits != b.hits) ? (a.hits > b.hits) : (a.rep_idx < b.rep_idx);
                              });
                }
                const uint32_t best_hits = tw.cands[0].hits;
                auto is_strong_cand = [&](const GreedyClusterWorkspace::CandHit& c) noexcept -> bool {
                    return (static_cast<uint32_t>(c.hits) * 4u >= best_hits * 3u) ||
                           (ws.rep_tier[c.rep_idx] == 2 && static_cast<uint32_t>(c.hits) * 2u >= best_hits);
                };
                std::sort(tw.cands.begin(), tw.cands.end(),
                          [&](const GreedyClusterWorkspace::CandHit& a,
                             const GreedyClusterWorkspace::CandHit& b) {
                              const bool sa = is_strong_cand(a);
                              const bool sb = is_strong_cand(b);
                              if (sa != sb) return sa;
                              if (sa) return a.rep_idx < b.rep_idx;
                              return (a.hits != b.hits) ? (a.hits > b.hits) : (a.rep_idx < b.rep_idx);
                          });

                for (const auto& ch : tw.cands) {
                    const uint32_t r_slot = ch.rep_idx;
                    const std::string_view seq_r = views[r_slot];
                    const int32_t diag = ch.diag_sum_last;
                    const auto de = align::evaluate_anchor_diagonal(seq_i, seq_r, diag, profile_);
                    if (de.decision == align::DiagDecision::AcceptUngapped) {
                        tile_ungapped_fb[k] = r_slot;
                        break;
                    }
                    if (de.decision == align::DiagDecision::Reject &&
                        ch.hits < std::max<uint32_t>(5u, len_i / 100u)) {
                        continue;
                    }
                    out_t.push_back(AlignPairTask{
                        static_cast<LocalSeqId>(i), r_slot, ch.diag_sum_last, profile_.band_width});
                    out_r.push_back(TileDpRef{static_cast<uint32_t>(k), r_slot});
                }
            };

            if (nthreads > 1) {
                #pragma omp parallel num_threads(nthreads)
                {
                    const int tid = omp_get_thread_num();
                    #pragma omp for schedule(dynamic, 4)
                    for (size_t k = 0; k < tile_n; ++k) {
                        scan_tile_item(k, tid);
                    }
                }
            } else {
                for (size_t k = 0; k < tile_n; ++k) {
                    scan_tile_item(k, 0);
                }
            }

            for (size_t k = 0; k < tile_n; ++k) {
                assigned_slot[b_start + k] = tile_ungapped_fb[k];
            }

            size_t phase1_dp = 0;
            for (int t = 0; t < nthreads; ++t) phase1_dp += th_tasks[static_cast<size_t>(t)].size();
            if (phase1_dp > 0) {
                flat_tasks.clear();
                flat_refs.clear();
                flat_tasks.reserve(phase1_dp);
                flat_refs.reserve(phase1_dp);
                for (int t = 0; t < nthreads; ++t) {
                    flat_tasks.insert(flat_tasks.end(), th_tasks[static_cast<size_t>(t)].begin(), th_tasks[static_cast<size_t>(t)].end());
                    flat_refs.insert(flat_refs.end(), th_refs[static_cast<size_t>(t)].begin(), th_refs[static_cast<size_t>(t)].end());
                }
                total_dp += phase1_dp;
                flat_res.resize(phase1_dp);
                if (nthreads == 1) simd_arena.reset();
                align::align_banded_batch_views_simd(
                    flat_tasks.data(), flat_res.data(), phase1_dp,
                    [&](size_t m) noexcept {
                        return std::pair<std::string_view, std::string_view>{
                            views[flat_tasks[m].query_id], views[flat_tasks[m].target_id]};
                    },
                    profile_.similarity, profile_.coverage, profile_.cov_mode, FailSpanMode::None,
                    nthreads, (nthreads == 1) ? &simd_arena : nullptr);

                std::fill(tile_dp_settled.begin(), tile_dp_settled.begin() + static_cast<ptrdiff_t>(tile_n), 0);
                for (size_t m = 0; m < phase1_dp; ++m) {
                    if (flat_res[m].passed) {
                        const uint32_t lk = flat_refs[m].local_k;
                        if (!tile_dp_settled[lk]) {
                            tile_dp_settled[lk] = 1;
                            assigned_slot[b_start + lk] = flat_refs[m].cand_id;
                        }
                    }
                }
            }
        }

        // Phase 2: Collect intra-tile survivors and resolve pairwise coverage with 32-lane AVX-512
        survivors.clear();
        for (size_t i = b_start; i < b_end; ++i) {
            const uint32_t r_slot = assigned_slot[i];
            if (r_slot == UINT32_MAX) {
                survivors.push_back(static_cast<uint32_t>(i));
            } else {
                const uint32_t mc = ++ws.rep_member_counts[r_slot];
                if (enable_hub_tiers_) {
                    if (mc >= kMegaPromoteMembers && ws.rep_tier[r_slot] < 2) {
                        insert_into_tier(r_slot, views[r_slot], 2);
                    } else if (mc >= kHubPromoteMembers && ws.rep_tier[r_slot] < 1) {
                        insert_into_tier(r_slot, views[r_slot], 1);
                    }
                }
            }
        }
        const size_t num_surv = survivors.size();
        if (num_surv == 0) {
            if (progress != nullptr) progress->add(tile_n);
            continue;
        }

        first_intra_hit.assign(num_surv, UINT32_MAX);
        intra_is_rep.assign(num_surv, 0);
        if (tile_ungapped_fb.size() < num_surv) tile_ungapped_fb.resize(num_surv);
        if (tile_dp_settled.size() < num_surv) tile_dp_settled.resize(num_surv);
        std::fill(tile_ungapped_fb.begin(), tile_ungapped_fb.begin() + static_cast<ptrdiff_t>(num_surv), UINT32_MAX);

        if (num_surv > 1 && num_surv <= 16) {
            for (int t = 0; t < nthreads; ++t) {
                th_tasks[static_cast<size_t>(t)].clear();
                th_refs[static_cast<size_t>(t)].clear();
            }
            auto scan_small_surv = [&](size_t si, int tid) {
                auto& tw = ws.par_threads[static_cast<size_t>(tid)];
                auto& out_t = th_tasks[static_cast<size_t>(tid)];
                auto& out_r = th_refs[static_cast<size_t>(tid)];
                const uint32_t qi = survivors[si];
                const std::string_view seq_i = views[qi];
                const int bits_i = __builtin_popcountll(ws.sig_lo[qi]) + __builtin_popcountll(ws.sig_hi[qi]);

                for (size_t sj = 0; sj < si; ++sj) {
                    const uint32_t r_slot = survivors[sj];
                    const std::string_view seq_r = views[r_slot];
                    if (!pass_length_gate(static_cast<uint32_t>(seq_i.size()),
                                          static_cast<uint32_t>(seq_r.size()),
                                          profile_.coverage, profile_.cov_mode)) {
                        continue;
                    }
                    const int bits_r = __builtin_popcountll(ws.sig_lo[r_slot]) + __builtin_popcountll(ws.sig_hi[r_slot]);
                    const int min_bits = std::min(bits_i, bits_r);
                    if (min_bits >= 8) {
                        const int inter = __builtin_popcountll(ws.sig_lo[qi] & ws.sig_lo[r_slot]) +
                                          __builtin_popcountll(ws.sig_hi[qi] & ws.sig_hi[r_slot]);
                        if (static_cast<float>(inter) < min_sig_ratio * static_cast<float>(min_bits)) continue;
                    }
                    const size_t cp = tw.arena.checkpoint();
                    const int32_t diag = align::estimate_best_diagonal(seq_i, seq_r, tw.arena, lut);
                    tw.arena.rewind(cp);
                    const auto de = align::evaluate_anchor_diagonal(seq_i, seq_r, diag, profile_);
                    if (de.decision == align::DiagDecision::AcceptUngapped) {
                        tile_ungapped_fb[si] = static_cast<uint32_t>(sj);
                        break;
                    }
                    if (de.decision == align::DiagDecision::NeedBandedDp) {
                        out_t.push_back(AlignPairTask{
                            qi, r_slot, static_cast<int16_t>(std::clamp(diag, -32767, 32767)), profile_.band_width});
                        out_r.push_back(TileDpRef{static_cast<uint32_t>(si), static_cast<uint32_t>(sj)});
                    }
                }
            };
            if (nthreads > 1) {
                #pragma omp parallel num_threads(nthreads)
                {
                    const int tid = omp_get_thread_num();
                    #pragma omp for schedule(dynamic, 1)
                    for (size_t si = 1; si < num_surv; ++si) {
                        scan_small_surv(si, tid);
                    }
                }
            } else {
                for (size_t si = 1; si < num_surv; ++si) {
                    scan_small_surv(si, 0);
                }
            }
        } else if (num_surv > 16) {
            for (uint32_t sl : surv_dirty) surv_head[sl] = UINT32_MAX;
            surv_dirty.clear();
            surv_nodes.clear();

            for (size_t rev = num_surv - 1; rev > 0; --rev) {
                const uint16_t sj = static_cast<uint16_t>(rev - 1);
                const std::string_view seq_s = views[survivors[sj]];
                const uint32_t s_sample_mask = (seq_s.size() > 4096) ? 3u : ((seq_s.size() > 1024) ? 1u : 0u);
                uint64_t raw_win = 0;
                uint32_t run = 0;
                for (size_t p = 0; p < seq_s.size(); ++p) {
                    const uint8_t c = lut[static_cast<unsigned char>(seq_s[p])];
                    if (c == kInvalidResidue) { run = 0; raw_win = 0; continue; }
                    raw_win = ((raw_win << bits_per_aa) | c) & win_mask;
                    if (++run >= index_span) {
                        if (!pass_window_complexity(raw_win)) continue;
                        const uint32_t win = extract_index_key(raw_win);
                        if ((kmer_sample_bits(win) & s_sample_mask) != 0) continue;
                        const size_t sp = p + 1 - index_span;
                        const size_t h = ((static_cast<uint64_t>(win) * 11400714819323198485ULL) >> 32) &
                                         (kSurvTabSize - 1);
                        const uint32_t cur_h = surv_head[h];
                        if (cur_h == UINT32_MAX) surv_dirty.push_back(static_cast<uint32_t>(h));
                        if (cur_h != UINT32_MAX &&
                            surv_nodes[cur_h].sj == sj &&
                            surv_nodes[cur_h].kmer_key == win) {
                            continue;
                        }
                        const uint32_t nid = static_cast<uint32_t>(surv_nodes.size());
                        surv_nodes.push_back(SurvNode{
                            sj, static_cast<uint16_t>(std::min<size_t>(65534, sp)), win, cur_h});
                        surv_head[h] = nid;
                    }
                }
            }

            for (int t = 0; t < nthreads; ++t) {
                th_tasks[static_cast<size_t>(t)].clear();
                th_refs[static_cast<size_t>(t)].clear();
            }

            auto scan_large_surv = [&](size_t si, int tid, uint64_t& short_dp) {
                auto& tw = ws.par_threads[static_cast<size_t>(tid)];
                auto& out_t = th_tasks[static_cast<size_t>(tid)];
                auto& out_r = th_refs[static_cast<size_t>(tid)];
                const uint32_t qi = survivors[si];
                const std::string_view seq_i = views[qi];
                const uint32_t len_i = static_cast<uint32_t>(seq_i.size());
                if (len_i < index_span) {
                    for (size_t sj = 0; sj < si; ++sj) {
                        if (match_pair_direct(qi, survivors[sj], tw.arena, short_dp)) {
                            tile_ungapped_fb[si] = static_cast<uint32_t>(sj);
                            break;
                        }
                    }
                    return;
                }

                tw.touched.clear();
                const uint32_t q_sample_mask = (len_i > 4096) ? 3u : ((len_i > 2048) ? 1u : 0u);
                uint64_t raw_win = 0;
                uint32_t run = 0;
                for (size_t p = 0; p < seq_i.size(); ++p) {
                    const uint8_t c = lut[static_cast<unsigned char>(seq_i[p])];
                    if (c == kInvalidResidue) { run = 0; raw_win = 0; continue; }
                    raw_win = ((raw_win << bits_per_aa) | c) & win_mask;
                    if (++run >= index_span) {
                        if (!pass_window_complexity(raw_win)) continue;
                        const uint32_t win = extract_index_key(raw_win);
                        if ((kmer_sample_bits(win) & q_sample_mask) != 0) continue;
                        const int32_t q_pos = static_cast<int32_t>(p + 1 - index_span);
                        const size_t h = ((static_cast<uint64_t>(win) * 11400714819323198485ULL) >> 32) &
                                         (kSurvTabSize - 1);

                        uint32_t nid = surv_head[h];
                        int steps = 0;
                        while (nid != UINT32_MAX && steps < 128) {
                            const SurvNode& nd = surv_nodes[nid];
                            if (nd.sj >= si) break;
                            if (nd.kmer_key == win) {
                                const uint32_t r_slot = survivors[nd.sj];
                                const uint32_t len_r = static_cast<uint32_t>(views[r_slot].size());
                                if (pass_length_gate(len_i, len_r, profile_.coverage, profile_.cov_mode)) {
                                    const uint16_t w = (len_r > 4096) ? 4u : ((len_r > 1024) ? 2u : 1u);
                                    const int32_t d = q_pos - static_cast<int32_t>(nd.pos16);
                                    if (tw.hit_counts[nd.sj] == 0) {
                                        tw.touched.push_back(nd.sj);
                                        tw.anchor_diag[nd.sj] = d;
                                        tw.diag_votes[nd.sj] = 1;
                                        tw.hit_counts[nd.sj] = w;
                                    } else if (std::abs(d - tw.anchor_diag[nd.sj]) <= colinear_tol) {
                                        if (tw.diag_votes[nd.sj] < 65535) ++tw.diag_votes[nd.sj];
                                        tw.hit_counts[nd.sj] = static_cast<uint16_t>(
                                            std::min<uint32_t>(65535u, static_cast<uint32_t>(tw.hit_counts[nd.sj]) + w));
                                    } else if (tw.diag_votes[nd.sj] <= 1) {
                                        tw.anchor_diag[nd.sj] = d;
                                        tw.diag_votes[nd.sj] = 1;
                                    } else {
                                        --tw.diag_votes[nd.sj];
                                    }
                                }
                            }
                            nid = nd.next;
                            ++steps;
                        }
                    }
                }

                const uint16_t min_hits = (profile_.similarity >= 0.85f)
                                              ? static_cast<uint16_t>(std::clamp<int>(static_cast<int>(len_i) / 35, 1, 16))
                                              : uint16_t{2};
                tw.cands.clear();
                for (uint32_t sj : tw.touched) {
                    const uint16_t hits = tw.hit_counts[sj];
                    tw.hit_counts[sj] = 0;
                    tw.diag_votes[sj] = 0;
                    if (hits >= min_hits) {
                        tw.cands.push_back(GreedyClusterWorkspace::CandHit{
                            sj, hits, static_cast<int16_t>(std::clamp(tw.anchor_diag[sj], -32767, 32767))});
                    }
                }
                if (tw.cands.empty()) return;

                if (tw.cands.size() > 8) {
                    std::partial_sort(tw.cands.begin(), tw.cands.begin() + 8, tw.cands.end(),
                                      [](const GreedyClusterWorkspace::CandHit& a,
                                         const GreedyClusterWorkspace::CandHit& b) {
                                          return (a.hits != b.hits) ? (a.hits > b.hits) : (a.rep_idx < b.rep_idx);
                                      });
                    tw.cands.resize(8);
                }
                std::sort(tw.cands.begin(), tw.cands.end(),
                          [](const GreedyClusterWorkspace::CandHit& a,
                             const GreedyClusterWorkspace::CandHit& b) {
                              return a.rep_idx < b.rep_idx;
                          });

                for (const auto& ch : tw.cands) {
                    const uint32_t sj = ch.rep_idx;
                    const uint32_t r_slot = survivors[sj];
                    const std::string_view seq_r = views[r_slot];
                    const int32_t diag = ch.diag_sum_last;
                    const auto de = align::evaluate_anchor_diagonal(seq_i, seq_r, diag, profile_);
                    if (de.decision == align::DiagDecision::AcceptUngapped) {
                        tile_ungapped_fb[si] = sj;
                        break;
                    }
                    if (de.decision == align::DiagDecision::Reject && ch.hits < 5) continue;
                    out_t.push_back(AlignPairTask{
                        qi, r_slot, ch.diag_sum_last, profile_.band_width});
                    out_r.push_back(TileDpRef{static_cast<uint32_t>(si), sj});
                }
            };

            if (nthreads > 1) {
                #pragma omp parallel num_threads(nthreads) reduction(+:total_dp)
                {
                    const int tid = omp_get_thread_num();
                    uint64_t short_dp = 0;
                    #pragma omp for schedule(dynamic, 2)
                    for (size_t si = 1; si < num_surv; ++si) {
                        scan_large_surv(si, tid, short_dp);
                    }
                    total_dp += short_dp;
                }
            } else {
                uint64_t short_dp = 0;
                for (size_t si = 1; si < num_surv; ++si) {
                    scan_large_surv(si, 0, short_dp);
                }
                total_dp += short_dp;
            }
        }

        if (num_surv > 1) {
            for (size_t si = 0; si < num_surv; ++si) {
                first_intra_hit[si] = tile_ungapped_fb[si];
            }
            size_t phase2_dp = 0;
            for (int t = 0; t < nthreads; ++t) phase2_dp += th_tasks[static_cast<size_t>(t)].size();
            if (phase2_dp > 0) {
                flat_tasks.clear();
                flat_refs.clear();
                flat_tasks.reserve(phase2_dp);
                flat_refs.reserve(phase2_dp);
                for (int t = 0; t < nthreads; ++t) {
                    flat_tasks.insert(flat_tasks.end(), th_tasks[static_cast<size_t>(t)].begin(), th_tasks[static_cast<size_t>(t)].end());
                    flat_refs.insert(flat_refs.end(), th_refs[static_cast<size_t>(t)].begin(), th_refs[static_cast<size_t>(t)].end());
                }
                total_dp += phase2_dp;
                flat_res.resize(phase2_dp);
                if (nthreads == 1) simd_arena.reset();
                align::align_banded_batch_views_simd(
                    flat_tasks.data(), flat_res.data(), phase2_dp,
                    [&](size_t m) noexcept {
                        return std::pair<std::string_view, std::string_view>{
                            views[flat_tasks[m].query_id], views[flat_tasks[m].target_id]};
                    },
                    profile_.similarity, profile_.coverage, profile_.cov_mode, FailSpanMode::None,
                    nthreads, (nthreads == 1) ? &simd_arena : nullptr);

                std::fill(tile_dp_settled.begin(), tile_dp_settled.begin() + static_cast<ptrdiff_t>(num_surv), 0);
                for (size_t m = 0; m < phase2_dp; ++m) {
                    if (flat_res[m].passed) {
                        const uint32_t si = flat_refs[m].local_k;
                        if (!tile_dp_settled[si]) {
                            tile_dp_settled[si] = 1;
                            first_intra_hit[si] = flat_refs[m].cand_id;
                        }
                    }
                }
            }
        }

        for (size_t si = 0; si < num_surv; ++si) {
            const uint32_t qi = survivors[si];
            const uint32_t hit_sj = first_intra_hit[si];
            uint32_t chosen_slot = UINT32_MAX;

            if (hit_sj != UINT32_MAX) {
                if (intra_is_rep[hit_sj]) {
                    chosen_slot = survivors[hit_sj];
                } else {
                    for (size_t rk = 0; rk < si; ++rk) {
                        if (intra_is_rep[rk] &&
                            match_pair_direct(qi, survivors[rk], fallback_arena, total_dp)) {
                            chosen_slot = survivors[rk];
                            break;
                        }
                    }
                }
            }

            if (chosen_slot == UINT32_MAX) {
                intra_is_rep[si] = 1;
                chosen_slot = qi;
                ws.rep_member_counts[qi] = 1;
                ++st.output_clusters;
            } else {
                ++ws.rep_member_counts[chosen_slot];
            }
            assigned_slot[qi] = chosen_slot;
        }

        for (size_t si = 0; si < num_surv; ++si) {
            if (intra_is_rep[si]) {
                const uint32_t qi = survivors[si];
                const uint32_t mc = ws.rep_member_counts[qi];
                const uint8_t init_tier = enable_hub_tiers_
                                              ? ((mc >= kMegaPromoteMembers) ? 2 : ((mc >= kHubPromoteMembers) ? 1 : 0))
                                              : 0;
                ws.rep_indices.push_back(qi);
                insert_into_tier(qi, views[qi], init_tier);
            }
        }

        if (progress != nullptr) progress->add(tile_n);
    }

    st.banded_alignments = total_dp;
    out_assignments.reserve(out_assignments.size() + count);
    for (size_t i = 0; i < count; ++i) {
        out_assignments.emplace_back(ordered_ids[i], ordered_ids[assigned_slot[i]]);
    }
}

template <typename IdT>
void LocalGreedyClustererT<IdT>::cluster_macro_group_exact_simd(
    const IdT* sorted_ids,
    const std::string_view* views,
    size_t count,
    size_t threads,
    GreedyClusterWorkspaceT<IdT>& ws,
    GreedyClusterStats& st,
    std::vector<std::pair<IdT, IdT>>& out_assignments) const {
    if (count < 64 || profile_.fast_mode) {
        cluster_macro_group(sorted_ids, views, count, ws, st, out_assignments);
        return;
    }

    const int nthreads = (!omp_in_parallel() && threads > 1) ? static_cast<int>(threads) : 1;

    size_t total_est_kmers = 0;
    for (size_t i = 0; i < count; ++i) {
        const size_t L = views[i].size();
        if (L > 4096) total_est_kmers += L / 4;
        else if (L > 1024) total_est_kmers += L / 2;
        else total_est_kmers += L;
    }
    const size_t init_target = std::min<size_t>(
        1ULL << 21,
        std::max<size_t>(4096, (profile_.similarity < 0.75f) ? (total_est_kmers * 2) : (total_est_kmers / 2)));
    size_t tab_cap = 4096;
    while (tab_cap < init_target) tab_cap <<= 1;
    size_t tab_mask = tab_cap - 1;

    if (ws.index_table.size() < tab_cap) {
        ws.index_table.assign(tab_cap, GreedyClusterWorkspace::HashBucket{});
    } else {
        for (uint32_t slot : ws.dirty_slots) {
            ws.index_table[slot] = GreedyClusterWorkspace::HashBucket{};
        }
    }
    ws.dirty_slots.clear();
    ws.posting_nodes.clear();
    ws.rep_indices.clear();
    ws.rep_member_counts.assign(count, 0);
    ws.rep_tier.assign(count, 0);
    ws.rep_hit_counts.assign(count, 0);
    ws.rep_diag_votes.assign(count, 0);
    ws.rep_anchor_diag.assign(count, 0);

    if (ws.par_threads.size() < static_cast<size_t>(nthreads)) {
        ws.par_threads.resize(static_cast<size_t>(nthreads));
    }
    if (nthreads > 1) {
        #pragma omp parallel num_threads(nthreads)
        {
            ws.par_threads[static_cast<size_t>(omp_get_thread_num())].ensure_size(count);
        }
    } else {
        ws.par_threads[0].ensure_size(count);
    }

    constexpr uint32_t kHubPromoteMembers  = 4;
    constexpr uint32_t kMegaPromoteMembers = 64;
    constexpr int kMaxMegaSteps   = 512;
    constexpr int kMaxHubSteps    = 128;
    constexpr int kMaxRecentSteps = 64;
    constexpr size_t kMaxCands    = 8;

    const bool use_spaced5 = (profile_.similarity < 0.48f);
    const bool use_spaced6 = !use_spaced5 && (profile_.alphabet_size <= 16);
    const uint8_t index_span = use_spaced5 ? 7 : (use_spaced6 ? 8 : 5);
    const uint8_t bits_per_aa = (use_spaced5 || use_spaced6) ? 4 : 5;
    const uint64_t win_mask = (1ULL << (index_span * bits_per_aa)) - 1ULL;
    const int32_t colinear_tol = std::max<int32_t>(16, profile_.band_width);
    const uint8_t* lut = profile_.alphabet_lut;
    const bool is_set_cover = (profile_.cluster_mode == ClusterMode::SetCover &&
                               profile_.cov_mode != CoverageMode::TargetShort);

    auto extract_index_key = [&](uint64_t w) noexcept -> uint32_t {
        if (use_spaced5) {
            return static_cast<uint32_t>(
                (w & 0xFFu) | (((w >> 12) & 0xFu) << 8) | (((w >> 20) & 0xFFu) << 12));
        }
        if (!use_spaced6) return static_cast<uint32_t>(w);
        return static_cast<uint32_t>(
            (w & 0xFFFu) | (((w >> 16) & 0xFu) << 12) | (((w >> 24) & 0xFFu) << 16));
    };
    auto pass_window_complexity = [&](uint64_t w) noexcept -> bool {
        if (use_spaced5) {
            uint32_t m = 0;
            for (int s = 0; s < 7; ++s) m |= (1u << ((w >> (s * 4)) & 0xFu));
            return __builtin_popcount(m) >= 3;
        }
        if (!use_spaced6) return true;
        uint32_t m = 0;
        for (int s = 0; s < 8; ++s) m |= (1u << ((w >> (s * 4)) & 0xFu));
        return __builtin_popcount(m) >= 4;
    };
    auto kmer_sample_bits = [](uint32_t win) noexcept -> uint32_t {
        return static_cast<uint32_t>((static_cast<uint64_t>(win) * 0x9E3779B97F4A7C15ULL) >> 62);
    };

    auto rehash_double = [&]() {
        std::vector<GreedyClusterWorkspace::HashBucket> saved;
        saved.reserve(ws.dirty_slots.size());
        for (uint32_t slot : ws.dirty_slots) {
            saved.push_back(ws.index_table[slot]);
            ws.index_table[slot] = GreedyClusterWorkspace::HashBucket{};
        }
        ws.dirty_slots.clear();
        tab_cap <<= 1;
        tab_mask = tab_cap - 1;
        if (ws.index_table.size() < tab_cap) {
            ws.index_table.resize(tab_cap, GreedyClusterWorkspace::HashBucket{});
        }
        for (const auto& entry : saved) {
            size_t rh = ((static_cast<uint64_t>(entry.kmer_key) * 11400714819323198485ULL) >> 32) & tab_mask;
            while (ws.index_table[rh].kmer_key != UINT32_MAX) rh = (rh + 1) & tab_mask;
            ws.index_table[rh] = entry;
            ws.dirty_slots.push_back(static_cast<uint32_t>(rh));
        }
    };

    auto insert_into_tier = [&](uint32_t rep_slot_idx, std::string_view seq, uint8_t tier) {
        const uint8_t eff_tier = enable_hub_tiers_ ? tier : 0;
        ws.rep_tier[rep_slot_idx] = eff_tier;
        const uint16_t rep_stride = (seq.size() > 4096) ? 4u : ((seq.size() > 1024) ? 2u : 1u);
        const uint32_t sample_mask = rep_stride - 1u;
        uint64_t raw_win = 0;
        uint32_t run = 0;
        for (size_t p = 0; p < seq.size(); ++p) {
            const uint8_t c = lut[static_cast<unsigned char>(seq[p])];
            if (c == kInvalidResidue) { run = 0; raw_win = 0; continue; }
            raw_win = ((raw_win << bits_per_aa) | c) & win_mask;
            if (++run >= index_span) {
                if (!pass_window_complexity(raw_win)) continue;
                const uint32_t win = extract_index_key(raw_win);
                if ((kmer_sample_bits(win) & sample_mask) != 0) continue;
                const size_t start_pos = p + 1 - index_span;

                size_t h = ((static_cast<uint64_t>(win) * 11400714819323198485ULL) >> 32) & tab_mask;
                while (ws.index_table[h].kmer_key != UINT32_MAX && ws.index_table[h].kmer_key != win) {
                    h = (h + 1) & tab_mask;
                }
                if (ws.index_table[h].kmer_key == UINT32_MAX) {
                    if ((ws.dirty_slots.size() + 1) * 2 >= tab_cap) {
                        rehash_double();
                        h = ((static_cast<uint64_t>(win) * 11400714819323198485ULL) >> 32) & tab_mask;
                        while (ws.index_table[h].kmer_key != UINT32_MAX) h = (h + 1) & tab_mask;
                    }
                    ws.index_table[h].kmer_key = win;
                    ws.dirty_slots.push_back(static_cast<uint32_t>(h));
                }
                auto& bkt = ws.index_table[h];
                uint32_t& head_ref = (eff_tier == 2) ? bkt.mega_head
                                                     : ((eff_tier == 1) ? bkt.hub_head : bkt.recent_head);
                if (head_ref != UINT32_MAX && ws.posting_nodes[head_ref].rep_idx == rep_slot_idx) continue;
                const uint32_t node_id = static_cast<uint32_t>(ws.posting_nodes.size());
                ws.posting_nodes.push_back(GreedyClusterWorkspace::PostingNode{
                    rep_slot_idx,
                    static_cast<uint16_t>(std::min<size_t>(65534, start_pos)),
                    rep_stride,
                    head_ref});
                head_ref = node_id;
            }
        }
    };

    // Exact k-mer probe & top-8 candidate ranking identical to `cluster_macro_group`
    auto probe_candidates = [&](std::string_view seq_i,
                                uint16_t* hit_counts,
                                uint16_t* diag_votes,
                                int32_t* anchor_diag,
                                std::vector<uint32_t>& touched,
                                std::vector<GreedyClusterWorkspace::CandHit>& out_cands) {
        out_cands.clear();
        const uint32_t len_i = static_cast<uint32_t>(seq_i.size());
        if (ws.rep_indices.empty() || len_i < index_span) return;

        touched.clear();
        const uint16_t q_stride = (len_i > 4096) ? 4u : ((len_i > 2048) ? 2u : 1u);
        const uint32_t q_sample_mask = q_stride - 1u;
        uint64_t raw_win = 0;
        uint32_t run = 0;

        auto accumulate_tier_list = [&](uint32_t head_idx,
                                        uint8_t expected_tier,
                                        int max_steps,
                                        int32_t q_pos) {
            uint32_t node_idx = head_idx;
            int steps = 0;
            while (node_idx != UINT32_MAX && steps < max_steps) {
                const auto& nd = ws.posting_nodes[node_idx];
                const uint32_t r_slot = nd.rep_idx;
                if (ws.rep_tier[r_slot] != expected_tier) {
                    node_idx = nd.next;
                    continue;
                }
                const uint32_t len_r = static_cast<uint32_t>(views[r_slot].size());
                if (!pass_length_gate(len_i, len_r, profile_.coverage, profile_.cov_mode)) {
                    if (!is_set_cover && profile_.cov_mode != CoverageMode::TargetShort) {
                        if (expected_tier == 0 ||
                            !pass_length_gate(
                                len_i,
                                static_cast<uint32_t>(static_cast<float>(len_r) * profile_.coverage),
                                profile_.coverage, profile_.cov_mode)) {
                            break;
                        }
                    }
                    node_idx = nd.next;
                    continue;
                }
                const uint16_t eff_w = std::max<uint16_t>(nd.weight, q_stride);
                const int32_t d = q_pos - static_cast<int32_t>(nd.pos16);
                if (hit_counts[r_slot] == 0) {
                    touched.push_back(r_slot);
                    anchor_diag[r_slot] = d;
                    diag_votes[r_slot] = 1;
                    hit_counts[r_slot] = eff_w;
                } else if (std::abs(d - anchor_diag[r_slot]) <= colinear_tol) {
                    if (diag_votes[r_slot] < 65535) ++diag_votes[r_slot];
                    hit_counts[r_slot] = static_cast<uint16_t>(
                        std::min<uint32_t>(65535u, static_cast<uint32_t>(hit_counts[r_slot]) + eff_w));
                } else if (diag_votes[r_slot] <= 1) {
                    anchor_diag[r_slot] = d;
                    diag_votes[r_slot] = 1;
                } else {
                    --diag_votes[r_slot];
                }
                node_idx = nd.next;
                ++steps;
            }
        };

        for (size_t p = 0; p < seq_i.size(); ++p) {
            const uint8_t c = lut[static_cast<unsigned char>(seq_i[p])];
            if (c == kInvalidResidue) { run = 0; raw_win = 0; continue; }
            raw_win = ((raw_win << bits_per_aa) | c) & win_mask;
            if (++run >= index_span) {
                if (!pass_window_complexity(raw_win)) continue;
                const uint32_t win = extract_index_key(raw_win);
                if ((kmer_sample_bits(win) & q_sample_mask) != 0) continue;
                const int32_t q_pos = static_cast<int32_t>(p + 1 - index_span);

                size_t h = ((static_cast<uint64_t>(win) * 11400714819323198485ULL) >> 32) & tab_mask;
                while (ws.index_table[h].kmer_key != UINT32_MAX) {
                    if (ws.index_table[h].kmer_key == win) {
                        const auto& bkt = ws.index_table[h];
                        if (enable_hub_tiers_) {
                            accumulate_tier_list(bkt.mega_head, 2, kMaxMegaSteps, q_pos);
                            accumulate_tier_list(bkt.hub_head, 1, kMaxHubSteps, q_pos);
                        }
                        accumulate_tier_list(
                            bkt.recent_head, 0, enable_hub_tiers_ ? kMaxRecentSteps : 96, q_pos);
                        break;
                    }
                    h = (h + 1) & tab_mask;
                }
            }
        }

        const uint16_t min_hits = (profile_.similarity >= 0.85f)
                                      ? static_cast<uint16_t>(std::clamp<int>(static_cast<int>(len_i) / 60, 1, 8))
                                      : uint16_t{1};
        for (uint32_t r_slot : touched) {
            const uint16_t hits = hit_counts[r_slot];
            hit_counts[r_slot] = 0;
            diag_votes[r_slot] = 0;
            if (hits >= min_hits) {
                out_cands.push_back(GreedyClusterWorkspace::CandHit{
                    r_slot, hits, static_cast<int16_t>(std::clamp(anchor_diag[r_slot], -32767, 32767))});
            }
        }
        if (out_cands.empty()) return;

        if (out_cands.size() > kMaxCands) {
            std::partial_sort(out_cands.begin(), out_cands.begin() + kMaxCands, out_cands.end(),
                              [](const GreedyClusterWorkspace::CandHit& a,
                                 const GreedyClusterWorkspace::CandHit& b) {
                                  return (a.hits != b.hits) ? (a.hits > b.hits) : (a.rep_idx < b.rep_idx);
                              });
            out_cands.resize(kMaxCands);
        } else {
            std::sort(out_cands.begin(), out_cands.end(),
                      [](const GreedyClusterWorkspace::CandHit& a,
                         const GreedyClusterWorkspace::CandHit& b) {
                          return (a.hits != b.hits) ? (a.hits > b.hits) : (a.rep_idx < b.rep_idx);
                      });
        }
        const uint32_t best_hits = out_cands[0].hits;
        auto is_strong_cand = [&](const GreedyClusterWorkspace::CandHit& c) noexcept -> bool {
            return (static_cast<uint32_t>(c.hits) * 4u >= best_hits * 3u) ||
                   (ws.rep_tier[c.rep_idx] == 2 && static_cast<uint32_t>(c.hits) * 2u >= best_hits);
        };
        std::sort(out_cands.begin(), out_cands.end(),
                  [&](const GreedyClusterWorkspace::CandHit& a,
                     const GreedyClusterWorkspace::CandHit& b) {
                      const bool sa = is_strong_cand(a);
                      const bool sb = is_strong_cand(b);
                      if (sa != sb) return sa;
                      if (sa) return a.rep_idx < b.rep_idx;
                      return (a.hits != b.hits) ? (a.hits > b.hits) : (a.rep_idx < b.rep_idx);
                  });
    };

    struct CachedDpEntry {
        uint32_t r_slot = UINT32_MAX;
        int32_t diag = 0;
        uint8_t passed = 0;
    };
    struct PreEvalRef {
        uint32_t local_k;
        uint8_t slot_c;
    };

    const size_t max_tile = 256;
    std::vector<std::array<CachedDpEntry, kMaxCands>> dp_cache(max_tile);
    std::vector<uint8_t> dp_cache_cnt(max_tile, 0);
    std::vector<uint32_t> snap_ungapped(max_tile, UINT32_MAX);
    std::vector<uint8_t> snap_exact(max_tile, 1);
    std::vector<std::vector<AlignPairTask>> th_tasks(static_cast<size_t>(nthreads));
    std::vector<std::vector<PreEvalRef>> th_refs(static_cast<size_t>(nthreads));
    std::vector<AlignPairTask> flat_tasks;
    std::vector<PreEvalRef> flat_refs;
    std::vector<AlignPairResult> flat_res;
    ScratchArena simd_arena(256ULL * 1024);
    ScratchArena scalar_arena(256ULL * 1024);

    out_assignments.reserve(out_assignments.size() + count);

    for (size_t b_start = 0; b_start < count;) {
        // Seed the first 16 Set-Cover top-gain centers sequentially (< 50 us) so the index is populated
        // before the first 96/256-item 32-lane AVX-512 snapshot pre-evaluation tile!
        const size_t tile_n = (b_start == 0)
                                  ? std::min<size_t>(count, 16)
                                  : std::min<size_t>(count - b_start, max_tile);
        const bool run_pre_simd = (b_start > 0 && !ws.rep_indices.empty());

        if (run_pre_simd) {
            std::fill(dp_cache_cnt.begin(), dp_cache_cnt.begin() + static_cast<ptrdiff_t>(tile_n), 0);
            std::fill(snap_ungapped.begin(), snap_ungapped.begin() + static_cast<ptrdiff_t>(tile_n), UINT32_MAX);
            std::fill(snap_exact.begin(), snap_exact.begin() + static_cast<ptrdiff_t>(tile_n), 1);
            for (int t = 0; t < nthreads; ++t) {
                th_tasks[static_cast<size_t>(t)].clear();
                th_refs[static_cast<size_t>(t)].clear();
            }

            auto pre_scan_k = [&](size_t k, int tid) {
                auto& tw = ws.par_threads[static_cast<size_t>(tid)];
                auto& out_t = th_tasks[static_cast<size_t>(tid)];
                auto& out_r = th_refs[static_cast<size_t>(tid)];
                const size_t i = b_start + k;
                const std::string_view seq_i = views[i];
                const uint32_t len_i = static_cast<uint32_t>(seq_i.size());

                probe_candidates(seq_i, tw.hit_counts.data(), tw.diag_votes.data(),
                                 tw.anchor_diag.data(), tw.touched, tw.cands);
                uint8_t c_cnt = 0;
                for (const auto& ch : tw.cands) {
                    const uint32_t r_slot = ch.rep_idx;
                    const std::string_view seq_r = views[r_slot];
                    const int32_t diag = tw.anchor_diag[r_slot];
                    const auto de = align::evaluate_anchor_diagonal(seq_i, seq_r, diag, profile_);
                    if (de.decision == align::DiagDecision::AcceptUngapped) {
                        snap_ungapped[k] = r_slot;
                        break;
                    }
                    if (de.decision == align::DiagDecision::Reject &&
                        ch.hits < std::max<uint32_t>(5u, len_i / 100u)) {
                        continue;
                    }
                    if (diag < -32767 || diag > 32767) {
                        snap_exact[k] = 0;
                        break;
                    }
                    dp_cache[k][c_cnt] = CachedDpEntry{r_slot, diag, 0};
                    out_t.push_back(AlignPairTask{
                        static_cast<LocalSeqId>(i), r_slot, static_cast<int16_t>(diag), profile_.band_width});
                    out_r.push_back(PreEvalRef{static_cast<uint32_t>(k), c_cnt});
                    ++c_cnt;
                }
                dp_cache_cnt[k] = c_cnt;
            };

            if (nthreads > 1) {
                #pragma omp parallel num_threads(nthreads)
                {
                    const int tid = omp_get_thread_num();
                    #pragma omp for schedule(dynamic, 4)
                    for (size_t k = 0; k < tile_n; ++k) pre_scan_k(k, tid);
                }
            } else {
                for (size_t k = 0; k < tile_n; ++k) pre_scan_k(k, 0);
            }

            size_t total_pre_dp = 0;
            for (int t = 0; t < nthreads; ++t) total_pre_dp += th_tasks[static_cast<size_t>(t)].size();
            if (total_pre_dp > 0) {
                flat_tasks.clear();
                flat_refs.clear();
                flat_tasks.reserve(total_pre_dp);
                flat_refs.reserve(total_pre_dp);
                for (int t = 0; t < nthreads; ++t) {
                    flat_tasks.insert(flat_tasks.end(), th_tasks[static_cast<size_t>(t)].begin(), th_tasks[static_cast<size_t>(t)].end());
                    flat_refs.insert(flat_refs.end(), th_refs[static_cast<size_t>(t)].begin(), th_refs[static_cast<size_t>(t)].end());
                }
                flat_res.resize(total_pre_dp);
                if (nthreads == 1) simd_arena.reset();
                align::align_banded_batch_views_simd(
                    flat_tasks.data(), flat_res.data(), total_pre_dp,
                    [&](size_t m) noexcept {
                        return std::pair<std::string_view, std::string_view>{
                            views[flat_tasks[m].query_id], views[flat_tasks[m].target_id]};
                    },
                    profile_.similarity, profile_.coverage, profile_.cov_mode, FailSpanMode::None,
                    nthreads, (nthreads == 1) ? &simd_arena : nullptr);

                for (size_t m = 0; m < total_pre_dp; ++m) {
                    const auto& rf = flat_refs[m];
                    dp_cache[rf.local_k][rf.slot_c].passed = flat_res[m].passed ? 1 : 0;
                }
            }
        }

        // Exact sequential commit (`100%` bit-for-bit identical to `cluster_macro_group`!)
        bool index_mutated = !run_pre_simd;
        for (size_t k = 0; k < tile_n; ++k) {
            const size_t i = b_start + k;
            const std::string_view seq_i = views[i];
            const uint32_t len_i = static_cast<uint32_t>(seq_i.size());
            uint32_t assigned_r_slot = UINT32_MAX;

            if (!index_mutated && snap_exact[k]) {
                const uint8_t c_cnt = dp_cache_cnt[k];
                for (uint8_t c = 0; c < c_cnt; ++c) {
                    ++st.banded_alignments;
                    if (dp_cache[k][c].passed) {
                        assigned_r_slot = dp_cache[k][c].r_slot;
                        break;
                    }
                }
                if (assigned_r_slot == UINT32_MAX) {
                    assigned_r_slot = snap_ungapped[k];
                }
            } else if (!ws.rep_indices.empty() && len_i >= index_span) {
                probe_candidates(seq_i, ws.rep_hit_counts.data(), ws.rep_diag_votes.data(),
                                 ws.rep_anchor_diag.data(), ws.touched_reps, ws.candidates);
                const uint8_t c_cnt = run_pre_simd ? dp_cache_cnt[k] : uint8_t{0};

                for (const auto& ch : ws.candidates) {
                    const uint32_t r_slot = ch.rep_idx;
                    const std::string_view seq_r = views[r_slot];
                    const int32_t diag = ws.rep_anchor_diag[r_slot];

                    const auto diag_eval = align::evaluate_anchor_diagonal(seq_i, seq_r, diag, profile_);
                    if (diag_eval.decision == align::DiagDecision::AcceptUngapped) {
                        assigned_r_slot = r_slot;
                        break;
                    }
                    if (diag_eval.decision == align::DiagDecision::Reject &&
                        ch.hits < std::max<uint32_t>(5u, len_i / 100u)) {
                        continue;
                    }

                    bool found_cached = false;
                    bool cached_pass = false;
                    for (uint8_t c = 0; c < c_cnt; ++c) {
                        if (dp_cache[k][c].r_slot == r_slot && dp_cache[k][c].diag == diag) {
                            found_cached = true;
                            cached_pass = (dp_cache[k][c].passed != 0);
                            break;
                        }
                    }
                    if (found_cached) {
                        ++st.banded_alignments;
                        if (cached_pass) {
                            assigned_r_slot = r_slot;
                            break;
                        }
                    } else {
                        scalar_arena.reset();
                        const auto sw = eval_gapped_or_fast(
                            seq_i, seq_r, diag, profile_, scalar_arena, st.banded_alignments);
                        if (sw.passed) {
                            assigned_r_slot = r_slot;
                            break;
                        }
                    }
                }
            }

            if (assigned_r_slot == UINT32_MAX) {
                const uint32_t my_slot = static_cast<uint32_t>(i);
                ws.rep_indices.push_back(my_slot);
                ws.rep_member_counts[my_slot] = 1;
                insert_into_tier(my_slot, seq_i, 0);
                assigned_r_slot = my_slot;
                ++st.output_clusters;
                index_mutated = true;
            } else {
                const uint32_t mc = ++ws.rep_member_counts[assigned_r_slot];
                if (enable_hub_tiers_) {
                    if (mc >= kMegaPromoteMembers && ws.rep_tier[assigned_r_slot] < 2) {
                        insert_into_tier(assigned_r_slot, views[assigned_r_slot], 2);
                        index_mutated = true;
                    } else if (mc >= kHubPromoteMembers && ws.rep_tier[assigned_r_slot] < 1) {
                        insert_into_tier(assigned_r_slot, views[assigned_r_slot], 1);
                        index_mutated = true;
                    }
                }
            }
            out_assignments.emplace_back(sorted_ids[i], sorted_ids[assigned_r_slot]);
        }

        b_start += tile_n;
    }
}

template class LocalGreedyClustererT<uint32_t>;
template class LocalGreedyClustererT<uint64_t>;

}  // namespace yclust
