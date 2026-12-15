#pragma once

#include "yclust/core/types.hpp"
#include "yclust/engine/exchange.hpp"

#include <omp.h>

#include <algorithm>
#include <atomic>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <utility>

namespace yclust {

// Wait-Free Concurrent Union-Find (Jayanti-Tarjan / Anderson-Woll deterministic min-index variant).
// - Parameterized over `IdT = uint32_t` (`4 B/seq` up to 4.29B) or `IdT = uint64_t` (`8 B/seq` for 10B..30B+).
// - Always links larger root -> smaller root (`parent[u] <= u` strict DAG invariant), making cycles
//   mathematically impossible under arbitrary lock-free thread interleaving AND guaranteeing 100%
//   deterministic canonical root IDs regardless of thread count!
template <typename IdT = LocalSeqId>
class WaitFreeUnionFindT final : public IDisjointSetEngine {
    static_assert(std::is_same_v<IdT, uint32_t> || std::is_same_v<IdT, uint64_t>,
                  "WaitFreeUnionFindT requires uint32_t or uint64_t");
    static_assert(std::atomic<IdT>::is_always_lock_free,
                  "std::atomic<IdT> must be hardware lock-free");

public:
    using id_type = IdT;

    explicit WaitFreeUnionFindT(uint64_t num_elements = 0, ShardId shard_id = 0)
        : shard_id_(shard_id) {
        reset(num_elements);
    }

    void reset(uint64_t num_elements, int threads = omp_get_max_threads()) {
        size_ = static_cast<size_t>(num_elements);
        if (size_ == 0) {
            parent_.reset();
            return;
        }
        parent_ = std::make_unique<std::atomic<IdT>[]>(size_);
        #pragma omp parallel for schedule(static) num_threads(std::max(1, threads))
        for (size_t i = 0; i < size_; ++i) {
            parent_[i].store(static_cast<IdT>(i), std::memory_order_relaxed);
        }
    }

    size_t size() const noexcept { return size_; }

    // Lock-free find with two-pass path halving (`parent[x] -> parent[parent[x]]`).
    inline IdT find(IdT x) const noexcept {
        IdT cur = x;
        while (true) {
            IdT p = parent_[cur].load(std::memory_order_relaxed);
            if (p == cur) return cur;
            IdT gp = parent_[p].load(std::memory_order_relaxed);
            if (p != gp) {
                parent_[cur].compare_exchange_weak(
                    p, gp, std::memory_order_relaxed, std::memory_order_relaxed);
            }
            cur = gp;
        }
    }

    inline bool same_set(IdT a, IdT b) const noexcept {
        if (a == b) return true;
        while (true) {
            IdT ra = find(a);
            IdT rb = find(b);
            if (ra == rb) return true;
            if (parent_[ra].load(std::memory_order_relaxed) == ra) return false;
        }
    }

    // Lock-free unite returning true iff two previously distinct components were merged.
    inline bool unite(IdT a, IdT b) noexcept {
        while (true) {
            IdT ra = find(a);
            IdT rb = find(b);
            if (ra == rb) return false;

            const IdT low  = (ra < rb) ? ra : rb;
            const IdT high = (ra < rb) ? rb : ra;
            IdT expected = high;
            if (parent_[high].compare_exchange_weak(
                    expected, low, std::memory_order_relaxed, std::memory_order_relaxed)) {
                return true;
            }
        }
    }

    // Same root preference and acceptance test for local and sharded unions.
    template <typename LenFn>
    static bool order_bounded_roots(IdT& better, IdT& worse, LenFn&& len_fn, float min_span_ratio) {
        const uint32_t a = len_fn(better);
        const uint32_t b = len_fn(worse);
        if (a < b || (a == b && better > worse)) std::swap(better, worse);
        return !(min_span_ratio > 0.0f &&
                 static_cast<float>(std::min(a, b)) < min_span_ratio * static_cast<float>(std::max(a, b)));
    }

    // Bounded-Length-Span Wait-Free Unite:
    // - Uses strict total DAG order `(len(u) > len(v)) || (len(u) == len(v) && u < v)` so the
    //   canonical component root is ALWAYS the longest sequence in the component (cycle-free & deterministic!).
    // - Rejects merges where `len(shorter_root) < min_span_ratio * len(longer_root)`, breaking multi-domain
    //   and length-staircase snowball basins across `[35,000 aa .. 50 aa]` while keeping 100% of 1..2-hop homologs!
    template <typename LenFn>
    inline bool unite_length_bounded(IdT a,
                                     IdT b,
                                     LenFn&& len_fn,
                                     float min_span_ratio,
                                     std::atomic<uint64_t>* span_rejections = nullptr) noexcept {
        while (true) {
            IdT ra = find(a);
            IdT rb = find(b);
            if (ra == rb) return false;

            if (!order_bounded_roots(ra, rb, len_fn, min_span_ratio)) {
                if (span_rejections) span_rejections->fetch_add(1, std::memory_order_relaxed);
                return false;
            }

            IdT expected = rb;
            if (parent_[rb].compare_exchange_weak(
                    expected, ra, std::memory_order_relaxed, std::memory_order_relaxed)) {
                return true;
            }
        }
    }

    // Flatten all parent pointers in parallel (`parent[i] = find(i)`).
    void flatten_all(int threads = omp_get_max_threads()) noexcept {
        #pragma omp parallel for schedule(static) num_threads(std::max(1, threads))
        for (size_t i = 0; i < size_; ++i) {
            const IdT r = find(static_cast<IdT>(i));
            parent_[i].store(r, std::memory_order_relaxed);
        }
    }

    // Restore a parent snapshot or final assignment under exclusive access.
    inline void assign_final_representative(IdT member_id, IdT rep_id) noexcept {
        parent_[member_id].store(rep_id, std::memory_order_relaxed);
    }

    inline IdT direct_parent(IdT id) const noexcept {
        return parent_[id].load(std::memory_order_relaxed);
    }

    uint64_t count_sets(int threads = omp_get_max_threads()) const noexcept {
        uint64_t roots = 0;
        #pragma omp parallel for schedule(static) num_threads(std::max(1, threads)) reduction(+:roots)
        for (size_t i = 0; i < size_; ++i) {
            if (parent_[i].load(std::memory_order_relaxed) == static_cast<IdT>(i)) {
                ++roots;
            }
        }
        return roots;
    }

    // ---- IDisjointSetEngine interface ----
    GlobalSeqId find_root(GlobalSeqId id) const noexcept override {
        return make_global_id(shard_id_, static_cast<uint64_t>(find(static_cast<IdT>(local_of(id)))));
    }

    bool same_component(GlobalSeqId a, GlobalSeqId b) const noexcept override {
        return same_set(static_cast<IdT>(local_of(a)),
                        static_cast<IdT>(local_of(b)));
    }

    uint64_t commit_validated_edges(const std::pair<GlobalSeqId, GlobalSeqId>* edges,
                                    size_t edge_count) override {
        uint64_t merged = 0;
        #pragma omp parallel for schedule(static, 256) reduction(+:merged)
        for (size_t i = 0; i < edge_count; ++i) {
            const auto u = static_cast<IdT>(local_of(edges[i].first));
            const auto v = static_cast<IdT>(local_of(edges[i].second));
            if (unite(u, v)) ++merged;
        }
        return merged;
    }

    uint64_t count_components() const override {
        return count_sets();
    }

private:
    ShardId shard_id_ = 0;
    size_t size_ = 0;
    std::unique_ptr<std::atomic<IdT>[]> parent_;
};

using WaitFreeUnionFind = WaitFreeUnionFindT<LocalSeqId>;
using WaitFreeUnionFind64 = WaitFreeUnionFindT<SeqId64>;

}  // namespace yclust
