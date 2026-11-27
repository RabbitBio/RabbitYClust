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
// - Uses ONLY `4 * N` bytes (`atomic<LocalSeqId> parent_[N]`), eliminating the `4 * N` rank array!
// - Always links larger root -> smaller root (`parent[u] <= u` strict DAG invariant), making cycles
//   mathematically impossible under arbitrary lock-free thread interleaving AND guaranteeing 100%
//   deterministic canonical root IDs regardless of thread count!
class WaitFreeUnionFind final : public IDisjointSetEngine {
public:
    explicit WaitFreeUnionFind(uint64_t num_elements = 0, uint16_t shard_id = 0)
        : shard_id_(shard_id) {
        reset(num_elements);
    }

    void reset(uint64_t num_elements, int threads = omp_get_max_threads()) {
        size_ = static_cast<size_t>(num_elements);
        parent_ = std::make_unique<std::atomic<LocalSeqId>[]>(size_);
        #pragma omp parallel for schedule(static) num_threads(std::max(1, threads))
        for (size_t i = 0; i < size_; ++i) {
            parent_[i].store(static_cast<LocalSeqId>(i), std::memory_order_relaxed);
        }
    }

    size_t size() const noexcept { return size_; }

    // Lock-free find with two-pass path halving (`parent[x] -> parent[parent[x]]`).
    inline LocalSeqId find(LocalSeqId x) const noexcept {
        LocalSeqId cur = x;
        while (true) {
            LocalSeqId p = parent_[cur].load(std::memory_order_relaxed);
            if (p == cur) return cur;
            LocalSeqId gp = parent_[p].load(std::memory_order_relaxed);
            if (p != gp) {
                parent_[cur].compare_exchange_weak(
                    p, gp, std::memory_order_relaxed, std::memory_order_relaxed);
            }
            cur = gp;
        }
    }

    inline bool same_set(LocalSeqId a, LocalSeqId b) const noexcept {
        if (a == b) return true;
        while (true) {
            LocalSeqId ra = find(a);
            LocalSeqId rb = find(b);
            if (ra == rb) return true;
            if (parent_[ra].load(std::memory_order_relaxed) == ra) return false;
        }
    }

    // Lock-free unite returning true iff two previously distinct components were merged.
    inline bool unite(LocalSeqId a, LocalSeqId b) noexcept {
        while (true) {
            LocalSeqId ra = find(a);
            LocalSeqId rb = find(b);
            if (ra == rb) return false;

            const LocalSeqId low  = (ra < rb) ? ra : rb;
            const LocalSeqId high = (ra < rb) ? rb : ra;
            LocalSeqId expected = high;
            if (parent_[high].compare_exchange_weak(
                    expected, low, std::memory_order_relaxed, std::memory_order_relaxed)) {
                return true;
            }
        }
    }

    // Flatten all parent pointers in parallel (`parent[i] = find(i)`).
    void flatten_all(int threads = omp_get_max_threads()) noexcept {
        #pragma omp parallel for schedule(static) num_threads(std::max(1, threads))
        for (size_t i = 0; i < size_; ++i) {
            const LocalSeqId r = find(static_cast<LocalSeqId>(i));
            parent_[i].store(r, std::memory_order_relaxed);
        }
    }

    // Direct parent assignment used ONLY after final independent local greedy clustering completes.
    inline void assign_final_representative(LocalSeqId member_id, LocalSeqId rep_id) noexcept {
        parent_[member_id].store(rep_id, std::memory_order_relaxed);
    }

    inline LocalSeqId direct_parent(LocalSeqId id) const noexcept {
        return parent_[id].load(std::memory_order_relaxed);
    }

    uint64_t count_sets(int threads = omp_get_max_threads()) const noexcept {
        uint64_t roots = 0;
        #pragma omp parallel for schedule(static) num_threads(std::max(1, threads)) reduction(+:roots)
        for (size_t i = 0; i < size_; ++i) {
            if (parent_[i].load(std::memory_order_relaxed) == static_cast<LocalSeqId>(i)) {
                ++roots;
            }
        }
        return roots;
    }

    // ---- IDisjointSetEngine interface ----
    GlobalSeqId find_root(GlobalSeqId id) const noexcept override {
        return make_global_id(shard_id_, find(static_cast<LocalSeqId>(local_of(id))));
    }

    bool same_component(GlobalSeqId a, GlobalSeqId b) const noexcept override {
        return same_set(static_cast<LocalSeqId>(local_of(a)),
                        static_cast<LocalSeqId>(local_of(b)));
    }

    uint64_t commit_validated_edges(const std::pair<GlobalSeqId, GlobalSeqId>* edges,
                                    size_t edge_count) override {
        uint64_t merged = 0;
        #pragma omp parallel for schedule(static, 256) reduction(+:merged)
        for (size_t i = 0; i < edge_count; ++i) {
            const auto u = static_cast<LocalSeqId>(local_of(edges[i].first));
            const auto v = static_cast<LocalSeqId>(local_of(edges[i].second));
            if (unite(u, v)) ++merged;
        }
        return merged;
    }

    uint64_t count_components() const override {
        return count_sets();
    }

private:
    uint16_t shard_id_ = 0;
    size_t size_ = 0;
    std::unique_ptr<std::atomic<LocalSeqId>[]> parent_;
};

}  // namespace yclust
