#pragma once

#include "yclust/cluster/union_find.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <unordered_map>
#include <vector>

namespace yclust {

// Only the pipeline's main thread calls these operations. The indices are
// positions in the current pass, not ordinals in the original input.
template<class IdT>
struct ParentStore {
    static constexpr size_t batch = 1u << 18;
    virtual ~ParentStore() = default;
    virtual void reset(uint64_t n) = 0;
    virtual void read(const IdT* ids, IdT* parents, size_t n) = 0;
    virtual void write(const IdT* ids, const IdT* parents, size_t n) = 0;
    virtual void read_range(uint64_t start, IdT* parents, size_t n) = 0;
    virtual uint64_t flatten_and_count() = 0;
    // When all owners share an addressable window, rank zero has exclusive
    // access between collective resets and round-end flatten operations.
    virtual IdT* shared_data() noexcept { return nullptr; }

    // A later radix partition can inspect direct parents. Replay the CPU
    // path-halving writes in request order when those writes are observable.
    void roots(const IdT* ids, IdT* out, size_t n, bool halve);
};

namespace detail {

// Shared lookups are either parallel and read-only, or serial in CPU order.
// Only the latter can change a path that a later radix partition observes.
template<bool Halve, class IdT>
inline IdT shared_root(IdT* parents, IdT x) noexcept {
    for (;;) {
        const IdT p = parents[x];
        if (p == x) return x;
        const IdT gp = parents[p];
        if (p == gp) return p;
        if constexpr (Halve) parents[x] = gp;
        x = gp;
    }
}

// Compact a bounded set of requests and all ancestors without mutating them.
// Sorted IDs preserve the smaller-ID tie breaker for equal-length roots.
template<class IdT>
struct ParentWindow {
    std::vector<IdT> ids, original, slots;
    WaitFreeUnionFindT<IdT> local;

    bool load(ParentStore<IdT>& store, const IdT* keys, size_t n) {
        const size_t limit = std::min(4*n + 1024, 4*ParentStore<IdT>::batch);
        if (n > limit) return false;
        std::unordered_map<IdT, IdT> snapshot;
        snapshot.reserve(n);
        ids.clear();
        ids.reserve(n);
        for (size_t i = 0; i < n; ++i)
            if (snapshot.emplace(keys[i], keys[i]).second) ids.push_back(keys[i]);
        // Read only newly discovered ancestors. Each distinct ID makes at
        // most one round trip even if many endpoints share a deep chain.
        for (size_t first = 0; first < ids.size();) {
            const size_t end = ids.size();
            original.resize(end-first);
            store.read(ids.data()+first, original.data(), end-first);
            for (size_t i = first; i < end; ++i) {
                const IdT p = original[i-first];
                if (p == ids[i]) continue;
                snapshot.at(ids[i]) = p;
                if (snapshot.emplace(p, p).second) {
                    if (ids.size() == limit) return false;
                    ids.push_back(p);
                }
            }
            first = end;
        }
        std::sort(ids.begin(), ids.end());
        original.resize(ids.size());
        for (size_t i = 0; i < ids.size(); ++i) {
            auto& entry = snapshot.at(ids[i]);
            original[i] = entry;
            entry = static_cast<IdT>(i);
        }
        local.reset(ids.size(), 1);
        for (size_t i = 0; i < ids.size(); ++i)
            local.assign_final_representative(i, original[i] == ids[i] ? i : snapshot.at(original[i]));
        slots.resize(n);
        for (size_t i = 0; i < n; ++i) slots[i] = snapshot.at(keys[i]);
        return true;
    }

    void commit(ParentStore<IdT>& store) {
        std::vector<IdT> changed, values;
        for (size_t i = 0; i < ids.size(); ++i) {
            const IdT p = ids[local.direct_parent(i)];
            if (p != original[i]) {
                changed.push_back(ids[i]);
                values.push_back(p);
            }
        }
        if (!changed.empty()) store.write(changed.data(), values.data(), changed.size());
    }
};

// A single exceptionally deep path may exceed even a one-edge window.
// Walk it with constant scratch, including writes for rejected unions.
template<class IdT>
IdT halve_one(ParentStore<IdT>& store, IdT x) {
    for (;;) {
        IdT p, gp;
        store.read(&x, &p, 1);
        if (p == x) return x;
        store.read(&p, &gp, 1);
        if (p == gp) return p;
        store.write(&x, &gp, 1);
        x = gp;
    }
}

}  // namespace detail

template<class IdT>
void ParentStore<IdT>::roots(const IdT* ids, IdT* out, size_t n, bool halve) {
    if (!n) return;
    if (halve) {
        {
            detail::ParentWindow<IdT> w;
            if (w.load(*this, ids, n)) {
                for (size_t i = 0; i < n; ++i) out[i] = w.ids[w.local.find(w.slots[i])];
                w.commit(*this);
                return;
            }
        }
        if (n == 1) {
            out[0] = detail::halve_one(*this, ids[0]);
        } else {
            roots(ids, out, n/2, true);
            roots(ids+n/2, out+n/2, n-n/2, true);
        }
        return;
    }
    // No subsequent pruning before the round-end flatten. Only roots
    // matter here, so follow non-root links without writing back.
    read(ids, out, n);
    std::vector<uint32_t> pending;
    for (size_t i = 0; i < n; ++i)
        if (out[i] != ids[i]) pending.push_back(static_cast<uint32_t>(i));
    std::vector<IdT> keys(pending.size()), values(pending.size());
    while (!pending.empty()) {
        for (size_t i = 0; i < pending.size(); ++i) keys[i] = out[pending[i]];
        read(keys.data(), values.data(), pending.size());
        size_t keep = 0;
        for (size_t i = 0; i < pending.size(); ++i) {
            if (values[i] == keys[i]) continue;
            out[pending[i]] = values[i];
            pending[keep++] = pending[i];
        }
        pending.resize(keep);
    }
}

}  // namespace yclust
