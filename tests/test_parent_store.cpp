#include "yclust/engine/parent_store.hpp"

#include <atomic>
#include <cstdlib>
#include <iostream>
#include <unordered_map>
#include <utility>

namespace {

void require(bool ok, const char* message) {
    if (ok) return;
    std::cerr << "Parent window test failed: " << message << '\n';
    std::abort();
}

template<class IdT>
struct MemoryStore final : yclust::ParentStore<IdT> {
    std::unordered_map<IdT, IdT> parent;
    void reset(uint64_t) override { parent.clear(); }
    void read(const IdT* ids, IdT* out, size_t n) override {
        for (size_t i = 0; i < n; ++i) out[i] = parent.at(ids[i]);
    }
    void write(const IdT* ids, const IdT* values, size_t n) override {
        for (size_t i = 0; i < n; ++i) parent.at(ids[i]) = values[i];
    }
    // Sparse test IDs do not support global scans.
    void read_range(uint64_t, IdT*, size_t) override { std::abort(); }
    uint64_t flatten_and_count() override { std::abort(); }
};

template<class IdT>
void check_root_length_limit() {
    // Each adjacent pair has a length ratio above 0.8. The last merge
    // compares the shortest vertex with the longest root of the chain.
    auto length = [](IdT i) {
        constexpr uint32_t lengths[] = {360, 440, 540, 660, 810, 1000, 1000};
        return lengths[i];
    };
    constexpr float limit = .8f * .8f * .8f * .8f;
    yclust::WaitFreeUnionFindT<IdT> uf(7);
    std::atomic<uint64_t> rejected{0};
    for (IdT i = 6; i > 1; --i)
        require(uf.unite_length_bounded(i, i - 1, length, limit, &rejected), "chain merge failed");
    require(!uf.unite_length_bounded(1, 0, length, limit, &rejected), "span limit ignored");
    require(!uf.unite_length_bounded(1, 5, length, limit, &rejected), "redundant merge");
    require(uf.find(0) == 0 && rejected.load() == 1, "incorrect length rejection count");
    require(uf.unite_length_bounded(1, 0, length, 0.0f, &rejected), "unbounded merge failed");
    require(uf.find(0) == 5 && rejected.load() == 1, "root preference changed");
}

template<class IdT>
void check() {
    constexpr IdT count = 2057;
    MemoryStore<IdT> store;
    yclust::WaitFreeUnionFindT<IdT> serial(count);
    // Preserve relative order for ties. All 64-bit keys share their low 32 bits.
    auto key = [](IdT i) {
        return static_cast<IdT>(0xf0000001ULL + i * (sizeof(IdT) == 8 ? (1ULL << 32) : 17ULL));
    };
    std::unordered_map<IdT, IdT> dense;
    for (IdT i = 0; i < count; ++i) {
        dense[key(i)] = i;
        store.parent[key(i)] = key(i);
    }
    auto compare = [&] {
        for (IdT i = 0; i < count; ++i)
            require(store.parent.at(key(i)) == key(serial.direct_parent(i)), "direct parent mismatch");
    };
    auto length = [](IdT i) {
        constexpr uint32_t lengths[] = {50, 100, 200, 50, 100, 200, 123, 123};
        return lengths[i];
    };
    auto merge = [&](const std::vector<std::pair<IdT, IdT>>& edges) {
        std::vector<IdT> ids;
        for (auto [a, b] : edges) {
            ids.push_back(key(a));
            ids.push_back(key(b));
        }
        yclust::detail::ParentWindow<IdT> window;
        require(window.load(store, ids.data(), ids.size()), "small window did not fit");
        auto local_length = [&](IdT slot) { return length(dense.at(window.ids.at(slot))); };
        for (size_t i = 0; i < edges.size(); ++i) {
            const auto [a, b] = edges[i];
            const bool expected = serial.unite_length_bounded(a, b, length, 0.5f);
            const bool actual = window.local.unite_length_bounded(
                window.slots[2*i], window.slots[2*i+1], local_length, 0.5f);
            require(actual == expected, "bounded union decision mismatch");
        }
        window.commit(store);
        compare();
    };

    // The same lengths in opposite edge orders give different partitions.
    merge({{0, 1}, {1, 2}, {4, 5}, {3, 4}, {7, 6}});
    require(serial.direct_parent(0) == 1 && serial.direct_parent(3) == 3 &&
            serial.direct_parent(7) == 6, "order or equal-length tie lost");
    merge({{0, 3}});  // Rejection still halves 0 -> 1 -> 2.
    require(store.parent.at(key(0)) == key(2), "rejected union lost path update");
    merge({{7, 5}, {4, 0}, {7, 0}, {2, 3}});

    auto query = [&](std::vector<IdT> ids, bool halve) {
        std::vector<IdT> expected, out(ids.size());
        for (auto& i : ids) {
            IdT r = i;
            if (halve) r = serial.find(i);
            else while (serial.direct_parent(r) != r) r = serial.direct_parent(r);
            expected.push_back(key(r));
            i = key(i);
        }
        store.roots(ids.data(), out.data(), ids.size(), halve);
        require(out == expected, "roots differ from serial request order");
        compare();
    };
    query({}, false);
    query({}, true);
    std::vector<IdT> batch(yclust::ParentStore<IdT>::batch);
    for (size_t i = 0; i < batch.size(); ++i) batch[i] = (i * 5) % 8;
    query(batch, false);
    query(batch, true);

    // A chain too deep for a single small window forces the split and
    // one-key fallback. Later queries must see earlier path-halving writes.
    for (IdT i = 8; i + 1 < count; ++i) {
        serial.assign_final_representative(i, i + 1);
        store.parent[key(i)] = key(i + 1);
    }
    query({8, 20, 8, 9}, false);
    query({8, 20, 8, 9}, true);
    query({9, 8, 8, 20, 3}, true);
}

}  // namespace

int main() {
    omp_set_num_threads(1);
    check_root_length_limit<uint32_t>();
    check_root_length_limit<uint64_t>();
    check<uint32_t>();
    check<uint64_t>();
    std::cout << "Parent windows match serial roots, decisions and direct parents.\n";
}
