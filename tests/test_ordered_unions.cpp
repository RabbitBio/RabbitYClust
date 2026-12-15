#include "yclust/mpi/ordered_unions.hpp"

#include <cstdlib>
#include <iostream>
#include <memory>
#include <random>
#include <vector>

namespace {

void require(bool ok, const char* message) {
    if (ok) return;
    std::cerr << "Ordered UF test failed: " << message << '\n';
    MPI_Abort(MPI_COMM_WORLD, 1);
    std::abort();
}

template<class IdT>
void check(const yclust::mpi::MpiGrid& grid) {
    using Edge = yclust::OrderedEdge<IdT>;
    using UF = yclust::WaitFreeUnionFindT<IdT>;
    constexpr size_t count = 65536;
    const bool root = grid.rank() == 0;
    std::unique_ptr<UF> expected, actual;
    std::vector<uint32_t> lengths;
    if (root) {
        expected = std::make_unique<UF>(count);
        actual = std::make_unique<UF>(count);
        lengths.resize(count);
        for (size_t i = 0; i < count; ++i) lengths[i] = 32 + (37 * i) % 480;
        for (size_t i = 0; i < 6; ++i) lengths[i] = 50u << (i % 3);
        lengths[6] = lengths[7] = 123;
        for (IdT i = 8; i < 15; ++i) {
            expected->assign_final_representative(i, i + 1);
            actual->assign_final_representative(i, i + 1);
        }
    }
    auto length = [&](IdT i) {
        require(root, "worker used the coordinator's length callback");
        return lengths.at(i);
    };
    auto apply = [&](const std::vector<Edge>& edges, float ratio, bool require_worker = false) {
        std::vector<IdT> shared;
        if (root && !edges.empty()) {
            shared.resize(count);
            for (size_t i = 0; i < count; ++i) shared[i] = expected->direct_parent(i);
            yclust::detail::ParentWindow<IdT> w;
            if (yclust::mpi::stage_shared_window(shared.data(), edges.data(), edges.size(), w)) {
                for (size_t i = 0; i < edges.size(); ++i)
                    w.local.unite_length_bounded(w.slots[2*i], w.slots[2*i+1],
                        [&](IdT slot) { return length(w.ids.at(slot)); }, ratio);
                for (size_t i = 0; i < w.ids.size(); ++i)
                    shared[w.ids[i]] = w.ids.at(w.local.direct_parent(i));
            } else {
                for (const auto& edge : edges) {
                    auto a = yclust::detail::shared_root<true>(shared.data(), edge.u);
                    auto b = yclust::detail::shared_root<true>(shared.data(), edge.v);
                    if (a != b && UF::order_bounded_roots(a, b, length, ratio)) shared[b] = a;
                }
            }
        }
        const auto local = yclust::mpi::commit_ordered_unions<IdT>(
            grid, actual.get(), root ? edges.data() : nullptr, edges.size(), ratio, length);
        const auto total = grid.allreduce_sum_u64(local);
        require(total == edges.size(), "work count mismatch");
        if (!root) return;
        if (require_worker && grid.size() > 1)
            require(local < total, "no complete group processed by a worker");
        for (const auto& e : edges)
            expected->unite_length_bounded(e.u, e.v, length, ratio);
        for (IdT i = 0; i < count; ++i)
            require(expected->direct_parent(i) == actual->direct_parent(i),
                    "direct parent differs from serial bounded union");
        for (size_t i = 0; i < shared.size(); ++i)
            require(shared[i] == expected->direct_parent(i), "shared window changed the direct parent");
    };

    apply({}, 0.5f);
    // The two triples have identical lengths. Reversing the edge order
    // changes whether the shortest vertex joins the longest one.
    apply({{0, 1}, {4, 5}, {7, 6}, {1, 2}, {3, 4}, {8, 15}, {9, 17}, {8, 18}}, 0.5f, true);
    if (root) {
        require(actual->direct_parent(0) == 1 && actual->direct_parent(1) == 2,
                "accepted chain was lost or flattened prematurely");
        require(actual->direct_parent(3) == 3, "bounded merge should have failed");
        require(actual->direct_parent(7) == 6, "equal length tie used arrival order");
    }
    apply({{0, 2}}, 0.5f);
    apply({{2, 4}, {1, 5}, {0, 4}, {17, 17}, {17, 9}, {6, 7}}, 0.4096f);

    // Independent groups across an entire window, followed by bridges that
    // join groups assigned to different ranks in the previous window.
    std::mt19937 rng(49251);
    std::vector<Edge> edges(yclust::BasinExecutor::window);
    for (auto& edge : edges) {
        const auto base = static_cast<IdT>((rng() % (count / 32)) * 32);
        edge = {static_cast<IdT>(base + rng() % 32), static_cast<IdT>(base + rng() % 32)};
    }
    apply(edges, 0.64f, true);
    for (const size_t n : {4093u, 257u, 19u}) {
        edges.resize(n);
        for (auto& edge : edges)
            edge = {static_cast<IdT>(rng() % count), static_cast<IdT>(rng() % count)};
        apply(edges, n == 19 ? 0.0f : 0.4096f);
    }

    // Adversarial paths must stay bounded in memory and preserve halving.
    if (root) {
        expected->reset(count);
        actual->reset(count);
        for (IdT i = 0; i < 4096; ++i) {
            expected->assign_final_representative(i, i + 1);
            actual->assign_final_representative(i, i + 1);
        }
    }
    apply({{0, 1}, {1, 4096}}, 0.5f);
}

}  // namespace

int main(int argc, char** argv) {
    yclust::mpi::MpiSession session(&argc, &argv);
    yclust::mpi::MpiGrid grid;
    omp_set_num_threads(1);
    check<uint32_t>(grid);
    check<uint64_t>(grid);
    if (!grid.rank()) std::cout << "Ordered union windows match serial direct parents.\n";
}
