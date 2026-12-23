#pragma once

#include "yclust/engine/pipeline.hpp"
#include <omp.h>
#include <algorithm>
#include <vector>

namespace yclust {

// Only the pipeline's main thread calls these methods. All public IDs are
// original input ordinals, except the result of translate (pass-local IDs).
template<class IdT>
struct CascadeStore {
    static constexpr size_t window = 1u << 19;
    virtual ~CascadeStore() = default;
    virtual const std::vector<IdT>* active() const = 0;
    virtual size_t total_size() const = 0;
    virtual int threads() const = 0;
    virtual uint64_t active_count() const = 0;
    virtual std::vector<IdT> sample() = 0;
    virtual void translate(IdT* ids, size_t n) = 0;
    virtual void advance(bool weighted) = 0;
    virtual uint64_t flatten(bool boundary) = 0;
    virtual void read(const IdT* ids, IdT* out, size_t n) = 0;
    virtual void read_range(uint64_t first, IdT* out, size_t n) = 0;
    virtual void write(const IdT* ids, const IdT* reps, size_t n) = 0;
    virtual uint64_t emit_components(PipelineStats& stats, bool last) = 0;
    virtual void summarize(PipelineStats& stats) = 0;
};

struct CascadeExecutor {
    virtual ~CascadeExecutor() = default;
    // Check local multi-hop members and commit regrouped failures to their
    // input owners. Only the global number of failures returns to the driver.
    virtual uint64_t verify_boundary(uint32_t, const SimilarityProfile&) = 0;
    virtual uint64_t verify_boundary(uint64_t, const SimilarityProfile&) = 0;
#ifdef YCLUST_HAS_MPI
    virtual uint64_t rehome_mega_hubs(uint32_t, const SimilarityProfile&, bool singletons_only) = 0;
    virtual uint64_t rehome_mega_hubs(uint64_t, const SimilarityProfile&, bool singletons_only) = 0;
#endif
    virtual CascadeStore<uint32_t>& cascade(uint32_t) = 0;
    virtual CascadeStore<uint64_t>& cascade(uint64_t) = 0;
};

// Global refinements retain their logical query order. Stage a bounded range
// before an OpenMP scan, and send changed members back after the scan.
template<class IdT, class Fn>
void scan_assignments(const std::vector<IdT>& local, CascadeStore<IdT>* store, Fn visit) {
    if (!store) {
        visit(size_t{0}, local.data(), local.size());
        return;
    }
    const size_t total = store->total_size();
    const size_t window = CascadeStore<IdT>::window;
    std::vector<IdT> buf(std::min(total, window));
    for (size_t base = 0; base < total; base += window) {
        const size_t n = std::min(window, total-base);
        store->read_range(base, buf.data(), n);
        visit(base, buf.data(), n);
    }
}

template<class IdT>
class AssignmentChanges {
    std::vector<IdT>& local_;
    CascadeStore<IdT>* store_;
    struct List { std::vector<IdT> ids, values; };
    std::vector<List> per_thread_;
public:
    AssignmentChanges(std::vector<IdT>& local, CascadeStore<IdT>* store)
        : local_(local), store_(store), per_thread_(store ? std::max(omp_get_max_threads(), store->threads()) : 0) {}

    void set(IdT id, IdT value) {
        if (!store_) { local_[id] = value; return; }
        auto& out = per_thread_[omp_get_thread_num()];
        out.ids.push_back(id);
        out.values.push_back(value);
    }

    // Updates in a single batch refer to disjoint members. Flush between
    // dependent decisions, e.g. between the two passes of a refinement.
    void flush() {
        if (!store_) return;
        List batch;
        constexpr size_t window = CascadeStore<IdT>::window;
        for (auto& part : per_thread_) {
            for (size_t i = 0; i < part.ids.size();) {
                const size_t n = std::min(window - batch.ids.size(), part.ids.size()-i);
                batch.ids.insert(batch.ids.end(), part.ids.begin()+i, part.ids.begin()+i+n);
                batch.values.insert(batch.values.end(), part.values.begin()+i, part.values.begin()+i+n);
                i += n;
                if (batch.ids.size() == window) {
                    store_->write(batch.ids.data(), batch.values.data(), window);
                    batch.ids.clear();
                    batch.values.clear();
                }
            }
            part = {};
        }
        if (!batch.ids.empty()) store_->write(batch.ids.data(), batch.values.data(), batch.ids.size());
    }
};

}  // namespace yclust
