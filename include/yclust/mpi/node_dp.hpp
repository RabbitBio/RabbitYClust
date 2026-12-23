#pragma once
#ifdef YCLUST_HAS_MPI

#include "yclust/align/simd_banded_sw.hpp"
#include "yclust/mpi/node_dp_arena.hpp"
#include "yclust/mpi/bucket_sync.hpp"
#include "ips2ra.hpp"

#include <atomic>
#include <new>

namespace yclust::mpi {
namespace node_dp_detail {

// One original provider tile. Only offsets and tile indices cross the NUMA
// boundary. Full-width input IDs and the mutable bucket state stay local.
constexpr size_t tile = 1u << 18;
struct Row { uint32_t offset, length; };
struct Pair { Row q, t; int16_t diag; uint16_t band; };
struct Job {
    uint64_t cost;
    uint32_t begin;
    uint16_t count;  // zero denotes one scalar fallback
};
struct Plan {
    std::atomic<uint32_t> next{0};
    uint32_t jobs = 0;
    bool ready = false;
    Job job[tile];
    Pair pairs[tile];
    uint32_t order[tile];
    align::detail::PacketSpan packets[tile];
    AlignPairResult result[tile];
};
struct Shared {
    Plan plan;
    char data[NodeDpArena::capacity - sizeof(Plan)];
};
static_assert(sizeof(Shared) <= NodeDpArena::capacity);
static_assert(std::is_trivially_destructible_v<Shared>);

template<class IdT>
bool prepare(Shared& shared, const SequenceSource& source,
             const std::vector<AlignPairTaskT<IdT>>& tasks, float cov,
             CoverageMode mode, int threads, NodeDpStats& stats) {
    using namespace align::detail;
    const size_t n = tasks.size();
    if (n > tile) return false;
    auto& p = shared.plan;
    // Decode each distinct endpoint once on its own rank. A helper must
    // never query the owner's private prefetch window or issue RMA misses.
    struct Endpoint { IdT id; uint32_t slot; };
    std::vector<Endpoint> ids(2*n);
    for (uint32_t i = 0; i < n; ++i) {
        ids[2*i] = {tasks[i].query_id, 2*i};
        ids[2*i+1] = {tasks[i].target_id, 2*i+1};
    }
    if (ids.size() > 1)
        ips2ra::parallel::sort(ids.begin(), ids.end(), [](const Endpoint& x) { return x.id; }, threads);
    std::vector<Row> rows(ids.size());
    #pragma omp parallel for schedule(static) num_threads(threads) if(n >= 1024)
    for (size_t i = 0; i < ids.size(); ++i)
        if (!i || ids[i].id != ids[i-1].id) rows[i].length = source.length(ids[i].id);
    size_t bytes = 0;
    for (size_t i = 0; i < ids.size(); ++i) {
        if (i && ids[i].id == ids[i-1].id) rows[i] = rows[i-1];
        else {
            rows[i].offset = static_cast<uint32_t>(bytes);
            bytes += rows[i].length;
            if (bytes > sizeof(shared.data)) return false;
        }
        auto& pair = p.pairs[ids[i].slot / 2];
        (ids[i].slot % 2 ? pair.t : pair.q) = rows[i];
    }
    #pragma omp parallel for schedule(static) num_threads(threads) if(n >= 1024)
    for (size_t i = 0; i < ids.size(); ++i)
        if ((!i || ids[i].id != ids[i-1].id) && rows[i].length)
            source.decode(ids[i].id, shared.data + rows[i].offset);
    stats.bytes = bytes;

    // Match align_banded_batch_provider_simd before scheduling. Repacking
    // individual pairs could change the scalar tails and wide retry paths.
    std::vector<OrderBinItem> raw, sorted;
    raw.reserve(n);
    for (uint32_t i = 0; i < n; ++i) {
        Pair& x = p.pairs[i];
        x.diag = tasks[i].diag_hint;
        x.band = tasks[i].band_width;
        const auto q = x.q.length, t = x.t.length;
        if (!pass_length_gate(q, t, cov, mode)) continue;
        if (!x.band || x.band > 192 || q > kSimdMaxLen || t > kSimdMaxLen) {
            const auto cost = x.band ? band_cells(q, t, x.diag, x.band) : uint64_t(q)*t;
            p.job[p.jobs++] = {cost, i, 0};
            continue;
        }
        const uint16_t bw = std::max<uint16_t>(8, x.band);
        if (std::max(1, 1 - x.diag - bw) > std::min(int(t), int(q) - x.diag + bw)) continue;
        raw.push_back({compute_sort_bin(bw, q, t, x.diag), bw, i});
    }
    counting_sort_order_items(raw.data(), raw.size(), sorted, threads);
    std::vector<PacketSpan> spans;
    build_packet_spans(sorted, spans);
    std::copy(spans.begin(), spans.end(), p.packets);
    const size_t chunk = spans.size() >= threads*128u ? 8 : spans.size() >= threads*32u ? 4 : 2;
    for (size_t first = 0; first < spans.size(); first += chunk) {
        const size_t count = std::min(chunk, spans.size() - first);
        uint64_t cost = 0;
        for (size_t a = first; a < first + count; ++a) {
            const auto& sp = spans[a];
            uint64_t peak = 0;
            for (size_t j = sp.start; j < sp.start + sp.len; ++j) {
                p.order[j] = sorted[j].idx;
                const auto& x = p.pairs[p.order[j]];
                peak = std::max(peak, band_cells(x.q.length, x.t.length, x.diag, sp.bw));
            }
            cost += peak;
        }
        p.job[p.jobs++] = {cost, uint32_t(first), uint16_t(count)};
    }
    std::sort(p.job, p.job + p.jobs, [](const Job& a, const Job& b) { return a.cost > b.cost; });
    return true;
}

// Claim whole chunks, starting with the largest predicted jobs. Each worker
// drains its own socket before helping the peer. No MPI calls in this region.
inline void execute(Shared* home, Shared* peer, float sim, float cov, CoverageMode mode,
                    FailSpanMode fail, int threads, NodeDpStats& stats) {
    using namespace align::detail;
    uint64_t helped = 0;
    #pragma omp parallel num_threads(threads) reduction(+:helped)
    {
        thread_local ScratchArena arena(512ULL * 1024);
        PacketItem items[8*kSimdPacketWidth];
        PacketSpan spans[8];
        std::vector<PacketItem> stage, retry;
        for (auto* shared : {home, peer}) {
            auto& p = shared->plan;
            const auto view = [&](Row r) { return std::string_view(shared->data + r.offset, r.length); };
            for (;;) {
                const auto j = p.next.fetch_add(1, std::memory_order_relaxed);
                if (j >= p.jobs) break;
                const auto& job = p.job[j];
                if (!job.count) {
                    const auto& x = p.pairs[job.begin];
                    arena.reset();
                    p.result[job.begin] = x.band
                        ? align::banded_smith_waterman(view(x.q), view(x.t), x.diag, x.band,
                              sim, cov, mode, arena, fail == FailSpanMode::RootNegOnly)
                        : align::exact_smith_waterman(view(x.q), view(x.t), sim, cov, mode, arena);
                    helped += shared != home;
                    continue;
                }
                uint32_t k = 0;
                for (size_t i = 0; i < job.count; ++i) {
                    const auto& sp = p.packets[job.begin + i];
                    spans[i] = {k, sp.len, sp.bw};
                    for (uint32_t s = sp.start; s < sp.start + sp.len; ++s) {
                        const auto idx = p.order[s];
                        const auto& x = p.pairs[idx];
                        items[k++] = {view(x.q), view(x.t), x.diag, sp.bw, idx};
                    }
                }
                eval_chunk_2stage_simd(items, spans, job.count, sim, cov, mode, fail,
                                       p.result, stage, retry, arena);
                if (shared != home) helped += k;
            }
        }
    }
    stats.helped = helped;
}

} // namespace node_dp_detail

template<class IdT>
bool align_node_batch(const NodeDpArena& arena, const SequenceSource& source,
                      const std::vector<AlignPairTaskT<IdT>>& tasks,
                      std::vector<AlignPairResult>& results, float sim, float cov,
                      CoverageMode mode, FailSpanMode fail, int threads, NodeDpStats& stats) {
    using namespace node_dp_detail;
    if (!arena.enabled() || !std::atomic<uint32_t>::is_always_lock_free) return false;
    const double start = MPI_Wtime();
    auto* mine = new (arena.local()) Shared;
    mine->plan.ready = prepare(*mine, source, tasks, cov, mode, threads, stats);
    stats.prepare_s = MPI_Wtime() - start;
    stats.begin_s = arena.fence();
    auto* peer = static_cast<Shared*>(arena.peer());
    const bool ready = mine->plan.ready && peer->plan.ready;
    if (ready) execute(mine, peer, sim, cov, mode, fail, threads, stats);
    stats.end_s = arena.fence();
    if (!ready) {
        stats.fallback = 1;
        return false;
    }
    stats.tasks = tasks.size();
    results.assign(mine->plan.result, mine->plan.result + tasks.size());
    return true;
}

} // namespace yclust::mpi
#endif
