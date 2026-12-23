#pragma once

#include "yclust/align/diag_filter.hpp"
#include "yclust/align/simd_banded_sw.hpp"
#include "yclust/core/progress.hpp"

#include <exception>

namespace yclust {

inline constexpr size_t kBoundaryChunk = 256;

struct BoundaryWork {
    uint64_t initial, retries, splices;
};

// The OpenMP driver and MPI input owners use the same length-filtered
// verification kernel. Keep each decoded pair through the optional wide
// retry. A non-null pending array defers SW to a separate batch executor.
template<bool Count, class IdT, class Pair>
BoundaryWork verify_boundary_chunks(const SeqProvider& provider, const SimilarityProfile& target_prof,
                                    int nthreads, const std::vector<Pair>& verify_pairs,
                                    size_t first, size_t last, AlignPairTaskT<IdT>* pending,
                                    bool gpu_screened, ProgressBar* progress,
                                    std::vector<std::pair<IdT, IdT>>& drifted) {
    constexpr size_t kBvChunk = kBoundaryChunk;
    uint64_t initial = 0, retries = 0, splices = 0;
    std::vector<std::vector<std::pair<IdT,IdT>>> failures(nthreads);
    std::vector<std::exception_ptr> errors(nthreads);
    #pragma omp parallel num_threads(nthreads) reduction(+:initial,retries,splices)
    {
        // Allocate scratch inside the guarded chunk. A worker cannot
        // propagate an exception across the OpenMP region into MPI.
        ScratchArena arena(0);
        std::vector<IdT> fetch_ids;
        uint32_t pair_fr_slot[kBvChunk];
        std::vector<aastore::SequenceId> id_sc;
        auto& local_drifted = failures[omp_get_thread_num()];
        auto& error = errors[omp_get_thread_num()];
        const auto verify = [&](size_t ci) {
            fetch_ids.reserve(kBvChunk * 2);
            const size_t c0 = ci * kBvChunk;
            const size_t c1 = std::min<size_t>(verify_pairs.size(), c0 + kBvChunk);
            const size_t cnt = c1 - c0;

            fetch_ids.clear();
            size_t total_chars = 0;
            // Adjacent pairs sharing a root reuse its decoded sequence.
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
                    if constexpr (Count) ++splices;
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

                if constexpr (Count) initial += n_sub;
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
                        if constexpr (Count) retries += n_wide;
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
            if (progress) progress->add(cnt);
        };

        #pragma omp for schedule(dynamic, 1)
        for (size_t ci = first; ci < last; ++ci) {
            if (error) continue;
            try { verify(ci); }
            catch (...) { error = std::current_exception(); }
        }
    }
    for (const auto& error : errors)
        if (error) std::rethrow_exception(error);
    for (const auto& part : failures)
        drifted.insert(drifted.end(), part.begin(), part.end());
    return {initial, retries, splices};
}

}  // namespace yclust
