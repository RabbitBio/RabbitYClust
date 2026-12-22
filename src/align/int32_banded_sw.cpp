#include "yclust/align/int32_banded_sw.hpp"

#if defined(__AVX512F__) || defined(__AVX2__)
#include "yclust/align/simd_blosum.hpp"

#include <algorithm>
#include <immintrin.h>

namespace yclust::align::detail {
namespace {

// Lane l evaluates row r+l. Shift down by one row, inserting the last
// lane from the preceding block at the top of the new block.
#if defined(__AVX512F__)
constexpr int lanes = 16;
using Vec = int32_t __attribute__((vector_size(64)));
inline Vec shift(Vec v, Vec preceding) {
    return (Vec)_mm512_alignr_epi32((__m512i)v, (__m512i)preceding, 15);
}
inline Vec expand(const uint8_t* p) {
    return (Vec)_mm512_cvtepu8_epi32(_mm_loadu_si128(reinterpret_cast<const __m128i*>(p)));
}
inline Vec lookup(const int32_t* scores, Vec indices) {
    return (Vec)_mm512_i32gather_epi32((__m512i)indices, scores, 4);
}
#else
constexpr int lanes = 8;
using Vec = int32_t __attribute__((vector_size(32)));
inline Vec shift(Vec v, Vec preceding) {
    const auto bridge = _mm256_permute2x128_si256((__m256i)preceding, (__m256i)v, 0x21);
    return (Vec)_mm256_alignr_epi8((__m256i)v, bridge, 12);
}
inline Vec expand(const uint8_t* p) {
    return (Vec)_mm256_cvtepu8_epi32(_mm_loadl_epi64(reinterpret_cast<const __m128i*>(p)));
}
inline Vec lookup(const int32_t* scores, Vec indices) {
    return (Vec)_mm256_i32gather_epi32(scores, (__m256i)indices, 4);
}
#endif

// Carry spans instead of start coordinates. Resetting all fields at
// score zero makes the next positive diagonal a fresh local alignment.
struct Path {
    Vec score, matches, cols, q_span, t_span;
};
struct Boundary { Path h, f; };

inline Path shift(const Path& v, const Path& preceding) {
    return {shift(v.score, preceding.score), shift(v.matches, preceding.matches),
            shift(v.cols, preceding.cols), shift(v.q_span, preceding.q_span),
            shift(v.t_span, preceding.t_span)};
}

inline Path select(Vec cond, const Path& a, const Path& b) {
    return {cond ? a.score : b.score, cond ? a.matches : b.matches,
            cond ? a.cols : b.cols, cond ? a.q_span : b.q_span,
            cond ? a.t_span : b.t_span};
}

inline Path gap(Path h, Path prev, int open, int extend, bool vertical) {
    h.score -= open;
    prev.score -= extend;
    Path g = select(h.score >= prev.score, h, prev);
    g.cols += 1;
    if (vertical) g.q_span += 1;
    else g.t_span += 1;
    return g;
}

}  // namespace

BandedBest int32_banded_sw(std::string_view query, std::string_view target,
                           int32_t diag, int32_t bw, uint32_t min_matches,
                           ScratchArena& arena) {
    const int32_t qlen = static_cast<int32_t>(query.size());
    const int32_t tlen = static_cast<int32_t>(target.size());
    const int32_t first = std::max(1, 1 + diag - bw);
    const int32_t last = std::min(qlen, tlen + diag + bw);
    const int width = 2 * bw + 1;
    const auto& mat = blosum62_matrix();
    const auto& tables = simd_blosum_tables();

    // Consecutive lanes visit decreasing target positions. Pad the
    // reachable slice for both the band and the skew of the row block.
    const int lo = std::max(1, first - diag - bw);
    const int hi = std::min(tlen, last - diag + bw);
    const int pad = width + lanes;
    const size_t bytes = size_t(hi - lo + 1) + 2 * pad;
    if (!arena.checkpoint())
        arena.ensure_capacity(width * sizeof(Boundary) + bytes + ScratchArena::kAlignment);
    auto* bottom = arena.allocate<Boundary>(width);
    std::fill_n(bottom, width, Boundary{});
    auto* reversed = arena.allocate<uint8_t>(bytes);
    std::fill_n(reversed, pad, uint8_t{255});
    for (int j = hi; j >= lo; --j)
        reversed[pad + hi - j] = tables.pack256[static_cast<unsigned char>(target[j - 1])];
    std::fill_n(reversed + bytes - pad, pad, uint8_t{255});

    BandedBest best{};
    best.last_row = qlen;
    Vec offsets{};
    for (int l = 0; l < lanes; ++l) offsets[l] = 2 * l;
    for (int r = first; r <= last; r += lanes) {
        const int n = std::min(lanes, last - r + 1);
        Vec q{};
        for (int l = 0; l < n; ++l)
            q[l] = tables.pack256[static_cast<unsigned char>(query[r + l - 1])];
        const Vec q_idx = q & 31;
        const int j0 = r - diag - bw;
        const int steps = width + 2 * (n - 1);
        best.issued += uint64_t(steps) * lanes;
        Path left{}, e{}, f{}, row_best{};
        Path diagonal = shift(Path{}, bottom[0].h);
        Vec row_matches{};

        // At step k lane l visits (r+l, j0+k-l), band index k-2*l.
        // Left and up come from step k-1, diagonal is the prior up.
        // The preceding block's last row is consumed before overwriting
        // its slot, so only one band of boundary vectors is required.
        for (int k = 0; k < steps; ++k) {
            const Boundary incoming = k + 1 < width ? bottom[k + 1] : Boundary{};
            const Path up = shift(left, incoming.h);
            e = gap(left, e, mat.gap_open, mat.gap_extend, false);
            f = gap(up, shift(f, incoming.f), mat.gap_open, mat.gap_extend, true);

            const Vec t = expand(reversed + (pad + hi - j0 - k));
            const Vec exact = (q == t) & (q_idx < 20);
            Path h = diagonal;
            h.score += lookup(tables.flat1024, (q_idx << 5) | (t & 31));
            h.matches -= exact;  // true vector comparisons are -1
            h.cols += 1;
            h.q_span += 1;
            h.t_span += 1;
            diagonal = up;

            // Strict comparisons preserve scalar ties (diagonal, E, F).
            // A gap cannot re-enter the band after leaving it along its
            // own axis. Only H can seed a positive score on a new axis.
            h = select(e.score > h.score, e, h);
            h = select(f.score > h.score, f, h);
            const Vec valid = (offsets <= k) & (offsets + width > k) & (t != 255);
            left = select(valid & (h.score > 0), h, Path{});
            row_best = select(left.score > row_best.score, left, row_best);
            row_matches = left.matches > row_matches ? left.matches : row_matches;
            if (k >= 2 * (lanes - 1))
                bottom[k - 2 * (lanes - 1)] = {left, f};
        }

        // Commit rows in scalar order, discarding speculative work past
        // the early exit, even when failed-pair metadata is requested.
        for (int l = 0; l < n; ++l) {
            if (row_best.score[l] > best.score) {
                best.score = row_best.score[l];
                best.matches = row_best.matches[l];
                best.cols = row_best.cols[l];
                best.q_span = row_best.q_span[l];
                best.t_span = row_best.t_span[l];
            }
            if (best.matches < min_matches &&
                uint32_t(row_matches[l]) + uint32_t(qlen - r - l) < min_matches) {
                best.last_row = r + l;
                return best;
            }
        }
    }
    return best;
}

}  // namespace yclust::align::detail
#endif
