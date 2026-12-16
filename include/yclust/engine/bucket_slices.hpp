#pragma once

#include "yclust/engine/basin_executor.hpp"

namespace yclust::detail {

constexpr uint32_t max_unsplit_bucket = 4096;

// Select the head on the complete bucket before splitting. The in-place
// swaps are significant: they fix which members appear in each slice.
template<class It, class Root, class Real, class Length>
void slice_bucket(RangeSpan span, It first, Root root, Real real, Length length,
                  std::vector<RangeSpan>& out) {
    constexpr uint32_t heads = 8, slice = 2040;
    using Id = decltype(root(*first));
    Id chosen[heads]{};
    uint32_t count = 0;
    while (count < heads) {
        uint32_t best = UINT32_MAX, longest = 0;
        Id lowest = invalid_seq_id<Id>();
        for (uint32_t k = count; k < span.length; ++k) {
            const auto& e = first[k];
            const Id r = root(e);
            if (std::find(chosen, chosen + count, r) != chosen + count) continue;
            const auto len = length(e);
            const auto id = real(e);
            if (best == UINT32_MAX || len > longest || (len == longest && id < lowest)) {
                best = k;
                longest = len;
                lowest = id;
            }
        }
        if (best == UINT32_MAX) break;
        chosen[count] = root(first[best]);
        std::swap(first[count], first[best]);
        ++count;
    }
    if (count <= 1) {
        out.push_back(span);
        return;
    }
    for (uint64_t offset = count; offset < span.length; offset += slice)
        out.push_back({span.offset + offset, std::min(slice, uint32_t(span.length - offset)), count, span.offset});
}

}  // namespace yclust::detail
