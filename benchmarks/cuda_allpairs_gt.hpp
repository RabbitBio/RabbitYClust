#pragma once

#include <cstdint>
#include <string>
#include <vector>

namespace yclust::audit {

struct GpuQueryTargetPair {
    uint32_t qi;
    uint32_t target_id;
};

// 100% mathematically lossless Multi-GPU candidate generator for Bidirectional Exact-SW audit (`cov_mode == 0`):
// - Stage 1: Tile-32 coalesced 23-symbol Bit-Parallel Longest Common Subsequence (`LCS23(u, v) >= M_min`)
// - Stage 2: Zero-VRAM Shared-Memory Warp-Wavefront Linear-Gap Local DP (`a*M - b*(C - M) >= S_min`)
// - Long-sequence (>4096 aa) pairs are losslessly routed via exact length + 20-AA histogram fallback.
bool generate_lossless_bidirectional_candidates_cuda(
    const std::vector<std::string>& seqs,
    const std::vector<uint32_t>& queries,
    float similarity,
    float coverage,
    int host_threads,
    std::vector<GpuQueryTargetPair>& out_cands);

}  // namespace yclust::audit
