#include "yclust/align/simd_banded_sw.hpp"
#include "yclust/mpi/mpi_grid.hpp"
#include "yclust/mpi/node_dp.hpp"

#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <string>
#include <vector>

namespace {
using namespace yclust;
using namespace yclust::mpi;

void require(bool ok, const char* message, size_t slot = 0) {
    if (ok) return;
    std::cerr << "Node DP test failed at slot " << slot << ": " << message << '\n';
    MPI_Abort(MPI_COMM_WORLD, 1);
    std::abort();
}

// Only the owner's shard is visible. A helper must use the shared sequences.
class Slice final : public SequenceSource {
    uint64_t first_;
    const std::vector<std::string> seqs_{
        std::string(64, 'W'), std::string(64, 'W'), std::string(40, 'W') + std::string(24, 'D'),
        std::string(64, 'D'), std::string(3001, 'W'), std::string(3001, 'W'), std::string(13, 'W')};
public:
    explicit Slice(uint64_t first) : first_(first) {}
    uint64_t size() const noexcept override { return first_ + 65536; }
    uint32_t length(uint64_t id) const override {
        require(id >= first_ && id < size(), "non-local ordinal");
        // Synthetic large endpoints for the byte limit, with no payload allocation.
        return id - first_ < seqs_.size() ? seqs_[id - first_].size() : 16384u;
    }
    void decode(uint64_t id, char* dst) const override {
        require(id - first_ < seqs_.size(), "unexpected decode");
        const auto& s = seqs_[id - first_];
        std::memcpy(dst, s.data(), s.size());
    }
};

template<class Id>
void exercise(const NodeDpArena& arena, int rank, int donor, size_t small, FailSpanMode fail) {
    constexpr int threads = 2;
    constexpr auto mode = CoverageMode::Bidirectional;
    const Id first = (sizeof(Id) == 8 ? 38000000000ULL : 3000000000ULL) + 65536u * rank;
    const Slice source(first);
    const SeqProvider provider(source, threads, true);
    std::vector<AlignPairTaskT<Id>> tasks;
    const size_t count = rank == donor ? 9217 : small;
    for (size_t i = 0; i < count; ++i) {
        const Id target = first + (i % 31 == 0 ? 2 : i % 5 == 0 ? 3 : 1);
        tasks.push_back({first, target, static_cast<int16_t>(int(i % 7) - 3),
                         static_cast<uint16_t>(i % 3 ? 8 : 16)});
    }
    if (count) {
        tasks.push_back({first + 4, first + 5, 0, 8});  // int32 SW
        tasks.push_back({first, first + 1, 0, 193});    // scalar SW
        tasks.push_back({first, first + 1, 0, 0});      // exact SW
        tasks.push_back({first, first + 6, 0, 8});      // length rejection
        tasks.push_back({first, first + 1, 200, 8});    // empty band
    }
    std::vector<AlignPairResult> got, expected(tasks.size());
    NodeDpStats stats{};
    require(align_node_batch(arena, source, tasks, got, .5f, .8f, mode, fail, threads, stats),
            "unexpected fallback");
    require(got.size() == tasks.size(), "result count");
    if (rank != donor && !small) require(stats.helped > 0, "empty peer did no work");
    align::align_banded_batch_provider_simd(provider, tasks.data(), expected.data(), tasks.size(),
                                            .5f, .8f, mode, fail, threads, threads);
    bool failed_retry = false;
    for (size_t i = 0; i < tasks.size(); ++i) {
        const auto& a = expected[i];
        const auto& b = got[i];
        require(a.passed == b.passed && a.identity == b.identity && a.score == b.score &&
                a.matches == b.matches && a.aligned_cols == b.aligned_cols &&
                a.q_aligned_span == b.q_aligned_span && a.t_aligned_span == b.t_aligned_span &&
                a.escalated == b.escalated, "provider mismatch", i);
        failed_retry |= !a.passed && a.escalated && a.q_aligned_span && a.t_aligned_span;
    }
    if (rank == donor && fail == FailSpanMode::RootNegOnly)
        require(failed_retry, "missing failed wide retry");
}

void check_limits(const NodeDpArena& arena, int rank) {
    const Slice source(0);
    for (bool bytes : {false, true}) {
        std::vector<AlignPairTaskT<uint32_t>> tasks;
        if (rank == 0) {
            if (bytes) {
                for (uint32_t i = 0; i < 8193; ++i) tasks.push_back({8 + 2*i, 9 + 2*i, 0, 8});
            } else tasks.resize((1u << 18) + 1, {0, 1, 0, 8});
        }
        NodeDpStats stats{};
        std::vector<AlignPairResult> got;
        require(!align_node_batch(arena, source, tasks, got, .5f, .8f, CoverageMode::Bidirectional,
                                  FailSpanMode::None, 2, stats), "expected collective fallback");
    }
}
}  // namespace

int main(int argc, char** argv) {
    yclust::mpi::MpiSession session(&argc, &argv);
    yclust::mpi::MpiGrid grid;
    require(grid.size() == 2, "requires two ranks");
    yclust::mpi::NodeDpArena arena(grid);
    if (!arena.enabled()) return 77;
    exercise<uint32_t>(arena, grid.rank(), 0, 0, yclust::FailSpanMode::None);
    check_limits(arena, grid.rank());
    exercise<uint64_t>(arena, grid.rank(), 1, 67, yclust::FailSpanMode::RootNegOnly);
}
