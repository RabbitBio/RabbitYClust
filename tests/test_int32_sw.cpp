#include "yclust/align/simd_banded_sw.hpp"
#include "yclust/align/diag_filter.hpp"

#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <random>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace {
using namespace yclust;

struct Pair {
    std::string query, target;
    int16_t diagonal = 0;
    uint16_t band = 16;
};

// A small resident shard can have global ordinals well beyond 2^32.
class Pairs final : public SequenceSource {
    const std::vector<Pair>& pairs_;
    uint64_t first_;
    const std::string& at(uint64_t id) const {
        const auto& pair = pairs_.at((id - first_) / 2);
        return (id - first_) % 2 ? pair.target : pair.query;
    }
public:
    Pairs(const std::vector<Pair>& pairs, uint64_t first) : pairs_(pairs), first_(first) {}
    uint64_t size() const noexcept override { return first_ + 2 * pairs_.size(); }
    uint32_t length(uint64_t id) const override { return static_cast<uint32_t>(at(id).size()); }
    void decode(uint64_t id, char* dst) const override {
        const auto& s = at(id);
        std::memcpy(dst, s.data(), s.size());
    }
};

void check(bool ok, const char* path, size_t index, const char* field) {
    if (!ok) {
        std::cerr << "Alignment mismatch in " << path << " at pair " << index << " (" << field << ")\n";
        std::abort();
    }
}

void compare(const AlignPairResult& ref, const AlignPairResult& got, const char* path, size_t i) {
    check(ref.passed == got.passed, path, i, "passed");
    check(ref.identity == got.identity, path, i, "identity");
    check(ref.score == got.score, path, i, "score");
    check(ref.matches == got.matches, path, i, "matches");
    check(ref.aligned_cols == got.aligned_cols, path, i, "columns");
    check(ref.q_aligned_span == got.q_aligned_span, path, i, "query span");
    check(ref.t_aligned_span == got.t_aligned_span, path, i, "target span");
    check(ref.escalated == got.escalated, path, i, "escalated");
}

template<class Id>
std::vector<AlignPairResult> exercise(const std::vector<Pair>& pairs, float sim,
                                     CoverageMode mode, FailSpanMode fail, int threads) {
    constexpr float cov = 0.8f;
    constexpr Id first = sizeof(Id) == 8 ? static_cast<Id>(1ULL << 33) : 0;
    const Pairs source(pairs, first);
    const SeqProvider provider(source, threads, true);
    std::vector<AlignPairTaskT<Id>> tasks;
    std::vector<AlignPairResult> ref, views(pairs.size()), fetched(pairs.size());
    ScratchArena arena;
    for (size_t i = 0; i < pairs.size(); ++i) {
        const auto& p = pairs[i];
        const bool preserve = fail == FailSpanMode::RootNegOnly;
        tasks.push_back({static_cast<Id>(first + 2*i), static_cast<Id>(first + 2*i + 1),
                         p.diagonal, p.band});
        ref.push_back(align::banded_smith_waterman_scalar(
            p.query, p.target, p.diagonal, p.band, sim, cov, mode, arena, preserve));
        const auto got = align::banded_smith_waterman(
            p.query, p.target, p.diagonal, p.band, sim, cov, mode, arena, preserve);
        compare(ref[i], got, "direct", i);
        check(arena.checkpoint() == 0, "direct", i, "arena checkpoint");
        views[i].score = fetched[i].score = -1;  // Detect skipped writes on rejected pairs.
    }
    const auto get = [&](size_t i) {
        return std::pair<std::string_view, std::string_view>{pairs[i].query, pairs[i].target};
    };
    align::align_banded_batch_views_simd(tasks.data(), views.data(), tasks.size(), get,
                                         sim, cov, mode, fail, threads, nullptr, threads > 1);
    align::align_banded_batch_provider_simd(provider, tasks.data(), fetched.data(), tasks.size(),
                                            sim, cov, mode, fail, threads, 4);
    for (size_t i = 0; i < pairs.size(); ++i) {
        compare(ref[i], views[i], "views", i);
        compare(ref[i], fetched[i], "provider", i);
    }
    return ref;
}

std::string sequence(size_t n) {
    std::mt19937 rng(1729);
    std::string s(n, 'A');
    for (auto& c : s) c = "ACDEFGHIKLMNPQRSTVWY"[rng() % 20];
    return s;
}

void check_scores() {
    const std::string w(4097, 'W');
    const auto one = exercise<uint32_t>({{w, w}}, .9f, CoverageMode::Bidirectional, FailSpanMode::None, 1);
    check(one[0].passed && one[0].score == 11 * 4097, "W/W", 0, "32-bit score");

    // The first row-major optimum (45 W) and the earlier anti-diagonal
    // optimum (55 C) both score 495, but have different alignment metadata.
    const std::string q = std::string(45, 'W') + std::string(55, 'C') + std::string(3000, 'A');
    const std::string t = std::string(55, 'C') + std::string(40, 'R') +
                          std::string(45, 'W') + std::string(2960, 'R');
    const auto ties = exercise<uint64_t>({{q, t, 0, 128}, {q, w.substr(0, 3100), 3200, 8}},
                                          .9f, CoverageMode::Bidirectional, FailSpanMode::RootNegOnly, 1);
    check(!ties[0].passed && ties[0].score == 495 && ties[0].matches == 45, "tie", 0, "first optimum");
    check(ties[1].score == 0, "clipped", 1, "empty band");
}

void check_long_spans() {
    const std::string q(70001, 'W');
    const auto out = exercise<uint64_t>({{q, q, 0, 8}}, .9f, CoverageMode::Bidirectional,
                                         FailSpanMode::None, 1);
    const auto& a = out.front();
    check(a.passed && a.matches == q.size() && a.aligned_cols == q.size() &&
          a.q_aligned_span == q.size() && a.t_aligned_span == q.size() &&
          a.score == 770011, "long", 0, "32-bit spans");

    // The ungapped filter must not wrap before a long pair reaches SW.
    const std::string s(140000, 'A');
    auto t = s;
    for (size_t i = 0; i < t.size(); i += 4) t[i] = 'G';
    const auto profile = SimilarityProfile::from_similarity(.9f, .8f);
    const auto filter = align::evaluate_anchor_diagonal(s, t, 0, profile);
    check(filter.decision == align::DiagDecision::NeedBandedDp &&
          filter.max_hsp_blosum == 525000, "long", 0, "chained filter");
}

void check_band_edges() {
    std::mt19937 rng(2026);
    ScratchArena arena;
    const auto mode = CoverageMode::Bidirectional;
    for (int i = 0; i < 80; ++i) {
        const auto q = sequence(2801 + rng() % 300);
        auto t = q;
        for (auto& c : t)
            if (rng() % 3 == 0) c = "WYAkjoU*BzX"[rng() % 11];
        t.insert(rng() % t.size(), 1 + rng() % 20, 'G');
        const int widths[] = {1, 8, 17, 36, 96, 192, 193};
        const int bw = widths[i % 7];
        const int diag = (i % 4 == 0) ? int(q.size()) - i : int(rng() % 51) - 25;
        const int d = i % 8 < 4 ? diag : -diag;
        const auto ref = align::banded_smith_waterman_scalar(q, t, d, bw, .8f, .8f, mode, arena);
        const auto got = align::banded_smith_waterman(q, t, d, bw, .8f, .8f, mode, arena);
        compare(ref, got, "random band", i);
    }
}

void check_batches() {
    const auto base = sequence(3400);
    std::vector<Pair> pairs;
    // Include the old length boundary, both sides of the int16 score
    // boundary and an incomplete final packet for either vector width.
    for (size_t n : {2800, 2801, 2978, 2979}) {
        const std::string w(n, 'W');
        pairs.push_back({w, w});
    }
    for (int i = -7; i <= 7; ++i) {
        auto q = base.substr(0, 3000 + i);
        auto t = q;
        t.insert(1300, 5, 'G');
        t.replace(700, 9, "XBZjUOoJu");
        for (size_t j = 4; j < t.size(); j += 37) t[j] = 'R';
        if (i < 0) std::swap(q, t);
        pairs.push_back({q, t, static_cast<int16_t>(i), 16});
    }
    pairs.push_back({base.substr(0, 2799), base.substr(0, 2801), -1, 8});
    pairs.push_back({base, std::string(base.size(), 'X'), 0, 36});
    const auto result = exercise<uint64_t>(pairs, .9f, CoverageMode::Bidirectional,
                                           FailSpanMode::RootNegOnly, 4);
    check(result[2].score == 32758 && result[3].score == 32769, "W/W", 3, "overflow boundary");
    check(result[4].passed && !result.back().passed, "mixed", 4, "pass and fail");
}

void check_coverage_and_retry() {
    const auto q = sequence(3201);
    const auto t = q.substr(0, 2111);
    const std::vector<Pair> clipped{{q, t, 0, 9}, {t, q, 0, 9}};
    for (const auto mode : {CoverageMode::Bidirectional, CoverageMode::QueryRep, CoverageMode::TargetShort}) {
        const auto ref = exercise<uint32_t>(clipped, .9f, mode, FailSpanMode::None, 1);
        for (size_t i = 0; i < ref.size(); ++i)
            check(ref[i].passed == (mode == CoverageMode::TargetShort), "coverage", i, "coverage gate");
    }

    auto inserted = q;
    inserted.insert(1600, 53, 'G');
    const auto retry = exercise<uint64_t>({{q, inserted, 0, 16}, {inserted, q, 0, 16}},
                                           .5f, CoverageMode::Bidirectional, FailSpanMode::SlideRetry, 2);
    for (size_t i = 0; i < retry.size(); ++i)
        check(retry[i].passed && retry[i].escalated, "wide retry", i, "escalation");

    // Unknown diagonal is an int32 sentinel and cannot be stored in a batch task.
    ScratchArena arena;
    const auto offset = std::string(52, 'P') + q;
    const auto ref = align::banded_smith_waterman_scalar(
        q, offset, align::kUnknownDiagHint, 16, .9f, .8f, CoverageMode::Bidirectional, arena, false);
    const auto got = align::banded_smith_waterman(
        q, offset, align::kUnknownDiagHint, 16, .9f, .8f, CoverageMode::Bidirectional, arena, false);
    check(ref.passed, "unknown diagonal", 0, "estimated anchor");
    compare(ref, got, "unknown diagonal", 0);
}
}  // namespace

int main() {
    check_scores();
    check_long_spans();
    check_band_edges();
    check_batches();
    check_coverage_and_retry();
    return 0;
}
