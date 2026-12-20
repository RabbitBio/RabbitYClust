#include "yclust/engine/aa_window.hpp"

#include <filesystem>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <unistd.h>

using namespace yclust;

namespace {
void require(bool ok) {
    if (!ok) throw std::runtime_error("AAStore pair schedule check failed");
}

void exercise(const std::filesystem::path& tmp) {
    const auto input = tmp / "input.fa", db = tmp / "fixture.aastore";
    constexpr uint32_t late = 8 * 4096;
    std::string a;
    for (int i = 0; i < 8; ++i) a += "ACDEFGHIKLMNPQRSTVWY";
    std::string b = a;
    b.insert(75, "G");
    b.pop_back();
    {
        std::ofstream out(input);
        for (uint32_t i = 0; i <= late; ++i)
            out << ">" << i << '\n' << (i == 1 ? b : a) << '\n';
    }
    aastore::BuildOptions opts;
    opts.threads = 2;
    aastore::build_fasta(input, db, opts);
    SeqProvider file(db, SeqProviderOptions{0, 2, false});
    ScanSource source(file);
    source.enable_retirement();
    require(source.stripes() == 9);
    #pragma omp parallel for num_threads(4)
    for (int s = 0; s < 9; ++s) source.select_until(0, s);
    source.select_until(1, 8);
    source.select_until(2, 0);
    source.select_until(late, 8);
    source.prepare(4, true);
    require(source.unique() == 4 && source.residues() == 4*a.size());
    size_t notifications = 0;
    source.native_ready(2, [&](size_t s, uint64_t, uint64_t) { require(s == notifications++); });
    require(notifications == 9);
    source.expose(8);
    auto missing = [&](uint32_t id) {
        std::string bytes(a.size(), ' ');
        try { source.decode(id, bytes.data()); }
        catch (const std::out_of_range&) { return true; }
        return false;
    };
    require(missing(late) && !missing(2));
    require(source.retire_before(8) == a.size());
    require(missing(2) && !missing(0) && !missing(1));
    const SeqProvider cached(source, 1, true);
    SimilarityProfile prof;
    aa_window::PairSchedule<uint32_t> queue(1);
    queue.schedule(0, 8);
    const auto make = [](size_t, std::vector<BucketItem>& items) {
        items = {{0,0,160,10}, {1,1,160,10}, {late,late,160,10}};
    };
    require(queue.pending(8));
    require(queue.predict(8, source, cached, prof, 2, 2, make) == 1);
    source.expose(9);
    const AlignPairTask t{0, 1, 0, prof.band_width};
    std::vector<AlignPairTask> tasks{t, {0,1,1,prof.band_width}, {1,0,0,prof.band_width},
                                     {0,1,0,uint16_t(prof.band_width+1)}, t, t};
    std::vector<VerifiedEdge> edges;
    require(queue.consume(0, 1, tasks, edges) == 1);
    require(tasks.size() == 5 && tasks[1].diag_hint == 1 && tasks[2].query_id == 1 &&
            tasks[3].band_width == prof.band_width+1 && tasks[4].diag_hint == 0);
    require(edges.size() == 1 && edges[0].u == 0 && edges[0].v == 1);
    AlignPairResult check{};
    align::align_banded_batch_provider_simd(cached, &t, &check, 1, prof.similarity, prof.coverage,
        lsh_alignment_coverage(prof), FailSpanMode::None, 2, 2);
    require(check.passed && edges[0].id_q15 == pack_identity_q15(check.identity));
    require(source.retire_before(9) == 3*a.size() && source.retire_before(9) == 0);
    require(missing(0) && missing(1) && missing(late));
}
}

int main() {
    namespace fs = std::filesystem;
    const auto tmp = fs::temp_directory_path() / ("yclust-pair-test-" + std::to_string(getpid()));
    require(fs::create_directory(tmp));
    try { exercise(tmp); }
    catch (...) { fs::remove_all(tmp); throw; }
    fs::remove_all(tmp);
    std::cout << "AAStore pair cache and last-use retirement OK\n";
}
