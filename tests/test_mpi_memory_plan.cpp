#include "yclust/mpi/memory_plan.hpp"
#include "yclust/engine/pipeline.hpp"

#include <stdexcept>
#include <string>

using namespace yclust::mpi::memory_detail;

static void expect_failure(const std::vector<Sample>& samples, const std::string& scope) {
    try {
        check_scopes(samples);
    } catch (const std::runtime_error& e) {
        if (std::string(e.what()).find(scope) == std::string::npos) throw;
        return;
    }
    throw std::logic_error("Expected insufficient memory on " + scope);
}

int main() {
    // One physical node with two tasks. The input is already charged, and
    // the two leaf limits are private, but the parent budget is shared.
    std::vector<Sample> samples{
        {0, 0, 100, 300, 0, 0, 60}, {0, 0, 100, 200, 0, 0, 40},
        {1, 1, 100, 300, 0, 0, 60}, {1, 1, 100, 200, 0, 0, 40},
        {1, 2, 60, 300, 0, 0, 60}, {1, 3, 40, 200, 0, 0, 40}};
    check_scopes(samples);
    samples[5].available = 39;
    expect_failure(samples, "cgroup 3");
    samples[5].available = 40;
    samples[2].available = samples[3].available = 99;
    expect_failure(samples, "cgroup 1");
    samples[0].available = samples[1].available = 99;
    expect_failure(samples, "physical host");

    // Copy phase needs 100, then another 70-50 bytes after releasing
    // both original shards. Compare phase totals, not per-rank peaks.
    samples = {{0, 0, 120, 40, 50, 40, 10}, {0, 0, 120, 10, 50, 10, 60}};
    check_scopes(samples);
    samples[0].available = samples[1].available = 119;
    expect_failure(samples, "additional_required=120");
    samples[1].workspace = 0;
    samples[0].available = samples[1].available = 99;
    expect_failure(samples, "additional_required=100");

    // A second copy of the input is optional. Lack of space for it must
    // leave the heap usable instead of rejecting the entire job.
    if (check_scopes(samples, true)) throw std::logic_error("Unexpected SHM staging capacity");
    samples[0].available = samples[1].available = 100;
    if (!check_scopes(samples, true)) throw std::logic_error("SHM staging at capacity rejected");

    yclust::PipelineOptions p;
    p.stream_sketch_rows = true;
    if (round_workspace(p, 100, 0) != 7200 || round_workspace(p, 100, 1))
        throw std::logic_error("Coordinator scratch charged to a DP worker");
    p.lsh_round_batch = 0;
    p.max_rounds_override = 2;
    if (round_workspace(p, 100, 1) != 7600 || round_workspace(p, 100, 2) != 1200)
        throw std::logic_error("Streamed round slots were not respected");
    p.stream_sketch_rows = false;
    if (round_workspace(p, 100, 2) != 7600)
        throw std::logic_error("Resident worker matrix missing");

    // A complete image per shared-memory group, including a partial block.
    constexpr uint64_t block = 1ULL << 20;
    const auto bytes = 5 * block + 3;
    if (replica_share(bytes, 0, 3) != 2 * block || replica_share(bytes, 1, 3) != 2 * block ||
        replica_share(bytes, 2, 3) != block + 3 || replica_share(bytes, 0, 1) != bytes)
        throw std::logic_error("Incorrect first-touch shares");
}
