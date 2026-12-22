#include "yclust/mpi/memory_plan.hpp"

#ifdef YCLUST_HAS_MPI

#include "yclust/mpi/checked_io.hpp"
#include "yclust/mpi/dist_pipeline.hpp"

#include <sys/stat.h>
#include <algorithm>
#include <array>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <map>
#include <string>

namespace yclust::mpi {
namespace memory_detail {

// Match the interleaved first touch in DistSeqStore::replicate_input.
uint64_t replica_share(uint64_t bytes, int rank, int size) {
    constexpr uint64_t block = 1ULL << 20;
    const uint64_t full = bytes / block;
    return (full / size + (uint64_t(rank) < full % size)) * block +
           (uint64_t(rank) == full % size ? bytes % block : 0);
}

// Coordinator-only and replicated round drivers operate on global rows.
// Workers that only serve alignment requests have no round workspace.
uint64_t round_workspace(const PipelineOptions& p, uint64_t total, uint32_t rank) {
    const bool teams = p.lsh_round_batch != 1;
    if (!teams && rank) return 0;
    const auto band = std::max(1u, p.hashes_per_band_override);
    // The first cascade pass has at least 12 columns. Without a cascade
    // auto profiles start at 16. Count only guaranteed slots in the first
    // batch, before any stopping decisions or active-set shrinkage.
    const bool cascade = p.allow_micro_core_cascade && p.similarity < 0.75f;
    const auto columns = cascade ? 12u : p.max_rounds_override ? std::min(p.max_rounds_override, 64u) : 16u;
    const auto rounds = columns / band;
    const auto slots = p.lsh_round_batch ? std::min(p.lsh_round_batch, rounds) : rounds;
    // Small default plans build the matrix on all team members, even if
    // they have no slot. A streamed worker only computes a block on demand.
    const bool matrix = !p.stream_sketch_rows && total < 20000000 && p.max_rounds_override <= 64;
    const auto block = matrix || rank < slots ? 8 * sizeof(PackedSketch) : 0;
    const auto lane = (band > 1 ? 2 : 1) * sizeof(PackedSketch);
    const auto snapshot = teams ? sizeof(uint32_t) : 0;
    return total * (block + lane + snapshot);
}

bool check_scopes(const std::vector<Sample>& samples, bool optional) {
    std::map<std::pair<uint64_t, uint64_t>, Sample> scopes;
    for (const auto& s : samples) {
        auto& sum = scopes[{s.device, s.inode}];
        // Counters are sampled independently. Use the largest observed headroom
        // for this scope rather than rejecting on a single transient low reading.
        sum.available = std::max(sum.available, s.available);
        sum.resident += s.resident;
        sum.replica += s.replica;
        sum.released += s.released;
        sum.workspace += s.workspace;
    }
    for (const auto& [key, s] : scopes) {
        // The old shards and new image overlap only during replication.
        const auto additional = s.replica + (s.workspace - std::min(s.workspace, s.released));
        if (additional <= s.available) continue;
        if (optional) return false;
        const auto scope = key.second ? "cgroup " + std::to_string(key.second) : "physical host";
        throw std::runtime_error("[MPI memory] insufficient memory on " + scope +
            ", available=" + std::to_string(s.available) +
            " additional_required=" + std::to_string(additional) +
            " resident_shards=" + std::to_string(s.resident) +
            " replica_copy=" + std::to_string(s.replica) +
            " workspace_min=" + std::to_string(s.workspace) +
            " bytes. Request more memory or distribute the input across more nodes.");
    }
    return true;
}

namespace {
namespace fs = std::filesystem;

uint64_t host_available() {
    std::ifstream in("/proc/meminfo");
    std::string key, units;
    uint64_t kib;
    while (in >> key >> kib >> units)
        if (key == "MemAvailable:") return kib * 1024;
    return UINT64_MAX;
}

// A task may have a private leaf limit as well as a shared job or step
// limit. Both must fit. Identify scopes by inode, not by paths or MPI groups.
void cgroup_samples(std::vector<Sample>& out) {
    std::ifstream membership("/proc/self/cgroup");
    std::string line;
    while (std::getline(membership, line)) {
        const auto a = line.find(':'), b = line.find(':', a + 1);
        if (a == std::string::npos || b == std::string::npos) continue;
        const auto controllers = line.substr(a + 1, b - a - 1);
        const bool v2 = controllers.empty();
        if (!v2 && ("," + controllers + ",").find(",memory,") == std::string::npos) continue;
        const fs::path root = v2 ? "/sys/fs/cgroup" : "/sys/fs/cgroup/memory";
        const auto path = fs::path(line.substr(b+1)).lexically_normal().relative_path();
        for (auto dir = path.empty() ? root : root / path; ; dir = dir.parent_path()) {
            uint64_t limit, used;
            struct stat st{};
            if (std::ifstream(dir / (v2 ? "memory.max" : "memory.limit_in_bytes")) >> limit &&
                std::ifstream(dir / (v2 ? "memory.current" : "memory.usage_in_bytes")) >> used &&
                ::stat(dir.c_str(), &st) == 0) {
                // Cached file pages from ingest may be reclaimed. The file
                // counter also includes tmpfs (MPI windows), which must stay.
                std::ifstream stats(dir / "memory.stat");
                std::string key;
                uint64_t n, file = 0, shmem = 0;
                while (stats >> key >> n) {
                    if (key == (v2 ? "file" : "total_cache")) file = n;
                    if (key == (v2 ? "shmem" : "total_shmem")) shmem = n;
                }
                const auto charged = used - std::min(used, file - std::min(file, shmem));
                Sample s = out.front();
                s.device = st.st_dev;
                s.inode = st.st_ino;
                s.available = limit - std::min(limit, charged);
                out.push_back(s);
            }
            if (dir == root || dir == dir.root_path()) break;
        }
    }
}

enum class Phase { Input, OptionalCopy, Workspace };

bool check(const MpiGrid& grid, Sample local, Phase phase) {
    // --mpi-shm-size can split a single host into several independent groups.
    // Reconstruct the physical host for accounting only.
    struct Host {
        MPI_Comm comm = MPI_COMM_NULL;
        ~Host() { MPI_Comm_free(&comm); }
    } host;
    MPI_Comm_split_type(grid.comm(), MPI_COMM_TYPE_SHARED, grid.rank(), MPI_INFO_NULL, &host.comm);
    int rank, size;
    MPI_Comm_rank(host.comm, &rank);
    MPI_Comm_size(host.comm, &size);
    std::vector<Sample> mine, all;
    std::vector<int> sizes, starts;
    checked_io(grid.comm(), [&] {
        local.available = host_available();
        mine.push_back(local);
        cgroup_samples(mine);
        if (!rank) {
            sizes.resize(size);
            starts.resize(size);
        }
    });
    const int bytes = static_cast<int>(mine.size() * sizeof(Sample));
    MPI_Gather(&bytes, 1, MPI_INT, sizes.data(), 1, MPI_INT, 0, host.comm);
    checked_io(grid.comm(), [&] {
        if (rank) return;
        int total = 0;
        for (int i = 0; i < size; ++i) {
            starts[i] = total;
            total += sizes[i];
        }
        all.resize(total / sizeof(Sample));
    });
    MPI_Gatherv(mine.data(), bytes, MPI_BYTE, all.data(), sizes.data(), starts.data(), MPI_BYTE, 0, host.comm);
    int fits = 1;
    checked_io(grid.comm(), [&] {
        if (!rank) fits = check_scopes(all, phase == Phase::OptionalCopy);
    });
    if (phase == Phase::OptionalCopy) {
        MPI_Bcast(&fits, 1, MPI_INT, 0, host.comm);
        return fits != 0;
    }
    if (phase == Phase::Input) return true;
    std::array<uint64_t, 3> totals{}, peaks{};
    for (const auto& s : all) {
        if (s.inode) continue;
        totals[0] += s.resident;
        totals[1] += s.replica;
        totals[2] += s.workspace;
    }
    MPI_Reduce(totals.data(), peaks.data(), 3, MPI_UINT64_T, MPI_MAX, 0, grid.comm());
    if (!grid.rank())
        std::fprintf(stderr, "[MPI memory] max_host_shards_bytes=%llu max_host_replica_copy_bytes=%llu "
                     "max_host_workspace_min_bytes=%llu\n", static_cast<unsigned long long>(peaks[0]),
                     static_cast<unsigned long long>(peaks[1]), static_cast<unsigned long long>(peaks[2]));
    return true;
}
} // namespace

void check_input_allocation(const MpiGrid& grid, uint64_t bytes) {
    check(grid, {0, 0, 0, 0, 0, 0, bytes}, Phase::Input);
}

bool can_stage_shm_copy(const MpiGrid& grid, uint64_t bytes) {
    return check(grid, {0, 0, 0, 0, bytes, 0, 0}, Phase::OptionalCopy);
}

} // namespace memory_detail

void check_memory_plan(const MpiGrid& grid, const DistSeqStore& store, const DistPipelineOptions& opts) {
    const auto n = store.local_num_sequences(), total = store.global_num_sequences();
    const auto& p = opts.base;
    const auto resident = store.local_packed_bytes() + 16 + (n + 1) * sizeof(uint64_t) + n * sizeof(uint16_t);
    memory_detail::Sample s{0, 0, 0, resident, 0, 0, n * sizeof(GlobalSeqId)};
    const bool remote = grid.allreduce_max_u64(!store.all_shards_local_or_shm());
    if (opts.replicate_input && remote) {
        const auto image = grid.allreduce_sum_u64(store.replica_segment_bytes());
        s.replica = memory_detail::replica_share(image, grid.shm_rank(), grid.shm_size());
        s.released = resident;
    }
    // Count only unavoidable storage. Cache capacity is not a reservation.
    // Variable bucket sizes, alignments, and allocator overhead can raise RSS.
    if (opts.sharded_engine) {
        // Local representative output and the direct links for pass zero.
        s.workspace = 2 * n * sizeof(GlobalSeqId);
    } else {
        const bool distributed = p.lsh_round_batch == 1 && grid.size() > 1 && !opts.coordinator &&
            p.enable_edge_validation && p.component_mode == ComponentMode::ConnectedComponents;
        if (distributed) {
            // Full first pass on input cuts. A resident sketch uses at least
            // eight packed columns, a length and one ordered index slot
            // (packed key and at least a 32-bit ordinal) per local sequence.
            s.workspace = n * (8 * sizeof(PackedSketch) + sizeof(uint32_t) +
                               sizeof(uint64_t) + sizeof(uint32_t));
        } else {
            // Output conversion follows LSH. The coordinator's compact
            // length table, when present, lives through both phases.
            s.workspace = std::max(s.workspace, memory_detail::round_workspace(p, total, grid.rank()));
            if (p.lsh_round_batch == 1 && !grid.rank()) s.workspace += total * sizeof(uint16_t);
        }
        if (remote && !opts.replicate_input)
            s.workspace += n * sizeof(uint32_t);
    }
    // verbose is rank-local, so every rank must participate in the report.
    memory_detail::check(grid, s, memory_detail::Phase::Workspace);
}

} // namespace yclust::mpi

#endif
