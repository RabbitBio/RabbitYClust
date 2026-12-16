#include "yclust/mpi/cache_profile.hpp"

#ifdef YCLUST_HAS_MPI

#include "yclust/core/simd.hpp"
#include "yclust/mpi/checked_io.hpp"
#include "yclust/mpi/dist_store.hpp"

#include <omp.h>

#include <array>
#include <atomic>
#include <cmath>
#include <iostream>
#include <sstream>
#include <vector>

namespace yclust::mpi {
namespace {

enum Field : size_t {
    LengthCalls, DecodeCalls, SharedLengths, SharedDecodes,
    RemoteLengths, RemoteDecodes, RemoteBytes, FileLengths, FileDecodes, FileBytes,
    PageHits, PageFills, PageBytes, IndexHits, IndexFills, IndexBytes, Opens,
    Requested, Unique, Clipped, Fetched, FetchedBytes,
    EstLengthIds, EstDecodeIds, FieldCount
};
constexpr const char* fields[] = {
    "length_calls", "decode_calls", "shared_lengths", "shared_decodes",
    "remote_lengths", "remote_decodes", "remote_bytes", "file_lengths", "file_decodes", "file_bytes",
    "page_hits", "page_fills", "page_bytes", "index_hits", "index_fills", "index_bytes", "opens",
    "requested", "unique", "clipped", "fetched", "fetched_bytes",
    "est_remote_length_ids", "est_remote_decode_ids"
};
static_assert(sizeof(fields) / sizeof(*fields) == FieldCount);
constexpr size_t stages = static_cast<size_t>(MetricStage::Count);
using Report = std::array<std::array<uint64_t, FieldCount>, stages>;
constexpr auto relaxed = std::memory_order_relaxed;

// One HyperLogLog per rank, stage and access type. Request deduplication is
// exact within prepare(); the union of ordinals across batches is estimated
// without retaining a set proportional to database size.
struct Distinct {
    static constexpr size_t n = 4096;
    std::array<std::atomic<uint8_t>, n> registers{};

    void add(uint64_t id) noexcept {
        const auto hash = simd::murmur3_fmix64(id, 0x9e3779b97f4a7c15ULL);
        auto& cell = registers[hash & (n - 1)];
        const uint8_t value = 1 + __builtin_clzll(hash | (n - 1));
        auto old = cell.load(relaxed);
        while (old < value && !cell.compare_exchange_weak(old, value, relaxed)) {}
    }
    uint64_t estimate() const {
        size_t empty = 0;
        double sum = 0;
        for (const auto& cell : registers) {
            const int value = cell.load(relaxed);
            empty += value == 0;
            sum += std::ldexp(1.0, -value);
        }
        const double raw = 0.7213 / (1 + 1.079 / n) * n * n / sum;
        return std::llround(empty && raw <= 2.5 * n ? n * std::log(double(n) / empty) : raw);
    }
};

// Separate ordinary OpenMP lanes. Atomics also handle concurrent host teams
// with overlapping lane numbers, without needing a per-thread lifetime hook.
struct alignas(64) Lane {
    std::array<std::atomic<uint64_t>, EstLengthIds> values{};
    void add(Field f, uint64_t n = 1) noexcept { values[f].fetch_add(n, relaxed); }
};
struct Stage {
    std::array<Lane, 128> lanes{};
    Distinct lengths, decodes;
    Lane& lane() noexcept { return lanes[omp_get_thread_num() % lanes.size()]; }
};

}  // namespace

struct CacheProfile::Impl {
    const PipelineMetrics& metrics;
    std::array<Stage, stages> data{};
    explicit Impl(const PipelineMetrics& m) : metrics(m) {}
    Stage& current() noexcept { return data[static_cast<size_t>(metrics.current_stage())]; }
};

CacheProfile::CacheProfile(const PipelineMetrics& m) : impl_(std::make_unique<Impl>(m)) {}
CacheProfile::~CacheProfile() = default;

void CacheProfile::access(SequencePath path, bool decode, uint64_t id, uint32_t length) noexcept {
    auto& stage = impl_->current();
    auto& lane = stage.lane();
    lane.add(decode ? DecodeCalls : LengthCalls);
    if (path == SequencePath::Local) return;
    if (path == SequencePath::Shared) {
        lane.add(decode ? SharedDecodes : SharedLengths);
        return;
    }
    lane.add(decode ? RemoteDecodes : RemoteLengths);
    (decode ? stage.decodes : stage.lengths).add(id);
    const uint64_t bytes = DistSeqStore::packed_byte_length(length);
    if (decode) lane.add(RemoteBytes, bytes);
    if (path == SequencePath::File) {
        lane.add(decode ? FileDecodes : FileLengths);
        if (decode) lane.add(FileBytes, bytes);
    }
}

void CacheProfile::page(bool index, size_t bytes, bool opened) noexcept {
    auto& lane = impl_->current().lane();
    lane.add(bytes ? PageFills : PageHits);
    if (bytes) lane.add(PageBytes, bytes);
    if (index) {
        lane.add(bytes ? IndexFills : IndexHits);
        if (bytes) lane.add(IndexBytes, bytes);
    }
    if (opened) lane.add(Opens);
}

void CacheProfile::requests(uint64_t submitted, uint64_t distinct, uint64_t clipped) noexcept {
    auto& lane = impl_->current().lane();
    lane.add(Requested, submitted);
    lane.add(Unique, distinct);
    lane.add(Clipped, clipped);
}

void CacheProfile::fetched(uint64_t records, uint64_t bytes) noexcept {
    auto& lane = impl_->current().lane();
    lane.add(Fetched, records);
    lane.add(FetchedBytes, bytes);
}

void CacheProfile::report(MPI_Comm comm, bool verbose) const {
    Report local{};
    for (size_t i = 0; i < stages; ++i) {
        const auto& stage = impl_->data[i];
        for (const auto& lane : stage.lanes)
            for (size_t j = 0; j < lane.values.size(); ++j)
                local[i][j] += lane.values[j].load(relaxed);
        local[i][EstLengthIds] = stage.lengths.estimate();
        local[i][EstDecodeIds] = stage.decodes.estimate();
    }
    int rank, size;
    MPI_Comm_rank(comm, &rank);
    MPI_Comm_size(comm, &size);
    std::vector<Report> all;
    checked_io(comm, [&] { if (!rank) all.resize(size); });
    MPI_Gather(&local, sizeof(local), MPI_BYTE, all.data(), sizeof(local), MPI_BYTE, 0, comm);
    if (rank || !verbose) return;
    for (int r = 0; r < size; ++r) {
        std::ostringstream line;
        for (size_t i = 0; i < stages; ++i) {
            const auto& row = all[r][i];
            line << "[MPI cache] rank=" << r << " stage="
                 << PipelineMetrics::stage_name(static_cast<MetricStage>(i));
            for (size_t j = 0; j < row.size(); ++j) line << ' ' << fields[j] << '=' << row[j];
            line << '\n';
        }
        std::cerr << line.str();
    }
}

}  // namespace yclust::mpi
#endif
