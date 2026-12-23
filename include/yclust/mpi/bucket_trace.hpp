#pragma once

#ifdef YCLUST_HAS_MPI

#include "yclust/mpi/bucket_sync.hpp"
#include "yclust/mpi/mpi_grid.hpp"

#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <iomanip>
#include <sstream>
#include <type_traits>
#include <vector>

namespace yclust::mpi {

struct BucketTrace {
    uint64_t rows = 0, reps = 0, records = 0, bytes = 0, request_bytes = 0, metadata_bytes = 0;
    uint64_t miss_bytes = 0, dp_tasks = 0, windows = 0, round = 0, part = 0, wave = 0;
    double partition_s = 0, partition_mpi_s = 0, collect_s = 0, plan_s = 0, fetch_s = 0;
    double first_s = 0, overlap_s = 0, compute_s = 0, dp_s = 0, ready_s = 0;
    double first_commit_s = 0, second_commit_s = 0, cc_s = 0, gather_s = 0, filter_s = 0;
    double select_s = 0, cache_s = 0;
    double fetch_mpi_s = 0, fetch_hidden_mpi_s = 0;
    double select_mpi_s = 0, cache_mpi_s = 0, pull_mpi_s = 0;
    PipelineMetrics::SyncSamples sync;
    NodeDpStats node;
    StaticBucketStats allocation;
    double allocation_s = 0, allocation_mpi_s = 0;
    size_t select_end = 0, cache_begin = 0;
    CommitTiming u, d;
    CcTiming cc;
};

// Append locally during filtering. Gather only after the last measured wave.
class BucketTraces {
    std::vector<BucketTrace> traces_;

    using Samples = PipelineMetrics::SyncSamples;
    struct Totals {
        double local = 0, comm = 0, wait = 0;

        void report(const char* scope, int divisor) const {
            std::fprintf(stderr, "[MPI Pull/Filter] scope=%s pull_s=%.9f local_s=%.9f "
                "comm_s=%.9f wait_est_s=%.9f\n", scope, (local+comm+wait)/divisor,
                local/divisor, comm/divisor, wait/divisor);
        }
    };

    static void print(int rank, size_t step, const BucketTrace& t, const Samples& fastest,
                      const NodeDpStats& peer, Totals& root, Totals& all) {
        // A small collective includes both service time and waiting for late
        // arrivals. Compare durations, never clocks on different hosts.
        const size_t matched = std::min(fastest.count, fastest.seconds.size());
        // Pair-local arrival and completion fences are additional to the
        // existing full-grid calls. Count their skew against their own peer.
        const double node_wait = std::max(0., t.node.begin_s - peer.begin_s)
                               + std::max(0., t.node.end_s - peer.end_s);
        double wait = node_wait, select_wait = 0, cache_wait = 0;
        for (size_t j = 0; j < matched; ++j) {
            const double excess = t.sync.seconds[j] - fastest.seconds[j];
            wait += excess;
            if (j < t.select_end) select_wait += excess;
            if (j >= t.cache_begin) cache_wait += excess;
        }
        const double pull = t.filter_s - t.dp_s - t.second_commit_s;
        const double comm = t.pull_mpi_s - wait;
        const double local = pull - t.pull_mpi_s;
        const auto add = [&](Totals& x) {
            x.local += local;
            x.comm += comm;
            x.wait += wait;
        };
        if (!rank) add(root);
        add(all);
        std::ostringstream out;
        out << std::fixed << std::setprecision(9)
            << "[P16 sync] rank=" << rank << " step=" << step << " round=" << t.round
            << " part=" << t.part << " wave=" << t.wave << " rows=" << t.rows << " reps=" << t.reps
            << " records=" << t.records << " bytes=" << t.bytes << " request_bytes=" << t.request_bytes
            << " metadata_bytes=" << t.metadata_bytes << " miss_bytes=" << t.miss_bytes
            << " dp_tasks=" << t.dp_tasks << " windows=" << t.windows
            << " partition_s=" << t.partition_s << " partition_mpi_s=" << t.partition_mpi_s
            << " collect_s=" << t.collect_s << " plan_s=" << t.plan_s << " fetch_s=" << t.fetch_s
            << " first_s=" << t.first_s << " overlap_s=" << t.overlap_s << " compute_s=" << t.compute_s
            << " dp_s=" << t.dp_s << " ready_s=" << t.ready_s << " first_commit_s=" << t.first_commit_s
            << " second_commit_s=" << t.second_commit_s << " cc_s=" << t.cc_s
            << " select_s=" << t.select_s << " cache_s=" << t.cache_s
            << " gather_s=" << t.gather_s << " filter_s=" << t.filter_s;
        const auto commit = [&](const char* prefix, const CommitTiming& c) {
            out << prefix << "enter_s=" << c.enter_s << prefix << "dedup_s=" << c.dedup_s
                << prefix << "count_s=" << c.count_s << prefix << "budget_s=" << c.budget_s
                << prefix << "connect_s=" << c.connect_s << prefix << "retain_s=" << c.retain_s
                << prefix << "budget_mpi_s=" << c.budget_mpi_s
                << prefix << "connect_mpi_s=" << c.connect_mpi_s
                << prefix << "retain_mpi_s=" << c.retain_mpi_s;
        };
        commit(" u_", t.u);
        commit(" d_", t.d);
        out << " cc_enter_s=" << t.cc.enter_s << " cc_local_s=" << t.cc.local_s
            << " cc_global_s=" << t.cc.global_s << " cc_publish_s=" << t.cc.publish_s
            << " cc_local_mpi_s=" << t.cc.local_mpi_s << " cc_global_mpi_s=" << t.cc.global_mpi_s
            << " cc_publish_mpi_s=" << t.cc.publish_mpi_s
            << " fetch_mpi_s=" << t.fetch_mpi_s << " fetch_hidden_mpi_s=" << t.fetch_hidden_mpi_s
            << " select_mpi_s=" << t.select_mpi_s << " cache_mpi_s=" << t.cache_mpi_s
            << " sync_calls=" << t.sync.count << " sync_matched=" << matched
            << " first_sync_s=" << t.sync.seconds[0]
            << " first_wait_s=" << (matched ? t.sync.seconds[0] - fastest.seconds[0] : 0.)
            << " select_wait_s=" << select_wait << " cache_wait_s=" << cache_wait
            << " static_before=" << t.allocation.before << " static_after=" << t.allocation.after
            << " static_sent=" << t.allocation.sent << " static_received=" << t.allocation.received
            << " static_bytes=" << t.allocation.bytes << " static_s=" << t.allocation_s
            << " static_mpi_s=" << t.allocation_mpi_s
            << " node_tasks=" << t.node.tasks << " node_helped=" << t.node.helped
            << " node_bytes=" << t.node.bytes << " node_fallback=" << t.node.fallback
            << " node_prepare_s=" << t.node.prepare_s << " node_start_s=" << t.node.begin_s
            << " node_end_s=" << t.node.end_s << " node_mpi_s=" << t.node.mpi_s
            << " node_wait_s=" << node_wait
            << " pull_s=" << pull << " pull_mpi_s=" << t.pull_mpi_s
            << " pull_comm_s=" << comm << " pull_local_s=" << local << " pull_wait_s=" << wait << '\n';
        std::fputs(out.str().c_str(), stderr);
    }

public:
    BucketTrace& append() { return traces_.emplace_back(); }

    void report(const MpiGrid& grid, bool verbose) const {
        static_assert(std::is_trivially_copyable_v<BucketTrace>);
        const size_t count = traces_.size();
        const auto largest = grid.allreduce_max_u64(count);
        if (grid.allreduce_max_u64(count != largest))
            throw CollectiveValidationError("Inconsistent bucket trace counts across ranks");
        if (!count) return;

        // Keep root scratch within 4 MiB or one complete step, whichever is larger.
        constexpr size_t capacity = (4u << 20) / sizeof(BucketTrace);
        const size_t batch = std::min(count, std::max<size_t>(1, capacity / grid.size()));
        std::vector<BucketTrace> rows(grid.rank() ? 0 : batch * grid.size());
        Totals root, all;
        for (size_t start = 0; start < count; start += batch) {
            const size_t n = std::min(batch, count - start);
            const int bytes = static_cast<int>(n * sizeof(BucketTrace));
            MPI_Gather(traces_.data() + start, bytes, MPI_BYTE, rows.data(), bytes, MPI_BYTE, 0, grid.comm());
            if (grid.rank() || !verbose) continue;
            for (size_t i = 0; i < n; ++i) {
                auto fastest = rows[i].sync;
                for (int rank = 1; rank < grid.size(); ++rank) {
                    const auto& peer = rows[rank * n + i].sync;
                    if (peer.count != fastest.count) {
                        fastest.count = 0;  // No reliable pairing for this wave.
                        break;
                    }
                    for (size_t j = 0; j < std::min(fastest.count, fastest.seconds.size()); ++j)
                        fastest.seconds[j] = std::min(fastest.seconds[j], peer.seconds[j]);
                }
                for (int rank = 0; rank < grid.size(); ++rank) {
                    const auto& t = rows[rank * n + i];
                    const int peer = t.node.peer < 0 ? rank : t.node.peer;
                    print(rank, start + i, t, fastest, rows[peer * n + i].node, root, all);
                }
            }
        }
        if (!grid.rank() && verbose) {
            root.report("rank0", 1);
            all.report("rank_mean", grid.size());
        }
    }
};

}  // namespace yclust::mpi

#endif  // YCLUST_HAS_MPI
