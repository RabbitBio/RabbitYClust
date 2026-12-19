#include "store_io.hpp"

#include "byte_range_planner.hpp"
#include "io_uring_backend.hpp"
#include "aastore/direct_io.hpp"
#include "metadata.hpp"
#include "read_timer.hpp"

#include <algorithm>
#include <atomic>
#include <cstring>
#include <exception>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

namespace aastore {
namespace {

struct CacheHitGroup {
    size_t request_begin = 0;
    size_t request_end = 0;
};

struct CacheMissGroup {
    size_t request_begin = 0;
    size_t request_end = 0;
    size_t miss_index = 0;
};

struct CacheHitDecodeStats {
    uint64_t workers = 0;
    uint64_t wall_ns = 0;
    uint64_t total_ns = 0;
    uint64_t max_busy_ns = 0;
};

struct BatchDecodeContext {
    const uint8_t* prefix_packed = nullptr;
    uint64_t prefix_packed_bytes = 0;
    SequenceRequests* requests = nullptr;
    const SequenceRequests* read_requests = nullptr;
    Batch* batch = nullptr;
    bool direct_output = false;
};

char* batch_request_output(const BatchDecodeContext* ctx,
                           const SequenceRequest& request) {
    if (ctx->direct_output) {
        return reinterpret_cast<char*>(request.output_position);
    }
    return ctx->batch->storage.data() + request.output_position;
}

struct CacheHitDecodeContext {
    BatchDecodeContext* decode = nullptr;
    std::vector<CacheHitGroup>* groups = nullptr;
    size_t maximum_workers = 1;
    CacheHitDecodeStats stats;
    std::atomic<size_t> next_group{0};
    std::vector<uint64_t> decode_ns;
};

bool decode_cache_hit_slice(void* opaque, size_t worker,
                            uint64_t byte_budget, size_t group_budget) {
    auto* ctx = static_cast<CacheHitDecodeContext*>(opaque);
    if (ctx->groups->empty()) return false;
    const bool diagnostics = ctx->decode->batch->stats.diagnostics_collected;
    const DiagnosticTimer decode_timer(diagnostics);
    bool more = true;
    while (byte_budget != 0 && group_budget-- != 0) {
        const size_t group_index = ctx->next_group.fetch_add(
            1, std::memory_order_relaxed);
        if (group_index >= ctx->groups->size()) {
            more = false;
            break;
        }
        const CacheHitGroup& group = (*ctx->groups)[group_index];
        const SequenceRequest& first =
            (*ctx->decode->requests)[group.request_begin];
        char* first_output = batch_request_output(ctx->decode, first);
        decode_request_from_extent(
            first, ctx->decode->prefix_packed, 0,
            ctx->decode->prefix_packed_bytes, first_output,
            !ctx->decode->direct_output);
        for (size_t i = group.request_begin + 1;
             i < group.request_end; ++i) {
            std::memcpy(
                batch_request_output(ctx->decode, (*ctx->decode->requests)[i]),
                first_output,
                static_cast<size_t>(first.length) +
                    (ctx->decode->direct_output ? 0 : 1));
        }
        const uint64_t references = group.request_end - group.request_begin;
        const uint64_t output_bytes =
            (first.length + (ctx->decode->direct_output ? 0 : 1)) * references;
        byte_budget -= std::min(byte_budget, output_bytes);
    }
    if (diagnostics) ctx->decode_ns[worker] += decode_timer.elapsed_ns();
    return more;
}

void decode_cache_hit_worker(void* opaque, size_t worker) {
    decode_cache_hit_slice(opaque, worker,
                          std::numeric_limits<uint64_t>::max(),
                          std::numeric_limits<size_t>::max());
}

bool decode_cache_hit_work(void* opaque, size_t worker) {
    return decode_cache_hit_slice(opaque, worker, 256 * 1024, 256);
}

void prepare_cache_hit_decode(CacheHitDecodeContext* ctx, size_t workers) {
    ctx->next_group.store(0, std::memory_order_relaxed);
    ctx->decode_ns.assign(
        ctx->decode->batch->stats.diagnostics_collected ? workers : 0, 0);
    ctx->stats = {};
    ctx->stats.workers = std::min(workers, ctx->groups->size());
}

void finish_cache_hit_decode(CacheHitDecodeContext* ctx) {
    for (uint64_t value : ctx->decode_ns) {
        ctx->stats.total_ns += value;
        ctx->stats.max_busy_ns = std::max(ctx->stats.max_busy_ns, value);
    }
}

void decode_cache_hits(CacheHitDecodeContext* ctx) {
    if (ctx->groups->empty()) return;
    const size_t worker_count =
        std::min(ctx->maximum_workers, ctx->groups->size());
    prepare_cache_hit_decode(ctx, worker_count);
    std::vector<std::exception_ptr> errors(worker_count);

    const DiagnosticTimer wall_timer(ctx->decode->batch->stats.diagnostics_collected);
    run_indexed_workers(worker_count, [&](size_t worker) noexcept {
        try {
            decode_cache_hit_worker(ctx, worker);
        } catch (...) {
            errors[worker] = std::current_exception();
        }
    });
    ctx->stats.wall_ns = wall_timer.elapsed_ns();
    rethrow_worker_errors(errors);
    finish_cache_hit_decode(ctx);
}

void publish_cache_hit_decode(BatchStats* target,
                              const CacheHitDecodeStats& source,
                              bool publish_wall) {
    target->workers = std::max(target->workers, source.workers);
    if (!target->diagnostics_collected) return;
    if (publish_wall) target->worker_wall_ns += source.wall_ns;
    target->cache_decode_ns += source.total_ns;
    target->decode_ns += source.total_ns;
    target->worker_max_busy_ns =
        std::max(target->worker_max_busy_ns, source.max_busy_ns);
}

void scatter_cache_misses(BatchDecodeContext* decode,
                          const std::vector<CacheMissGroup>& groups,
                          const SequenceRequests& misses,
                          size_t maximum_workers) {
    if (groups.empty()) return;
    const size_t worker_count = std::min(maximum_workers, groups.size());
    std::vector<std::exception_ptr> errors(worker_count);
    std::atomic<size_t> next_group{0};
    run_indexed_workers(worker_count, [&](size_t worker) noexcept {
        try {
            while (true) {
                const size_t group_index = next_group.fetch_add(
                    1, std::memory_order_relaxed);
                if (group_index >= groups.size()) break;
                const CacheMissGroup& group = groups[group_index];
                const SequenceRequest& miss = misses[group.miss_index];
                const char* first_output =
                    batch_request_output(decode, miss);
                for (size_t i = group.request_begin + 1;
                     i < group.request_end; ++i) {
                    std::memcpy(
                        batch_request_output(
                            decode, (*decode->requests)[i]),
                        first_output,
                        static_cast<size_t>(miss.length) +
                            (decode->direct_output ? 0 : 1));
                }
            }
        } catch (...) {
            errors[worker] = std::current_exception();
        }
    });
    rethrow_worker_errors(errors);
}

struct UringDecodeContext {
    BatchDecodeContext* decode = nullptr;
    const ReadPlan* plan = nullptr;
    std::vector<uint64_t>* decode_ns = nullptr;
};

void decode_uring_range(void* opaque, size_t worker, size_t range_index,
                        const uint8_t* packed, uint64_t range_bytes) {
    UringDecodeContext* ctx = static_cast<UringDecodeContext*>(opaque);
    const ByteRange& range = ctx->plan->ranges[range_index];
    if (range_bytes != range.end - range.begin) {
        throw std::runtime_error("io_uring range size mismatch");
    }
    const bool diagnostics = ctx->decode->batch->stats.diagnostics_collected;
    const DiagnosticTimer decode_timer(diagnostics);
    for (size_t i = range.request_begin; i < range.request_end; ++i) {
        const SequenceRequest& request =
            (*ctx->decode->read_requests)[i];
        decode_request_from_extent(
            request, packed, range.begin, range.end,
            batch_request_output(ctx->decode, request),
            !ctx->decode->direct_output);
    }
    if (diagnostics) (*ctx->decode_ns)[worker] += decode_timer.elapsed_ns();
}

struct PreadWorkerStats {
    uint64_t read_ns = 0;
    uint64_t decode_ns = 0;
};

struct BatchLayoutState {
    SequenceRequests requests;
    uint64_t arena_bytes = 0;
    size_t threads = 1;
};

void prepare_batch_layout(const Metadata* metadata,
                          uint64_t sequence_count,
                          StorageMode storage_mode,
                          const std::vector<SequenceId>* ids,
                          const ReadOptions* options,
                          Batch* batch,
                          BatchLayoutState* state,
                          char* const* outputs) {
    const DiagnosticTimer layout_timer(options->collect_diagnostics);
    batch->stats.diagnostics_collected = options->collect_diagnostics;
    const bool direct_output = outputs != nullptr;
    const uint64_t terminator_bytes = direct_output ? 0 : 1;
    state->threads = std::max<size_t>(1, options->threads);
    state->requests.resize(ids->size());
    if (!direct_output) {
        batch->offsets.resize(ids->size());
        batch->lengths.resize(ids->size());
    }
    batch->stats.full_memory = storage_mode == StorageMode::FullMemory;
    batch->stats.prefix_memory = storage_mode == StorageMode::PartialMemory;
    batch->stats.requested_sequences = ids->size();

    const size_t prepare_workers = ids->size() >= 65536
        ? std::min(state->threads, ids->size())
        : size_t{1};
    std::vector<uint64_t> chunk_totals(prepare_workers, 0);
    std::vector<std::exception_ptr> prepare_errors(prepare_workers);
    run_indexed_workers(prepare_workers, [&](size_t worker) noexcept {
        try {
            const size_t begin = ids->size() * worker / prepare_workers;
            const size_t end =
                ids->size() * (worker + 1) / prepare_workers;
            uint64_t local_total = 0;
            for (size_t i = begin; i < end; ++i) {
                const SequenceId id = (*ids)[i];
                if (id >= sequence_count) {
                    throw std::out_of_range("sequence id out of range");
                }
                const uint64_t start = metadata->start_position(id);
                const uint64_t length =
                    metadata->start_position(id + 1) - start;
                if (length > std::numeric_limits<uint64_t>::max() - terminator_bytes ||
                    local_total > std::numeric_limits<uint64_t>::max() -
                        length - terminator_bytes) {
                    throw std::length_error("batch output arena overflow");
                }
                if (direct_output) {
                    if (length != 0 && outputs[i] == nullptr) {
                        throw std::invalid_argument("batch output is null");
                    }
                } else {
                    batch->lengths[i] = length;
                }
                state->requests[i] = SequenceRequest{id, i, start, length};
                local_total += length + terminator_bytes;
            }
            chunk_totals[worker] = local_total;
        } catch (...) {
            prepare_errors[worker] = std::current_exception();
        }
    });
    rethrow_worker_errors(prepare_errors);

    for (uint64_t chunk_total : chunk_totals) {
        if (state->arena_bytes >
            std::numeric_limits<uint64_t>::max() - chunk_total) {
            throw std::length_error("batch output arena overflow");
        }
        state->arena_bytes += chunk_total;
    }
    if (!direct_output && state->arena_bytes > static_cast<uint64_t>(
            std::numeric_limits<size_t>::max())) {
        throw std::length_error(
            "batch output arena exceeds address space");
    }

    if (storage_mode != StorageMode::FullMemory) {
        const DiagnosticTimer sort_timer(options->collect_diagnostics);
        if (!options->input_sorted) {
            sort_requests_by_sequence_id(
                state->requests, state->threads, sequence_count);
        }
        batch->stats.sort_ns = sort_timer.elapsed_ns();
    }

    batch->stats.requested_residues = state->arena_bytes -
        static_cast<uint64_t>(ids->size()) * terminator_bytes;
    if (direct_output) {
        run_indexed_workers(prepare_workers, [&](size_t worker) {
            const size_t begin = ids->size() * worker / prepare_workers;
            const size_t end = ids->size() * (worker + 1) / prepare_workers;
            for (size_t i = begin; i < end; ++i) {
                SequenceRequest& request = state->requests[i];
                request.output_position = reinterpret_cast<size_t>(
                    outputs[request.output_position]);
            }
        });
        batch->stats.layout_ns = layout_timer.elapsed_ns() - batch->stats.sort_ns;
        return;
    }

    std::vector<uint64_t> physical_totals(prepare_workers, 0);
    run_indexed_workers(prepare_workers, [&](size_t worker) {
        const size_t begin =
            state->requests.size() * worker / prepare_workers;
        const size_t end =
            state->requests.size() * (worker + 1) / prepare_workers;
        uint64_t total = 0;
        for (size_t i = begin; i < end; ++i) {
            total += state->requests[i].length + 1;
        }
        physical_totals[worker] = total;
    });

    std::vector<uint64_t> physical_bases(prepare_workers, 0);
    uint64_t cursor = 0;
    for (size_t worker = 0; worker < prepare_workers; ++worker) {
        physical_bases[worker] = cursor;
        cursor += physical_totals[worker];
    }
    if (cursor != state->arena_bytes) {
        throw std::runtime_error(
            "physical output layout size mismatch");
    }
    batch->storage.resize_uninitialized(
        static_cast<size_t>(state->arena_bytes));
    run_indexed_workers(prepare_workers, [&](size_t worker) {
        const size_t begin =
            state->requests.size() * worker / prepare_workers;
        const size_t end =
            state->requests.size() * (worker + 1) / prepare_workers;
        uint64_t output_offset = physical_bases[worker];
        for (size_t i = begin; i < end; ++i) {
            SequenceRequest& request = state->requests[i];
            const size_t original_index = request.output_position;
            batch->offsets[original_index] = output_offset;
            request.output_position = static_cast<size_t>(output_offset);
            if (request.length == 0) {
                batch->storage[static_cast<size_t>(output_offset)] = '\0';
            }
            output_offset += request.length + 1;
        }
    });

    batch->stats.layout_ns =
        layout_timer.elapsed_ns() - batch->stats.sort_ns;
    batch->stats.requested_residues =
        state->arena_bytes - static_cast<uint64_t>(ids->size());
}

struct BatchCacheWork {
    SequenceRequests misses;
    std::vector<CacheHitGroup> hits;
    std::vector<CacheMissGroup> miss_groups;
    const SequenceRequests* read_requests = nullptr;
};

void prepare_batch_cache(StorageMode storage_mode,
                         uint64_t prefix_packed_bytes,
                         SequenceRequests* requests,
                         BatchStats* stats,
                         BatchCacheWork* work) {
    if (storage_mode != StorageMode::PartialMemory) {
        work->read_requests = requests;
        return;
    }

    work->misses.reserve(requests->size());
    work->hits.reserve(requests->size());
    work->miss_groups.reserve(requests->size());

    size_t begin = 0;
    while (begin < requests->size()) {
        size_t end = begin + 1;
        while (end < requests->size() &&
               (*requests)[end].sequence_id ==
                   (*requests)[begin].sequence_id) {
            ++end;
        }
        const SequenceRequest& first = (*requests)[begin];
        if (first.length != 0) {
            const PackedByteExtent extent =
                packed_byte_extent(first);
            const uint64_t references = end - begin;
            if (extent.end <= prefix_packed_bytes) {
                stats->cache_hits += references;
                if (stats->diagnostics_collected) {
                    stats->cache_hit_residues += first.length * references;
                }
                work->hits.push_back(CacheHitGroup{begin, end});
            } else {
                stats->cache_misses += references;
                if (stats->diagnostics_collected) {
                    stats->cache_miss_residues += first.length * references;
                }
                work->misses.push_back(first);
                work->miss_groups.push_back(CacheMissGroup{
                    begin, end, work->misses.size() - 1});
            }
        }
        begin = end;
    }
    work->read_requests = &work->misses;
}

void publish_read_plan(BatchStats* stats,
                       const ReadPlan* plan,
                       StorageMode storage_mode) {
    if (storage_mode == StorageMode::NoMemory) {
        stats->requested_residues = plan->requested_residues;
    }
    stats->ranges = plan->ranges.size();
    stats->read_bytes = plan->read_bytes;
    stats->max_range_bytes = plan->max_range_bytes;
    if (stats->diagnostics_collected) {
        stats->unique_packed_bytes = plan->unique_packed_bytes;
        stats->merged_gaps = plan->merged_gaps;
        stats->free_merges = plan->free_merges;
        stats->overread_bytes = plan->read_bytes - plan->unique_packed_bytes;
    }
}

bool execute_uring_batch(int packed_descriptor,
                         const ReadOptions* options,
                         size_t threads,
                         const ReadPlan* plan,
                         BatchDecodeContext* decode,
                         CacheHitDecodeContext* cache_hits,
                         const std::vector<CacheMissGroup>* miss_groups,
                         const SequenceRequests* misses,
                         BatchStats* stats) {
    if (options->io_backend == IoBackend::Pread) return false;

    IoUringStats uring_stats;
    std::string unavailable_reason;
    const DiagnosticTimer wall_timer(options->collect_diagnostics);
    const size_t uring_workers = std::min(threads, plan->ranges.size());
    prepare_cache_hit_decode(cache_hits, uring_workers);
    size_t queue_depth = std::max<size_t>(1, options->io_queue_depth);
    if (options->io_buffer_bytes != 0 && plan->max_range_bytes != 0) {
        const uint64_t depth_from_buffer = std::max<uint64_t>(
            1, options->io_buffer_bytes /
                   plan->max_range_bytes / uring_workers);
        queue_depth = std::min<uint64_t>(queue_depth, depth_from_buffer);
    }

    std::vector<uint64_t> decode_ns(options->collect_diagnostics ? uring_workers : 0, 0);
    UringDecodeContext uring_decode_ctx;
    uring_decode_ctx.decode = decode;
    uring_decode_ctx.plan = plan;
    uring_decode_ctx.decode_ns = &decode_ns;

    const bool used_uring = read_ranges_io_uring(
        packed_descriptor, plan->ranges, uring_workers, queue_depth,
        cache_hits->groups->empty() ? nullptr : decode_cache_hit_work, cache_hits,
        decode_uring_range, &uring_decode_ctx,
        uring_stats, unavailable_reason, options->collect_diagnostics);
    if (!used_uring) {
        if (options->io_backend == IoBackend::IoUring) {
            throw std::runtime_error(
                "io_uring unavailable: " + unavailable_reason);
        }
        return false;
    }

    const uint64_t wall_ns = wall_timer.elapsed_ns();
    finish_cache_hit_decode(cache_hits);
    publish_cache_hit_decode(stats, cache_hits->stats, false);
    stats->io_uring = true;
    stats->io_workers = uring_workers;
    stats->decode_workers = uring_workers;
    stats->io_queue_depth = uring_stats.max_outstanding;
    stats->io_submissions = uring_stats.submissions;
    stats->io_completions = uring_stats.completions;
    stats->io_submit_calls = uring_stats.submit_calls;
    stats->io_submit_ns = uring_stats.submit_ns;
    stats->io_wait_calls = uring_stats.wait_calls;
    stats->io_empty_waits = uring_stats.empty_waits;
    stats->workers = std::max<uint64_t>(stats->workers, uring_workers);
    stats->worker_wall_ns += wall_ns;
    stats->worker_max_busy_ns =
        std::max(stats->worker_max_busy_ns, wall_ns);
    stats->read_ns += uring_stats.wait_ns;
    for (uint64_t value : decode_ns) stats->decode_ns += value;
    scatter_cache_misses(
        decode, *miss_groups, *misses, threads);
    return true;
}

void execute_pread_batch(int packed_descriptor,
                         size_t threads,
                         const ReadPlan* plan,
                         BatchDecodeContext* decode,
                         CacheHitDecodeContext* cache_hits,
                         const std::vector<CacheMissGroup>* miss_groups,
                         const SequenceRequests* misses,
                         BatchStats* stats) {
    decode_cache_hits(cache_hits);
    publish_cache_hit_decode(stats, cache_hits->stats, true);

    const bool parallel_single_range = plan->ranges.size() == 1 &&
        threads > 1 && decode->read_requests->size() >= 65536;
    const size_t worker_count = std::min(threads, plan->ranges.size());
    stats->workers = std::max<uint64_t>(
        stats->workers,
        parallel_single_range ? threads : worker_count);

    const bool diagnostics = stats->diagnostics_collected;
    std::vector<PreadWorkerStats> worker_stats(diagnostics ? worker_count : 0);
    std::vector<std::exception_ptr> errors(worker_count);
    std::atomic<size_t> next_range{0};
    const DiagnosticTimer wall_timer(diagnostics);
    run_indexed_workers(worker_count, [&](size_t worker) noexcept {
        try {
            std::vector<uint8_t, NoInitAllocator<uint8_t>> buffer;
            while (true) {
                const size_t range_index = next_range.fetch_add(
                    1, std::memory_order_relaxed);
                if (range_index >= plan->ranges.size()) break;
                const ByteRange& range = plan->ranges[range_index];
                const uint64_t range_bytes = range.end - range.begin;
                if (range_bytes > static_cast<uint64_t>(
                        std::numeric_limits<size_t>::max())) {
                    throw std::length_error(
                        "packed byte range exceeds address space");
                }
                const size_t needed = static_cast<size_t>(range_bytes);
                if (needed > buffer.size()) buffer.resize(needed);

                const DiagnosticTimer read_timer(diagnostics);
                if (parallel_single_range) {
                    pread_exact_parallel(
                        packed_descriptor, buffer.data(), range_bytes,
                        range.begin, threads);
                } else {
                    pread_exact(packed_descriptor, buffer.data(),
                                range_bytes, range.begin);
                }
                if (diagnostics) worker_stats[worker].read_ns += read_timer.elapsed_ns();

                const DiagnosticTimer decode_timer(diagnostics);
                if (parallel_single_range) {
                    constexpr size_t kRequestGrain = 4096;
                    std::vector<std::exception_ptr> decode_errors(
                        threads);
                    std::atomic<size_t> next_request{range.request_begin};
                    run_indexed_workers(
                        threads, [&](size_t decode_worker) noexcept {
                            try {
                                while (true) {
                                    const size_t begin =
                                        next_request.fetch_add(
                                            kRequestGrain,
                                            std::memory_order_relaxed);
                                    if (begin >= range.request_end) break;
                                    const size_t end = std::min(
                                        range.request_end,
                                        begin + kRequestGrain);
                                    for (size_t i = begin; i < end; ++i) {
                                        const SequenceRequest& request =
                                            (*decode->read_requests)[i];
                                        decode_request_from_extent(
                                            request, buffer.data(),
                                            range.begin, range.end,
                                            batch_request_output(
                                                decode, request),
                                            !decode->direct_output);
                                    }
                                }
                            } catch (...) {
                                decode_errors[decode_worker] =
                                    std::current_exception();
                            }
                        });
                    rethrow_worker_errors(decode_errors);
                } else {
                    for (size_t i = range.request_begin;
                         i < range.request_end; ++i) {
                        const SequenceRequest& request =
                            (*decode->read_requests)[i];
                        decode_request_from_extent(
                            request, buffer.data(), range.begin, range.end,
                            batch_request_output(decode, request),
                            !decode->direct_output);
                    }
                }
                if (diagnostics) {
                    worker_stats[worker].decode_ns += decode_timer.elapsed_ns();
                }
            }
        } catch (...) {
            errors[worker] = std::current_exception();
        }
    });
    stats->worker_wall_ns += wall_timer.elapsed_ns();
    rethrow_worker_errors(errors);
    for (const PreadWorkerStats& worker : worker_stats) {
        stats->read_ns += worker.read_ns;
        stats->decode_ns += worker.decode_ns;
        stats->worker_max_busy_ns = std::max(
            stats->worker_max_busy_ns,
            worker.read_ns + worker.decode_ns);
    }
    scatter_cache_misses(decode, *miss_groups, *misses, threads);
}

void decode_full_memory(const StoreReadContext& store,
                        const SequenceRequests& requests,
                        size_t thread_count,
                        BatchDecodeContext* decode) {
    if (requests.empty()) return;
    Batch& batch = *decode->batch;
    const size_t worker_count = requests.size() < 4096
        ? size_t{1}
        : std::min(thread_count, requests.size());
    batch.stats.workers = worker_count;

    const bool diagnostics = batch.stats.diagnostics_collected;
    std::vector<uint64_t> decode_ns(diagnostics ? worker_count : 0, 0);
    std::vector<std::exception_ptr> errors(worker_count);

    const DiagnosticTimer wall_timer(diagnostics);
    run_indexed_workers(worker_count, [&](size_t worker) noexcept {
        const DiagnosticTimer decode_timer(diagnostics);
        try {
            const size_t begin =
                requests.size() * worker / worker_count;
            const size_t end =
                requests.size() * (worker + 1) / worker_count;
            for (size_t i = begin; i < end; ++i) {
                const SequenceRequest& request = requests[i];
                decode_request_from_extent(
                    request, store.full_packed, 0,
                    store.full_packed_bytes,
                    batch_request_output(decode, request),
                    !decode->direct_output);
            }
        } catch (...) {
            errors[worker] = std::current_exception();
        }
        if (diagnostics) decode_ns[worker] = decode_timer.elapsed_ns();
    });
    batch.stats.worker_wall_ns = wall_timer.elapsed_ns();
    rethrow_worker_errors(errors);
    for (uint64_t value : decode_ns) {
        batch.stats.decode_ns += value;
        batch.stats.worker_max_busy_ns = std::max(
            batch.stats.worker_max_busy_ns, value);
    }
}

}  // namespace

void fill_batch_from_store(const StoreReadContext& store,
                           const std::vector<SequenceId>& ids,
                           const ReadOptions& options,
                           Batch& batch,
                           char* const* outputs) {
    BatchLayoutState layout;
    prepare_batch_layout(
        store.metadata, store.metadata->sequence_count(),
        store.storage_mode, &ids, &options, &batch, &layout, outputs);
    BatchDecodeContext decode_ctx;
    decode_ctx.prefix_packed = store.prefix_packed;
    decode_ctx.prefix_packed_bytes = store.prefix_packed_bytes;
    decode_ctx.requests = &layout.requests;
    decode_ctx.batch = &batch;
    decode_ctx.direct_output = outputs != nullptr;
    if (store.storage_mode == StorageMode::FullMemory) {
        decode_full_memory(store, layout.requests, layout.threads, &decode_ctx);
        return;
    }

    BatchCacheWork cache;
    prepare_batch_cache(
        store.storage_mode,
        store.prefix_packed_bytes, &layout.requests, &batch.stats, &cache);

    decode_ctx.read_requests = cache.read_requests;

    CacheHitDecodeContext cache_hit_ctx;
    cache_hit_ctx.decode = &decode_ctx;
    cache_hit_ctx.groups = &cache.hits;
    cache_hit_ctx.maximum_workers = layout.threads;

    const DiagnosticTimer plan_timer(options.collect_diagnostics);
    const ReadPlan plan = plan_byte_ranges(*cache.read_requests, options);
    batch.stats.range_plan_ns = plan_timer.elapsed_ns();
    publish_read_plan(&batch.stats, &plan, store.storage_mode);

    if (plan.ranges.empty()) {
        decode_cache_hits(&cache_hit_ctx);
        publish_cache_hit_decode(
            &batch.stats, cache_hit_ctx.stats, true);
        return;
    }

    // Direct reads use aligned positional I/O. An unaligned io_uring
    // request would fail or bypass the direct-read instrumentation.
    if (direct_io::enabled() && options.io_backend == IoBackend::IoUring) {
        throw std::invalid_argument("O_DIRECT requires the pread backend");
    }
    if (!direct_io::enabled() && execute_uring_batch(
            store.packed_descriptor, &options, layout.threads, &plan,
            &decode_ctx, &cache_hit_ctx, &cache.miss_groups,
            &cache.misses, &batch.stats)) {
        return;
    }
    execute_pread_batch(
        store.packed_descriptor, layout.threads, &plan, &decode_ctx,
        &cache_hit_ctx, &cache.miss_groups, &cache.misses, &batch.stats);
}

}  // namespace aastore
