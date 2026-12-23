# P13 sharded sequence access

`--mpi-sequence-rma` keeps the compressed sequence database distributed.
The node that owns a sequence publishes it for passive MPI reads. The
coordinator uses the same read path as every worker, even when a full
copy would fit in its cache. The feature is opt-in. The default MPI
storage policy and OpenMP command are unchanged.

The alternative `--mpi-sequence-packed` uses the same sharded storage,
cache admission and deterministic verification order. Owners send contiguous
replies to batches of IDs over a dedicated MPI communicator. Select exactly
one transport when using these options.

## Running

Use a CPU MPI build, at least two ranks, verified edges, canonical
connected components and a single LSH round per snapshot. All ranks must
see the input during ingestion. Plain AAStore works without conversion to
a distributed archive. Set the same options on every rank.

```bash
mpirun -np 2 ./build_mpi/yclust easy-cluster -i nr100.aastore \
  -o mpi/out.tsv --rep-fasta mpi/reps.fa --tmp-dir mpi/tmp \
  -s 0.90 --cov 0.80 --cov-mode 0 --cluster-mode 0 --no-progress \
  -t 36 --memory-limit 128 --mpi-local-cc --mpi-parallel-buckets \
  --mpi-sequence-rma --mpi-cache-mib 1024 --mpi-bucket-overlap \
  --mpi-bucket-profile
```

For a single-host diagnostic, add `--mpi-shm-size 1` to exercise remote
access between two local ranks. Normally local and shared-memory reads
take precedence. If the entire database is accessible through shared
memory, the program bypasses RMA. Multiple ranks in one shared-memory
group can share their local slices while accessing other groups via RMA.
The shared-memory publication step may temporarily hold both heap and
shared copies of each local slice.

RMA enables on-demand bucket prefetch. It excludes
`--mpi-replicate-input`, `--mpi-push-sequences` and batched LSH rounds.
Remote access requires `MPI_THREAD_MULTIPLE` because an OpenMP worker can
read an uncached sequence while another thread prefetches the next batch.
`--mpi-cache-profile` collects detailed stage counts and disables overlap.
Use `--mpi-bucket-profile` to measure overlap.

For packed replies, replace `--mpi-sequence-rma` in the example above
with `--mpi-sequence-packed`. Keep all other flags unchanged. Both modes
require `MPI_THREAD_MULTIPLE` and keep passive windows for exceptional misses.

## Data flow

1. Each rank loads its own ordinal interval. Three read-only windows expose
   the existing 5-bit sequence bytes, existing 64-bit start offsets, and a
   new 32-bit exact length per **local** sequence. The owner keeps this
   storage alive through all passes. Ranks exchange sizes once at setup.
2. [P12](p12-local-cc.md) distributes sketches and prunes candidate buckets
   as before. The bucket owner plans reads for the surviving spans before
   ungapped screening and DP. Some prefetched sequences can therefore be
   eliminated before a full alignment.
3. The caller skips local and shared records, sorts the remaining IDs by
   owner and local ordinal, and removes duplicates within the window. It
   uses exact bucket lengths where possible. If a block includes an unknown
   or overflowing length, it fetches that block's exact lengths. Accepted
   rows require offsets followed by compressed payloads.
4. The reader coalesces adjacent ranges. A single MPI Get describes up to
   512 disjoint ranges from one owner. Local completion makes the target
   data available in the reader's buffer. An MPI implementation may issue
   many transport operations for one such Get.
5. With overlap enabled and enough threads, a worker validates the current
   window while the calling thread prepares the next one. The buffers
   switch only after the worker finishes. Each rank advances independently
   between synchronization points. The existing bucket redistribution, CC
   exchanges and round boundaries still apply. In particular, P12 queries
   remote old-root lengths when they cannot all be read locally.
6. Final clustering prepares consecutive groups of complete connected
   components on each rank. Member order, inherited edge offsets and the
   mapping back to global ordinals remain fixed. Each group finishes before
   the next fetch. Oversized components stay intact. A cache miss reads
   the exact sequence on demand. Oversized reads decode in blocks of
   65,536 residues.

## Packed replies

The packed path replaces the bulk reads in steps 3 and 4. For rows with
unknown lengths the requester first asks for a vector of exact lengths.
After the usual admission checks, it posts receives into the final 5-bit
cache and sends a sorted list of owner-local IDs. Each 64-bit word includes
a length check in the high 16 bits. The first word identifies the operation.
Offsets stay on the owner. Verification sees the same IDs and byte boundaries
in both modes.

* One rank can have eight requests in flight across all peers. Each list
  has at most 32,768 records and each regular data reply at most 2 MiB.
  An admitted sequence larger than this cap is sent alone directly from
  immutable storage. The cache budget still applies to it.
* The owner serves requests on a separate thread. It checks the lengths,
  computes reply offsets, and copies compressed records into alternating
  send buffers. Packets of at least 2,048 records can use OpenMP helpers.
  The owner team, including the service thread, has one thread per 16
  configured threads, rounded down and clamped to the range 1–4.
* The request and reply tags are separate. One sender per direction and
  MPI ordering within a peer pair preserve the association between posted
  receives and replies. Buffers are reused only after completion. A rank
  finishing its own windows keeps serving other ranks through the final
  shutdown barrier. There is no collective per transfer window. The CC
  synchronization points remain unchanged.
* During overlapped verification, the compute team leaves room for the
  requester and the owner team when possible. Small teams retain at least
  one compute thread. Final clustering continues to prepare one group of
  complete basins at a time. Threading and message arrival order do not
  change negative-cache updates, root priorities or representative choices.

The retained cache limit excludes the fixed number of in-flight ID arrays,
owner scratch, MPI buffers, the immutable sequence shard and its indices.
Service memory does not grow with the number of peers. By default, clients
submit requests in sorted shard order and reuse the eight slots in order.

### LSH window size and request scheduling

With `--mpi-sequence-packed`, the following controls are independent.

* `--mpi-bucket-window-batches 1` prepares one whole compute batch per
  window. The default on a flat grid allows up to eight, subject to
  the cache budget. Shorter windows can start computation earlier when
  `--mpi-bucket-overlap` is enabled. They also reduce the scope of
  deduplication. Measure the resulting `bucket_bytes` and `exposed_s`.
* `--mpi-bucket-rotate` schedules payloads over the entire admitted LSH
  window, across the 65,536-row directory blocks. With equally sized,
  contiguous shared-memory groups, each requester starts at its lane in
  the next group, skipping absent owners. It cycles through owners one
  packet at a time. The per-owner limit is the larger of two packets and
  the ceiling of eight divided by the number of owners with unsent data.
  The total remains eight. MPI_Waitsome allows a slot to be reused as
  soon as both its request and reply have completed.
* `--mpi-bucket-prune` moves the validator's existing representative
  selection, length and position checks ahead of the packed pull. It
  requests remote representatives of viable spans, preserving the original
  window boundaries, validation order and component snapshot. Verification
  reuses the prepared representatives. This option defaults to off.

Rotation adds one pointer per admitted directory block and one cursor per
participating owner on the requester. It preserves admission order, sorted
lookup, packet boundaries and receive offsets. Length requests, individual
misses and final clustering retain their existing scheduling. The current
window must still finish before its sequences are used. With all input
available in shared memory the program bypasses remote transfers.

Use `--mpi-bucket-profile --mpi-bucket-sync-profile` to record rank-local
timing and traffic for each LSH wave. The report is gathered after clustering.
For the packed path, include `plan_s` alongside `compute_s` and uncovered
fetch time when comparing windows. Planning precedes both the new pull and
the previous window's verification. The entry reductions measure time
inside MPI, including transport and waiting. See the
[NC-E timing definitions](p163-nce-100m/method.md).

P18 adds two `[MPI Pull/Filter]` summaries to this opt-in report. Compare
`rank0` with the LSH summary and use `rank_mean` for the average cost per
rank. Each wave contributes `filter_s - dp_s - second_commit_s`. The outer
LSH timer also covers command dispatch and wave setup and teardown.

| Per-wave field | Time in seconds |
|---|---|
| `pull_local_s` | Remaining wall time outside measured MPI, including filtering, packing requests, thread scheduling, and local memory operations |
| `pull_comm_s` | Exposed MPI time after subtracting estimated arrival skew, including request service and waits that the estimator cannot separate |
| `pull_wait_s` | Estimated waiting from different arrival times at small full-grid collectives |
| `fetch_mpi_s`, `fetch_hidden_mpi_s` | Requester calls for batched transfers and the subset concurrent with worker computation |
| `select_mpi_s`, `cache_mpi_s` | Inclusive MPI time in deduplication and negative-cache publication |
| `first_wait_s`, `select_wait_s`, `cache_wait_s` | Subsets of `pull_wait_s`. The first collective may itself be part of selection. |

The first three fields sum to `pull_s`. Each rank measures MPI call
durations locally. After the workers finish a window, subtract only the
intersection of requester calls with worker execution. Owner threads run
concurrently and do not add to these times. The small-message estimator
starts after local verification and skips the aligned commit. It matches
existing full-grid count exchanges and short reductions by wave and call
order. Each rank's excess over the shortest duration of that call is an
estimate of waiting. Transport jitter can contribute to this difference.
No additional synchronization is needed inside a wave.

Check `sync_matched` against `sync_calls`. Up to 128 calls per wave are
retained. If counts disagree across ranks the whole wave is unmatched.
Unmatched calls, payload exchanges and waits for packed replies stay in
`pull_comm_s`. See the [8-node NR100M results](p18-pull-filter-100m-s50/README.md).

Pruning uses up to two extra windows of scratch. Each needs one bucket
item, one old root and one selection byte per input row, plus two
32-bit counts per span. These vectors are outside the sequence cache
budget. Profiling also retains one fixed-size trace per wave on each rank.

## Memory and accounting

For a shard with `n` sequences and `b` compressed bytes, the main sequence
arrays occupy approximately `b + 14n` bytes including the existing compact
lengths and offsets. Allow additional space for overflow entries, names,
alignment padding and ingestion. The aggregate RAM must still hold one
packed database across the ranks.

For example, the NR 100M input averages 225.37 compressed bytes per row.
At that same average, 39 billion records would need about 9.34 TB for
these arrays, or 136 GiB per node with 64 evenly sized shards. This
projection excludes all clustering workspace. A different length
distribution or uneven cuts can change the peak considerably.

`--mpi-cache-mib` bounds the retained remote compressed bytes and their
index arrays across **both** active and standby windows on one rank.
The request list is limited to 4,194,304 rows and metadata reads use
blocks of up to 65,536 rows. Sorting scratch, MPI storage, sketches,
parent and edge shards, assignments, and decoded alignment buffers
require separate space. A single large component can still require
substantial decoded memory during refinement.

| Log field | Interpretation |
|---|---|
| `max_local_packed`, `max_length_index` | Largest owner payload and additional local length table, in bytes |
| `peak_cache_bytes` | Largest combined retained window allocation on one rank |
| `records`, `packed_bytes` | Summed batch fetches across ranks and stages, including repeated reads |
| `bucket_records`, `bucket_bytes` | Subset fetched during bucket validation |
| `metadata_bytes`, `batch_gets` | Batch offset and length bytes, and MPI Get calls for all batch data |
| `packed_requests`, `length_requests` | All packed request messages and the subset asking for lengths |
| `request_bytes` | Packed request lists including their operation words |
| `owner_pack_ns` | Owner preparation time summed over all ranks, lengths and payloads, in both LSH and final clustering |
| `skipped` | Deduplicated requests rejected at admission, excluding rows beyond the planning limit |
| `miss_length`, `miss_decode` | Individual length and decode accesses outside retained windows |
| `miss_bytes`, `miss_metadata_bytes` | Additional compressed bytes and metadata for individual reads |
| `fetch_s`, `overlap_s`, `exposed_s` | Rank-local bucket preparation, its intersection with computation, and the remaining preparation time |

Sum `packed_bytes`, `metadata_bytes`, `miss_bytes` and `miss_metadata_bytes`
to obtain logical response bytes. In packed mode add `request_bytes` for
the outgoing ID lists. Individual reads use
`4*miss_length + 12*miss_decode` metadata bytes.
CC routes, sketch exchange, protocol overhead
and NIC counters have separate accounting. Use device counters and MPI
transport diagnostics on two physical hosts to establish hardware RDMA.

## Verification

See [the p3 NR 100M comparison](p13-p3/validation.md) for measured
memory, data volume, verification overlap and output parity.
The [packed reply comparison](p13-packed-p3/validation.md) reports both
transports in the same executable, with complete output checks against
standalone OpenMP.

Run CTest in both builds. The MPI suite includes sparse requests, duplicate
IDs, empty owners, overflow lengths, concurrent misses, a budget smaller
than a single sequence, mixed shared/remote owners, cascade passes and
oversized basins. For a single-pass 100M comparison, use
`YCLUST_LSH_TIMING=1` on both commands and save `run.log`, `out.tsv` and
`reps.fa` for each run.

```bash
python3 tools/p12/verify.py omp mpi --csv rounds.csv
python3 tools/p12/compare_stages.py omp/run.log mpi/run.log --cores 36 72
```
