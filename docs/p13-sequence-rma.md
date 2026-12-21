# P13 sharded sequence access

`--mpi-sequence-rma` keeps the compressed sequence database distributed.
The node that owns a sequence publishes it for passive MPI reads. The
coordinator uses the same read path as every worker, even when a full
copy would fit in its cache. The feature is opt-in. The default MPI
storage policy and OpenMP command are unchanged.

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
| `skipped` | Deduplicated requests rejected at admission, excluding rows beyond the planning limit |
| `miss_length`, `miss_decode` | Individual length and decode accesses outside retained windows |
| `miss_bytes`, `miss_metadata_bytes` | Additional compressed bytes and metadata for individual reads |
| `fetch_s`, `overlap_s`, `exposed_s` | Rank-local bucket preparation, its intersection with computation, and the remaining preparation time |

Sum `packed_bytes`, `metadata_bytes`, `miss_bytes` and `miss_metadata_bytes`
to obtain logical sequence bytes. Individual reads use
`4*miss_length + 12*miss_decode` metadata bytes.
CC routes, sketch exchange, protocol overhead
and NIC counters have separate accounting. Use device counters and MPI
transport diagnostics on two physical hosts to establish hardware RDMA.

## Verification

See [the p3 NR 100M comparison](p13-p3/validation.md) for measured
memory, data volume, verification overlap and output parity.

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
