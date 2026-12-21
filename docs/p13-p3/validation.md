# P13 sharded sequences on p3

The first 100M run used revision `a0d6552`. The test host has two 36-core
Xeon Platinum 8373C sockets. No InfiniBand device was visible to the job.
The MPI job used the Open MPI 4.1.1 software stack on a single host. These
measurements exercise one-sided access between processes. They cannot
establish hardware RDMA throughput or multi-host scaling.

## Setup

The two Release builds used GCC 14, OpenMP, CPU instructions native to p3,
and TBB 2021.8.0. MPI was enabled only in the distributed build. AAStore
io_uring and CUDA were disabled. The benchmark staged the NR 100M AAStore
containing 35,989,776,510 residues on tmpfs with interleaved NUMA placement.
Output also went to tmpfs. Staging and verification were outside program
timing. Each configuration ran once, sequentially.

The MPI runs used two ranks with 36 cores per rank, local allocation on
CPUs 0–35 and 36–71, and one logical node per rank. OpenMP ran on CPUs
0–35 with local allocation. Both commands used `YCLUST_LSH_TIMING=1`,
`OMP_PROC_BIND=close`, explicit core places, `OMP_DYNAMIC=FALSE`,
`OMP_MAX_ACTIVE_LEVELS=1` and `GOMP_SPINCOUNT=1000`.

All configurations used `easy-cluster` with TSV and representative FASTA
output and `-t 36 -s 0.90 --cov 0.80 --cov-mode 0 --cluster-mode 0
--memory-limit 128 --no-progress`. The MPI commands included
`--mpi-shm-size 1 --mpi-parallel-buckets --mpi-local-cc`. P13 added
`--mpi-sequence-rma --mpi-cache-mib 1024 --mpi-bucket-overlap
--mpi-bucket-profile`. The [historical P12 comparison](../p12-p3/minhash.md)
used `--mpi-replicate-input` and an earlier build. Treat that comparison as
diagnostic. Build differences, window scheduling, MPI thread support and
the additional old-root queries can all affect the timing.

## Validation against standalone OpenMP

All ten rounds matched on bucket, pruning, validation, alignment, merge
and component counts. The final component count was 55,926,661 and the
cluster count was 56,924,601. The check compared the complete files byte
by byte and matched the earlier P12 SHA-256 values.

| Output | Bytes | SHA-256 |
|---|---:|---|
| TSV | 2,690,509,789 | `48981f0c4847998cd2e165a996495a9e054850e7ecf10f39556e98f6938e543c` |
| Representative FASTA | 19,706,036,390 | `0046709a665923835f3ce404c47cb5357e077abfd82c81a54bf9b2fe9347edad` |

| Scope | OpenMP 1 × 36 | MPI 2 × 36 | Ratio |
|---|---:|---:|---:|
| LSH grouping | 160.133 s | 229.448 s | 0.70× |
| Final clustering | 319.147 s | 186.619 s | 1.71× |
| Combined | 479.280 s | 416.067 s | 1.15× |
| End to end | 518.154 s | 443.888 s | 1.17× |

The last row includes ingestion and output. This comparison changes
the execution path and doubles the number of physical cores within
one host. See [stage timings](scaling.csv) and [CC counters](rounds.csv).

After this run the prefetch entry points were consolidated, rank-local
error handling was hardened and cache profiling was extended. On the
updated code, an independent OpenMP build matched the per-round counters
and both output digests on a 700-sequence fixture. The MPI cases included
two ranks at 0.90, three ranks with 64-bit IDs, four partitions and two
passes at 0.50, and four ranks in two shared-memory groups at 0.90.
The full 100M comparison above applies to the first revision.

## Memory and data movement

| Metric | P12 replicated | P13 sharded |
|---|---:|---:|
| Largest local packed sequence set | 22.537 GB | 11.270 GB |
| Maximum RSS across individual MPI ranks | 32.92 GiB | 20.14 GiB |
| Ten rounds through primary sort | 25.536 s | 24.129 s |
| Ready validation spans through CC | 71.384 s | 204.576 s |
| Entire LSH grouping | 97.601 s | 229.448 s |
| Final clustering | 152.258 s | 186.619 s |
| End to end | 285.190 s | 443.888 s |

P13 used another 200,000,000 bytes per rank for the exact length table.
Peak retained remote data including the index reached 572,805,973 bytes
on one rank, 546.27 MiB of the 1,024 MiB budget. The per-rank RSS high
water mark fell by 38.8%. The input on tmpfs is separate from the resident
packed shards.

The following counts sum over both ranks. A record fetched in multiple
windows contributes each time.

| Source | Records | Logical compressed bytes |
|---|---:|---:|
| Bucket windows | 164,765,260 | 40,135,136,645 |
| Other batches | 26,984,593 | 6,620,921,158 |
| Individual decodes | 2,048 | 463,006 |

Batch metadata added 1,641,937,196 bytes. The 6,144 individual length
reads and 2,048 decodes needed 49,152 more metadata bytes. Total logical
reads were 48,398,507,157 bytes. Across all batches the code issued
789,685 MPI Get calls, including sparse derived datatypes. No submitted
record was rejected by the cache budget.

Sketch redistribution accounted for 11,596,872,952 logical inter-rank
bytes in both MPI jobs. CC routes grew from 431,470,412 to 1,416,489,228
bytes with sharded input. P12 can access old-root lengths directly when
the whole database is locally available. With partitioned input it queries
those lengths from their owners. RMA bytes are measured separately from
the existing stage traffic counters.

## Overlap

| Rank | Windows | Verification during prefetch | Preparation | Overlap | Exposed | Fraction overlapped |
|---|---:|---:|---:|---:|---:|---:|
| 0 | 85 | 75 | 184.731 s | 64.154 s | 120.576 s | 34.7% |
| 1 | 85 | 75 | 192.420 s | 62.353 s | 130.067 s | 32.4% |

The intervals cover request generation, sorting, remote access and cache
construction. The measured overlap is a time intersection. A separate
control would be needed to quantify the speedup due solely to overlap.
Rank 1 spent 67.982 s verifying buckets. Even if all of that work had
overlapped, it could have covered only 35.3% of its preparation time.
Reducing the cost of fetching sparse records is therefore the first
priority. Final clustering spent up to 33.558 s per rank preparing
sequence windows and 140.917 s computing, with sequential preparation
between groups of whole components.
