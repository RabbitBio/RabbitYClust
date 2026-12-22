# Unified OpenMP and MPI on NR100M

The tested commit is `121391239ba8042cc9e2a40099c543d772992edf`. Its first parent is P18 (`caee894`) and its second is the OpenMP AAStore branch (`01810c8`). The P19 changes are excluded. All three execution paths use `prepare_representatives` for prior-root selection and the candidate metadata checks. OpenMP schedules AAStore reads when preload is disabled. MPI retains the P18 distributed sequence shards.

## What matched

For each threshold, [the checker](../../tools/unified/verify.py) compared both the automatic OpenMP run and the two-rank MPI run with an independent full-memory OpenMP run. It streamed the MPI shards in manifest order, checked the number and size of records per shard, and compared every byte of the TSV and representative FASTA. No sorting or relabeling was performed. The [comparison receipts](parity.csv) include the SHA-256 of each byte stream. At 0.90 both digests also match the archived P18 OpenMP run.

| Similarity | Rounds per pass | Connected components after the last LSH pass | Output clusters | TSV bytes | FASTA bytes |
|---|---|---:|---:|---:|---:|
| 0.90 | 10 | 55,926,661 | 56,924,601 | 2,690,509,789 | 19,706,036,390 |
| 0.50 | 7 + 18 + 48 | 21,926,916 | 24,141,048 | 2,684,526,279 | 7,318,662,422 |

Bucket, same-root, metadata, diagonal, negative-cache, DP, merge and component counters agreed [round by round](rounds.csv). The basin summaries, banded DP and fast-star counts agreed for each pass. At 0.50 the cascade processed 100,000,000, 62,452,681 and 38,416,561 active sequences at 0.92, 0.68 and 0.50. Boundary verification checked 48,766,458 members and reassigned 3,429,536. Mega-hub refinement indexed 4,096 hubs and reassigned 6,002 sequences after 1,592,510 banded DP checks. This last check covers the case where a low preload budget previously allowed the MPI path to skip refinement.

## Setup

The input was a single NR AAStore containing 100,000,000 sequences and 35,989,776,510 residues. Six cases ran serially on a5000, a dual-socket Xeon Platinum 8373C host. Separate Release builds with and without MPI used GCC 14.2.1, Open MPI 4.1.1, CUDA off and AAStore io_uring off. CTest passed 10/10 in OpenMP and 24/24 in MPI. The standalone AAStore readiness test passed with buffered and direct I/O.

All cases used `easy-cluster` with `--cov 0.80 --cov-mode 0 --cluster-mode 0 --memory-limit 16 --no-progress`, the default rounds and the similarity indicated above. The 16 GiB value guides memory planning. Process RSS can exceed it. The input was prewarmed, all four files were resident before each run, and output was written to tmpfs. Timings are single-run diagnostics on one host. Cold-storage throughput and multi-node scaling remain unmeasured here.

* OpenMP used 72 physical cores (0–71) and interleaved memory across sockets. `--storage full` forced preload. With `--storage auto`, the 22,493,610,319-byte packed file exceeded the preload budget and both runs selected disk mode. The two final read buffers shared an 8 GiB budget. Disk mode used `YCLUST_AA_IO_BASE=63`.
* MPI used two 36-thread ranks pinned to CPUs 0–35 and 36–71 with memory local to each socket. Each rank was a separate shared-memory domain. The run used packed sequence transport, distributed local CC, parallel buckets, overlap, pruning, a one-batch window, 1024 MiB of cache per rank and sharded output.

The MPI-specific flags were

```sh
--mpi-shm-size 1 --mpi-group-size 2 --mpi-sequence-packed --mpi-local-cc \
--mpi-parallel-buckets --mpi-bucket-overlap --mpi-bucket-profile \
--mpi-cache-mib 1024 --mpi-basin-parallel-scan --sharded-output \
--mpi-bucket-window-batches 1 --mpi-bucket-rotate --mpi-bucket-sync-profile \
--mpi-bucket-prune
```

## Timing and memory

| Similarity | OpenMP full (s) | OpenMP auto (s) | MPI (s) | Full RSS (GiB) | Auto RSS (GiB) | RSS reduction |
|---|---:|---:|---:|---:|---:|---:|
| 0.90 | 292.221 | 313.738 | 263.948 | 36.91 | 29.85 | 19.1% |
| 0.50 | 1,649.502 | 1,784.824 | 2,397.385 | 36.37 | 28.92 | 20.5% |

[Run measurements](results.csv) use the program's total wall time. The boundary and mega-hub columns are included in final clustering. OpenMP RSS is the process high-water mark from GNU time. The MPI launcher's measurement cannot give simultaneous aggregate RSS across ranks.

At 0.50, MPI took 2,397.385 s and full-memory OpenMP took 1,649.502 s. The boundary step took 576.517 s versus 166.117 s and accounted for 410.400 s of the 747.883 s gap. LSH grouping took 996.256 s versus 637.369 s. These observations include the different output layouts and communication costs.

[Disk-mode final clustering](final.csv) skipped decoding 40.48% of non-singleton members at 0.90. At 0.50 the corresponding fractions were 45.60%, 31.19% and 26.88% across the three passes. Members in later passes can also occur in earlier passes. The direct I/O counters are inactive for these buffered runs, so zero in the byte and I/O timing fields carries no bandwidth information.

## Rechecking original outputs

Run these checks on the original directories containing `run.log`, `out.tsv` and `reps.fa`. For MPI the last two paths are shard directories containing their manifests.

```sh
for s in 90 50
do
    for mode in mpi disk
    do
        python3 tools/unified/verify.py "full${s}" "${mode}${s}" --similarity "0.${s}"
    done
done
```
