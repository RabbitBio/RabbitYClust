# P12 on p3 after separating MinHash key sorting

Code revision `92e6feb`. The p3 host has two 36-core Xeon Platinum 8373C
sockets. The baseline used the OpenMP executable on cores 0–35. The MPI
executable ran two ranks, one per socket on cores 0–35 and 36–71, with 36
threads each. Both ran sequentially on the same 100M NR AAStore with
35,989,776,510 amino acids. Input and outputs were in tmpfs. Staging and
output verification were outside program timing. The binaries had the
same SHA-256 digests as those used for the initial a5000 timing probe.
There was no comparable sustained background CPU load in the p3 samples.

Both commands set `YCLUST_LSH_TIMING=1` and used `-s 0.90 --cov 0.80
--cov-mode 0 --cluster-mode 0 --memory-limit 128 -t 36 --no-progress`.
MPI added `--mpi-replicate-input --mpi-shm-size 1 --mpi-parallel-buckets
--mpi-local-cc`. Each MPI rank held a local copy of the packed sequences.

| Scope | OpenMP 1 × 36 (s) | MPI 2 × 36 (s) | Speedup | Efficiency |
|---|---:|---:|---:|---:|
| Round start through primary MinHash sort | 31.477 | 25.536 | 1.23× | 61.6% |
| Primary key sort alone | 1.206 | 1.013 | 1.19× | 59.5% |
| After primary sort through CC | 128.104 | 72.049 | 1.78× | 88.9% |
| Ready validation spans through CC | 123.911 | 71.384 | 1.74× | 86.8% |
| Entire LSH grouping | 160.051 | 97.601 | 1.64× | 82.0% |
| Final clustering | 316.621 | 152.258 | 2.08× | 104.0% |
| After primary sort through CC plus final clustering | 444.725 | 224.307 | 1.98× | 99.1% |
| Entire LSH grouping plus final clustering | 476.672 | 249.859 | 1.91× | 95.4% |
| End to end | 519.884 | 285.190 | 1.82× | 91.1% |

These scopes overlap. See the [timing definitions](../p12-local-cc.md)
and [full comparison](scaling.csv). Within every round the four disjoint
intervals summed to its elapsed time. LSH grouping includes another
0.470 s and 0.016 s respectively outside the round intervals.

The two paths prune at different points, so the ready-span comparison
best isolates validation and CC. On MPI the 24.523 s of preparation
included index construction with streamed sketches (14.746 s) and bucket
exchange (9.776 s). The exchange interval includes local work. Partition
reported 2.220 s maximum time in instrumented MPI calls and 11.597 GB
logical inter-rank payload. These measurements cannot give network time.

Each configuration ran once. Final clustering exceeded 2× in this pair.
The two implementations differ in scheduling and memory placement, and
the combined ratio depends heavily on this observation. Excluding the
initial stages changes the timing scope. The algorithm still computes
MinHash keys each round and consumes the preceding round's component
labels. This experiment measures one host with two CPU sockets.

All ten rounds agreed on bucket counts, pruning, alignment and component
counters. Final CC count was 55,926,661 and final cluster count was
56,924,601. The complete 2,690,509,789-byte TSV and 19,706,036,390-byte
representative FASTA matched byte for byte and reproduced the
[original P12 digests](../p12-a5000/validation.md).
