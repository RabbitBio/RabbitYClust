# A5000 validation of P12.0 through P12.2

Code revision 0b7abb0 based on 6432993. All jobs ran on a single CPU host with two 36-core Xeon Platinum 8373C sockets, GCC 14.2.1, Open MPI 4.1.1 and CUDA disabled. Each branch was built in Release mode. The comparison used 100,000,000 NR sequences and 35,989,776,510 amino acids in a single AAStore.

## Correctness

The P12 output matches both the frozen P11.0 OpenMP executable and the P12 branch built separately without MPI. Every byte in the full TSV and representative FASTA was compared. Bucket, pruning, cache, DP and component counters match on every round. The final output contains 56,924,601 clusters after refinement. The 55,926,661 connected components are the input to refinement.

~~~text
out.tsv  bytes=2690509789  sha256=48981f0c4847998cd2e165a996495a9e054850e7ecf10f39556e98f6938e543c  identical
reps.fa  bytes=19706036390  sha256=0046709a665923835f3ce404c47cb5357e077abfd82c81a54bf9b2fe9347edad  identical
All 10 rounds match. Final CC count 55926661.
E=49495187 B=455478 T=30 remote_bytes=431470412
~~~

All 20 MPI and 7 OpenMP tests passed. The output parity test was repeated after extending the AAStore checks. Separate builds also passed the 32-bit tagged snapshot and 64-bit cascade plus radix-partition checks.

## Per-round communication

The [round table](rounds.csv) uses one-based epoch numbers. For this workload every epoch corresponds to one logical LSH round. The 10 epochs contain 49,495,187 verified edges. The 455,478 connections B correspond to 0.920% of the input edges. P12 performs 30 propagation sweeps, peaking at 9 in round 2. Earlier simulation used a changed-connector test. P12 stops when no pending vote can improve the last reported root. This saves one sweep each in rounds 6 and 8. Every E, U, I, S, H, J, B, subscription addition and invalidation count matches the previous two-node trace simulation.

The local CC router records 431,470,412 inter-rank bytes across all epochs including routing fields and padding. The MPI partition stage records 11,596,872,952 sent bytes, including bucket exchange. These counters have different scopes. Both measure logical payload on the host. No network bandwidth or multi-node scaling was measured. The new router optimizes the first epoch for disjoint buckets. Later discovery currently reports all active roots. The previous simulation omitted known singletons and used compact records.

## One observation per executable

| Run | Sketch s | LSH grouping s | FinalCluster s | Output s | Program total s |
|---|---:|---:|---:|---:|---:|
| omp100 | 12.239 | 85.897 | 186.247 | 46.909 | 326.775 |
| omp-current | 12.130 | 85.895 | 190.026 | 50.994 | 334.643 |
| mpi100 | 11.852 | 99.398 | 157.645 | 23.560 | 300.688 |

The MPI test used two isolated MPI shared-memory groups with one rank per socket and 36 OpenMP threads per rank. Each group had a local copy of the compressed sequences. The two OpenMP runs used 72 threads across both sockets. Flags were `-s 0.90 --cov 0.80 --cov-mode 0 --cluster-mode 0 --memory-limit 128`. MPI also used `--mpi-local-cc --mpi-parallel-buckets --mpi-replicate-input --mpi-shm-size 1`. Parent labels were sharded by 50 million rows per rank. All 426,322,229 validation DP tasks ran on bucket owners. No task replay on rank zero was required. Reported totals follow each program's own timing boundaries. Other build and test activity overlapped these validation jobs, so use these times only as diagnostics.

Run names refer to the frozen OpenMP reference (omp100), current non-MPI build (omp-current), and the opt-in distributed build (mpi100).
