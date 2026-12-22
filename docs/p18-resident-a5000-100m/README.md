# Resident MPI shards on NR100M at 50% identity

On 23 December 2026, the P18 resident build finished in **2,258.514 s** on
A5000, **106.163 s (4.49%)** less than the same-day control. Both MPI runs
matched the full-memory OpenMP reference byte for byte.

## Comparison

| Program | Commit | Wall (s) | LSH (s) | Final clustering (s) | Write (s) |
|---|---|---:|---:|---:|---:|
| MPI control, 16 GiB setting | `36a0f98` | 2,364.677 | 992.617 | 1,344.657 | 9.777 |
| MPI resident | `62d9670` | 2,258.514 | 916.366 | 1,314.933 | 9.737 |
| Earlier MPI | `1213912` | 2,397.385 | 996.256 | 1,371.186 | 16.090 |
| Earlier OpenMP full | `1213912` | 1,649.502 | 637.369 | 977.944 | 24.640 |

The two new measurements each used one timed run, control first. Both
include the candidate lookup optimization from `20b7d5b`. The
[earlier measurements](../unified-a5000-100m/README.md) predate that merge.
The 5.79% reduction from earlier MPI includes both changes. Wall time
includes ingestion and other overhead. The program reports each stage
separately in [results.csv](results.csv).

| Within final clustering | Control (s) | Resident (s) | Time saved (s) |
|---|---:|---:|---:|
| Three basin passes | 687.109 | 683.087 | 4.022 |
| Boundary check | 577.043 | 552.150 | 24.893 |
| Mega-hub rehoming | 80.503 | 79.695 | 0.808 |

LSH accounted for 76.251 s of the observed wall-time reduction. Its banded
alignment time fell from 700.809 to 623.887 s for the same 816,116,187
alignments. A single pair of runs cannot establish how much of this
difference is repeatable.

The control treated the partitioned input as partially loaded during boundary
verification. The resident path assigned 23,695,281 of the 47,390,759
distributed boundary alignments to rank 1. Both runs checked 48,766,458
multi-hop members and reassigned 3,429,536. The alignment count measures
only the dispatched work. Boundary time fell by 4.31% and still exceeded
the historical OpenMP time by 386.033 s. Profiling the remaining coordinator
work and individual remote reads would help explain that gap.

## Reproduction

Both runs used GCC 14.2.1, Open MPI 4.1.1, CPU-only Release builds on one
dual-socket Xeon Platinum 8373C host. The two ranks each used 36 OpenMP
threads. Rank 0 used CPUs 0–35 and NUMA node 0, rank 1 CPUs 36–71 and
NUMA node 1. Each rank was its own shared-memory group. This exercises
partitioned input on one machine. Multi-node scaling remains unmeasured.

The [input checksums](input.sha256) cover all four AAStore files. All input
pages were warm before timing. Both runs wrote sharded results to tmpfs.
The launch command binds each rank to its socket.

```sh
export OMP_NUM_THREADS=36 OMP_DYNAMIC=FALSE OMP_PLACES=threads OMP_PROC_BIND=close
export YCLUST_LSH_TIMING=1 OPENBLAS_NUM_THREADS=1
export OMPI_MCA_btl=self,vader,tcp OMPI_MCA_pml=ob1
mpirun --bind-to none --oversubscribe -np 2 bash -c '
  rank=$OMPI_COMM_WORLD_RANK
  first=$((36 * rank))
  exec numactl --physcpubind="$first-$((first+35))" --membind="$rank" "$@"
' rank ./yclust easy-cluster -i 100.aastore -t 36 -s 0.50 \
  --cov 0.80 --cov-mode 0 --cluster-mode 0 --no-progress \
  -o "$run/out.tsv" --rep-fasta "$run/reps.fa" --tmp-dir "$run/tmp" \
  --mpi-shm-size 1 --mpi-group-size 2 --mpi-sequence-packed --mpi-local-cc \
  --mpi-parallel-buckets --mpi-bucket-overlap --mpi-bucket-profile \
  --mpi-cache-mib 1024 --mpi-basin-parallel-scan --sharded-output \
  --mpi-bucket-window-batches 1 --mpi-bucket-rotate --mpi-bucket-sync-profile \
  --mpi-bucket-prune > "$run/run.log" 2>&1
```

Set `run` to a fresh directory and create its `tmp` subdirectory before use.
Add `--memory-limit 16` only for the control. The resident build rejected
that option in a separate two-rank CLI check. The remote batch cache was
1 GiB per rank in both runs. The resident startup check counted 23,537,360,702
bytes of input shards, zero replica bytes and a minimum of 8,400,000,000 bytes
of additional workspace on the host. Dynamic allocations raise peak usage.

## Validation

[The verifier](../../tools/unified/verify.py) checked every round of each
cascade pass (7, 18 and 48 rounds), basin and alignment counts, boundary
and mega-hub results, cluster totals and both output manifests. It read the
parts in manifest order and compared every byte with the archived OpenMP
files. Both MPI versions produced the same [verification report](parity.txt).
The TSV contained 100,000,000 assignments and the FASTA contained
24,141,048 representatives.

```sh
python3 tools/unified/verify.py "$openmp_reference" "$control_run" --similarity 0.50
python3 tools/unified/verify.py "$openmp_reference" "$resident_run" --similarity 0.50
```
