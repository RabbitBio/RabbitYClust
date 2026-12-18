# A5000 CPU round experiments

## P11 MPI parity

Use two separate Release builds with the same compiler. The OpenMP build
below acts as the reference and runs without the MPI launcher.

```bash
source /opt/rh/gcc-toolset-14/enable
export PATH=/usr/lib64/openmpi/bin:$PATH
export LD_LIBRARY_PATH=/usr/lib64/openmpi/lib:${LD_LIBRARY_PATH:-}
for mode in OFF ON; do
  cmake -S src -B "build-$mode" -DCMAKE_BUILD_TYPE=Release \
    -DYCLUST_ENABLE_MPI="$mode" -DYCLUST_ENABLE_CUDA=OFF \
    -DYCLUST_BUILD_TESTS=ON -DYCLUST_BUILD_BENCHMARKS=OFF \
    -DPython3_EXECUTABLE="$(command -v python3.12)"
  cmake --build "build-$mode" -j 10
done
parity=(python3.12 src/tools/route_b/test_mpi.py --omp build-OFF/yclust --mpi build-ON/yclust)
"${parity[@]}" --out tiny
"${parity[@]}" --out wide --wide --shm-size 1 --ranks 3 --cases b4 legacy
"${parity[@]}" --input 1m_nr.fa --out nr90 --threads 18 --shm-size 2
"${parity[@]}" --input 1m_nr.fa --out nr50 --threads 18 --shm-size 2 --threshold 0.50 --cases b4 legacy
"${parity[@]}" --input 10m_nr.fa --out nr10 --threads 18 --shm-size 2 --ranks 4 --cases b4 legacy
```

`legacy` means default per-round CC with MPI input replication (P11.0).
The other MPI cases combine replication and round scheduling (P11.1).
Every case gets its own OpenMP reference using the same logical batch size.
The script checks ordered TSV and representative FASTA bytes, including
descriptions. It retains the exact command, input and executable hashes,
logs and both output hashes. Use `--reuse` to resume an unchanged run.
Python 3.11 or newer and an Open MPI compatible launcher are required.
The MPI CTest target also exercises the synthetic fixture in single-process
and multi-process modes with the same MPI-enabled binary.

The synthetic input covers ties, indels, length boundaries and incomplete
batches. The harness checks that ranks exit cleanly on an insufficient
replica budget and incompatible round settings. The 3-rank test forces
64-bit IDs and B4 scheduling in two waves.
With four ranks and `--shm-size 2`, two independent shared-memory groups
exchange data on one physical host. The harness checks actual replica traffic.
This layout tests correctness only. For production leave the group size on
automatic and bind ranks to separate sets of physical cores.

## Original OpenMP study

This directory accompanies the experimental CPU path based on P10 at `15286b6`.
The scripts assume a dedicated A5000 with two Xeon Platinum 8373C sockets and physical
cores 0–35 and 36–71. They use CPU code throughout. The S0 cache and auditor paths and
SHA-256 values are in `audit.py`. The SHA-256 values identify the original paper
evaluation inputs and audit program, independent of the experimental executable.

## Reproduction

Place the source under `src` in an empty working directory on A5000. From its parent run

```bash
source /opt/rh/gcc-toolset-14/enable
cmake -S src -B build -DCMAKE_BUILD_TYPE=Release -DYCLUST_ENABLE_MPI=OFF \
  -DYCLUST_ENABLE_CUDA=OFF -DYCLUST_BUILD_TESTS=ON -DYCLUST_BUILD_BENCHMARKS=OFF
cmake --build build -j 10
OMP_NUM_THREADS=8 ctest --test-dir build --output-on-failure
python3.12 src/tools/route_b/test_rounds.py build/yclust
bash src/tools/route_b/stage.sh
```

The driver runs one clustering at a time. The same command continues a partially
completed experiment on an unchanged executable. Creating `STOP` pauses at the next
run boundary. Remove the marker to resume. Run `python3.12 src/tools/route_b/summarize.py`
to inspect completed runs, including any worker or thread count differences in output.

## Protocol

- A uses the default per-round policy. B2, B4 and B8 share labels across 2, 4 or
  8 rounds. B-All shares labels for one complete cascade pass. Each pass starts afresh.
- The B path freezes both rejection caches when present and exposes updates at the next
  boundary. The component-pair cache retains the original activation rule. On a single
  pass it is eligible at 10M and disabled at 1M and 100M. This experiment isolates the
  feedback interval without a separate root-cache ablation. Batch size changes the
  early stopping checkpoints. The number of rounds can differ, especially with B-All.
- Label reads use a dense snapshot. The live monotone CC accepts verified edges while
  the old labels remain visible. The inherited edge stream is capped in logical order.
  B uses a fixed packet layout parameter of 32 regardless of the OpenMP team size.
  Raw DP tasks at 100M follow deterministic 64-bucket blocks with dynamic scheduling.
  This local implementation does not emulate inter-node transfers.
- All runs use bidirectional coverage 0.80 and cluster mode 0. Accuracy uses S0 FASTA
  at 36 threads and thresholds 0.90, 0.70, 0.50 and 0.40. Audit queries include all
  one million sequences. Purity counts direct non-self member to representative
  assignments. Pairwise recall uses directed SW positives. Macro recall averages over
  queries with positives. Boundary recall covers the first of five equal-width
  identity intervals above the threshold. No F1 is computed.
- Accuracy runs enable LSH DP counters, including retries and screening. The observed
  cell counts sum valid SIMD and scalar cells through early exit. FinalCluster DP
  counts are separate. The timed scaling runs disable kernel counters.
- Scaling uses fixed 10M and 100M inputs converted once to AAStore at 0.90. Conversion
  time is excluded. Wall time includes loading, clustering and writing. The grouping
  timer includes streamed sketch construction at 100M. Do not sum these two timers.
  All methods use the same 128 GiB preload setting. Runs at 9, 18 and 36 threads bind
  to socket 0. The 72-thread run uses both sockets with interleaved memory.
- B2 has two simultaneous rounds. B4, B8 and B-All have up to four. Total threads
  remain fixed at each point. B at one concurrent round retains within-round
  parallelism and the same frozen state. Use the 36- and 72-thread controls to
  distinguish parallel scheduling effects from changes in workload. Full TSV hashes
  are compared within the same input, threshold and variant. A and B can differ.
- Each scaling point is one observation. Speedup is reference time divided by
  measured time. Parallel efficiency is relative to the 9-thread point.
  The 36-to-72 comparison also crosses a NUMA boundary.

## Output

`runs/<configuration>/` holds command, SHA-256, peak RSS, execution log and timing
records. Large TSVs are removed after hashing unless a discrepancy is detected.
The report contains per-pass counts, accuracy deltas in percentage points, all
timings, paired speedups and reproducibility checks. A single configuration has
status `single` until another completed configuration verifies its output.

To examine differences between pairwise and macro recall, run the following
diagnostic after all 20 full audits. It uses the existing evaluation NumPy
environment. For each threshold it recomputes the hits and macro recall,
checks both against the auditor, and divides the valid queries into the
top 1% by number of true neighbors and the remaining queries. Ties use FASTA
order. Contributions in `report/degree.csv` use the full denominator, so the
two groups sum to the overall change from A.

```bash
envdir="$HOME/nr_latest_202612/s40_bench/paper_v1_fHe6Cg/evalenv"
OPENBLAS_NUM_THREADS=1 "$envdir/bin/python" src/tools/route_b/degree.py 90 70 50 40
```
