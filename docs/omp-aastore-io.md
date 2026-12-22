# OpenMP AAStore storage and edge validation

For sequential CPU CC, `easy-cluster` and `cluster` default to `--storage auto`.
Use `--storage full` to force preload, or `--storage disk` to bypass preload
and schedule AAStore reads. These paths share the same clustering parameters.
The memory limit also guides sketch and edge storage. It is not an RSS cap.
Distributed MPI keeps the P18 sharded transport. It accepts the default
`auto` and rejects explicit full/disk and final-buffer options.

All paths call `prepare_representatives` to select candidates and test
lengths and anchor geometry. Planning uses a fixed snapshot of the old
roots. The order in which data arrive does not determine accepted edges.
Each disk partition maps active indices back to the original sequence IDs.
Single-wave raw DP can predict work on decoded prefixes and retire them
after their last use. Ordered negative-cache waves retain the existing
replay order. In the final stage, already resolved components need no
sequence reads. The remaining batches share `--final-buffer-mib` across
two buffers. A larger single component still needs its clustering workspace.

## Historical I/O experiments

The following measurements used a Linux, CPU-only, single-pass run of
`easy-cluster` on an existing AAStore. The tested configuration is 100M NR,
similarity 0.90, coverage 0.80, coverage mode 0, cluster mode 0, 128 physical
cores and 32 GiB for the pipeline's memory-limit option. This option is a
planning input. It does not cap the process RSS.

Build the Release target with MPI, CUDA and AAStore io_uring disabled.
Set the following variables only on the benchmark command.

| Variable | Meaning |
|---|---|
| `YCLUST_AA_MODE=full` | Force preload. Check for `resident=1`. |
| `YCLUST_AA_MODE=sync` | Force partial storage. Finish loading the current batch before starting its validation. |
| `YCLUST_AA_MODE=async` | Same batch assignment, within each wave prepare batch i+1 while validating batch i. |
| `YCLUST_AA_MODE=scan` | Scan packed.bin once per LSH validation wave and verify ready buckets while the scan advances. This requires a single radix partition. |
| `YCLUST_AA_MODE=ready` | Submit one selected-ID bitmap to AAStore and publish decoded prefixes as merged ranges complete. Use a single radix partition. |
| `YCLUST_AA_DIRECT=1` | Open packed.bin with O_DIRECT in all modes, including the full preload. Failure to enable it is fatal. |
| `YCLUST_AA_IO_BASE=112` | Pin the I/O team to consecutive Linux CPUs starting here. Use only on a matching topology. |

An explicit CLI policy takes precedence over `YCLUST_AA_MODE`. With both unset,
the automatic storage policy applies. To reproduce the original comparison,
use the 100M configuration above and a single hash per band, no round
batching and no negative caches. Smaller inputs can select a different path.

## Example

Use an otherwise idle host with logical CPUs 0 through 127 mapping to physical
cores, one thread per core. Make a cold start for every command, including the
reference. On an isolated copy of the input, flush the four files, issue
POSIX_FADV_DONTNEED for each, and check that fincore reports zero resident
bytes. Keep the name and metadata files in this check. Repeat the fincore
check on packed.bin after each run.

```sh
mode=async  # repeat separately for ready, scan, sync and full, with cold input each time
mkdir "$out/$mode"
OMP_NUM_THREADS=128 OMP_DYNAMIC=false OMP_PLACES=cores OMP_PROC_BIND=close \
YCLUST_AA_MODE="$mode" YCLUST_AA_DIRECT=1 YCLUST_AA_IO_BASE=112 \
taskset -c 0-127 ./yclust easy-cluster -i "$db" \
    -o "$out/$mode/out.tsv" --rep-fasta "$out/$mode/reps.fa" \
    --tmp-dir "$out/$mode" -t 128 -s 0.90 --cov 0.80 --cov-mode 0 \
    --cluster-mode 0 --memory-limit 32 --no-progress
```

Check the three `[AA totals]` records for direct=1 and the expected residency.
Compare both output files with cmp against a reference produced by the
unmodified binary. Compare the per-round counters after stripping elapsed
times. Equal cluster counts alone do not establish output equality.

## Scheduling and interpretation

- The metadata gate selects bucket representatives before any ungapped or
  banded validation. In sync and async modes, eligible spans use three slots
  in sorted order. A distinct ID is loaded once per slot. A head repeated
  across slots can be read more than once. Loads use AAStore's sorted
  get_into interface, with a 16 KiB merge gap and a 1 MiB range limit.
- All disk modes reserve 16 readers and use 112 verification threads on
  this host. The in-memory control uses the original thread policy.
  All modes use 128 cores for the full job. The comparison isolating
  prefetch alone is sync versus async. Comparing async and scan also
  changes the read plan, decode policy and bucket readiness order.
- The wave holds the original component snapshot until all slots finish.
  Ungapped edges are committed first and aligned edges next. I/O order
  never assigns sequence IDs or breaks ties.
- `[AA wave] io` integrates time with one or more packed-file preads in
  progress. `io_overlap` measures the intersection with the validation
  interval including task handling and barriers. Sum both columns before
  dividing. The ratio describes temporal overlap. Use the paired wall
  times separately to report observed savings.
- For sync and async, `load` includes request deduplication, allocation and decoding. The first
  slot cannot overlap validation in its wave. `wait` measures elapsed time
  waiting for the preparation futures, including the first slot.
- The streaming sketch is inside LSH time. The original prototype gathered
  every non-singleton basin synchronously. The current final stage skips
  resolved components and reports its own `[AA final]` counters. FASTA
  output and final clustering are outside the LSH overlap counters.

## Single forward scan

Under `YCLUST_AA_MODE=scan`, mark the union of IDs selected by the metadata
gate in one bitmap. A bucket waits for the largest ID it needs. Assign it
to that ID's stripe. Keep all its representatives, including shared heads.
The scanner uses up to 24 consecutive ID stripes. Each stripe reads the
next contiguous byte range, with up to 16 independent 2 MiB preads in
flight. Calls may complete out of order within a stripe. Consecutive
stripes share the last partial 20 KiB block in RAM to keep both 4 KiB
direct I/O boundaries and 5-byte codec groups aligned.

The scanner only decodes selected sequences and publishes each immutable
prefix via a future. The consumer can coalesce completed stripes and begin
validation while the producer advances. A slow bucket or a busy compute
team cannot force a reread. The full set of decoded candidates remains
live until the end of the wave. Peak candidate storage can therefore
approach the size of the uncompressed database on a dense workload.

Check the per-wave values of `bytes` against the size of packed.bin.
`unique` and `residues` count each selected ID once per wave. For scan,
`plan` includes marking, decoded layout and bucket grouping. `load` counts
the elapsed scan and selective decode time. `[AA scan]` records report
the half-open stripe range [from, to) released to the compute team.
Per-wave read counts exclude the initial sampling, streaming sketches,
final refinement and representative FASTA output.

## AAStore range plan with ordered ready notifications

Use `YCLUST_AA_MODE=ready` with the same command and binding options. The
caller allocates the output pool for the union of all selected IDs and
submits the bitmap, destinations and 24 exclusive ID boundaries to
`aastore::Store::get_into_ready`. AAStore expands the bitmap in increasing
ID order, calls the native byte range planner once (16 KiB maximum gap,
1 MiB range limit) and issues positional reads from a shared work queue.
A merged range can serve several adjacent batches. Its first batch owns
it, so publication boundaries do not add I/O. Parallel readers may finish
out of order. A callback publishes a prefix only after all earlier ranges
have finished decoding. The API currently supports file-backed pread.

The consumer waits for the next prefix via a future, coalesces any other
prefixes already available and invokes the same validator as the scan
experiment. A bucket is ready after the highest selected ID it needs
has been published. All decoded data remain live for the entire wave.
The order and number of callbacks are fixed. The number of verification
blocks depends on the relative speed of the reader and consumer.

`[AA ready]` reports coalesced intervals [from, to), with the number of
IDs, DP tasks, buckets and newly completed ranges for each interval.
`[AA wave] load` includes planning within AAStore, reading and decoding.
Only outstanding pread calls count towards `io`. Exclude sketch building,
final clustering and output from this overlap calculation.

A standalone library test is in
`thirdparty/RabbitAAStore/tests/ready_test.cpp`. Build it with C++17,
pthread, the AAStore public headers and the built libaastore.a. Pass an
empty test directory on a filesystem supporting direct reads. Run in
separate processes with `YCLUST_AA_DIRECT=0` and `YCLUST_AA_DIRECT=1`.
The test covers shared ranges across cuts, sparse and empty batches,
publication ordering, immediate comparison of decoded bytes and error
propagation.
