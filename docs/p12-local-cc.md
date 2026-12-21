# P12 distributed local CC

The opt-in `--mpi-local-cc` path builds on P11.0 (`6432993`). The
existing OpenMP algorithm defines the reference result. P12 keeps its
bucket keys, validation predicates, history cutoff, component preference
and final refinement. The default MPI path is unchanged.

## Execution

```bash
mpirun -np 2 ./build_mpi/yclust easy-cluster -i nr100.aastore \
  -o mpi/out.tsv --rep-fasta mpi/reps.fa --tmp-dir mpi/tmp \
  -s 0.90 --cov 0.80 --cov-mode 0 --cluster-mode 0 -t 36 \
  --no-progress --memory-limit 128 --mpi-parallel-buckets --mpi-local-cc
```

Use the same flags on every rank. The feature requires the CPU canonical
distributed CC path, at least two ranks, verified edges, a single round
per snapshot and a zero replicated delta budget. `--mpi-replicate-input`
is optional. It makes sequence access local for isolating CC in benchmarks.
The parent mapping always stays sharded, including within one machine.

### P12.0 · Sketch and bucket preparation

Each input rank builds KHF columns for its own rows. The existing sketch
partitioner routes complete keys to a single rank and sorts by key and
pass ID. When input and parent ID cuts coincide on a full pass, later
partitions carry the flat parent in the same packet as the sketch. The
extra ordinal slot normally used for subsets is free in a full pass.
Restore the original sequence ID before validation. Uneven cuts, cascade
subsets and sequence push use the existing collision-only label lookup.
Multi-wave validation rereads current roots between waves.

### P12.1 · Local contraction

A worker collects validated edges and leaves the inheritance order intact.
For the 100M single-band path it joins ungapped and aligned commits into
one CC epoch. It maps endpoints to previous roots, omits old self loops,
sorts and compacts the remaining root IDs, and runs a parallel local UF.
The canonical representative has greatest length and then smallest ID.
Sorting IDs before compaction preserves this tie break. The full pass
reuses the bucket's label snapshot and can read lengths locally when
resident. Subsets and coordinator windows use owner queries as needed.

One rank is one contraction domain. Separate ranks on the same physical
node still exchange messages. When every prior component is a singleton
and bucket ownership is exclusive, a root can occur on only one rank.
This epoch skips the election and immediately writes changed roots. The
ordered coordinator path can split an endpoint across workers and keeps
the full election. It publishes each committed window before subsequent
negative-cache reads. Thus an epoch may be shorter than a round.

### P12.2 · Shared roots and subscriptions

Each worker submits one local winner per distinct active old root to
that root's parent owner. Subsequent epochs conservatively include
singletons in discovery. Only owners that saw multiple workers reply.
After discovery a worker sends another vote only if its component knows
a better winner than the last owner response. Owners remember the best
vote so far and notify their participants only on improvement. A global
test stops as soon as no worker has a better vote left. Every improved
label follows a validated connection and priorities form a strict total
order. At termination every occurrence of every shared root agrees,
including single-shared-root leaves. A private root has a unique writer.

For each old component the owner keeps the ranks that reference that
root. Losing roots notify these ranks once. Every rank updates its
members from the old flat labels, then registers only newly referenced
remote winners. A surviving root can only gain members, so references
expire only when the root loses. The directory is cleared on each pass.
This covers historical members with no current verified edge. No rank
materializes a full global graph or a full changed-root list.

## Measurements

### MinHash sort and downstream work

Set `YCLUST_LSH_TIMING=1` on both commands to log four disjoint intervals
per sequential LSH round. The coordinator uses its own steady clock and
does not introduce MPI barriers. Overlapping round batches and round teams
skip this diagnostic. Each radix partition reuses the in-memory entries
handed off by `sort_minhash_keys`. Later rounds still use the preceding
round's component labels. No bucket files are written.

| Field | Work charged to the interval |
|---|---|
| `prepare_s` | Column loading, streamed sketch generation, key creation, any pre-sort pruning and MPI redistribution |
| `sort_s` | Primary MinHash key sort only |
| `buckets_s` | Equal-key runs, ordering ties by sequence ID, any post-sort pruning and preparing validation spans |
| `validate_cc_s` | Candidate filtering, alignments, CC updates and the final flatten and count of the round |

The four intervals sum to the round wall time. They exclude setup and
release outside the round loop, including any non-streamed sketch build.
Sum `buckets_s` and `validate_cc_s` for work after the primary sort. Use
`validate_cc_s` alone to compare the same logical input on both paths.
The ordinary in-memory OpenMP path prunes same-bucket children before
sorting, while the distributed path prunes after receiving and sorting
complete buckets. A slower peer can cause waiting in a subsequent
coordinator interval. The measurements describe the running pipeline,
not a replay on precomputed buckets.

Compare two single-pass logs with the same round counters. The rows
ending in `plus_final` add final refinement once. The summary's existing
`Sort/Scan` and `Sort/Route` counters are residuals and include work
outside the primary key sort.

```bash
python3 tools/p12/compare_stages.py omp36.log mpi72.log --cores 36 72 > scaling.csv
```

See the [p3 timing comparison](p12-p3/minhash.md) for the NR 100M run
with 36 OpenMP threads and two MPI ranks of 36 threads each.

### Component propagation

`[P12]` logs report one row per nonempty commit epoch. E counts effective
verified edges, I counts rank-root incidences, U counts distinct active
roots, S counts shared roots, H counts their incidences, and J counts
local components touching a shared root. B = H − J counts spanning
connections before cross-worker deduplication. T counts proposal/reply
sweeps, including discovery. Each sweep also tests for global termination.
The reported rank-zero timings are local elapsed intervals, including
waiting. They are not global maxima.

`remote_bytes` adds the sizes of records sent by the new CC router to
other ranks, including struct padding, routing fields, elections, remote
priority queries, root writes, notifications and registrations. It excludes
sketch packets, pre-existing parent lookup collectives, reductions, MPI
framing, relay copies, inherited edges and downstream stages. A one-host
run measures logical inter-rank payload and cannot establish inter-node
bandwidth or strong scaling. The current memory limit does not cap all
scratch allocations. Contracting a wave requires space proportional to its
local verified endpoints. A skewed bucket or many remote subscriptions
can dominate an individual rank's memory.

For a one-pass workload with one nonempty CC epoch per round, save
`run.log`, `out.tsv` and `reps.fa` under each run directory. Compare the
two unmodified outputs and extract a round report with

```bash
python3 tools/p12/verify.py omp mpi --csv rounds.csv
```

The component tests cover either ID width, empty shards, shared-root
chains, repeated edges, changing subscriptions and pass resets. The MPI
parity tests exercise both bucket label paths and multi-wave CPU replay.

See the [A5000 validation record](p12-a5000/validation.md) for the 100M
output digests, stage timings and per-round measurements.
