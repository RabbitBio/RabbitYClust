# RabbitYClust v2.0

**RabbitYClust** is an ultra-scalable, alignment-verified protein sequence clustering engine designed to scale smoothly from million-sequence benchmarks (`1M`) through full NCBI NR (`707M+`) and `10B–30B` single-node runs up to **supercomputer-scale (`20,000`-node, `100B–1T` sequence)** distributed MPI execution.

Unlike heuristic-only prefilter pipelines that sacrifice cluster purity or split homologous families at twilight identity (`50%`), RabbitYClust combines **Renyi collision-entropy adaptive spaced-seed MinHash sketching**, **percolation-controlled wave LSH**, **64-way/32-way AVX-512 (and optional Multi-GPU CUDA) affine-gap banded Smith-Waterman validation**, and **intra-basin Dynamic Sparse-Graph Set-Cover** to maintain **>99.3% Exact-SW cluster purity** alongside high homologous recall across `s = 0.50–0.99`.

---

## Key Features

- **Self-Contained 5-Bit Protein Store (`RabbitAAStore`)**: Embedded `thirdparty/RabbitAAStore` packs amino acids into `5 bits/residue` (`~0.625 B/aa`) with zero-disk `.fa.gz` streaming ingestion, SIMD batch decoding, memory-bounded `pread` streaming, and wave-streamed non-redundant representative FASTA export (`--rep-fasta`)—no external CD-HIT or sequence library installation required.
- **Native Protein Sequence & Fragment Deduplication**: Supports both full-length near-identical dereplication (`-s 0.99..1.00 --cov 0.95 --cov-mode 0 --fast`) and substring/ORF fragment containment deduplication (`--cov-mode 1 --cluster-mode 2`) via a post-LSH sliding-window containment-minimizer pass that absorbs truncated fragments into full-length parent proteins without multi-domain chimeric bridging.
- **Collision-Entropy Adaptive Spaced-Seed Sketching**: Samples dataset Renyi collision entropy $H_2$ online to select contiguous 20-AA seeds (`k = 8..12`) at high identity and 8-pattern complementary 15-AA BLOSUM62 spaced seeds (`w = 5..14`) in the twilight zone, accelerated by `BMI2 PEXT` and `AVX-512` / `AVX2` rolling KHF MinHash lanes with 2D length/anchor keying.
- **Percolation-Controlled Alignment Verification**: Prevents chimeric and multi-domain hub snowballs *during* LSH grouping via 64-way `AVX-512BW` ungapped diagonal filtering and 32-way `AVX-512` (or CUDA Multi-GPU) affine-gap Gotoh banded Smith-Waterman verification, paired with multi-stage geometric dimensionality reduction (`Pass 1 -> Pass 2 -> Pass 3`) for `s < 0.75`.
- **Three Clustering Semantics**:
  - `--cluster-mode 0` (**Dynamic Graph Set-Cover**, default): Maximizes homologous family consolidation while strictly enforcing pairwise alignment thresholds between every member and its representative.
  - `--cluster-mode 2` (**Longest-First Greedy**): Classic CD-HIT length-ordered greedy representative selection.
  - `--cluster-mode 1` (**Connected Component**): Ultra-fast single-linkage homology basin extraction without intra-basin pairwise partitioning.
- **CPU and MPI output parity** is checked on the raw TSV and representative FASTA, in input order. The default CPU and MPI paths use the same candidate and representative selection rules and deterministic connected components. The separate `--mpi-sharded-engine` has different heuristics.
- **True `10B–30B` Ultra-Scale Architecture**:
  - **Runtime Dual-Width IDs**: Zero-overhead `32-bit` (`uint32_t`) execution below `4.29B` sequences, automatically promoting to `64-bit` (`uint64_t`) above `4,294,967,294` sequences (or via `--force-64bit`).
  - **OpenMP memory planning** uses `--memory-limit` for sequence preload, radix partitioning, sketch spilling and edge retention. Peak memory also includes task lists and alignment workspaces.
  - **MPI memory planning** keeps packed sequence shards and sketch blocks in RAM. Each host must have space for its ranks' shards and working data. Omit `--memory-limit` from MPI commands.
- **Zero-MPI-IO SMP & Supercomputer MPI Distributed Engine (`-DYCLUST_ENABLE_MPI=ON`, `--mpi-sharded-engine`)**:
  - **Adaptive SMP Topology + 2D Grid Collectives (`MpiGrid`)**: Automatically detects physical node shared-memory domains (`MPI_COMM_TYPE_SHARED`), uses zero-framing 1-hop direct RDMA `MPI_Alltoallv` across `<= 100+` multi-NUMA compute nodes (`P <= 512` ranks), and switches seamlessly to bounded $\approx \sqrt{P} \times \sqrt{P}$ `col_comm` + `row_comm` 2D relays above `512` ranks (supporting arbitrary/prime rank counts $P$ and automatic `> 1 GiB` 64-bit chunking).
  - **Zero-Extra-RAM `MPI_Win_allocate_shared` Store + Cross-Epoch `RemotePivotCache` + Lazy Headers**: Publishes NUMA-first-touched 5-bit sequence shards in-place into intra-node MPI-3 shared memory (`0` MPI messages and `0` intermediate copies across same-node NUMA ranks), caches up to `~2.1M` (`512 MiB`) hot remote Hub Pivots across LSH epochs, cascade passes, and `BoundaryCheck` so power-law hubs traverse inter-node links once, and defers FASTA/`.aastore`/`.dist_aastore` headers on demand until output writing (`0 B/seq` header RAM during LSH & `FinalCluster`).
  - **Zero-MPI-IO `GridPosixWaveWriter` + `P`-Way Distributed Canopy + Checkpointing**: Completely eliminates `MPI_File_*` (`MPI-IO`) runtime dependency (zero Lustre/GPFS extent-lock thrashing, zero MDS `MPI_File_set_size` stalls, zero ROMIO collective-buffering deadlocks); provides RTS/CTS flow-controlled single-file POSIX wave streaming (`< 128 MiB` scratch) or node-local `--sharded-output` with an ordered `manifest.txt`, `P`-way distributed Canopy Hub deduplication (`--mpi-mega-basin 32768`), and per-cascade `--checkpoint-dir` / `--resume` fault tolerance.

---

## Installation

### Dependencies

- **OS**: Linux (`x86_64`; `AVX-512BW` + `BMI2` recommended for peak throughput, automatic `AVX2` / scalar fallback supported)
- **Build System**: `CMake >= 3.16`
- **Compiler**: `C++17` compiler (`GCC >= 8.5` or `Clang >= 10`)
- **System Libraries**: `OpenMP`, `Intel TBB` (`tbb-devel` / `libtbb-dev`), `zlib` (`zlib-devel` / `zlib1g-dev`)
- **Optional GPU Backend**: `CUDA Toolkit >= 11.4` (only when `-DYCLUST_ENABLE_CUDA=ON`)
- **Optional Supercomputer Distributed Backend**: Any MPI-3 implementation such as `OpenMPI`, `MPICH`, `Cray MPICH`, or `Intel MPI` (only when `-DYCLUST_ENABLE_MPI=ON`)

All third-party C++ dependencies (`RabbitAAStore`, `ips2ra`, `CLI11`, `kseq.h`) are Vendored inside `thirdparty/`.

### Build (Pure-CPU, Default)

```bash
git clone https://github.com/RabbitBio/RabbitYClust.git
cd RabbitYClust

cmake -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j $(nproc)

# Run unit & parity test suite
ctest --test-dir build --output-on-failure -V
```

### Build with Optional CUDA Multi-GPU Acceleration

```bash
cmake -B build_cuda \
  -DCMAKE_BUILD_TYPE=Release \
  -DYCLUST_ENABLE_CUDA=ON

cmake --build build_cuda -j $(nproc)
```

### Build with Multi-Node / Supercomputer MPI Backend

```bash
cmake -B build_mpi \
  -DCMAKE_BUILD_TYPE=Release \
  -DYCLUST_ENABLE_MPI=ON

cmake --build build_mpi -j $(nproc)
ctest --test-dir build_mpi --output-on-failure -V
```

> **Tip**: Pass `-DYCLUST_CUDA_PORTABLE=ON` to build a multi-architecture CUDA fatbinary (`SM 70..90`) or `-DYCLUST_MARCH_NATIVE=OFF` when cross-packaging portable CPU binaries.

Build artifacts produced in `build/` (or `build_mpi/`):
- `yclust`: Main CLI executable (`makedb`, `easy-cluster`, `sketch`, `cluster`, `info`)
- `yclust_clustered_nr`: Standalone zero-MPI-dependency post-processor for building official NCBI-style `ClusteredNR` (`nr_cluster_seq`) FASTA & `Ctrl-A` expanded membership tables
- `yclust_audit`: Exact Smith-Waterman ground-truth purity & recall auditor

---

## Quick Start

### 1. One-Shot End-to-End Clustering from FASTA (`easy-cluster`)

```bash
# High-sensitivity Set-Cover clustering (default --cluster-mode 0) at 90% identity
./build/yclust easy-cluster \
  -i proteins.fasta \
  -o clusters_s90.tsv \
  -s 0.90 --cov 0.80 \
  -t 64

# Twilight-zone family clustering (50% identity, automatic 3-pass geometric cascade)
./build/yclust easy-cluster \
  -i proteins.fasta \
  -o clusters_s50.tsv \
  -s 0.50 --cov 0.80 \
  -t 64
```

**OpenMP on multiple NUMA nodes.** For a single CPU process, `-t` sets the
thread budget. For example, on a two-socket allocation with 128 physical
cores and one hardware thread per core, run
`OMP_PLACES=cores OMP_PROC_BIND=close ./build/yclust easy-cluster -i proteins.fasta -o clusters.tsv -t 128`.
The program respects the launcher's affinity. On Linux it samples the actual
OpenMP team before short, in-memory LSH passes. If the team spans NUMA nodes,
LSH uses at most the requested count and targets one worker per 16,384 active
sequences, keeping at least 64 workers when available for the 64 cache stripes.
The log reports any reduction. A 1M pass can therefore use 64 LSH workers
while refinement and Slide still use the full 128-thread budget. This affects
worker scheduling only. Packet layout follows the requested thread count.
Passes with at least 5M active sequences, streamed sketches, MPI and GPU
execution retain their existing scheduling.

### 2. Protein Sequence & Fragment Deduplication (`.fa.gz` -> `--rep-fasta`)

Stream directly from `.fa.gz` without uncompressed temporary files and export a non-redundant representative FASTA (`--rep-fasta`, with optional `--keep-descriptions`):

```bash
# Substring / Metagenomic ORF fragment deduplication (absorbs truncated fragments into full-length parents)
./build/yclust easy-cluster \
  -i metagenome_orfs.fa.gz \
  -o nr99_clusters.tsv \
  --rep-fasta nr99_reps.fasta \
  --keep-descriptions \
  -s 0.99 --cov 0.90 --cov-mode 1 \
  --cluster-mode 2 --fast \
  -t 64

# Strict full-length near-identical dereplication (bidirectional coverage)
./build/yclust easy-cluster \
  -i proteins.fa.gz \
  --rep-fasta derep100.fasta \
  -s 1.00 --cov 0.99 --cov-mode 0 \
  --cluster-mode 2 --fast \
  -t 64
```

### 3. Build Reusable `.aastore` Database Once (`makedb` + `easy-cluster`)

For large databases (such as NCBI NR or UniRef) or multi-threshold runs, build the compact 5-bit `.aastore` directory once (from `.fasta` or `.fa.gz`) and pass it directly to `easy-cluster`:

```bash
# Step 1: Pack FASTA or FASTA.gz into 5-bit RabbitAAStore (~5x smaller than ASCII FASTA)
./build/yclust makedb \
  -i nr.fa.gz \
  -o nr.aastore \
  -t 64 --overwrite

# Step 2: Cluster directly from nr.aastore (supports --fast for s >= 0.85 or --gpu with CUDA build)
./build/yclust easy-cluster \
  -i nr.aastore \
  -o nr90.tsv \
  -s 0.90 --cov 0.80 \
  --memory-limit 128 -t 64
```

#### OpenMP sequence storage

For OpenMP clustering with deterministic connected components and one LSH round at a time,
`easy-cluster` and `cluster` select `--storage auto` by default. The complete 5-bit
sequence payload is preloaded when it fits the configured preload budget and
available memory leaves room for estimated working data. The estimate reserves
192 bytes per sequence for 32-bit IDs and 256 for 64-bit IDs. These are planning
estimates, and peak RSS depends on the input. Other backends retain their existing
AAStore preload policy.

Use `--storage full` to force complete preload, overriding the preload budget.
Use `--storage disk` to read candidates in batches without preloading the payload.
For MPI, omit `--memory-limit`, `--storage full`, `--storage disk` and
`--final-buffer-mib`. The default `--storage auto` leaves MPI shard access unchanged.
Both modes use the same clustering parameters. In disk mode the final pass first
checks whether verified edges and sequence lengths already determine a cluster.
Only unresolved components need sequence data. They are loaded in ID order within
each batch. When multiple batches are needed, the next can load while the current
batch is processed. Smaller buffers can increase repeated reads of the same pages.

`--final-buffer-mib` limits the combined decoded sequence data in the two
final clustering buffers. The automatic size uses half the planning budget
(32 GiB if zero) and at most a quarter of available memory, with a 1 MiB floor
and 16 GiB ceiling. A component larger than the budget goes directly to the
clustering workspace. That workspace, lookup tables, and LSH allocations
are separate. The `[AA final]` log reports skipped members, decoded residues,
batch counts and buffer usage. Setting `YCLUST_AA_DIRECT=1` enables direct I/O
and physical request accounting for `packed.bin` on supported filesystems.

### 4. Ultra-Scale `1B–30B` Metagenomic Clustering

For large single-node OpenMP jobs, point `--tmp-dir` to fast local NVMe storage and set `--memory-limit` in GiB. OpenMP selects 64-bit sequence IDs for large inputs and can spill single-hash sketch rows to disk when the row buffers exceed the planning budget.

```bash
./build/yclust easy-cluster \
  -i metaclust_10b.aastore \
  -o metaclust_10b_s50.tsv \
  --tmp-dir /nvme/yclust_spill \
  -s 0.50 --cov 0.80 \
  --memory-limit 256 \
  -t 128
```

### 5. Component construction and MPI reproducibility

`cluster` and `easy-cluster` build homology basins from accepted edges before selecting the final representatives. By default, connected components (CC) use every accepted edge without checking the relative lengths of the current roots. Edge validation and Set-Cover refinement remain enabled. The `--cluster-mode` option independently selects the refinement policy. In particular, `--cluster-mode 1` returns coarse components and skips intra-basin refinement.

| Flags for either subcommand | Basin construction | Root length test |
|---|---|---|
| Default, or `--no-uf-root-length-limit` alone | Deterministic CC | Off |
| `--ordered-uf` | Previous ordered Union-Find | Previous mode-dependent test |
| `--ordered-uf --no-uf-root-length-limit` | Previous ordered Union-Find | Off |

Use `--ordered-uf` to reproduce the previous default. The ordered test compares the shorter and longer root lengths at each merge. It already skips the test for `--cov-mode 1` or `--cluster-mode 1`. To reproduce a previous ablation that used `--no-uf-root-length-limit`, pass both flags. Changing the construction method can change basin membership and the final TSV. The `[UF]` log identifies the selected mode and effective length ratio for each pass.

**Experimental round batching.** Both `cluster` and `easy-cluster` accept
`--lsh-round-batch 1` (original algorithm), `2` (B2), `4` (B4), `8` (B8) or
`all` (B-All). In B4, for example, up to four consecutive LSH rounds evaluate
candidates against the same connected components and rejection caches.
Accepted edges can link components immediately, but workers only see updated
labels and cache entries at the next batch. B-All groups all rounds of each cascade
pass separately. Changing the batch size can change which pairs are verified,
the basin sizes and the final assignments.

In OpenMP, use `--lsh-round-workers 1` (default) to process the rounds of a batch in
sequence while retaining OpenMP parallelism within each round. Set it to `0`
for up to four concurrent rounds or a larger value to specify the limit. The
rounds share the `-t` thread budget. For example, to evaluate B4 with up to
two rounds in parallel on 32 CPU threads, run

```bash
./build/yclust easy-cluster -i proteins.aastore -o b4.tsv -t 32 \
  --lsh-round-batch 4 --lsh-round-workers 2
```

B2 through B-All require CPU execution, default CC and edge validation.
Multi-rank runs require `easy-cluster --mpi-replicate-input`. Block streaming
is supported if the current columns fit in memory. Each concurrent round
has its own sort buffers, candidate vectors and edge storage. Allow memory
for this workspace in addition to the input.

Batching evaluates the early stop rule at batch boundaries using the mean
merge yield per round. The total round count can therefore change. The
round number in the log is the last zero-based index in the batch. The
grouping timer measures wall time, while the overlapping filter and align
timers report mean worker contributions per concurrent group. Streaming
sketch time is included in the grouping timer. Set `YCLUST_OMP_DP_METRICS=1`
for LSH kernel cell counts during CPU diagnosis. This adds instrumentation
overhead. See [the A5000 experiments](tools/route_b/README.md).

#### MPI memory requirements

MPI `easy-cluster` keeps packed sequence shards in RAM and processes sketch
blocks in memory. **Remove `--memory-limit` from MPI commands.** Both MPI
engines reject any explicit value, including `0` and `32`, before loading
input. A single process using the OpenMP path of an MPI-enabled binary
still accepts the option.

At startup, MPI checks the minimum memory needed on each physical host
and under any detected Linux cgroup limits. The `[MPI memory]` line reports
the largest host totals for input shards, replica copies and minimum
workspace. These maxima can come from different hosts. If a check fails,
the job reports the available and required bytes and stops. Request more
memory or distribute the input over more nodes.

Leave headroom for buckets, whole basins, alignment tasks, caches and
communication buffers. Their sizes depend on the data, so a job can still
run out of memory after passing the check. The default MPI engine follows
the OpenMP 32 GiB default for logical partitioning and edge inheritance
regardless of physical memory. `--stream-sketch-rows` processes eight
columns at a time in RAM on MPI. OpenMP can spill these blocks to disk.

**Experimental MPI input replication.** Add `--mpi-replicate-input` to a
multi-rank CPU `easy-cluster` run to share one complete packed sequence
database per shared-memory group (P11.0). With the default batch size of 1, this retains
distributed bucket processing. With B2, B4, B8 or B-All, ranks work on
different LSH rounds (P11.1). For example, these two commands select B4
with four rounds in each full batch.

```bash
./build/yclust easy-cluster -i proteins.fa -o omp.tsv -s 0.90 -t 18 \
  --lsh-round-batch 4 --rep-fasta omp.fa
mpirun -np 4 ./build_mpi/yclust easy-cluster -i proteins.fa -o mpi.tsv -s 0.90 -t 18 \
  --mpi-replicate-input --lsh-round-batch 4 --rep-fasta mpi.fa
cmp omp.tsv mpi.tsv && cmp omp.fa mpi.fa
```

Give each MPI rank `-t` CPU cores and leave `--lsh-round-workers` at 1.
Two ranks process B4 in two waves using the same frozen state. With more
than four ranks, surplus ranks still join the collective operations.
Validated edges feed distributed CC. Inheritance limits and rejection
cache updates follow logical round order. Early stopping is checked once
per batch. The target is identical output to OpenMP at the **same batch
size**, including representative IDs and output order.

Each replica includes offsets, compact lengths, overflow records and packed
residues. During transfer, the original shards and the new replica may
coexist. Check shared-memory capacity and allow space for per-rank
sketches, snapshots and working buffers. By default each node forms one
shared-memory group. Setting `--mpi-shm-size` can create multiple groups
and copies per host. MPI reuses an existing shared mapping when all ranks
already have access to the full input.

Replication requires the default MPI engine, CC and edge validation. It
excludes GPU execution, `--stream-sketch-rows` and remote cache, push and
bucket fetch flags. MPI round batching also excludes `--mpi-parallel-buckets`,
`--mpi-cc-delta-mib` and `--mpi-basin-weight residues`.

#### Default MPI execution

Default CPU-only MPI uses the same sketch schedule, bucket validation rules, deterministic connected components (CC) and refinement tiers as OpenMP. With multiple ranks and edge validation enabled, each input owner sketches its active records. Each hash-range owner constructs complete buckets and filters candidates. Rank 0 drives the pass and wave boundaries. The ordered Union-Find control and runs with edge validation disabled keep the coordinator's bucket generator.

| Stage | Work done on multiple ranks | State on rank 0 |
|---|---|---|
| Input and output | Contiguous input shards, local lengths and ordered writers | Global ordinal directory and random sequence access |
| Sketch and LSH | Active subsets, sketch columns, bucket routing, pivot selection, filtering and banded alignment | Profile and wave schedule. Global DP task lists and cache replay only on the fallback path |
| Components | Contiguous parent shards, accepted edges, distributed inheritance selection for locally aligned waves and round-end pointer jumping | One local shard, inheritance budget and fallback SW results |
| FinalCluster | Grouping, whole-basin scheduling, cascade subtree metadata, seed edges and refinement | Local root descriptors, a compressed size distribution and one worker queue |
| Cascade and output | Direct assignments, stable active IDs, path compression and final cluster counts | One local shard, schedule samples and bounded assignment windows |
| Boundary check | Input owners verify members and exchange failed pairs for whole-group reclustering | One input shard, assigned groups and global counters |
| MegaHubRehome | Count memberships on representative owners, merge the top 4,096 hubs, scan and score local queries, resolve moves and update local assignments | One input shard and the same hub index as every other rank |
| Slide | Batched alignments and retries on the in-memory path | Candidate scans, priority resolution and cross-basin updates |

**MegaHubRehome.** The distributed cascade keeps queries on their input owners through filtering, alignment and retry. Each rank fetches the selected hub sequences once for indexing. For inputs up to 20 million sequences, owners count departures and exchange incoming flags and proposed destinations for the selected hubs so a representative can move only after its dependents leave. Above 20 million, only singleton representatives can move. The existing eligibility checks, including the 200 million sequence upper bound, still apply. The `[MPI MegaHub]` line reports proposed and committed moves and remote fetches for this stage. The separate phase maxima can come from different ranks.

**Bucket ownership.** The global active count determines the sketch layout, length and position phases, partition count and validation waves. Each partition routes records by contiguous ranges of the full band key. Each bucket owner sorts by active ID and selects the common pivots before splitting very large buckets. A prefix sum of counts by original bucket length reconstructs the OpenMP work order without gathering the bucket contents. The `Sketch rows on workers` and `LSH buckets on workers` lines count active rows per pass and validation spans after splitting.

Each rank owns a contiguous range of parent labels. The `Parent shard on rank 0` line identifies the shared or message path. Bucket owners resolve parent labels in a shared MPI window or exchange batches of requests with the owners. Use `--mpi-shm-size 1` to exercise the message path on a single host.

**Bucket-local DP.** Each pass uses the global active count. With at least 50,000,000 active sequences, one hash per band, one validation wave per partition and both negative caches disabled, OpenMP runs the original tasks without deduplication. MPI can then run those tasks on their bucket owners. They preserve query direction, diagonal hints and duplicate tasks. Owners generate tasks from groups of up to 524,288 bucket entries, keeping each span intact, and align up to 262,144 pairs per SIMD batch. A group can produce more tasks than entries. Each owner keeps its accepted edges until the whole wave finishes against the same component snapshot.

Owners commit ungapped edges first and DP edges second. Every verified pair participates in CC. Only the edges passed on to FinalCluster are subject to the inheritance budget. If the limit falls inside a batch, ranks use global radix histograms to select the exact OpenMP prefix, including packed sort keys and their tie breaks. The task list, alignment results and crossing batch stay distributed.

**Deduplicated waves.** Bucket owners can also align candidates in the current sequence window when the CPU requires deduplication. They stage each task with its pass flag, packed identity and root rejection decision. Ranks exchange 64-bit task keys by range. Only keys that occur on multiple ranks require a second exchange of candidate details. The same directed task wins as in OpenMP. Only that result can affect edges, cache entries and logical alignment counts. Physical work includes any discarded duplicate evaluations.

**Cache consistency.** Each rank reads a frozen pair cache (32 MiB) and, when enabled, a root cache (another 32 MiB). Slot owners apply diagonal rejections in bucket order followed by failed DP updates in task-key order. DP rejections use the roots after CC merging. Each update limit applies globally across the wave. Owners publish changed slots before the next wave. This exchanges cache state even on nodes with no local work.

A final pass with an active root cache and identity in `[0.62, 0.80)` retains coordinator replay because SIMD packet boundaries can affect later root-cache decisions. In that case rank 0 maintains the caches and workers use shared snapshots or request matching entries. A layout-sensitive batch stays on rank 0.

When a failed alignment can update the root negative cache (`RootNegOnly`),
both CPU and MPI execute the wide retry for every escalated pair. A
pass/fail screen alone cannot decide which span and identity should be
cached. Using the wide result also for failed pairs keeps that decision
consistent between full SIMD packets and scalar tails. The extra work is
limited to these retries below 80% identity. Compare both the raw files
and the per-round counters when validating a new build.

**Default CC.** Each component uses the longest active sequence as its root, breaking length ties by the smallest active ID. This priority gives a unique root for a given edge set. The final representative can change during refinement. The local CPU path links roots with atomic updates. MPI distributes windows of up to 262,144 accepted edges. Each worker proposes links from lower-priority roots to higher-priority roots. The owner of each source root chooses the highest-priority target, and workers retry unresolved edges until their endpoints meet. This lets multiple ranks process edges from the same component. The `CC edges on workers` log counts edges assigned outside rank 0, excluding retries.

The next validation wave sees completed components. Later radix partitions read canonical root labels regardless of the intermediate tree shape. The global inheritance budget and order still determine which edges pass to FinalCluster. With multiple radix partitions this can give different results from the former unbounded Union-Find, which read immediate parents.

**Ordered Union-Find control.** With `--ordered-uf`, the coordinator processes up to 262,144 edges at a time. It reads the ancestor paths, sorts the distinct IDs to preserve equal-length ties, and distributes independent groups. Each group replays its edges in order. A rejected merge may still shorten a path. Later radix partitions can observe these direct parents, so the CPU and MPI paths preserve the logical order of the relevant lookups. Changed parents go back to their owners before the next window. If the ancestor set exceeds the window budget, the coordinator splits the window in order and can follow a single deep path one hop at a time.

**Cascade order.** In multi-rank validated CC, each input owner stores the direct representative of its original ordinals, including links from earlier passes. Owners retain self links in input order. An exclusive prefix sum gives each survivor its exact OpenMP pass ID even when a shard has no survivors. A local bitmap with prefix counts translates original ordinals to pass IDs. The adaptive schedule samples the same global positions as OpenMP. CC owners receive the corresponding original IDs and lengths in pass order.

Each basin worker sends changed assignments to the input owners. A run without FinalCluster uses the canonical CC roots directly. At the end of the cascade, the owners follow the links to their terminal roots. Only members whose first link differs from their terminal root enter boundary verification. Refinements commit updates between dependent decisions. Input owners supply the final assignments to the ordered writers. The `Active shard on rank 0` and `Assignment shard on rank 0` lines show local and global record counts.

**Boundary verification.** Each input owner works in windows of up to
524,288 local members. It fetches the distinct remote representatives for
each window before the length check. The same decoded sequences serve the
diagonal screen, the first banded alignment and any wide retry. The owners
route failed pairs by a hash of the terminal root. This keeps siblings
together across windows and input shards. Each group is clustered in
deterministic order and its new assignments go back to the input owners.
The largest sibling group must fit on one rank. Records exceeding the
prefetch capacity remain readable through MPI RMA.

The `[MPI boundary]` line separates checked members, length rejections,
ungapped successes, initial SW calls, retries and failed members. Fast mode
reports splice checks separately. `remote_records` counts prefetched
records during verification and regrouping. `miss_bytes` measures the
logical bytes of individual remote reads outside the prepared batches.
The `[MPI boundary timing]` values are the largest per-rank times for
preparation, length filtering, verification and regrouping. Different ranks
may set these maxima. Use `[BoundaryCheck]` for total elapsed time.

**Memory and scale.** For A active sequences on P ranks, a CC owner holds at most ceil(A/P) parents, one 32-bit priority per local vertex and, in a subset pass, one original ordinal per local vertex. Flattening temporarily uses a second local parent shard. The original-ordinal mapping is released with the parents. Each input owner stores one assignment ID per local input record and at most one active ID per record. Actual input cuts can be uneven. Shared pages may appear in the resident memory totals of multiple processes.

**FinalCluster scheduling.** Each non-root member goes to its root's owner. That owner keeps one descriptor per local non-singleton root. For M members in non-singleton basins, ranks exchange a histogram for sizes through roughly sqrt(M) and the sparse set of larger sizes. The histogram also gives exact size quantiles and top-five values. An exclusive prefix per size orders ties by root across parent ranges. Every rank computes the same largest-first assignment to the least-loaded rank, with rank ID breaking ties. Repeated sizes on other shards can be skipped in bulk. Global scheduling state uses O(sqrt(M) + P) words per rank in addition to local jobs and members.

The owners send member lists directly to the assigned ranks. Later SetCover passes aggregate weights and length bounds by original root ID across ranks, then fetch only the metadata for the assigned members. Bound MPI workers use their full OpenMP team on one large basin at a time for the ordinary 16,384-member tier. This avoids overlapping core bindings from several concurrent teams. Fast graph mode retains its lower tier threshold and concurrent batching. Each basin stays intact, and assignment updates go back to the input owners.

Rank 0 still holds the surviving representative list during optional consolidation. On the replay path it also holds the wave's DP tasks and ordered cache updates and handles any inheritance cutoff. A single large bucket or basin must fit on its owner. The owner may receive a skewed share of children before scheduling. Individual basin lengths and optional consolidation slots are limited to 32 bits. Single-rank, coordinator, ordered UF and unvalidated paths retain the CPU cascade tables.

**Reading MPI diagnostics.** `[MPI] Bucket DP` reports `local_tasks` as logical owner-local alignments and `local_passed` as their successes. `selected_waves` counts local waves requiring deduplication and `redundant_dp` counts extra evaluations discarded there. `replay_tasks` counts raw candidates sent to rank 0. Deduplication can reduce the number of alignments actually run on the replay path. `[MPI metrics]` reports per-stage work, largest single batch, maximum-to-mean work ratio, median and maximum rank time, and rank 0 and maximum per-rank payloads. For `LocalDP`, `max_batch_work` counts physical tasks in the largest generation group. `CoordinatorDP` covers distributed alignment batches launched by rank 0.

Stage times exclude nested stages. MPI times cover transfer and blocking in timed calls. `CommandWait` covers workers waiting in command broadcasts. Byte totals cover instrumented inter-rank payloads, including intermediate routing hops. They exclude self copies, control metadata, uninstrumented exchanges and storage reads. Use network counters for wire traffic. `peak_rss_kib_by_rank` records each process's lifetime high-water mark through final assignment, before output writing. Shared pages can appear in several ranks.

`BasinSchedule` counts descriptors on root owners. `Basin` counts members after assignment and measures the remaining grouping, routing and update work outside nested stages. `BasinPrepare` counts input IDs offered to the remote sequence loader. `BasinCompute` measures local refinement and counts banded alignments. `[MPI] Giant basins` reports the first tier's count, members, alignments, per-rank maxima and longest rank time for each pass with such basins. Equal member counts can still yield different compute times.

#### Comparing basin costs

The default `--mpi-basin-weight members` uses the number of members. The experimental `--mpi-basin-weight residues` sums the current pass's amino-acid lengths in 64 bits. Both options require at least two ranks, canonical validated CC and FinalCluster. Residue weighting restores original CC priorities after each round of competing hooks and sends one length with each child. It uses a separate cost histogram, with O(sqrt(R) + P) shared scheduling state per rank for R residues and P ranks. Local work lists still follow the same cardinality tiers and root tie order. Both schedules keep each basin intact.

Two independent switches change work sharing within a rank during medium-basin graph SetCover. Both are off by default and require dynamic SetCover in canonical distributed CC with FinalCluster. They preserve each basin's owner, hub selection order and result indices. Neither switch changes the giant or micro tiers.

- `--mpi-basin-parallel-scan` lets workers query an already constructed hub index for consecutive ranges of members. Each range writes its own results. The owner joins the tasks and appends them in member order before deduplication. A basin can use up to two ranges per worker, with at least eight members and about 8,192 residues on average per range. Small scans stay serial. Each worker reuses its own additional scratch across the medium tier.
- `--mpi-basin-scalar-first` dispatches scalar fallbacks in descending estimated DP cell count before handing out existing SIMD chunks. Workers can start those chunks while other workers complete scalar alignments. This only affects the initial and residual batches, and keeps the original SIMD packet composition for a given task array.

Add `--mpi-basin-profile` to either run to print one `[MPI basin]` line per rank per pass. Compare identical inputs, parameters and bindings. Repeat with profiling off for performance measurements. The profile adds timers and counters in the alignment kernels, plus a post-refinement length scan and a gather. The scan can trigger additional remote length requests.

- `prepare_s`, `align_s`, `cover_s`, `residual_s` and `finish_s` measure graph preparation, initial alignments, initial SetCover, residual alignments and final assignment for medium waves. They include serial setup and result commits.
- For each parallel region, `*_tail_s` averages the time from each worker's last recorded completion to the last worker's completion, then sums the averages across waves. This estimates finish-time spread. It excludes earlier idle intervals and MPI waits. `*_scalar_tail_s` only includes batches whose last reporting worker finished on a direct scalar fallback. `*_fallbacks` excludes internal retries within SIMD packets.
- `scan_chunks` and `scan_members` cover split hub-index scans. `scan_assisted` counts those members whose scans ran on another worker in the same rank. Use the elapsed times to evaluate the benefit.

- `members` and `residues` count the assigned non-singleton basins' members and their lengths once per pass. `dp` counts logical alignment requests. A request can be filtered, screened, evaluated exactly or retried with a wider band.
- `estimated_cells` sums in-bounds cells before early exit for the kernel passes actually entered. `executed_cells` counts the valid cells through each lane's last active row. Both include screens and retries. `screen_cells` is a subset. The kernel estimate is available after execution and does not drive scheduling.
- `simd_util` divides valid SIMD cells by `simd_issued`, the full vector width times the packet band width and rows run, including padding. Scalar work is separate. A cell in a screening pass and one in an exact alignment can have very different costs.
- `compute_s` measures wall time for local refinement. `giant_s`, `medium_s` and `micro_s` separate the tiers. `cpu_s` measures process CPU seconds, `dp_cpu_s` sums CPU seconds in the alignment kernels including packing, and `non_dp_cpu_s` covers remaining process CPU time, including dispatch, graph work, runtime overhead and spinning. `dp_thread_s` sums elapsed kernel time across threads and can exceed wall time. `other_slot_s` is the remaining thread capacity, which includes idle time.

Run `python3 tools/mpi_basin_profile.py members.log residues.log` on complete stderr logs to see per-pass means, medians, maxima and the value of each metric on the slowest refinement rank. Use `--csv` for data export. The rank with the most DP calls can differ from the rank that determines completion time.

#### Reusing a large database across nodes

Build the database once in a **new directory on storage readable by every rank**. Keep it unchanged through output. The V1 manifest is published after the shards close. The loader checks counts, sizes and sequence offsets. Changing the rank count reads only the intersecting ordinal ranges of each shard, including their deferred names. The archive stores the original input order. When reusing an older archive, verify its provenance and original sequence order separately.

```bash
# Example for an allocation with one rank per node. Set P and T to fit the allocation.
mpirun -np "$P" ./build_mpi/yclust makedb --sharded-db \
  -i /shared/input.fa -o /shared/input.dist_aastore -t "$T"

mpirun -np "$P" ./build_mpi/yclust easy-cluster \
  -i /shared/input.dist_aastore -o /shared/clusters.tsv \
  --mpi-cache-mib 4096 \
  -s 0.90 --cov 0.80 --cov-mode 0 --cluster-mode 0 -t "$T"
```

Use `--keep-descriptions` at both build and clustering time if representative FASTA descriptions are needed. Each rank still loads its own compressed slice into RAM. Building the archive skips the extra shared-memory copy. For multiple ranks per node, allow for both heap and shared copies during clustering startup, or use `--mpi-shm-size 1` to disable sharing.

#### Remote sequence access

The default MPI engine reads local and shared-memory records directly.
For records outside that group, it sends batches of IDs to the owning
ranks and receives packed 5-bit replies. FASTA, AAStore and distributed
AAStore inputs all use this path. There is no automatic full copy on rank 0
or file cache for remote sequences.

Use `--mpi-sequence-rma` to fetch batches with passive MPI reads instead.
Both transports use MPI RMA for individual misses, including records too
large for a batch. Remote access requires `MPI_THREAD_MULTIPLE`. When all
ranks can read every shard through shared memory, MPI bypasses the remote
transport. On partitioned input, the startup log reports `transport=packed`
or `transport=get`.

`--mpi-cache-mib` limits retained remote batches and their indexes per
rank (default 4096 MiB, minimum 1). Allow extra space for local shards,
request arrays, owner reply buffers and the graph. Increasing the cache
can reduce individual reads. Compare `miss_decode`, `miss_bytes` and
`peak_cache_bytes` in the `[P13] RMA` summary on the same input and layout.

**Experimental distributed local CC.** Add `--mpi-local-cc` to run the
[P12 pipeline](docs/p12-local-cc.md). Each rank contracts its verified
bucket edges, exchanges best labels on shared old roots and maintains
subscriptions for remote members. The default path stays available for
comparison. This CPU option requires at least two MPI ranks, verified
edges, the canonical CC engine and a round batch of one. Choose only one
of `--mpi-local-cc` and `--mpi-cc-delta-mib` with a nonzero budget.

**Optional incremental CC.** With `--mpi-cc-delta-mib 64`, each owner records roots that lose their root status during a round. At the round boundary, ranks gather the changed root and parent pairs if the complete list fits in 64 MiB. They follow chains of changes to the surviving roots and update all local members, including members absent from this round's edges. Larger rounds use the original distributed flattening procedure. Shared parent windows keep the existing shared-memory path. The flag requires canonical distributed CC with edge validation and at least two MPI ranks. Use the same setting on all ranks.

The value (0 to 2047 MiB, default 0 to disable) limits the replicated list **per rank**. Each change takes 8 bytes with 32-bit IDs or 16 bytes with 64-bit IDs. Allow additional space for the local journal, an 8-byte index per change, one temporary target per change and MPI buffers. The log line `[MPI] CC flatten` reports the path, changed root count, replicated list size and coordinator time. The list size excludes MPI overhead and traffic on the full path.

**Optional direct sequence transfer.** Add `--mpi-push-sequences` to the clustering command above to send each 5-bit sequence with its sketch record when the bucket owner cannot access the input shard through shared memory. This requires at least two ranks, canonical distributed CC and edge validation. The receiver uses the original sequence ID to look up the payload during filtering and bucket-local DP. The key, tie order, candidate checks and edge decisions stay the same. A fully shared input keeps the metadata-only route.

The sender transfers records before singleton removal and root pruning. The receiver retains the current partition's messages and lookup index across all filter waves. Budget this memory separately from `--mpi-cache-mib`. The `[MPI] Bucket push` line reports pushed records and packed bytes. Coordinator replay, FinalCluster and boundary checks still fetch remote sequences from their owners.

**Parallel bucket preparation.** Use `--mpi-parallel-buckets` to process sorted runs in parallel. Each rank assembles the resulting spans in key order. Allow extra memory for the partition's run descriptors, labels and lengths.

**On-demand bucket transfers.** For partitioned input, ranks prepare
remote records for surviving bucket spans by default. To set the window,
overlap or profiling options explicitly, include `--mpi-sequence-packed`,
`--mpi-sequence-rma` or the compatibility pair
`--mpi-prefetch --mpi-bucket-on-demand`. These options require at least
two ranks, canonical CC and edge validation. They exclude
`--mpi-push-sequences`. Use the same flags on all ranks.

For example, profile one compute batch per transfer window with overlap enabled.

```bash
mpirun -np "$P" ./build_mpi/yclust easy-cluster \
  -i /shared/input.dist_aastore -o /shared/profile.tsv -s 0.90 -t "$T" \
  --mpi-sequence-packed --mpi-parallel-buckets --mpi-bucket-overlap \
  --mpi-bucket-window-batches 1 --mpi-bucket-profile
```

Both `--mpi-bucket-rotate` and `--mpi-bucket-prune` require the explicit
`--mpi-sequence-packed` flag. Rotation staggers requests
across owners. Pruning applies metadata checks and representative selection
before requesting records.

A flat grid can group up to eight compute batches in one transfer window
by default. A grid with multiple groups uses one batch per window. Adding
`--mpi-bucket-overlap` lets a worker validate one window during the next
fetch. Both windows share the rank's cache budget. Overlap requires remote
access and at least two threads per rank. `--mpi-cache-profile` disables it.

With `--mpi-bucket-profile`, each rank reports whether overlap was enabled,
how many windows were launched and how many overlapped a fetch. Compare
`fetch_s`, `overlap_s`, `exposed_s` and total wall time across runs. The
`[P13] RMA` summary includes bucket payloads in `packed_bytes` and reports
their subset as `bucket_bytes`. Pushed payloads are counted separately.

Use `--mpi-coordinator` as a control to distribute only LSH alignments. The original `--mpi-sharded-engine` is a separate distributed heuristic with its own candidate selection, refinement and checkpoint support. It may produce different clusters and cannot be combined with `--mpi-coordinator`, `--ordered-uf` or `--no-uf-root-length-limit`. The independent `--sharded-output` option controls file organization.

Run `python3 tests/test_mpi_parity.py --cpu build/yclust --mpi build_mpi/yclust --mpirun-args='--oversubscribe --bind-to none'` to compare the two builds. Add `--fasta input.fa --output validation` to retain logs and files for a real input. The test checks per-round counters and SHA-256 digests of the raw TSV and representative FASTA, including record order. The CTest target `ParallelSortMargins` checks for lost or repeated records at parallel sort block boundaries.

Use `--multi-wave-only` separately for the synthetic 5M-row cache test. For a larger opt-in regression use `--local-dp-only --threads 4` with the same two builds. It generates 50,196,608 records, runs OpenMP and four MPI ranks with 64-bit IDs, and checks that both passes use bucket-local DP, including the second pass at exactly 50,000,000 rows. Allow several GiB of temporary disk space.

A single unsplit bucket or basin is limited to 4,294,967,295 records by its 32-bit count even when sequence IDs use 64 bits. The default CPU and distributed paths reject larger groups before casting their sizes.

#### Profiling remote sequence traffic

Use `--mpi-cache-profile` with at least two ranks on the default MPI engine
without input replication. Keep a complete stderr log. Repeat with profiling
off for timings because the profiler adds overhead and disables bucket overlap.

```bash
# Single-host diagnostic. Use an existing sharded database.
export OMP_PLACES=cores OMP_PROC_BIND=close OMP_DYNAMIC=FALSE
mpirun -np 4 --map-by ppr:2:socket:PE=32 --bind-to core build_mpi/yclust \
  easy-cluster -i input.dist_aastore -o members.tsv --rep-fasta reps.fa \
  -s 0.90 --cov 0.80 --cov-mode 0 --cluster-mode 0 -t 32 --no-progress \
  --mpi-shm-size 1 --mpi-cache-mib 256 --mpi-cache-profile 2>cache.log
python3 tools/mpi_cache_profile.py cache.log > stages.csv
python3 tools/mpi_cache_profile.py --ranks cache.log > ranks.csv
```

Remove `--mpi-shm-size 1` for the normal hardware topology. Keep the same
database, rank count and binding when comparing cache budgets.

- `[MPI cache]` counts length requests and decodes at the ordinal source.
  Remote records belong to shards outside the local shared-memory group,
  even when a batch already holds them. `remote_bytes` counts packed bytes
  consumed by decodes, including repeated access. Length queries add no
  payload bytes. Legacy file and page counters stay at zero.
- `requested` counts submitted remote IDs. `unique` sums per-list counts
  after deduplication. `clipped` counts distinct requests omitted from
  retained batches. `fetched` and `fetched_bytes` count retained records
  and their packed bytes. The two `est_remote_*` fields estimate distinct
  IDs per rank, stage and access type. Stage totals sum rank estimates,
  so the same ID can contribute once per rank.
- `[MPI traffic]` reports per-rank times and payloads. `grid_mpi_calls`
  counts instrumented MpiGrid communication calls, including waits.
  `route_messages` counts nonempty remote destinations in each routed
  Alltoallv or explicit send chunks, including relay hops. These are logical
  messages. Other MPI calls, transport framing and physical network packet
  counts are outside the route counters. `peak_rss_kib` is one pre-output
  high-water mark per process, repeated for each stage.

For example, on a two-socket host with 64 physical cores per socket:

```bash
OMP_PLACES=cores OMP_PROC_BIND=close \
  mpirun -np 2 --map-by ppr:1:socket:PE=64 --bind-to core \
  ./build_mpi/yclust easy-cluster -i input.fa -o clusters.tsv \
  --rep-fasta representatives.fa -s 0.90 --cov 0.80 -t 64
```

The larger jobs below opt into the original sharded algorithm. Compare their quality and timings separately.

- **4 Supported Input Formats (`-i` auto-detected)**:
  1. **Uncompressed FASTA** (`.fa` / `.fasta` / `.faa`): Rank-0 `stat` broadcast + direct byte-range record-aligned parallel `pread` & 5-bit packing (0 temporary files on shared FS).
  2. **Gzip FASTA** (`.fa.gz` / `.fasta.gz`): Streaming decompression and multi-rank wave distribution.
  3. **Single-Node `.aastore` Directory**: Parallel contiguous `[r*N/P, (r+1)*N/P)` sequential slice loading with lazy header reload.
  4. **MPI Sharded `.dist_aastore` Directory**: Reusable binary shards with range reads for arbitrary rank counts and deferred headers.
- **Recommended topology**. Use one MPI rank per NUMA domain and set `-t` to its physical core count. Assign contiguous world ranks to each node so `--sharded-output` aggregates each output file within a shared-memory domain. The MPI routing grid has no effect on writer placement.

```bash
# OpenMPI (mpirun, <= 100 nodes): 1 MPI rank per NUMA socket + node-aggregated POSIX sharded output
mpirun -np <total_numa_ranks> --map-by numa --bind-to numa \
  ./build_mpi/yclust easy-cluster --mpi-sharded-engine \
  -i nr.fasta \
  -o nr_s90_tsv_dir \
  --rep-fasta nr_s90_reps_dir \
  --sharded-output \
  -s 0.90 --cov 0.80 \
  -t <physical_cores_per_numa>

# Concatenate sharded parts in manifest order if a single file is needed (100% byte-identical to single-file output!)
awk '$1 == "part" { print "nr_s90_tsv_dir/" $5 }' nr_s90_tsv_dir/manifest.txt | xargs cat > nr_s90.tsv

# Slurm (srun): e.g. 4 NUMA domains/node x 32 physical cores/NUMA across N nodes + pass checkpointing
srun --nodes=N --ntasks-per-node=4 --cpus-per-task=32 --cpu-bind=ldoms \
  ./build_mpi/yclust easy-cluster --mpi-sharded-engine \
  -i metaclust_100b.fasta \
  -o metaclust_100b_s50_dir \
  --rep-fasta metaclust_100b_reps_dir \
  --sharded-output \
  -s 0.50 --cov 0.80 \
  --checkpoint-dir /lustre/scratch/yclust_ckpt \
  -t 32

# Optional: Prebuild a reusable sharded 5-bit database (.dist_aastore) once (supports arbitrary-P reload!)
mpirun -np 64 --map-by numa --bind-to numa \
  ./build_mpi/yclust makedb \
  -i metaclust_100b.fasta \
  -o metaclust_100b.dist_aastore \
  -t 36 --overwrite

mpirun -np 128 --map-by numa --bind-to numa \
  ./build_mpi/yclust easy-cluster --mpi-sharded-engine \
  -i metaclust_100b.dist_aastore \
  -o metaclust_100b_s70_dir --sharded-output \
  -s 0.70 --cov 0.80 -t 36
```

### 6. Building Official NCBI-Style `ClusteredNR` (`nr_cluster_seq` + Expanded Membership TSV)

To build a production `ClusteredNR` database aligned with NCBI's `nr_cluster_seq` specification (**90% identity, 90% bidirectional length coverage**, zero cluster splitting, curated RefSeq / Swiss-Prot / model-organism functional title prioritization, `Ctrl-A` multi-defline stripping & full accession expansion, and 80-column BLAST+ line wrapping):

```bash
# Step 1: Cluster full NCBI nr at 90% identity & 90% length coverage (single-node or multi-node MPI)
mpirun -np <total_numa_ranks> --map-by numa --bind-to numa \
  ./build_mpi/yclust easy-cluster --mpi-sharded-engine \
  -i nr.fasta \
  -o nr_s90_c90_dir \
  --sharded-output \
  -s 0.90 --cov 0.90 --cov-mode 0 \
  -t <physical_cores_per_numa>

# Step 2: Run standalone post-processor (accepts single TSV or --sharded-output directory directly!)
./build_mpi/yclust_clustered_nr \
  -i nr.fasta \
  -c nr_s90_c90_dir \
  -o nr_cluster_seq.fasta \
  -m nr_cluster_members.tsv \
  --out-summary nr_cluster_summary.tsv \
  -t 64

# Step 3: Build BLAST+ or DIAMOND search database from clean nr_cluster_seq.fasta
makeblastdb -in nr_cluster_seq.fasta -dbtype prot -parse_seqids -out nr_cluster_seq
# or: diamond makedb --in nr_cluster_seq.fasta -d nr_cluster_seq
```

---

## Command-Line Reference

### Subcommands

| Subcommand | Description |
| :--- | :--- |
| `easy-cluster` | End-to-end pipeline from `.fasta` / `.fa.gz` / `.aastore` / `.dist_aastore` to cluster TSV and/or representative FASTA (recommended). |
| `makedb` | Convert a `.fasta` or `.fa.gz` file into a compact 5-bit `.aastore` (single-node) or `.dist_aastore` (MPI `--sharded-db` / multi-rank) directory. |
| `sketch` | Precompute columnar KHF MinHash sketches with anchor positions to a `.sketch` file (single-node workflow). |
| `cluster` | Run streaming LSH + alignment-verified clustering from an existing `.aastore` + `.sketch` pair (single-node workflow). |
| `info` | Inspect compiled SIMD/BMI2 capabilities, adaptive profile parameters, and `.aastore` metadata. |

### `yclust easy-cluster` Options

| Option | Default | Description |
| :--- | :--- | :--- |
| `-i, --input PATH` | *Required* | Input `.fasta` / `.fa.gz` file **or** prebuilt `.aastore` / `.dist_aastore` directory. |
| `-o, --output PATH` | Optional* | Output cluster TSV file path (or output directory path when `--sharded-output` is set; *at least one of `-o` or `--rep-fasta` is required). |
| `--rep-fasta PATH` | Optional* | Output representative FASTA file path (or output directory path when `--sharded-output` is set; wave-streamed with bounded RAM). |
| `--keep-descriptions` | `false` | Preserve FASTA header descriptions when building from FASTA/FASTA.gz for `--rep-fasta`. |
| `-s, --similarity FLOAT` | `0.90` | Minimum sequence identity threshold in `[0.50, 1.00]`. |
| `--cov FLOAT` | `0.80` | Minimum alignment span coverage in `[0.10, 1.00]`. |
| `--cov-mode {0,1,2}` | `0` | Coverage definition: `0` = bidirectional (`query` & `rep`), `1` = shorter/member sequence (enables fragment containment absorption), `2` = representative sequence. |
| `--cluster-mode {0,1,2}` | `0` | `0` = Dynamic Graph Set-Cover (default, highest recall & compactness), `1` = Connected Component (coarse single-linkage), `2` = Longest-First greedy. |
| `--ordered-uf` | `false` | Select the previous ordered Union-Find and its mode-dependent root length test. The default uses deterministic connected components. |
| `--no-uf-root-length-limit` | `false` | Disable the root length test in `--ordered-uf`. The default component algorithm already skips this test. |
| `-t, --threads INT` | `1` | Number of OpenMP worker threads per process (defaults to `1` to prevent oversubscription). |
| `--memory-limit FLOAT` | `32.0` | OpenMP planning budget in GiB for preload, radix partitioning, sketch spilling and edge inheritance. MPI rejects any explicit value. |
| `--storage MODE` | `auto` | OpenMP AAStore policy, one of `auto`, `full` or `disk`. |
| `--final-buffer-mib INT` | `0` | OpenMP budget for decoded final clustering buffers. Zero selects the automatic size. |
| `--tmp-dir PATH` | Output dir | OpenMP scratch directory for temporary AAStore creation and radix-spill sketch files. |
| `--keep-db` | `false` | Retain generated `.aastore` directory when `-i` is a FASTA file. |
| `--mmseqs-tsv` | `false` | Emit `<rep_id>\t<member_id>` (MMseqs2 order) instead of default `<member_id>\t<rep_id>`. |
| `--fast` | `false` | Linear `O(L)` ungapped + single-shift splice validator for `s >= 0.85` (bypasses banded SW DP). |
| `--gpu` | `false` | Enable CUDA Multi-GPU batch banded Smith-Waterman validation (requires `-DYCLUST_ENABLE_CUDA=ON`). |
| `--min-len INT` | `11` | Minimum protein length to sketch (`< min-len` sequences remain singletons). |
| `-k, --kmer-weight INT` | `0` (auto) | Manual k-mer / spaced-seed weight override in `[5, 14]`. |
| `--alphabet-size INT` | `0` (auto) | Manual reduced alphabet override (`12`, `15`, or `20`). |
| `-m, --num-hashes INT` | `0` (auto) | Manual LSH round / hash column override. |
| `--lsh-round-batch {1,2,4,8,all}` | `1` | Experimental OpenMP rounds per component snapshot. `1` retains the original algorithm and `all` groups a whole pass. |
| `--lsh-round-workers INT` | `1` | Maximum concurrent rounds within a batch. `1` processes rounds sequentially. Automatic scheduling (`0`) and limits above `1` require batching. |
| `--radix-bits INT` | `0` (auto) | Manual MSB radix partition bits (`2^b` partitions; auto-scales up to `11` bits = `2,048` partitions). |
| `-b, --blacklist PATH` | None | Optional high-frequency seed blacklist file. |
| `--stream-sketch-rows` | `false` | Process eight sketch columns at a time. MPI keeps blocks in memory. OpenMP can spill to disk. Incompatible with MPI input replication. |
| `--force-64bit` | `false` | Force `64-bit` (`SeqId64`) engine even when `N < 4.29B` (for ultra-scale parity testing). |
| `--mpi-group-size INT` | `0` (auto) | Intra-group size hint for MPI 2D grid collectives (`0` = automatic 1-hop direct RDMA for `P <= 512`, $\lfloor\sqrt{P}\rfloor$ 2D grid for `P > 512`). |
| `--mpi-shm-size INT` | `0` (auto) | Max intra-node shared-memory (`MPI_Win_allocate_shared`) group size (`0` = automatic hardware SMP node via `MPI_COMM_TYPE_SHARED`). |
| `--mpi-replicate-input` | `false` | Share a full input replica per shared-memory group. Required for multi-rank LSH round batching. |
| `--mpi-cache-mib INT` | `4096` | Per-rank budget in MiB for retained remote batches and their indexes, minimum 1. |
| `--mpi-cache-profile` | `false` | Report sequence access and communication counters by rank and stage. Disables bucket overlap. |
| `--mpi-sequence-rma` | `false` | Fetch remote batches using passive MPI reads. Excludes `--mpi-sequence-packed`. Remote access requires `MPI_THREAD_MULTIPLE`. |
| `--mpi-sequence-packed` | Automatic for remote batches | Request packed replies from owners. Specify this flag explicitly for bucket rotation or pruning. Individual misses use MPI RMA. |
| `--mpi-bucket-rotate` | `false` | Interleave LSH payload requests across owners within each transfer window. Requires `--mpi-sequence-packed`. |
| `--mpi-bucket-prune` | `false` | Check metadata and select representatives before requesting remote sequences. Requires `--mpi-sequence-packed`. |
| `--mpi-prefetch` | Automatic for partitioned input | Explicitly enable remote prefetch for compatibility with `--mpi-bucket-on-demand`. |
| `--mpi-push-sequences` | `false` | Include remote 5-bit sequences in canonical bucket transfers. Requires additional memory for the current partition. |
| `--mpi-parallel-buckets` | `false` | Parallelize bucket preparation, parent label queries and packed sequence responses. |
| `--mpi-bucket-on-demand` | Automatic for remote bucket pulls | Enabled by either explicit sequence transport flag. When set separately, requires `--mpi-prefetch`. Excludes `--mpi-push-sequences`. |
| `--mpi-bucket-window-batches INT` | `8` | Prepare 1 to 8 compute batches together on a flat grid. Requires `--mpi-bucket-on-demand`. |
| `--mpi-bucket-overlap` | `false` | Validate the current window during the next on-demand pull. Requires `--mpi-bucket-on-demand`. |
| `--mpi-bucket-profile` | `false` | Report rank-local window, transfer and overlap statistics. Requires `--mpi-bucket-on-demand`. |
| `--mpi-local-cc` | off | Contract verified edges per rank and propagate changes across shared roots. |
| `--mpi-cc-delta-mib` | `0` | Replicate up to this many MiB of root changes per rank at each CC round boundary. Zero disables the feature. |
| `--mpi-basin-weight {members,residues}` | `members` | Distribute whole basins by member count or total amino acids in canonical distributed CC. |
| `--mpi-basin-profile` | `false` | Collect per-rank FinalCluster alignment work and CPU and wall times for each pass. |
| `--mpi-basin-parallel-scan` | `false` | Share medium-basin hub-index queries within a rank, then commit in member order. |
| `--mpi-basin-scalar-first` | `false` | Dispatch scalar fallbacks before SIMD chunks in medium SetCover batches. |
| `--mpi-mega-basin INT` | `32768` | Hub-Canopy stripping threshold for `--mpi-sharded-engine` only. Canonical MPI keeps each basin intact. |
| `--mpi-coordinator` | `false` | Keep the graph and refinement on rank 0, distributing only eligible LSH alignment batches. |
| `--mpi-sharded-engine` | `false` | Select the original distributed heuristic. Required for cascade checkpoints. |
| `--mpi-round-sync` | `false` | Synchronize the sharded algorithm after each round. This alone does not restore CPU equivalence. |
| `--sharded-output` | `false` | Write ordered POSIX shards and a `manifest.txt` per output. Each shared-memory domain writes one shard. Interleaved domains use one shard per rank to preserve record order. |
| `--checkpoint-dir PATH` | None | Save cascade pass checkpoints (with intra-group buddy-rank mirror) after each pass. |
| `--resume` | `false` | Resume distributed cascade from the latest valid pass in `--checkpoint-dir`. |
| `--force-mpi` | `false` | Force MPI distributed execution engine even when `world_size == 1`. |
| `--no-progress` | `false` | Disable interactive terminal progress bars. |

---

## Output Format

RabbitYClust writes one tab-separated line per input sequence:

- **Default (`<member>\t<representative>`)**:
  ```text
  WP_012345678.1	WP_000111222.1
  WP_000111222.1	WP_000111222.1
  ```
- **With `--mmseqs-tsv` (`<representative>\t<member>`)**:
  ```text
  WP_000111222.1	WP_000111222.1
  WP_000111222.1	WP_012345678.1
  ```
- **With `--sharded-output` (MPI directory output for `-o` and `--rep-fasta`)**:
  Each output directory contains `manifest.txt` and files under `group_XXXX/`. Concatenate the `part` entries in manifest order to reproduce the single-file TSV or representative FASTA byte for byte. The `--mpi-shm-size` setting can split one physical node into several shared-memory domains.

---

## Exact Smith-Waterman Accuracy Auditing (`yclust_audit`)

When built with `-DYCLUST_BUILD_BENCHMARKS=ON` (enabled by default), `yclust_audit` evaluates cluster assignments from RabbitYClust, MMseqs2 (`--format mmseqs`), or CD-HIT (`--format cdhit`) against unbanded **Exact Affine-Gap Gotoh Smith-Waterman** (`BLOSUM62`, gap open `-11`, gap extend `-1`):

```bash
./build/yclust_audit \
  -i proteins.fasta \
  -c clusters_s50.tsv \
  -s 0.50 --cov 0.80 --cov-mode 0 \
  --purity-samples 1000000 \
  --recall-queries 2000 \
  --seed 42 \
  -t 64
```

Reported ground-truth metrics include:
- **Member->Rep Purity**: Fraction of non-representative members satisfying exact Smith-Waterman identity & coverage to their assigned representative.
- **Pairwise & Macro Query SW Recall**: Exact-SW homologous pair co-clustering recall across length-stratified queries, broken down across 5 identity bands.
- **Cluster Distribution & Over-Splitting**: Singleton ratio, $N \cdot \text{HHI}$ concentration index, size histogram, and redundant representative rate.
