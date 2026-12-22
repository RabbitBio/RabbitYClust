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
  - **`0 B/seq` Paged Radix-Spill Sketching**: Automatically activates 8-lane MSB radix-partitioned disk spill (`--stream-sketch-rows`) when in-memory row buffers would exceed `--memory-limit`, keeping sketch RAM flat regardless of sequence count.
  - **Memory planning**. `--memory-limit` guides sequence preload, radix partitioning, sketch spilling and edge retention. Peak process memory also includes task lists and alignment workspaces.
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
Distributed MPI uses its own sequence shards. Omit the OpenMP storage options
when invoking MPI. The default `--storage auto` leaves the MPI transport unchanged.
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

When clustering billions of sequences on bounded-RAM nodes, point `--tmp-dir` to fast local NVMe storage and set `--memory-limit` (in GiB). RabbitYClust automatically activates `64-bit` sequence IDs (`N >= 4.29B`) and `0 B/seq` radix-spill sketching whenever row buffers exceed the memory budget:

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
has its own sort buffers, candidate vectors and edge storage. The memory
limit for preloading sequences does not bound all of this scratch space.

Batching evaluates the early stop rule at batch boundaries using the mean
merge yield per round. The total round count can therefore change. The
round number in the log is the last zero-based index in the batch. The
grouping timer measures wall time, while the overlapping filter and align
timers report mean worker contributions per concurrent group. Streaming
sketch time is included in the grouping timer. Set `YCLUST_OMP_DP_METRICS=1`
for LSH kernel cell counts during CPU diagnosis. This adds instrumentation
overhead. See [the A5000 experiments](tools/route_b/README.md).

**Experimental MPI input replication.** Add `--mpi-replicate-input` to a
multi-rank CPU `easy-cluster` run to share one complete packed sequence
database per node (P11.0). With the default batch size of 1, this retains
distributed bucket processing. With B2, B4, B8 or B-All, ranks work on
different LSH rounds (P11.1). For example, these two commands select B4
with four rounds in each full batch.

```bash
./build/yclust easy-cluster -i proteins.fa -o omp.tsv -s 0.90 -t 18 \
  --lsh-round-batch 4 --rep-fasta omp.fa
mpirun -np 4 ./build-mpi/yclust easy-cluster -i proteins.fa -o mpi.tsv -s 0.90 -t 18 \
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

The input replica includes offsets, compact lengths, overflow records and
packed residues. It must fit the per-node `--memory-limit` in GiB (32 by
default). Allow additional memory for the original input shards during
transfer and for per-rank sketches, snapshots, caches and working buffers.
Check the capacity of the MPI shared-memory backing store. On one node
the original shared mapping can be reused. The output writer still needs
sequence names. P11.1 keeps cascade coordination and the direct assignment
table on rank 0. Neither path can split a single replica across nodes.

Replication requires the default MPI engine, CC and edge validation. It
excludes GPU execution, forced row spill and remote cache, push and bucket
fetch flags. MPI round batching also excludes row-spilled sketches,
`--mpi-parallel-buckets`, `--mpi-cc-delta-mib` and
`--mpi-basin-weight residues`. The default MPI path below is unchanged.

Default CPU-only MPI uses the same sketch schedule, bucket validation rules, deterministic connected components (CC) and refinement tiers as OpenMP. With multiple ranks and edge validation enabled, each input owner sketches its active records. Each hash-range owner constructs complete buckets and filters candidates. Rank 0 drives the pass and wave boundaries. The ordered Union-Find control and runs with edge validation disabled keep the coordinator's bucket generator.

| Stage | Work done on multiple ranks | State on rank 0 |
|---|---|---|
| Input and output | Contiguous input shards, local lengths and ordered writers | Global ordinal directory and random sequence access |
| Sketch and LSH | Active subsets, sketch columns, bucket routing, pivot selection, filtering and banded alignment | Profile and wave schedule. Global DP task lists and cache replay only on the fallback path |
| Components | Contiguous parent shards, accepted edges, distributed inheritance selection for locally aligned waves and round-end pointer jumping | One local shard, inheritance budget and fallback SW results |
| FinalCluster | Grouping, whole-basin scheduling, cascade subtree metadata, seed edges and refinement | Local root descriptors, a compressed size distribution and one worker queue |
| Cascade and output | Direct assignments, stable active IDs, path compression and final cluster counts | One local shard, schedule samples and bounded assignment windows |
| Boundary, Slide and MegaHub | Batched alignments and retries on the in-memory path | Candidate scans, priority resolution and cross-basin updates |

**Bucket ownership.** The global active count determines the sketch layout, length and position phases, partition count and validation waves. Each partition routes records by contiguous ranges of the full band key. Each bucket owner sorts by active ID and selects the common pivots before splitting very large buckets. A prefix sum of counts by original bucket length reconstructs the OpenMP work order without gathering the bucket contents. The `Sketch rows on workers` and `LSH buckets on workers` lines count active rows per pass and validation spans after splitting.

Each rank owns a contiguous range of parent labels. The `Parent shard on rank 0` line identifies the shared or message path. Bucket owners resolve parent labels in a shared MPI window or exchange batches of requests with the owners. Use `--mpi-shm-size 1` to exercise the message path on a single host.

**Bucket-local DP.** Each pass uses the global active count. With at least 50,000,000 active sequences, one hash per band, one validation wave per partition and both negative caches disabled, OpenMP runs the original tasks without deduplication. MPI can then run those tasks on their bucket owners. They preserve query direction, diagonal hints and duplicate tasks. Owners generate tasks from groups of up to 524,288 bucket entries, keeping each span intact, and align up to 262,144 pairs per SIMD batch. A group can produce more tasks than entries. Each owner keeps its accepted edges until the whole wave finishes against the same component snapshot.

Owners commit ungapped edges first and DP edges second. Every verified pair participates in CC. Only the edges passed on to FinalCluster are subject to the inheritance budget. If the limit falls inside a batch, ranks use global radix histograms to select the exact OpenMP prefix, including packed sort keys and their tie breaks. The task list, alignment results and crossing batch stay distributed.

**Cache consistency.** If any condition fails, including when a later pass falls below the threshold, workers return to the existing replay path. Workers consult a frozen snapshot during a validation wave. On one shared-memory node they share a read-only copy when space permits. Otherwise they request matching negative-cache entries in batches. Rank 0 replays deferred updates by global bucket position and local update number. DP deduplication and the cache update limit apply to the whole wave. A layout-sensitive SIMD batch stays on rank 0 when regrouping could affect a later cache decision.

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

Each basin worker sends changed assignments to the input owners. A run without FinalCluster uses the canonical CC roots directly. At the end of the cascade, the owners follow the links to their terminal roots. Only members whose first link differs from their terminal root enter boundary verification. The coordinator reads these pairs in windows of at most 524,288 records. Refinements commit updates between dependent decisions. Input owners supply the final assignments to the ordered writers. The `Active shard on rank 0` and `Assignment shard on rank 0` lines show local and global record counts.

**Memory and scale.** For A active sequences on P ranks, a CC owner holds at most ceil(A/P) parents, one 32-bit priority per local vertex and, in a subset pass, one original ordinal per local vertex. Flattening temporarily uses a second local parent shard. The original-ordinal mapping is released with the parents. Each input owner stores one assignment ID per local input record and at most one active ID per record. Actual input cuts can be uneven. Shared pages may appear in the resident memory totals of multiple processes.

**FinalCluster scheduling.** Each non-root member goes to its root's owner. That owner keeps one descriptor per local non-singleton root. For M members in non-singleton basins, ranks exchange a histogram for sizes through roughly sqrt(M) and the sparse set of larger sizes. The histogram also gives exact size quantiles and top-five values. An exclusive prefix per size orders ties by root across parent ranges. Every rank computes the same largest-first assignment to the least-loaded rank, with rank ID breaking ties. Repeated sizes on other shards can be skipped in bulk. Global scheduling state uses O(sqrt(M) + P) words per rank in addition to local jobs and members.

The owners send member lists directly to the assigned ranks. Later SetCover passes aggregate weights and length bounds by original root ID across ranks, then fetch only the metadata for the assigned members. Bound MPI workers use their full OpenMP team on one large basin at a time for the ordinary 16,384-member tier. This avoids overlapping core bindings from several concurrent teams. Fast graph mode retains its lower tier threshold and concurrent batching. Each basin stays intact, and assignment updates go back to the input owners.

Rank 0 still holds refinement work lists, including sorted boundary candidates and the surviving representative list during optional consolidation. On the replay path it also holds the wave's DP tasks and ordered cache updates and handles any inheritance cutoff. A single large bucket or basin must fit on its owner. The owner may receive a skewed share of children before scheduling. Individual basin lengths and optional consolidation slots are limited to 32 bits. Single-rank, coordinator, ordered UF and unvalidated paths retain the CPU cascade tables.

**Reading MPI diagnostics.** `[MPI] Bucket DP` counts local waves, local raw tasks, local DP successes and raw tasks gathered for replay. Deduplication can reduce the number of alignments actually run on the replay path. `[MPI metrics]` reports per-stage work, largest single batch, maximum-to-mean work ratio, median and maximum rank time, and rank 0 and maximum per-rank payloads. For `LocalDP`, `max_batch_work` counts pending tasks in a generation group before SIMD batching. `CoordinatorDP` covers distributed alignment batches launched by rank 0.

Stage times exclude nested stages. MPI times cover transfer and blocking in timed calls. `CommandWait` covers workers waiting in command broadcasts. Byte totals cover instrumented inter-rank payloads, including intermediate routing hops. They exclude self copies, control metadata, uninstrumented exchanges and storage reads. Use network counters for wire traffic. `peak_rss_kib_by_rank` records each process's lifetime high-water mark through final assignment, before output writing. Shared pages can appear in several ranks.

`BasinSchedule` counts descriptors on root owners. `Basin` counts members after assignment and measures the remaining grouping, routing and update work outside nested stages. `BasinPrepare` counts input IDs offered to the remote sequence loader. `BasinCompute` measures local refinement and counts banded alignments. `[MPI] Giant basins` reports the first tier's count, members, alignments, per-rank maxima and longest rank time for each pass with such basins. Equal member counts can still yield different compute times.

#### Comparing basin costs

The default `--mpi-basin-weight members` uses the number of members. The experimental `--mpi-basin-weight residues` sums the current pass's amino-acid lengths in 64 bits. Both options require at least two ranks, canonical validated CC and FinalCluster. Residue weighting restores original CC priorities after each round of competing hooks and sends one length with each child. It uses a separate cost histogram, with O(sqrt(R) + P) shared scheduling state per rank for R residues and P ranks. Local work lists still follow the same cardinality tiers and root tie order. Both schedules keep each basin intact.

Two independent switches change work sharing within a rank during medium-basin graph SetCover. Both are off by default and require dynamic SetCover in canonical distributed CC with FinalCluster. They preserve each basin's owner, hub selection order and result indices. Neither switch changes the giant or micro tiers.

- `--mpi-basin-parallel-scan` lets workers query an already constructed hub index for consecutive ranges of members. Each range writes its own results. The owner joins the tasks and appends them in member order before deduplication. A basin can use up to two ranges per worker, with at least eight members and about 8,192 residues on average per range. Small scans stay serial. Each worker reuses its own additional scratch across the medium tier.
- `--mpi-basin-scalar-first` dispatches scalar fallbacks in descending estimated DP cell count before handing out existing SIMD chunks. Workers can start those chunks while other workers complete scalar alignments. This only affects the initial and residual batches, and keeps the original SIMD packet composition for a given task array.

Add `--mpi-basin-profile` to either run to print one `[MPI basin]` line per rank per pass. Compare identical inputs, parameters and bindings. Repeat with profiling off for performance measurements. The profile adds timers and counters in the alignment kernels, plus a post-refinement length scan and a gather. The scan may cause extra file reads on file-backed runs.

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

# Run on the host that will serve as rank 0. Use the same scratch path as the job.
python3 tools/mpi_cache_plan.py /shared/input.dist_aastore \
  --ranks "$P" --mpi-cache-mib 4096 --tmp-dir /local/nvme

mpirun -np "$P" ./build_mpi/yclust easy-cluster \
  -i /shared/input.dist_aastore -o /shared/clusters.tsv \
  --tmp-dir /local/nvme --mpi-cache-mib 4096 \
  -s 0.90 --cov 0.80 --cov-mode 0 --cluster-mode 0 -t "$T"
```

Use `--keep-descriptions` at both build and clustering time if representative FASTA descriptions are needed. Each rank still loads its own compressed slice into RAM. Building the archive skips the extra shared-memory copy. For multiple ranks per node, allow for both heap and shared copies during clustering startup, or use `--mpi-shm-size 1` to disable sharing.

`--mpi-cache-mib` sets the per-rank budget for remote sequence payloads and their indexes in canonical MPI (default 4096 MiB, minimum 1). Local and shared-memory records always take precedence. **By default**, when the largest possible remote set fits, the coordinator receives its missing shards and workers pull records for each work unit. Above that limit the default path requires a shared `.dist_aastore`.

**Experimental sharded input with MPI RMA.** Add `--mpi-sequence-rma` to keep
each packed shard on its owner and read remote sequences in bounded batches.
This skips the coordinator copy even on small inputs and accepts ordinary
AAStore input. Add `--mpi-bucket-overlap` to prefetch during verification.
See [P13 configuration and memory accounting](docs/p13-sequence-rma.md)
for requirements and how to distinguish logical RMA traffic from NIC traffic.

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

The sender transfers records before singleton removal and root pruning. The receiver retains the current radix partition's messages and lookup index across all filter waves. **Budget this extra memory separately from `--mpi-cache-mib`.** Peak memory depends on actual bucket skew. `[MPI] Bucket push` reports cumulative pushed records and compressed bytes across rounds, excluding metadata, framing and relay hops. Compare `Partition`, `Filter` and `LocalDP` together. Coordinator DP replay, FinalCluster and boundary checks still use the normal sequence source and may read the shared archive.

**Optional file-backed prefetch.** By default the full file-backed budget goes to page caching. Use `--mpi-prefetch` to reduce shared-file reads at the cost of additional MPI traffic and synchronization. This option affects only the file-backed path. About one quarter of the budget then goes to file pages. Ranks use the remainder for prepared sequence batches, including IDs, lengths, offsets and packed data. They request exact lengths from input owners before fetching the 5-bit records that fit. Bucket filtering and eligible LSH replay divide large working sets using the global mean record size. An entire bucket span stays together. Records outside the prepared set, including any oversized records, are available through file pages. When combined with `--mpi-push-sequences`, bucket filtering skips prefetch and other phases retain their usual prefetch behavior.

**Parallel bucket preparation (P8).** Use `--mpi-parallel-buckets` to split sorted records at key boundaries and process runs in parallel. The rank assembles the resulting spans in key order. Flat parent labels can be requested directly by owner, while later partitions still follow parent chains. Up to 16 threads per rank can prepare packed sequence replies. Allow extra memory for the partition's run descriptors, labels and lengths.

**Packed sequence requests (P13 and P16).** Use `--mpi-sequence-packed --mpi-bucket-overlap` to prefetch compressed replies during bucket verification. Add `--mpi-bucket-window-batches 1` for one compute batch per window, and independently add `--mpi-bucket-rotate` to stagger requests across owners. See [sharded sequence access](docs/p13-sequence-rma.md#packed-replies) for memory bounds, shared-memory behavior and timing.

**On-demand bucket transfer (P9).** Use `--mpi-prefetch --mpi-bucket-on-demand` without `--mpi-push-sequences`. With a file-backed cache, ranks exchange metadata first, discard singletons and redundant roots, then request distinct remote records for the surviving spans. Exact compact lengths avoid a separate length query. If any rank needs a full length or a span exceeds the fast path's batch limit, all ranks use ordinary prefetch for that batch. Shared input and resident caches keep their usual path. The startup line reports whether on-demand transfer is active.

On a single MPI group, each 8-byte request carries the owner's local sequence ID and the exact residue count. The owner verifies the count and packed size. The requester computes the byte offsets in advance and receives the reply directly into the packed batch. A mismatch stops all ranks before they exchange the reply. Multiple MPI groups keep their existing relay protocol.

Use `--mpi-bucket-window-batches 1` to prepare one compute batch at a time. The default of 8 allows one transfer window to cover up to eight consecutive compute batches from the same filtering wave. The original compute batch boundaries and the order of CC updates are preserved. A window can contain multiple transfers if the record count or byte limit binds. For P ranks on a flat grid, each requester takes at most 8,388,608 / P records and 1 GiB / P bytes per transfer (also capped at 512 MiB, or 128 MiB for a single batch). A multi-group grid uses one compute batch per window. The cache budget still controls retained data. Account separately for transient request arrays, previous indexes and owner-side packing buffers. Up to 256 MiB of reply scratch can be reused per rank.

In the `Bucket pull` log, `windows` counts collective preparations, including those that require the ordinary length protocol. `waves` counts transfers with known lengths. `fallback_batches` counts windows that use ordinary prefetch. Sequences excluded by the cache budget can still be read from file pages. The active protocol is logged as `known-length` or `relay`.

**Optional bucket overlap (P10).** Add `--mpi-bucket-overlap` to the P9 options to validate one window while pulling the next. After parallel request preparation, the MPI initialization thread progresses nonblocking request and reply exchanges. With `--mpi-parallel-buckets`, each rank reserves one thread per 16 cores for progress and packing, rounded down and clamped to 1–4 threads. Otherwise only the primary handles transfers. The remaining threads run validation and eligible local DP. Both slots share the original prefetch budget. If any rank cannot fit both windows, all ranks finish the current one before preparing the next with the full budget. `drained` counts these retries and those needed for full lengths. Short waves may contain only a single window and offer no overlap. The last window drains before edge commits, negative-cache replay or a new wave. Use close binding with one OpenMP place per core.

The pipeline needs a flat grid, file-backed on-demand pulls, at least two threads per rank and MPI thread support of at least `MPI_THREAD_FUNNELED`. Other configurations and `--mpi-cache-profile` use synchronous execution. A window requiring the full length protocol takes the synchronous fallback. Both P10 flags default to off.

With `--mpi-bucket-profile` each rank contributes one timing summary. `enabled` indicates eligibility, `launched` counts windows dispatched to the worker and `overlapped` counts positive intersections with the next fetch. `worker_dp_tasks` excludes synchronous tail work. `fetch_s` includes planning, request exchange, packing and direct receive into the final buffer. `wait_s` is the subset spent inside explicit nonblocking MPI waits. `gate_s` separately measures the collective that checks for remaining work. `overlap_s` measures the intersection of fetch and verification intervals on the same rank. `exposed_s` is the remainder of fetch time. Fetch and MPI timing can overlap LocalDP. Compare end-to-end wall times to assess actual speedup.

These options require canonical distributed CC, validated edges and at least two MPI ranks. Pass the same options to every rank. The `[MPI buckets]` lines report cumulative time by rank for each step. The maximum can come from a different rank for each step. `Bucket pull` bytes are included in `Sequence prefetch`, while `Bucket push` bytes are additional. These counters measure compressed sequence payloads and exclude protocol overhead.

The log lists capacities, prefetch counts and compressed payload bytes, and total bytes returned by cache reads. Repeated reads may hit the kernel page cache. Measure both traffic and shared storage loads on a pilot run. `--memory-limit` separately governs the CPU pipeline's logical preload mode and sketch spilling. Neither setting caps process RSS. Local shards, the shard directory, file handles, temporary request and relay buffers, thread workspaces, graph state, output headers and the kernel page cache have separate costs.

Before a database is available, `python3 tools/mpi_cache_plan.py --sequences 19B --mean-length 300 --ranks 32` gives an illustrative estimate assuming one rank per node. Replace the example mean and rank count. Check rank 0 memory and temporary disk independently. The planner models 64-bit IDs and a full eight-lane spill block. It cannot predict the graph, allocator or filesystem peak.

Use `--mpi-coordinator` as a control to distribute only LSH alignments. The original `--mpi-sharded-engine` is a separate distributed heuristic with its own candidate selection, refinement and checkpoint support. It may produce different clusters and cannot be combined with `--mpi-coordinator`, `--ordered-uf` or `--no-uf-root-length-limit`. The independent `--sharded-output` option controls file organization.

Run `python3 tests/test_mpi_parity.py --cpu build/yclust --mpi build_mpi/yclust --mpirun-args='--oversubscribe --bind-to none'` to compare the two builds. Add `--fasta input.fa --output validation` to retain logs and files for a real input. The test checks per-round counters and SHA-256 digests of the raw TSV and representative FASTA, including record order. The CTest target `ParallelSortMargins` checks for lost or repeated records at parallel sort block boundaries.

Use `--multi-wave-only` separately for the synthetic 5M-row cache test. For a larger opt-in regression use `--local-dp-only --threads 4` with the same two builds. It generates 50,196,608 records, runs OpenMP and four MPI ranks with 64-bit IDs, and checks that both passes use bucket-local DP, including the second pass at exactly 50,000,000 rows. Allow several GiB of temporary disk space.

A single unsplit bucket or basin is limited to 4,294,967,295 records by its 32-bit count even when sequence IDs use 64 bits. The default CPU and distributed paths reject larger groups before casting their sizes.

#### Profiling remote sequence traffic

Use `--mpi-cache-profile` on a canonical run with at least two ranks. The
flag also works on the shared-memory and resident paths. Use the same
build without the flag for timing. Counters, hashing and reporting have
measurable overhead. Keep one complete stderr log per run.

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

Remove `--mpi-shm-size 1` for the normal hardware topology. Check the input
and cache log lines to distinguish shared, resident and file-backed runs.
Only file-backed runs use `--mpi-prefetch`. Keep the same sharded database,
rank count and binding when comparing budgets. Record separate storage and
network counters for a multi-node deployment.

The file cache maps payload pages separately from metadata. If metadata
exceeds its page budget and all compact length pages fit in half of that
budget, each compact length page gets a dedicated slot. The remaining
metadata slots cover offsets and overflow records. Pages are still filled on
demand. This policy keeps repeated length lookups from evicting one another
through offset reads without increasing the configured page budget.

- `[MPI cache]` counts length requests and decodes at the ordinal source.
  Direct reads on input owners outside that interface, including parts of
  sketching, are outside its scope. Remote means outside the local and
  shared-memory shards, even if a prior transfer made the record resident.
  `remote_bytes` and `file_bytes` count the 5-bit records consumed by decodes,
  including repeated access. Length-only requests do not add payload bytes.
- `requested` counts remote IDs admitted to each preparation list, `clipped`
  counts those skipped at the list limit, and `unique` sums exact per-list
  deduplicated counts. `fetched` and `fetched_bytes` count records retained by
  the optional file-backed prefetcher. Resident worker pulls also generate
  traffic. The two `est_remote_*` fields use 4,096 HyperLogLog registers per
  rank, stage and access type. Stage totals sum rank estimates, so an ID
  accessed by two ranks contributes to both.
- `page_hits`, `page_fills` and `page_bytes` include the index-page subset
  reported as `index_*`. A hit refers to one 1 KiB cache page lookup. The
  last page of a shard can be shorter. File reads may hit the OS cache.
  `opens` counts successful file handle replacements including first opens.
  Startup probes count in Other. The optional basin profiler's extra length
  scan has its own ProfileScan stage.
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
| `--memory-limit FLOAT` | `32.0` | Memory budget in GiB governing sequence preload, MSB radix partitioning, sketch spilling, and LSH edge inheritance. |
| `--storage MODE` | `auto` | OpenMP AAStore policy, one of `auto`, `full` or `disk`. |
| `--final-buffer-mib INT` | `0` | Combined budget for decoded final clustering buffers. Zero selects the automatic size. |
| `--tmp-dir PATH` | Output dir | Scratch directory for temporary `.aastore` creation (when input is FASTA) and radix-spill sketch files. |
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
| `--stream-sketch-rows` | `false` | Force `0 B/seq` 8-lane paged radix-spill sketching regardless of sequence count. |
| `--force-64bit` | `false` | Force `64-bit` (`SeqId64`) engine even when `N < 4.29B` (for ultra-scale parity testing). |
| `--mpi-group-size INT` | `0` (auto) | Intra-group size hint for MPI 2D grid collectives (`0` = automatic 1-hop direct RDMA for `P <= 512`, $\lfloor\sqrt{P}\rfloor$ 2D grid for `P > 512`). |
| `--mpi-shm-size INT` | `0` (auto) | Max intra-node shared-memory (`MPI_Win_allocate_shared`) group size (`0` = automatic hardware SMP node via `MPI_COMM_TYPE_SHARED`). |
| `--mpi-cache-mib INT` | `4096` | Per-rank remote sequence cache budget in MiB for canonical MPI. Includes file pages and retained prefetch batches. |
| `--mpi-sequence-rma` | `false` | Publish local sequence shards for passive MPI reads. Enables on-demand bucket prefetch and requires MPI thread level MULTIPLE when remote access is needed. |
| `--mpi-sequence-packed` | `false` | Request compressed sequence batches from owners. Enables on-demand prefetch and uses MPI RMA for individual misses. Requires MPI thread level MULTIPLE and excludes `--mpi-sequence-rma`. |
| `--mpi-bucket-rotate` | `false` | Interleave LSH payload requests across owners within each transfer window. Requires `--mpi-sequence-packed`. |
| `--mpi-prefetch` | `false` | Fetch remote records from their MPI owners within the file-backed cache budget. Benchmark against page caching on the target filesystem. |
| `--mpi-push-sequences` | `false` | Include remote 5-bit sequences in canonical bucket transfers. Requires additional memory for the current partition. |
| `--mpi-parallel-buckets` | `false` | Parallelize bucket preparation, parent label queries and packed sequence responses. |
| `--mpi-bucket-on-demand` | `false` | Fetch surviving bucket members using known lengths when the cache is file-backed. Requires `--mpi-prefetch` and excludes `--mpi-push-sequences`. |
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
