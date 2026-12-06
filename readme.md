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
- **True `10B–30B` Ultra-Scale Architecture**:
  - **Runtime Dual-Width IDs**: Zero-overhead `32-bit` (`uint32_t`) execution below `4.29B` sequences, automatically promoting to `64-bit` (`uint64_t`) above `4,294,967,294` sequences (or via `--force-64bit`).
  - **`0 B/seq` Paged Radix-Spill Sketching**: Automatically activates 8-lane MSB radix-partitioned disk spill (`--stream-sketch-rows`) when in-memory row buffers would exceed `--memory-limit`, keeping sketch RAM flat regardless of sequence count.
  - **Bounded Memory Lifecycle**: `--memory-limit` strictly bounds sequence preload, MSB radix sort partitions, LSH verified-edge inheritance, compact basin maps, and wave-streamed TSV output.
- **20,000-Node Supercomputer MPI Distributed Engine (`-DYCLUST_ENABLE_MPI=ON`)**:
  - **2D Topology-Aware Grid Collectives (`MpiGrid`)**: Replaces flat `MPI_Alltoallv(MPI_COMM_WORLD)` ($O(P^2)$ queue pairs) with bounded $\approx \sqrt{P} \times \sqrt{P}$ `col_comm` + `row_comm` sub-communicators (supporting arbitrary/prime rank counts $P$ and automatic `> 1 GiB` chunking against 32-bit MPI count overflow).
  - **Block-Epoch Member-Stationary LSH & 2D Relay Pivot Pull**: Batches LSH rounds into `<= 4` coarse supersteps, prunes singletons and geometric overhangs on `32 B` metadata with zero sequence movement, and keeps member sequences 100% stationary in local 5-bit RAM (`~1.1 GB/node` at `100B / 20,000` nodes) while pulling deduplicated 5-bit pivots via intra-group relays.
  - **Two-Regime Distributed `FinalCluster` + Collective `MPI-IO` + Checkpointing**: Combines `MPI_Bcast` Hub-Canopy parallel stripping for mega-basins (`--mpi-mega-basin`) with LPT bin-packed Sparse-Graph Dynamic Set-Cover for normal basins, collective `MPI_File_write_at_all` single-file or `--sharded-output` export, and per-cascade `--checkpoint-dir` / `--resume` fault tolerance.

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

Build artifacts produced in `build/`:
- `yclust`: Main CLI executable (`makedb`, `easy-cluster`, `sketch`, `cluster`, `info`)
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

### 5. Distributed Multi-Node & Supercomputer MPI Clustering (`1B–100B+`)

When built with `-DYCLUST_ENABLE_MPI=ON`, `yclust` runs as an `MPI + OpenMP` hybrid engine supporting up to **`4,194,303` MPI ranks** (`22-bit` shard header × `42-bit` `4.40T` local sequences/rank). For multi-socket / multi-NUMA supercomputer nodes, spawn **1 MPI rank per NUMA domain** and set `-t` to the core count of each NUMA domain (note: `-t` defaults to `1` when omitted to prevent silent thread oversubscription):

```bash
# Slurm (srun): e.g. 4 NUMA domains/node x 32 OpenMP threads/NUMA across N nodes (0 temp files on Lustre/GPFS!)
srun --nodes=N --ntasks-per-node=4 --cpus-per-task=32 --cpu-bind=ldoms \
  ./build_mpi/yclust easy-cluster \
  -i metaclust_100b.fasta \
  -o metaclust_100b_s50.tsv \
  --rep-fasta metaclust_100b_reps.fasta \
  -s 0.50 --cov 0.80 \
  --checkpoint-dir /lustre/scratch/yclust_ckpt \
  -t 32

# OpenMPI (mpirun): 1 MPI rank per NUMA domain, bound to NUMA cores
mpirun --map-by ppr:1:numa --bind-to numa ./build_mpi/yclust easy-cluster \
  -i metaclust_100b.fasta \
  -o metaclust_100b_s50.tsv \
  -s 0.50 --cov 0.80 \
  -t 32

# Optional: Prebuild an MDS-safe hierarchical sharded 5-bit database (.dist_aastore) once
mpirun --bind-to none -np 64 ./build_mpi/yclust makedb \
  -i metaclust_100b.fasta \
  -o metaclust_100b.dist_aastore \
  -t 64 --overwrite
```

---

## Command-Line Reference

### Subcommands

| Subcommand | Description |
| :--- | :--- |
| `easy-cluster` | End-to-end pipeline from `.fasta` / `.fa.gz` or `.aastore` directory to cluster TSV and/or representative FASTA (recommended). |
| `makedb` | Convert a `.fasta` or `.fa.gz` file into a compact 5-bit `.aastore` database directory. |
| `sketch` | Precompute columnar KHF MinHash sketches with anchor positions to a `.sketch` file. |
| `cluster` | Run streaming LSH + alignment-verified clustering from an existing `.aastore` + `.sketch` pair. |
| `info` | Inspect compiled SIMD/BMI2 capabilities, adaptive profile parameters, and `.aastore` metadata. |

### `yclust easy-cluster` Options

| Option | Default | Description |
| :--- | :--- | :--- |
| `-i, --input PATH` | *Required* | Input `.fasta` / `.fa.gz` file **or** prebuilt `.aastore` directory. |
| `-o, --output PATH` | Optional* | Output cluster assignment TSV path (*at least one of `-o` or `--rep-fasta` is required). |
| `--rep-fasta PATH` | Optional* | Output FASTA path for non-redundant cluster representative sequences. |
| `--keep-descriptions` | `false` | Preserve FASTA header descriptions when building from FASTA/FASTA.gz for `--rep-fasta`. |
| `-s, --similarity FLOAT` | `0.90` | Minimum sequence identity threshold in `[0.50, 1.00]`. |
| `--cov FLOAT` | `0.80` | Minimum alignment span coverage in `[0.10, 1.00]`. |
| `--cov-mode {0,1,2}` | `0` | Coverage definition: `0` = bidirectional (`query` & `rep`), `1` = shorter/member sequence (enables fragment containment absorption), `2` = representative sequence. |
| `--cluster-mode {0,1,2}` | `0` | `0` = Dynamic Graph Set-Cover (default, highest recall & compactness), `1` = Connected Component (coarse single-linkage), `2` = Longest-First greedy. |
| `-t, --threads INT` | `1` | Number of OpenMP worker threads per process (defaults to `1` to prevent oversubscription). |
| `--memory-limit FLOAT` | `32.0` | Memory budget in GiB governing sequence preload, MSB radix partitioning, sketch spilling, and LSH edge inheritance. |
| `--tmp-dir PATH` | Output dir | Scratch directory for temporary `.aastore` creation (when input is FASTA) and radix-spill sketch files. |
| `--keep-db` | `false` | Retain generated `.aastore` directory when `-i` is a FASTA file. |
| `--mmseqs-tsv` | `false` | Emit `<rep_id>\t<member_id>` (MMseqs2 order) instead of default `<member_id>\t<rep_id>`. |
| `--fast` | `false` | Linear `O(L)` ungapped + single-shift splice validator for `s >= 0.85` (bypasses banded SW DP). |
| `--gpu` | `false` | Enable CUDA Multi-GPU batch banded Smith-Waterman validation (requires `-DYCLUST_ENABLE_CUDA=ON`). |
| `--min-len INT` | `11` | Minimum protein length to sketch (`< min-len` sequences remain singletons). |
| `-k, --kmer-weight INT` | `0` (auto) | Manual k-mer / spaced-seed weight override in `[5, 14]`. |
| `--alphabet-size INT` | `0` (auto) | Manual reduced alphabet override (`12`, `15`, or `20`). |
| `-m, --num-hashes INT` | `0` (auto) | Manual LSH round / hash column override. |
| `--radix-bits INT` | `0` (auto) | Manual MSB radix partition bits (`2^b` partitions; auto-scales up to `11` bits = `2,048` partitions). |
| `-b, --blacklist PATH` | None | Optional high-frequency seed blacklist file. |
| `--stream-sketch-rows` | `false` | Force `0 B/seq` 8-lane paged radix-spill sketching regardless of sequence count. |
| `--force-64bit` | `false` | Force `64-bit` (`SeqId64`) engine even when `N < 4.29B` (for ultra-scale parity testing). |
| `--mpi-group-size INT` | `0` (auto) | Intra-group size hint for 2D MPI grid collectives (`0` = automatic $\lfloor\sqrt{P}\rfloor$). |
| `--mpi-mega-basin INT` | `250000` | Basin size threshold above which MPI switches to parallel `MPI_Bcast` Hub-Canopy stripping. |
| `--mpi-round-sync` | `false` | Synchronize Union-Find after every individual LSH round instead of progressive `[1, 1, 2, 4, 8, 8, ...]` supersteps. |
| `--sharded-output` | `false` | Write hierarchical sharded `group_XXXX/part_YYYYYY` outputs instead of single collective `MPI-IO` file. |
| `--checkpoint-dir PATH` | None | Save cascade pass checkpoints (with intra-group buddy-rank mirror) after each pass. |
| `--resume` | `false` | Resume distributed cascade from the latest valid pass in `--checkpoint-dir`. |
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
