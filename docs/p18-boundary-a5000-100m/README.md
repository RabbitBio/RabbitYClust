# MPI boundary verification on NR100M at 50% identity

On A5000, processing each multi-hop member on its input owner reduced
boundary verification from **552.150 s to 240.907 s** (2.29×). End-to-end
time fell by **312.212 s (13.82%)**. Both output files matched the
full-memory OpenMP reference byte for byte.

## Measurements

| Time in seconds | Resident MPI `62d9670` | MPI `4d72139` | Earlier OpenMP full `1213912` |
|---|---:|---:|---:|
| Total wall | 2,258.514 | 1,946.302 | 1,649.502 |
| LSH | 916.366 | 916.615 | 637.369 |
| Final clustering | 1,314.933 | 1,001.356 | 977.944 |
| ↳ Three basin passes | 683.087 | 680.214 | 802.399 |
| ↳ Boundary check | 552.150 | 240.907 | 166.117 |
| ↳ Mega-hub rehoming | 79.695 | 80.236 | 9.427 |
| Output | 9.737 | 9.713 | 24.640 |

There was one timed run per version on 23 December 2026. The two MPI runs
used the same [command and input](../p18-resident-a5000-100m/README.md#reproduction),
GCC 14.2.1 and Open MPI 4.1.1. Each ran on one physical host with two
36-thread ranks pinned to separate sockets and separate shared-memory
groups. Input pages were warm, remote batches used a 1 GiB cache per rank
and outputs went to tmpfs. The OpenMP result is an earlier 72-thread
measurement. These timings do not measure scaling across networked hosts.

## What changed

Input owners retain the multi-hop members and their final roots after
path compression. Each rank fetches distinct remote roots in bounded
windows. Length checks, diagonal screening, banded verification and wide
retries all run on the member's owner. The two alignment passes reuse the
same decoded views. Only failures enter the exchange for reclustering.
Hashing the terminal root keeps all failed siblings together across ranks
and windows. Whole groups still need to fit on their assigned rank.

The new [boundary counters](boundary.txt) account for 48,766,458 checked
members. The length gate rejected 225,235, the ungapped check accepted
4,393,095, and 44,148,128 entered banded alignment. There were 3,242,631
wide retries. The two MPI versions performed the same 47,390,759 boundary
alignments and reassigned the same 3,429,536 members.

The largest rank times were 8.083 s for preparing windows, 0.864 s for
length filtering, 132.563 s for verification and 99.397 s for routing,
regrouping and writing assignments. The maxima can come from different
ranks. The regrouping timer includes synchronization during communication.
The stage fetched 11,155,939 records in batches and reported zero bytes
of individual fallback reads. Across the whole program, individual remote
length reads fell from 226,363,813 to 74,656,735 and individual remote
decodes from 36,409,932 to 8,953,556. See [results.csv](results.csv).

## Validation

The [verification report](parity.txt) covers 7, 18 and 48 LSH rounds,
basin and refinement statistics, 100,000,000 TSV assignments and
24,141,048 FASTA records. The verifier compares all output bytes in
manifest order. Run it on directories containing `run.log`, `out.tsv`
and `reps.fa`.

```sh
python3 tools/unified/verify.py "$openmp_reference" "$mpi_run" --similarity 0.50
```

Local Release tests passed in both builds (25 MPI-enabled and 10
OpenMP-only). The small A5000 fixtures also matched an independent OpenMP
executable for both ID widths, including length rejections, wide retries,
singletons and sibling groups of 16 and 17 members.
