# P18 MPI LSH on A5000, NR100M at 50% identity

Moving the 192 cached waves in pass 3 to bucket owners saved **133.34 s
end to end (6.85%)**. Both MPI runs matched the full-memory OpenMP reference
on all 73 rounds, all three basin summaries and both output files.
See the [byte comparison](parity.txt) and [shard checks](parts.txt).

| Seconds | Previous MPI `4d72139` | MPI `3babd08` | OpenMP `1213912` |
|---|---:|---:|---:|
| LSH pass 1, 100,000,000 active | 63.939 | 65.907 | 48.943 |
| LSH pass 2, 62,452,681 active | 274.416 | 274.453 | 226.049 |
| LSH pass 3, 38,416,561 active | 577.934 | 442.100 | 362.042 |
| LSH total | 916.615 | 782.779 | 637.369 |
| Final clustering | 1,001.356 | 1,002.804 | 977.944 |
| Total wall | 1,946.302 | 1,812.965 | 1,649.502 |

The [pass times](passes.csv) sum individual round timers. The [program
totals](results.csv) include time outside those timers. Pass 3 took 23.50%
less time, LSH took 14.60% less and final clustering took 1.45 s more.
The remaining gap to the earlier OpenMP run was 163.46 s, including 145.41 s
in LSH.

## What changed

The [previous run](before.txt) routed 224,005,210 candidates to the
coordinator. The [new run](after.txt) evaluated these on their bucket
owners and discarded nine duplicate results before they could affect
clustering. All 816,116,187 logical alignments ran locally. The ranks
shared the same component snapshot for both groups of edges in a wave.
Pass 3 used 192 CC epochs, down from 436. The maximum cumulative command
wait time fell from 173.22 s to 68.56 s. These counters can overlap.

The packed sequence service reported 106.18 GB versus 124.51 GB previously.
The filter stage now includes distributed key selection and cache updates.
Its instrumented MPI send volume rose from 10.52 GB to 22.00 GB. These
metrics cover different payloads. The maximum per-rank RSS was 19.52 GiB
versus 19.53 GiB previously. Scaling across networked hosts remains untested.

## Reproduction and scope

One timed run per build on 23 December 2026 used the same [input, flags
and CPU placement](../p18-resident-a5000-100m/README.md#reproduction).
The MPI runs used GCC 14.2.1, Open MPI 4.1.1, two 36-thread ranks on
separate sockets of a single host and isolated shared-memory domains.
The input AAStore was warm and output went to tmpfs. The comparison uses
the [previous boundary run](../p18-boundary-a5000-100m/README.md) and
the earlier 72-thread full-memory OpenMP run. The verifier read the
shards in manifest order and compared each byte without sorting or
relabeling. Another comparison after preserving the outputs gave the same
digests.

In this run all waves used local DP. Final passes in the identity range
`[0.62, 0.80)` with the root negative cache enabled retain coordinator
replay to preserve SIMD packet boundaries. The 5M-row regression checks
both the 50% local path and the 70% fallback. Local release builds passed
25 MPI and 10 OpenMP tests. Rebuilding OpenMP produced the same executable
SHA-256 as the previous P18 build.
