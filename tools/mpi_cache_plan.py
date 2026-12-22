#!/usr/bin/env python3
"""Read-only capacity estimates for canonical MPI clustering, one rank per node."""

import argparse
import os
from pathlib import Path
import shutil
import struct
from typing import NamedTuple


# DistSeqStore::write_shard_binary writes native uint64_t fields without padding.
HEADER = struct.Struct("=9Q")
OFFSET = struct.Struct("=Q")
MAGIC = 0x5943445348443031
MAX_RANKS = (1 << 22) - 1


class Shard(NamedTuple):
    count: int
    residues: int
    packed: int
    file_bytes: int

    @property
    def arrays(self):
        # Packed data with decoder padding, uint64 offsets and uint16 lengths.
        return self.packed + 16 + 8 * (self.count + 1) + 2 * self.count


def inspect_shard(path, expected):
    def require(ok, message):
        if not ok:
            raise ValueError(f"{path} {message}")

    require(path.is_file(), "is missing or not a regular file")
    with path.open("rb", buffering=0) as f:
        size = os.fstat(f.fileno()).st_size
        header = f.read(HEADER.size)
        require(len(header) == HEADER.size, "has a truncated V1 header")
        magic, n, aa, packed, overflow, names, nb, desc, db = HEADER.unpack(header)
        require(magic == MAGIC, "has an invalid V1 magic number or byte order")
        require(n == expected, f"contains {n} records, manifest lists {expected}")
        require(names in (0, 1) and desc in (0, 1), "has invalid text flags")
        require((names or not nb) and (desc or not db), "has inconsistent text sizes")
        require(overflow <= n and 65535 * overflow <= aa <=
                (n - overflow) * 65534 + overflow * 0xFFFFFFFF, "has invalid residue counts")
        require(5 * aa <= 8 * packed <= 5 * aa + 7 * n and packed <= aa,
                "has an impossible 5-bit payload size")
        index = 8 * (n + 1)
        text = HEADER.size + index + 2 * n + 12 * overflow + packed
        expected_size = text + (names + desc) * index + nb + db
        require(size == expected_size, f"is {size} bytes, expected {expected_size}")

        def endpoints(start, length, label):
            for offset, value in ((start, 0), (start + 8 * n, length)):
                f.seek(offset)
                require(f.read(8) == OFFSET.pack(value), f"has a bad {label} offset at byte {offset}")

        endpoints(HEADER.size, packed, "sequence")
        if names:
            endpoints(text, nb, "name")
        if desc:
            endpoints(text + names * index + nb, db, "description")
        return Shard(n, aa, packed, size)


def inspect_store(directory):
    manifest = directory / "manifest.txt"
    if not manifest.is_file() or not 0 < manifest.stat().st_size < 1 << 31:
        raise ValueError(f"{manifest} is missing or has an invalid size")
    required = ("magic", "num_shards", "total_sequences", "total_residues")
    fields = {}
    entries = []
    seen = set()
    with manifest.open(encoding="utf-8") as f:
        for line_no, line in enumerate(f, 1):
            words = line.split()
            if not words:
                continue
            key = words[0]
            if len(fields) < len(required):
                if key != required[len(fields)] or len(words) != 2:
                    raise ValueError(f"{manifest} line {line_no} expected {required[len(fields)]}")
                fields[key] = words[1]
            elif key == "shard" and len(words) == 4:
                _, rank, count, name = words
                rel = Path(name)
                if int(rank) != len(entries) or not 0 <= int(count) <= 1 << 42:
                    raise ValueError(f"{manifest} line {line_no} has a bad shard order or count")
                if rel.is_absolute() or ".." in rel.parts or rel in seen:
                    raise ValueError(f"{manifest} line {line_no} has an invalid or duplicate shard path")
                seen.add(rel)
                entries.append((directory / rel, int(count)))
            else:
                raise ValueError(f"{manifest} line {line_no} is invalid or duplicated")
    if fields.get("magic") != "YCLUST_DIST_AASTORE_V1" or len(fields) != 4:
        raise ValueError(f"{manifest} has a missing field or invalid V1 magic")
    if not 1 <= len(entries) <= MAX_RANKS or len(entries) != int(fields["num_shards"]):
        raise ValueError(f"{manifest} shard count mismatch")
    shards = [inspect_shard(path, count) for path, count in entries]
    if (sum(s.count for s in shards) != int(fields["total_sequences"]) or
            sum(s.residues for s in shards) != int(fields["total_residues"])):
        raise ValueError(f"{manifest} sequence or residue total mismatch")
    return shards, manifest.stat().st_size + sum(s.file_bytes for s in shards)


def sequence_count(value):
    if value.upper().endswith("B"):
        return int(value[:-1]) * 10**9
    return int(value)


def size(value):
    return f"{value:,} bytes ({value / (1 << 30):,.2f} GiB)"


def plan(args):
    directory = args.directory or args.input
    shards = []
    if directory:
        if args.mean_length is not None:
            raise ValueError("--mean-length is only valid with --sequences")
        shards, disk = inspect_store(directory)
        n = sum(s.count for s in shards)
        aa = sum(s.residues for s in shards)
        packed = sum(s.packed for s in shards)
        ranks = len(shards) if args.ranks is None else args.ranks
    else:
        n, mean, ranks = args.sequences, args.mean_length, args.ranks
        if n <= 0 or mean is None or not 0 < mean <= 0xFFFFFFFF or ranks is None:
            raise ValueError("provide positive --sequences, --mean-length and --ranks")
        aa = round(n * mean)
        # Each sequence starts on a byte boundary, with at most seven padding bits.
        packed = min(aa, (5 * aa + 7 * n) // 8)
    if not 1 <= ranks <= MAX_RANKS or not 1 <= args.mpi_cache_mib <= 0x7FFFFFFF:
        raise ValueError("rank count or cache size outside the supported positive range")
    if args.tmp_dir is not None and not args.tmp_dir.is_dir():
        raise ValueError("--tmp-dir must point to an existing directory")

    peak_count = (n + ranks - 1) // ranks
    if ranks == len(shards):
        peak_count = max(s.count for s in shards)
    if peak_count > 1 << 42:
        raise ValueError("a rank would exceed the 42-bit local ID capacity")
    print(f"Canonical MPI capacity model with {ranks:,} ranks, one rank per node")
    print(f"Input  {n:,} sequences, {aa:,} residues")
    if shards:
        empty = sum(s.count == 0 for s in shards)
        print(f"V1 metadata checked for {len(shards):,} shards including {empty:,} empty")
        print("Only headers, file sizes and offset endpoints checked. Payloads were not scanned.")
        print(f"Manifest and shard files  {size(disk)}")
        print(f"Packed sequences  {size(packed)}")
    else:
        print(f"Raw residue letters only, excluding FASTA headers and wrapping  {size(aa)}")
        print(f"Estimated packed sequences with high padding allowance  {size(packed)}")

    if ranks == len(shards):
        local = shards[0].arrays
        print(f"Largest local input arrays  {size(max(s.arrays for s in shards))}")
    else:
        # Re-sharding uses ordinal slices. Their lengths are unknown from the headers.
        def estimate(count):
            payload = (packed * count + n - 1) // n if n else 0
            return payload + 10 * count + 24

        local = estimate(n // ranks)
        print("Local array estimate assumes evenly distributed sequence lengths.")
        print(f"Estimated arrays for a rank with {peak_count:,} sequences  {size(estimate(peak_count))}")
    cache = (args.mpi_cache_mib << 20) if ranks > 1 else 0
    print(f"Rank 0 local input arrays  {size(local)}")
    print(f"Configured remote cache budget per rank  {size(cache)}")
    print("Default validated CC assuming 64-bit IDs")
    if ranks > 1:
        # Input owners keep exact lengths, local subset ordinals and sketch rows.
        # Parent ownership uses even contiguous slices of pass-local IDs.
        local_count = shards[0].count if ranks == len(shards) else peak_count
        lengths = 4 * local_count
        print(f"  Largest sketch shard, exact lengths  {size(4 * peak_count)}")
        parent_rows = (n + ranks - 1) // ranks
        print(f"  Largest input-owner assignment shard  {size(8 * peak_count)}")
        print(f"  Largest local cascade subset if all survive  {size(8 * peak_count)}")
        print(f"  Largest local SetCover subtree metadata  {size(8 * peak_count)}")
        print(f"  Local active bitmap and rank directory  {size(16 * ((peak_count + 63) // 64))}")
        print(f"  Active IDs on a parent owner if all survive  {size(8 * parent_rows)}")
        print(f"  Final statistics counters per rank, upper bound  {size(8 * parent_rows)}")
        print(f"  Parent and priority arrays per rank, upper bound  {size(12 * ((n + ranks - 1) // ranks))}")
        print(f"  In-memory eight-column block per rank, upper bound  {size(64 * peak_count)}")
        print(f"  Ordered index for one round on the largest shard  {size(16 * peak_count)}")
        print(f"  Owner length index for remote access  {size(4 * peak_count)}")
        lengths += 4 * local_count
    else:
        local_count = n
        lengths = 2 * n
        print(f"  Global compact lengths  {size(lengths)}")
        print(f"  In-memory eight-column block  {size(64 * n)}")
    print(f"  Rank 0 assignments  {size(8 * local_count)}")
    print(f"  Rank 0 cascade active IDs if all survive  {size(8 * local_count)}")
    print(f"  Rank 0 input, cache, lengths and assignments subtotal  {size(local + cache + lengths + 8 * local_count)}")
    print("This subtotal excludes active IDs, metadata, sketch columns, counters, overflow maps,")
    print("graph state, skew, routing, DP, refinement, output and allocator overhead.")
    print("Arrays have different lifetimes. This is not a peak memory estimate.")
    print("MPI keeps sketch blocks in RAM. Allow extra memory for full-column passes.")
    if args.tmp_dir is not None:
        free = shutil.disk_usage(args.tmp_dir).free
        print(f"Available on this host at {args.tmp_dir}  {size(free)}")
        print("Storage snapshot for inputs, outputs and explicit checkpoints.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("directory", nargs="?", type=Path, help="V1 .dist_aastore directory")
    source.add_argument("-i", "--input", type=Path, help="alternative to positional directory")
    source.add_argument("--sequences", type=sequence_count, help="estimated count, e.g. 19B or 39000000000")
    parser.add_argument("--mean-length", type=float, help="mean residues per sequence for estimates")
    parser.add_argument("--ranks", type=int, help="MPI ranks, defaults to the saved shard count")
    parser.add_argument("--mpi-cache-mib", type=int, default=4096, help="remote cache budget per rank (default 4096)")
    parser.add_argument("--tmp-dir", type=Path, help="check free space on this host without writing")
    args = parser.parse_args()
    try:
        plan(args)
    except (OSError, ValueError, OverflowError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
