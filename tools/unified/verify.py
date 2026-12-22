#!/usr/bin/env python3
"""Compare NR100M full-memory OpenMP with disk OpenMP or local-CC MPI.

Each directory contains run.log, out.tsv and reps.fa. MPI shards are read
in manifest order without creating a concatenated copy. Use --no-progress
when benchmarking so the log retains one line per round.
"""

import argparse
import hashlib
from pathlib import Path
import re
import sys


def require(ok, message):
    if not ok:
        raise ValueError(message)


def matches(text, pattern, count, where):
    rows = re.findall(pattern, text)
    require(len(rows) == count, f"{where}: expected {count} matches for {pattern}, got {len(rows)}")
    return rows


def check_pass(text, active, mpi, where):
    """Compare round work, aggregating any number of local-CC epochs per round."""
    if mpi:
        rows, = matches(text, r"\[P12\] distributed sketch rows=(\d+)", 1, where)
        parents, = matches(text, r"Parent shard on rank 0: \d+ of (\d+)", 1, where)
        require(int(rows) == int(parents) == active, f"{where}: wrong distributed sketch or parent size")
    rounds = []
    remaining = active
    epochs = merged = 0
    for line in text.splitlines():
        if mpi and "[P12] epoch=" in line:
            epochs += 1
            epoch, changes = re.search(r"epoch=(\d+).*? merged=(\d+)", line).groups()
            require(int(epoch) == epochs, f"{where}: unexpected CC epoch {epoch}")
            merged += int(changes)
        if "[Round " not in line:
            continue
        record = re.search(r"\[Round\s+(\d+)\]\s+(buckets=.*? -> components=\d+)", line)
        require(record and int(record[1]) == len(rounds), f"{where}: unexpected round {line}")
        fields = dict(re.findall(r"(\w+)=(\d+)", record[2]))
        changes = int(fields["merged"])
        remaining -= changes
        require(remaining == int(fields["components"]) and (not mpi or changes == merged),
                f"{where}: inconsistent CC counts at round {len(rounds)}")
        merged = 0
        rounds.append(record[2])
    require(rounds and not merged and (not mpi or epochs), f"{where}: incomplete LSH/CC pass")
    basins, = matches(text, r"\[FinalCluster\] Refining (\d+ .*?top5=\[[^\]]*\])", 1, where)
    final, = matches(text, r"\[FinalCluster\] Completed pass in .*?\(banded_dp=(\d+), fast_stars=(\d+)", 1, where)
    return rounds, basins, final


def parse(folder, similarity, reference=False):
    text = (folder / "run.log").read_text(errors="replace")
    mpi = "MPI Summary (" in text
    mode = re.findall(r"\[Storage\] mode=(\w+)", text)
    if reference:
        require(not mpi and mode in ([], ["full"]) and "[AA final]" not in text,
                f"{folder}: expected full OpenMP reference")
    elif not mpi:
        require(mode == ["disk"], f"{folder}: expected OpenMP disk storage or MPI")

    total, = matches(text, r"Total Sequences\s*:\s*(\d+)", 1, folder)
    require(int(total) == 100_000_000, f"{folder}: expected NR100M")
    clusters, = matches(text, r"Total Clusters\s*:\s*(\d+) \(singletons: (\d+), max_size: (\d+)\)", 1, folder)
    cascade = similarity == 0.50
    if cascade:
        headers = matches(text, r"\[Cascade Pass (\d+)/3\] (.*)", 3, folder)
        sections = re.split(r"\[Cascade Pass \d+/3\]", text)[1:]
        require([n for n, _ in headers] == ["1", "2", "3"] and "s=0.50" in headers[-1][1],
                f"{folder}: expected three consecutive cascade passes ending at s=0.50")
        active = [int(re.search(r"(\d+) (?:sequences|centroids)", h)[1]) for _, h in headers]
        require(active[0] == int(total), f"{folder}: wrong initial active count")
    else:
        require("[Cascade Pass " not in text, f"{folder}: unexpected cascade at s=0.90")
        headers = matches(text, r"\[AdaptiveProfile\] (.*)", 1, folder)
        sections, active = [text], [int(total)]
    passes = [check_pass(body, n, mpi, f"{folder} pass {i}")
              for i, (body, n) in enumerate(zip(sections, active), 1)]
    if mode == ["disk"]:
        matches(text, r"\[AA final\] pass=", len(passes), folder)
    boundary = matches(text, r"\[BoundaryCheck\] Verified (\d+).*?re-homed (\d+)", int(cascade), folder)
    hubs = matches(text, r"\[MegaHubRehome\] (.*?) in [\d.]+ s", int(cascade), folder)
    summary = {key: matches(text, rf"\b{key}=(\d+)", 1, folder)[0]
               for key in ("LSH_diag_rej", "LSH_SW", "Greedy_SW")}
    return mpi, passes, dict(profiles=headers, clusters=clusters, boundary=boundary,
                             mega_hubs=hubs, **summary)


def parts(path, mpi, records, size):
    if not mpi:
        yield path, records, size
        return
    kind, prefix, suffix = ("cluster_tsv", "part", "tsv") if path.name == "out.tsv" else (
        "rep_fasta", "rep_part", "fasta")
    lines = (path / "manifest.txt").read_text().splitlines()
    count = len(lines) - 5
    require(count > 0 and lines[:5] == [
        "magic YCLUST_SHARDED_OUTPUT_V1", f"kind {kind}", f"num_parts {count}",
        f"total_records {records}", f"total_bytes {size}",
    ], f"{path}: bad manifest or totals")
    for i, line in enumerate(lines[5:]):
        tag, number, rows, length, name = line.split()
        expected = f"group_{i // 256:04d}/{prefix}_{i:06d}.{suffix}"
        require((tag, number, name) == ("part", str(i), expected), f"{path}: invalid part {i}")
        yield path / name, int(rows), int(length)


def compare(left, right, mpi, records):
    size = left.stat().st_size
    digest = hashlib.sha256()
    lines_per_record = 1 if left.name == "out.tsv" else 2
    total = 0
    with left.open("rb") as ref:
        for path, rows, length in parts(right, mpi, records, size):
            require(path.stat().st_size == length, f"{path}: file size mismatch")
            start, lines, last = ref.tell(), 0, b""
            with path.open("rb") as part:
                for block in iter(lambda: part.read(4 << 20), b""):
                    offset = ref.tell()
                    require(ref.read(len(block)) == block, f"{path}: difference in block at byte {offset}")
                    digest.update(block)
                    lines += block.count(b"\n")
                    last = block[-1:]
            require(ref.tell() - start == length and lines == rows * lines_per_record
                    and (not length or last == b"\n"), f"{path}: record count or boundary mismatch")
            total += rows
            print(f"{path.name}  offset={start}  records={rows}  bytes={length}  identical",
                  file=sys.stderr, flush=True)
        require(total == records and ref.tell() == size > 0 and not ref.read(1),
                f"{right}: missing records or trailing bytes")
    print(f"{left.name}  bytes={size}  sha256={digest.hexdigest()}  identical", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("ref", type=Path)
    parser.add_argument("run", type=Path)
    parser.add_argument("--similarity", type=float, required=True, choices=(0.90, 0.50))
    args = parser.parse_args()
    _, expected, stats = parse(args.ref, args.similarity, reference=True)
    mpi, actual, observed = parse(args.run, args.similarity)
    for i, ((rounds, basins, final), (other, b, f)) in enumerate(zip(expected, actual), 1):
        require(len(rounds) == len(other), f"Pass {i}: {len(rounds)} vs {len(other)} rounds")
        for r, (x, y) in enumerate(zip(rounds, other)):
            require(x == y, f"Pass {i}, round {r}:\nREF {x}\nRUN {y}")
        require((basins, final) == (b, f), f"Pass {i}: basin or FinalCluster counters differ")
        print(f"Pass {i}: {len(rounds)} rounds, {rounds[-1].split()[-1]}, "
              f"banded_dp={final[0]}, fast_stars={final[1]} match", flush=True)
    for key, value in stats.items():
        require(value == observed[key], f"{key}: {value} vs {observed[key]}")
    clusters = int(stats["clusters"][0])
    for name, records in (("out.tsv", 100_000_000), ("reps.fa", clusters)):
        compare(args.ref / name, args.run / name, mpi, records)
    n = sum(len(rows) for rows, _, _ in expected)
    print(f"All {n} rounds match. s={args.similarity:.2f}, clusters={clusters}, "
          f"LSH_SW={stats['LSH_SW']}, Greedy_SW={stats['Greedy_SW']}.")


if __name__ == "__main__":
    main()
