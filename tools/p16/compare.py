#!/usr/bin/env python3
"""Summarize the four NC-E 100M eight-node LSH runs in RUNS/summary.csv.

Use tools/p15/verify_shards.py separately for full file parity. Window time
is compute plus uncovered fetch, accumulated on each rank before taking the
maximum. This excludes commits and is not a sum of per-round maxima.
"""

import argparse
import csv
from pathlib import Path
import re
import shlex
from statistics import mean, median


def read(folder, batches, rotate):
    text = (folder / "run.log").read_text(errors="replace")

    def check(ok, reason):
        if not ok:
            raise ValueError(f"{folder}: {reason}")

    def one(pattern):
        matches = re.findall(pattern, text)
        check(len(matches) == 1, f"expected one match for {pattern}")
        return matches[0]

    def fields(line):
        return dict(re.findall(r"(\w+)=([\w.]+)", line))

    check("MPI Summary (16 ranks x 24 threads)" in text and
          "thread_multiple=1 transport=packed service_threads=1" in text, "rank layout or transport")
    opts = fields(one(r"\[MPI\] Bucket options: (.+)"))
    check(opts["parallel"] == opts["on_demand"] == "1" and int(opts["window_batches"]) == batches,
          "unexpected bucket settings")
    if "rotate" in opts:
        check(int(opts["rotate"]) == rotate, "unexpected rotation setting")
    if (folder / "command.txt").is_file():
        cmd = shlex.split((folder / "command.txt").read_text())
        check("--sharded-output" in cmd and ("--mpi-bucket-rotate" in cmd) == rotate,
              "unexpected output or rotation flag")

    rounds = re.findall(r"\[Round\s+(\d+)\]\s+(buckets=.*? -> components=\d+)", text)
    check([int(i) for i, _ in rounds] == list(range(10)) and
          rounds[-1][1].endswith("components=55926661") and
          one(r"Total Clusters\s*:\s*(\d+)") == "56924601", "unexpected rounds or clusters")
    row = dict(run=folder.name, window_batches=batches, rotate=int(rotate))
    row["ingest_s"] = float(one(r"Ingested 100000000 sequences \(35989776510 aa\) across "
                                r"16 MPI ranks on 8 SMP node\(s\) .*? in ([\d.]+) s"))
    for key, label in (("sort_route_s", "Sort/Route"), ("pull_filter_s", "Pull/Filter"),
                       ("banded_sw_s", "BandedSW")):
        row[key] = float(one(label + r"=([\d.]+)s"))
    for key, label in (("lsh_s", "LSH Grouping"), ("final_s", "Final Cluster"),
                       ("write_s", "POSIX Write"), ("total_s", "Total Wall")):
        row[key] = float(one(label + r" Time\s*:\s*([\d.]+) s"))
    for name, key, work in (("Commit", "commit", 49495187), ("LocalDP", "local_dp", 426322229),
                            ("BasinCompute", "basin_compute", 104629250)):
        stats = fields(one(r"\[MPI metrics\] stage=" + name + r" (.+)"))
        check(int(stats["work"]) == work, f"unexpected {name} work")
        row[key + "_max_s"] = float(stats["max_s"])
        row[key + "_median_s"] = float(stats["median_s"])
    rss = one(r"peak_rss_kib_by_rank=([0-9,]+)").split(",")
    check(len(rss) == 16, "expected 16 RSS values")
    row["max_rank_rss_mib"] = max(map(int, rss)) / 1024

    transport = fields(one(r"\[P13\] RMA (.+)"))
    for key in ("bucket_records", "bucket_bytes"):
        row[key] = int(transport[key])
        check(row[key] > 0, f"missing {key}")
    ranks = [fields(line) for line in re.findall(r"\[MPI bucket profile\] (.+)", text)]
    ranks.sort(key=lambda r: int(r["rank"]))
    check([int(r["rank"]) for r in ranks] == list(range(16)), "incomplete rank profiles")
    windows = [int(r["windows"]) for r in ranks]
    for i, r in enumerate(ranks):
        check(r["enabled"] == "1" and 0 <= int(r["overlapped"]) <= int(r["launched"])
              <= windows[i] - len(rounds), f"window counts on rank {i}")
        f, o, e, first = (float(r[k]) for k in ("fetch_s", "overlap_s", "exposed_s", "first_s"))
        check(f > 0 and 0 <= o <= f and 0 <= first <= e + 2e-6 and abs(f - o - e) <= 2e-6,
              f"fetch timing on rank {i}")

    # Use decimal MB of compressed LSH replies per second of rank-local fetch.
    fetch = [float(r["fetch_s"]) for r in ranks]
    span = [float(r["compute_s"]) + float(r["exposed_s"]) for r in ranks]
    row.update(windows_min=min(windows), windows_mean=mean(windows), windows_max=max(windows),
               overlapped_mean=mean(int(r["overlapped"]) for r in ranks),
               payload_MB_s_per_rank=row["bucket_bytes"] / 1e6 / sum(fetch),
               overlap_pct=100 * sum(float(r["overlap_s"]) for r in ranks) / sum(fetch),
               rank01_fetch_mean_s=mean(fetch[:2]), other_fetch_mean_s=mean(fetch[2:]),
               max_fetch_s=max(fetch), slow_rank=span.index(max(span)),
               window_max_s=max(span), window_median_s=median(span),
               window_max_minus_median_s=max(span) - median(span),
               window_max_minus_rank0_s=max(span) - span[0])
    for key in ("compute_s", "fetch_s", "overlap_s", "exposed_s", "first_s"):
        row["mean_" + key] = mean(float(r[key]) for r in ranks)
    return row, rounds, (windows, row["bucket_records"], row["bucket_bytes"])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("runs", type=Path)
    runs = parser.parse_args().runs
    rows, paired = [], {}
    for name, batches, rotate in (("base", 8, False), ("small", 1, False),
                                  ("rotate", 8, True), ("both", 1, True)):
        row, rounds, transfers = read(runs / name, batches, rotate)
        if not rows:
            reference = rounds
        if rounds != reference:
            parser.error(f"{name}: round counters differ from base")
        # Smaller windows can fetch repeated IDs more often. Reordering packets
        # within the same window must preserve payload and window boundaries.
        if transfers != paired.setdefault(batches, transfers):
            parser.error(f"{name}: rotation changed windows or bucket payload")
        rows.append(row)
    with (runs / "summary.csv").open("w", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({k: round(v, 6) if isinstance(v, float) else v for k, v in row.items()})


if __name__ == "__main__":
    main()
