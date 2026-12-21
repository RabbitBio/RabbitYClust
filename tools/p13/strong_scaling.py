#!/usr/bin/env python3
"""Summarize a single NC-E 100M run each in CASE/{omp,mpi1,mpi2}.

Compute time is LSH + Final Cluster. Sketch is already inside LSH. Stage
maxima are independent diagnostics, not additive. Check output files separately.
"""

import argparse
import csv
import re
from pathlib import Path


def require(ok, message):
    if not ok:
        raise ValueError(message)


def fields(line):
    return dict(re.findall(r"(\w+)=([^\s,)\]]+)", line))


def records(text, marker):
    # Intel MPI startup diagnostics and rank prefixes can precede the marker.
    return [fields(line) for line in re.findall(re.escape(marker) + r" ([^\r\n]+)", text)]


def bucket_metrics(text, summary):
    name = summary["run"]
    remote = name == "mpi2"
    payloads = records(text, "[P13] RMA")
    require(len(payloads) <= 1, name + ": expected one pass")
    if payloads:
        summary.update({key: int(value) for key, value in payloads[0].items()})
    profiles = records(text, "[MPI bucket profile]")
    if profiles or remote:
        require(sorted(int(p["rank"]) for p in profiles) == list(range(summary["ranks"])),
                name + ": missing or duplicate bucket profiles")
    for p in profiles:
        p["run"] = name
        f, o, e = (float(p[k]) for k in ("fetch_s", "overlap_s", "exposed_s"))
        require(0 <= o <= f and abs(f - o - e) <= 2.1e-6,
                name + ": inconsistent bucket intervals on rank " + p["rank"])
    if not remote:
        require(not summary.get("bucket_bytes"), name + ": unexpected remote payload")
        return profiles

    require(summary.get("packed_requests", 0) > 0 and summary.get("bucket_bytes", 0) > 0,
            name + ": missing packed transport counters")
    require(all(p["enabled"] == "1" for p in profiles), name + ": overlap disabled")
    for field in ("fetch_s", "compute_s", "overlap_s", "exposed_s", "first_s", "tail_s"):
        if all(field in p for p in profiles):
            seconds = sum(float(p[field]) for p in profiles)
            summary["sum_" + field] = round(seconds, 6)
            summary["mean_" + field] = round(seconds / len(profiles), 6)
    fetch = summary["sum_fetch_s"]
    require(fetch > 0, name + ": no fetch time")
    # Rank-seconds include request setup and cache construction. Count only
    # compressed bucket payload. The final stage uses a different fetch path.
    summary["payload_MB_s_per_rank"] = round(summary["bucket_bytes"] / fetch / 1e6, 3)
    summary["overlap_pct"] = round(100 * summary["sum_overlap_s"] / fetch, 3)
    return profiles


def read(directory):
    name = directory.name
    text = (directory / "run.log").read_text(errors="replace")
    wall, rss, user, system = (directory / "time.txt").read_text().split()
    row = dict(run=name, launcher_s=float(wall), launcher_rss_kib=int(rss),
               launcher_user_s=float(user), launcher_system_s=float(system))

    def match(pattern):
        hits = re.findall(pattern, text)
        require(len(hits) == 1, "{}: expected one match for {}".format(name, pattern))
        return hits[0]

    row["sequences"] = int(match(r"Total Sequences\s*:\s*(\d+)"))
    row["clusters"] = int(match(r"Total Clusters\s*:\s*(\d+)"))
    require(row["sequences"] == 100000000, name + ": expected NR 100M")
    for key in ("LSH_SW", "LSH_diag_rej", "Greedy_SW"):
        row[key] = int(match(key + r"=(\d+)"))
    for key, label in (("total_s", "Total Wall"), ("lsh_s", "LSH Grouping"),
                       ("final_s", "Final Cluster"), ("write_s", "(?:Output|POSIX) Write")):
        row[key] = float(match(label + r" Time\s*:\s*([\d.]+) s"))
    row["compute_s"] = round(row["lsh_s"] + row["final_s"], 6)
    sketch = re.search(r"SIMD Sketch Time\s*:\s*([\d.]+) s", text)
    if sketch:
        row["sketch_s"] = float(sketch.group(1))
        row["lsh_minus_sketch_s"] = round(row["lsh_s"] - row["sketch_s"], 6)
    for key, label in (("sort_route_s", "Sort/Route"), ("pull_filter_s", "Pull/Filter"),
                       ("banded_sw_s", "BandedSW")):
        value = re.search(label + r"=([\d.]+)s", text)
        if value:
            row[key] = float(value.group(1))

    rounds = []
    for index, line in re.findall(r"\[Round\s+(\d+)\]\s+(buckets=.*? -> components=\d+)", text):
        require(int(index) == len(rounds), name + ": nonconsecutive rounds")
        counts = fields(line.replace(">128=", "gt128="))
        rounds.append(dict(run=name, round=int(index), **{k: int(v) for k, v in counts.items()}))
    require(rounds and sum(r["dp"] for r in rounds) == row["LSH_SW"],
            name + ": incomplete round counters")
    row.update(rounds=len(rounds), components=rounds[-1]["components"])
    timing = records(text, "[LSH timing]")
    if timing:
        require([int(t["round"]) for t in timing] == list(range(len(rounds))),
                name + ": incomplete round timing")
        for r, t in zip(rounds, timing):
            r.update({k: v for k, v in t.items() if k != "round"})
        for key in ("prepare_s", "sort_s", "buckets_s", "validate_cc_s"):
            if all(key in t for t in timing):
                row["rounds_" + key] = round(sum(float(t[key]) for t in timing), 9)

    if name == "omp":
        return row, rounds, [], []
    seqs, aa, ranks, nodes, seconds = match(
        r"Ingested (\d+) sequences \((\d+) aa\) across (\d+) MPI ranks on "
        r"(\d+) SMP node\(s\) \([^)]+\) in ([\d.]+) s")
    nranks, threads = match(r"MPI Summary \((\d+) ranks x (\d+) threads\)")
    row.update(aa=int(aa), ranks=int(ranks), nodes=int(nodes), threads=int(threads),
               ingest_s=float(seconds))
    require(int(seqs) == row["sequences"] and ranks == nranks and int(nodes) == int(name[-1])
            and int(ranks) == 2 * int(nodes) and int(threads) == 24,
            name + ": inconsistent ingestion or rank layout")
    profiles = bucket_metrics(text, row)
    peaks = re.search(r"peak_rss_kib_by_rank=([\d,]+)", text)
    if peaks:
        values = [int(x) for x in peaks.group(1).split(",")]
        require(len(values) == row["ranks"], name + ": incomplete rank RSS measurements")
        row["max_rank_rss_kib"] = max(values)
        for p in profiles:
            p["peak_rss_kib"] = values[int(p["rank"])]
    stages = []
    for marker, label in (("[MPI metrics] stage=", "stage"), ("[MPI buckets] step=", "step")):
        for item, line in re.findall(re.escape(marker) + r"(\w+) ([^\r\n]+)", text):
            metric = fields(line)
            stages.append(dict(run=name, kind=label, name=item, **metric))
            if "max_s" in metric:
                row[label + "_" + item + "_max_s"] = float(metric["max_s"])
    for epoch in records(text, "[P12]"):
        if "epoch" in epoch:
            r = rounds[int(epoch["epoch"]) - 1]
            r.update({"cc_" + k: v for k, v in epoch.items()})
    return row, rounds, profiles, stages


def write(path, rows):
    keys = list(dict.fromkeys(k for row in rows for k in row))
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=keys, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", type=Path)
    case = parser.parse_args().case
    summaries, rounds, profiles, stages = zip(*(read(case / name) for name in ("omp", "mpi1", "mpi2")))
    omp, one, two = summaries
    require(one["aa"] == two["aa"], "MPI residue counts differ")
    for key in ("sequences", "clusters", "components", "rounds", "LSH_SW", "LSH_diag_rej", "Greedy_SW"):
        require(omp[key] == one[key] == two[key], "different " + key)
    for i, group in enumerate(zip(*rounds)):
        for key in ("buckets", "max", "gt128", "same_root_skip", "meta_prune", "diag_ok",
                    "neg_hit", "dp", "merged", "components"):
            require(len({r[key] for r in group}) == 1, "round {}: different {}".format(i, key))

    scaling = []
    for key in dict.fromkeys(list(one) + list(two)):
        if not key.endswith("_s") or key.startswith(("mean_", "sum_", "launcher_user", "launcher_system")):
            continue
        a, b = one.get(key), two.get(key)
        result = dict(metric=key, mpi1_s=a, mpi2_s=b)
        if a and b:
            result.update(speedup=round(a / b, 5), efficiency_pct=round(50 * a / b, 3))
        scaling.append(result)
    write(case / "summary.csv", summaries)
    write(case / "scaling.csv", scaling)
    for name, groups in (("rounds", rounds), ("profiles", profiles), ("stages", stages)):
        write(case / (name + ".csv"), [r for group in groups for r in group])

    print("OMP and MPI counters agree: {sequences} sequences, {rounds} rounds, "
          "{components} CC, {clusters} clusters".format(**omp))
    for r in scaling:
        if r["metric"] in ("total_s", "compute_s", "lsh_s", "final_s", "write_s", "ingest_s") and "speedup" in r:
            print("{metric:12s} {mpi1_s:8.3f} -> {mpi2_s:8.3f} s  {speedup:.3f}x  "
                  "{efficiency_pct:.1f}%".format(**r))
    print("Remote buckets: mpi1 N/A, mpi2 {payload_MB_s_per_rank:.2f} MB/s per rank, "
          "{overlap_pct:.2f}% of fetch time overlapped".format(**two))


if __name__ == "__main__":
    main()
