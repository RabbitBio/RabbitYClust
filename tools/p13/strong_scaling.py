#!/usr/bin/env python3
"""Summarize NC-E 100M runs in CASE/omp and CASE/mpiN for each requested N.

Compute time is LSH + Final Cluster. Sketch is already inside LSH. Stage
maxima are independent diagnostics, not additive. Check output files separately.
In scaling.csv the unsuffixed speedup and efficiency_pct always compare 1 to 2
nodes. Additional comparisons use suffixes such as _1_to_8 and _4_to_8.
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
    remote = summary["nodes"] > 1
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
    summary["windows_per_rank"] = sum(int(p["windows"]) for p in profiles) / len(profiles)
    summary["overlapped_windows_per_rank"] = sum(int(p["overlapped"]) for p in profiles) / len(profiles)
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
    if "sum_first_s" in summary and summary["sum_exposed_s"] > 0:
        summary["first_exposed_pct"] = round(
            100 * summary["sum_first_s"] / summary["sum_exposed_s"], 3)
        # The initial fetch in each round cannot overlap its own validation.
        later = fetch - summary["sum_first_s"]
        summary["mean_later_exposed_s"] = round(
            (summary["sum_exposed_s"] - summary["sum_first_s"]) / len(profiles), 6)
        if later > 1e-6 * len(profiles):
            summary["later_overlap_pct"] = round(100 * summary["sum_overlap_s"] / later, 3)
    return profiles


def cc_metrics(text, summary, rounds):
    epochs = [e for e in records(text, "[P12]") if "epoch" in e]
    if not epochs:
        return
    require(sorted(int(e["epoch"]) for e in epochs) == list(range(1, len(rounds) + 1)),
            summary["run"] + ": incomplete or duplicate CC epochs")
    for epoch in epochs:
        r = rounds[int(epoch["epoch"]) - 1]
        r.update({"cc_" + k: v for k, v in epoch.items()})
    # These three disjoint intervals are measured on rank 0 only.
    parts = ("cc_rank0_local_s", "cc_rank0_global_s", "cc_rank0_publish_s")
    for key in parts:
        if all(key in r for r in rounds):
            summary[key] = round(sum(float(r[key]) for r in rounds), 6)
    if all(key in summary for key in parts):
        summary["cc_rank0_total_s"] = round(sum(summary[key] for key in parts), 6)
    for key in ("cc_remote_bytes", "cc_T"):
        if all(key in r for r in rounds):
            summary[key] = sum(int(r[key]) for r in rounds)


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
    require(int(seqs) == row["sequences"] and ranks == nranks and name == "mpi" + nodes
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
    cc_metrics(text, row, rounds)
    return row, rounds, profiles, stages


def write(path, rows):
    keys = list(dict.fromkeys(k for row in rows for k in row))
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=keys, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def suffix_for(m, n):
    return "" if (m, n) == (1, 2) else "_{}_to_{}".format(m, n)


def scaling_rows(mpi):
    for key in dict.fromkeys(k for row in mpi for k in row):
        if not key.endswith("_s") or key.startswith(("mean_", "sum_", "launcher_user", "launcher_system")):
            continue
        result = dict(metric=key, mpi1_s=mpi[0].get(key))
        for previous, current in zip(mpi, mpi[1:]):
            n = current["nodes"]
            b = current.get(key)
            result[current["run"] + "_s"] = b
            for m in dict.fromkeys((1, previous["nodes"])):
                a = result["mpi{}_s".format(m)]
                suffix = suffix_for(m, n)
                # Missing or zero timers (e.g. single-node fetch) have no ratio.
                result["speedup" + suffix] = round(a / b, 5) if a and b else None
                result["efficiency_pct" + suffix] = round(100 * m * a / (n * b), 3) if a and b else None
        yield result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", type=Path)
    parser.add_argument("--nodes", type=int, nargs="+", default=[1, 2], metavar="N",
                        help="increasing MPI node counts starting at 1, e.g. 1 2 4 8 (default: 1 2)")
    args = parser.parse_args()
    case, nodes = args.case, args.nodes
    if len(nodes) < 2 or nodes[0] != 1 or nodes != sorted(set(nodes)):
        parser.error("--nodes must start at 1 and include at least one larger count in increasing order")
    names = ["omp"] + ["mpi{}".format(n) for n in nodes]
    summaries, rounds, profiles, stages = zip(*(read(case / name) for name in names))
    omp, mpi = summaries[0], summaries[1:]
    require(len({s["aa"] for s in mpi}) == 1, "MPI residue counts differ")
    for key in ("sequences", "clusters", "components", "rounds", "LSH_SW", "LSH_diag_rej", "Greedy_SW"):
        require(len({s[key] for s in summaries}) == 1, "different " + key)
    for i, group in enumerate(zip(*rounds)):
        for key in ("buckets", "max", "gt128", "same_root_skip", "meta_prune", "diag_ok",
                    "neg_hit", "dp", "merged", "components"):
            require(len({r[key] for r in group}) == 1, "round {}: different {}".format(i, key))

    scaling = list(scaling_rows(mpi))
    write(case / "summary.csv", summaries)
    write(case / "scaling.csv", scaling)
    for name, groups in (("rounds", rounds), ("profiles", profiles), ("stages", stages)):
        write(case / (name + ".csv"), [r for group in groups for r in group])

    print("OMP and MPI counters agree: {sequences} sequences, {rounds} rounds, "
          "{components} CC, {clusters} clusters".format(**omp))
    print("Remote buckets: mpi1 N/A")
    for previous, current in zip(mpi, mpi[1:]):
        n = current["nodes"]
        suffix = suffix_for(1, n)
        print("MPI 1 -> {} nodes".format(n))
        for r in scaling:
            if r["metric"] not in ("total_s", "compute_s", "lsh_s", "final_s", "write_s", "ingest_s"):
                continue
            speedup = r["speedup" + suffix]
            if speedup is None:
                continue
            line = "{:12s} {:8.3f} -> {:8.3f} s  {:.3f}x  {:.1f}%".format(
                r["metric"], r["mpi1_s"], r[current["run"] + "_s"], speedup, r["efficiency_pct" + suffix])
            if previous["nodes"] != 1:
                step = suffix_for(previous["nodes"], n)
                if r["speedup" + step] is not None:
                    line += "  (vs {} nodes: {:.3f}x  {:.1f}%)".format(
                        previous["nodes"], r["speedup" + step], r["efficiency_pct" + step])
            print(line)
        print("Remote buckets: {run} {payload_MB_s_per_rank:.2f} MB/s per rank, "
              "{overlap_pct:.2f}% of fetch time overlapped".format(**current))


if __name__ == "__main__":
    main()
