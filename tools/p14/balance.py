#!/usr/bin/env python3
"""Rebuild NC-E 100M P14 A/B and profile tables alongside the archived logs.

Use the unprofiled rows for timing. The aggregate BasinCompute median is the
mean of the two central rank times. Profile compute_s wraps that timer. In
balance.csv slow_value follows the same slowest compute rank for all metrics.
File parity is checked separately by tools/p12/verify.py on the cluster.
"""

import argparse
import csv
from pathlib import Path
import re
import shlex
from statistics import mean, median


P13 = Path(__file__).resolve().parents[2] / "docs/p13-nce-100m/runs"
TIMES = ("ingest_s", "lsh_s", "final_s", "write_s", "total_s",
         "schedule_max_s", "seq_prepare_max_s", "compute_max_s", "compute_median_s")
CURVE_METRICS = TIMES + ("core_s", "sketch_s", "sort_route_s", "pull_filter_s", "banded_sw_s")
WORK = ("basins", "members", "residues", "dp", "stars", "giant_dp", "medium_dp", "micro_dp")
METRICS = WORK + (
    "executed_cells", "estimated_cells", "simd_issued", "simd_util", "scalar_cells",
    "cpu_cores", "dp_cpu_s", "non_dp_cpu_s", "compute_s", "giant_s", "medium_s", "micro_s",
    "prepare_s", "prepare_tail_s", "align_s", "align_tail_s", "cover_s", "cover_tail_s",
    "residual_s", "residual_tail_s", "finish_s", "finish_tail_s", "scan_members", "scan_assisted",
)


def check(ok, message):
    if not ok:
        raise ValueError(message)


def fields(line):
    return dict(token.split("=", 1) for token in line.split())


def placement(folder, nodes):
    # Combine many small per-rank files for the repository copy. Prefer
    # the original files when rebuilding directly in the raw job directory.
    target = folder / "placement.csv"
    if not (folder / "rank-0.txt").exists():
        with target.open() as f:
            return list(csv.DictReader(f))
    rows = []
    for i in range(2 * nodes):
        info = fields((folder / f"rank-{i}.txt").read_text())
        mem = (folder / f"memory-{i}.txt").read_text()
        for key in ("physcpubind", "membind"):
            info[key] = re.search(rf"^{key}: (.+)", mem, re.M)[1].strip()
        times = (folder / f"usage-{i}.txt").read_text().split()
        info.update(zip(("wall_s", "rss_kib", "user_s", "sys_s"), times))
        rows.append(info)
    if folder.parent != P13:
        save(target, rows)
    return rows


def layout(folder, nodes, profile, scan, *, resident):
    cmd = shlex.split((folder / "command.txt").read_text())
    flags = {"--mpi=pmi2", "--mpi-sequence-packed", "--mpi-local-cc", "--mpi-parallel-buckets",
             "--mpi-bucket-overlap", "--mpi-bucket-profile", "--mpi-cache-mib"}
    if profile:
        flags.add("--mpi-basin-profile")
    if scan:
        flags.add("--mpi-basin-parallel-scan")
    check(sorted(f for f in cmd if f.startswith("--mpi")) == sorted(flags), f"{folder}: MPI flags")
    # Archived runs used the former MPI budget. Validate that exact setting
    # only for old logs, and reject both spellings of the flag on new runs.
    limits = [f for f in cmd if f.partition("=")[0] == "--memory-limit"]
    if resident:
        check(not limits, f"{folder}: --memory-limit is only supported by OpenMP")
    else:
        check(limits == ["--memory-limit"] and cmd[cmd.index("--memory-limit") + 1] == "128",
              f"{folder}: expected archived --memory-limit 128")
    for opt, expected in (("-s", "0.90"), ("--cov", "0.80"), ("--cov-mode", "0"),
                          ("--cluster-mode", "0"), ("-t", "24"),
                          ("--mpi-cache-mib", "1024"), ("-N", str(nodes)), ("-n", str(nodes * 2))):
        check(cmd.count(opt) == 1 and cmd[cmd.index(opt) + 1] == expected, f"{folder}: {opt}")
    hosts, masks = [], {}
    info_rows = placement(folder, nodes)
    check(len(info_rows) == nodes * 2, f"{folder}: rank count")
    for i, info in enumerate(info_rows):
        host = info["host"]
        cpus = set()
        for interval in info["cpus"].split(","):
            ends = interval.split("-")
            cpus.update(range(int(ends[0]), int(ends[-1]) + 1))
        used = masks.setdefault(host, set())
        check((int(info["rank"]), int(info["local"]), int(info["threads"])) == (i, i % 2, 24)
              and len(cpus) == 24 and not cpus & used, f"{folder}: affinity on rank {i}")
        check(int(info["membind"]) == i % 2
              and set(map(int, info["physcpubind"].split())) == cpus,
              f"{folder}: NUMA binding on rank {i}")
        used.update(cpus)
        hosts.append(host)
    check(len(masks) == nodes and hosts[::2] == hosts[1::2], f"{folder}: node layout")
    expected = (folder.parent / f"hosts-{nodes}.txt").read_text().split()
    check(hosts[::2] == expected, f"{folder}: rank-to-host order differs")
    return hosts


def read(folder, variant, nodes):
    run = folder.name
    profile, scan = variant.startswith("prof-"), variant.endswith("scan")
    text = (folder / "run.log").read_text(errors="replace")
    hosts = layout(folder, nodes, profile, scan, resident="[MPI memory]" in text)
    # These receipts were created by the full byte comparison on NC-E.
    # Cross-check against the independent OMP reference retained by P13.
    receipt = P13 / f"mpi{nodes}-parity.log" if variant == "p13" else folder / "parity.log"
    expected = (P13 / "mpi1-parity.log").read_text().splitlines()[:3]
    check(receipt.read_text().splitlines()[:3] == expected, f"{run}: parity receipt differs")
    check((folder / "sizes.txt").read_text() == (P13 / "omp/sizes.txt").read_text(),
          f"{run}: size differs")
    counters = r"\[Round\s+(\d+)\]\s+(buckets=.*? -> components=\d+)"
    reference = re.findall(counters, (P13 / "omp/run.log").read_text())
    check(len(reference) == 10 and re.findall(counters, text) == reference,
          f"{run}: round telemetry differs")

    def one(pattern):
        matches = re.findall(pattern, text)
        check(len(matches) == 1, f"{run}: expected one match for {pattern}")
        return matches[0]

    check(one(r"MPI Summary \((\d+) ranks x 24 threads\)") == str(2 * nodes), run)
    if nodes == 1:
        check("(shared input)" in text and "sequence RMA bypassed" in text
              and "stage=BasinPrepare " not in text, f"{run}: shared input expected")
    else:
        check("(partitioned input)" in text and
              "thread_multiple=1 transport=packed service_threads=1" in text,
              f"{run}: packed remote input expected")
    summary = dict(run=run, nodes=nodes, ranks=nodes * 2, profile=int(profile), parallel_scan=int(scan))
    summary["ingest_s"] = float(one(
        rf"Ingested 100000000 sequences \(35989776510 aa\) across {2 * nodes} MPI ranks on "
        rf"{nodes} SMP node\(s\) .*? in ([\d.]+) s"))
    for key, name in (("lsh", "LSH Grouping"), ("final", "Final Cluster"),
                      ("write", "POSIX Write"), ("total", "Total Wall")):
        summary[key + "_s"] = float(one(name + r" Time\s*:\s*([\d.]+) s"))
    check(one(r"Total Clusters\s*:\s*(\d+)") == "56924601", f"{run}: clusters")
    for stage, label, work in (("BasinSchedule", "schedule", 9888241),
                               ("BasinPrepare", "seq_prepare", 53961580),
                               ("BasinCompute", "compute", 104629250)):
        if nodes == 1 and stage == "BasinPrepare":
            # Shared-memory lookups bypass batched remote preparation entirely.
            summary["seq_prepare_max_s"] = summary["seq_prepare_median_s"] = None
            continue
        row = fields(one(r"\[MPI metrics\] stage=" + stage + r" (.+)"))
        check(int(row["work"]) == work, f"{run}: {stage} work")
        summary[label + "_max_s"] = float(row["max_s"])
        summary[label + "_median_s"] = float(row["median_s"])
        if stage == "BasinCompute":
            summary["dp_max_mean"] = float(row["work_max_mean"])
    rss = one(r"peak_rss_kib_by_rank=([0-9,]+)").split(",")
    check(len(rss) == 2 * nodes, f"{run}: RSS rank count")
    summary["max_rank_rss_mib"] = max(map(int, rss)) / 1024
    summary["srun_s"] = float((folder / "time.txt").read_text().split()[0])
    peak, mid = summary["compute_max_s"], summary["compute_median_s"]
    summary.update(compute_gap_s=peak - mid, compute_max_median=peak / mid)
    summary["core_s"] = summary["lsh_s"] + summary["final_s"]
    summary["sketch_s"] = float(one(r"SIMD Sketch Time\s*:\s*([\d.]+) s"))
    for k, label in (("sort_route_s", "Sort/Route"), ("pull_filter_s", "Pull/Filter"),
                     ("banded_sw_s", "BandedSW")):
        summary[k] = float(one(label + r"=([\d.]+)s"))
    rows = [fields(line) for line in re.findall(r"\[MPI basin\] (.+)", text)]
    check(len(rows) == (2 * nodes if profile else 0), f"{run}: profile count")
    for i, row in enumerate(rows):
        check(int(row["rank"]) == i and row["weight"] == "members" and row["scalar_first"] == "0"
              and int(row["parallel_scan"]) == scan and (int(row["scan_chunks"]) > 0) == scan,
              f"{run}: profile rank {i} or scan policy")
        check(sum(int(row[t + "_dp"]) for t in ("giant", "medium", "micro")) == int(row["dp"])
              and 0 <= int(row["scan_assisted"]) <= int(row["scan_members"]) <= int(row["members"]),
              f"{run}: inconsistent counters for rank {i}")
        rows[i] = dict(run=run, host=hosts[i], cpu_cores=float(row["cpu_s"]) / float(row["compute_s"]), **row)
    if profile:
        for k, total in (("members", 53961580), ("basins", 9888241), ("dp", 104629250)):
            check(sum(int(row[k]) for row in rows) == total, f"{run}: incomplete {k}")
    return summary, rows


def distribution(rows):
    slow = max(rows, key=lambda r: float(r["compute_s"]))
    for key in METRICS:
        values = [float(row[key]) for row in rows]
        avg, mid, peak = mean(values), median(values), max(values)
        val = float(slow[key])
        yield dict(run=slow["run"], metric=key, mean=avg, median=mid, max=peak,
                   max_mean=peak / avg if avg else None, max_median=peak / mid if mid else None,
                   max_rank=values.index(peak), slow_rank=slow["rank"], slow_value=val,
                   slow_minus_mean=val - avg)


def save(path, rows):
    with path.open("w", newline="") as output:
        writer = csv.DictWriter(output, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({k: round(v, 6) if isinstance(v, float) else v for k, v in row.items()})


def curve(variant, group):
    """Use the same variant for the current, single-node and previous point."""
    check([s["nodes"] for s in group] == [1, 2, 4, 8], f"Incomplete curve: {variant}")
    for metric in CURVE_METRICS:
        first = group[0][metric]
        prev = None
        for sample in group:
            nodes = sample["nodes"]
            seconds = sample[metric]
            cumulative = first / seconds if first is not None else None
            step = prev / seconds if prev is not None else None
            yield dict(variant=variant, metric=metric, nodes=nodes, elapsed_s=seconds,
                       speedup_vs_1=cumulative,
                       efficiency_vs_1_pct=100 * cumulative / nodes if cumulative else None,
                       step_speedup=step, step_efficiency_pct=50 * step if step else None,
                       excess_vs_ideal_s=seconds - first / nodes if first is not None else None)
            prev = seconds


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("runs", type=Path)
    runs = parser.parse_args().runs.resolve()
    summaries, ranks, balance, scaling = [], [], [], []
    baseline, curves = {}, []
    for variant in ("p13", "base", "scan", "prof-base", "prof-scan"):
        full = variant in ("p13", "scan")
        group = []
        for n in ((1, 2, 4, 8) if full else (4, 8)):
            folder = P13 / f"mpi{n}" if variant == "p13" else runs / f"{variant}{n}"
            summary, rows = read(folder, variant, n)
            group.append(summary)
            if rows:
                assignment = [[r[key] for key in WORK] for r in rows]
                check(assignment == baseline.setdefault(n, assignment), f"{folder}: per-rank work differs")
                balance.extend(distribution(rows))
                ranks.extend(sorted(rows, key=lambda r: -float(r["compute_s"])))
        summaries.extend(group)
        if full:
            curves.extend(curve(variant, group))
        # Preserve the paired 4-to-8 experiment and its original CSV schema.
        left, right = group[-2:]
        for key in TIMES:
            speedup = left[key] / right[key]
            scaling.append(dict(variant=variant, metric=key, n4_s=left[key], n8_s=right[key],
                                speedup=speedup, efficiency_pct=50 * speedup))
    for name, data in (("summary", summaries), ("scaling", scaling), ("strong", curves),
                       ("ranks", ranks), ("balance", balance)):
        save(runs / f"{name}.csv", data)


if __name__ == "__main__":
    main()
