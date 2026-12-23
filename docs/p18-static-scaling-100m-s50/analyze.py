"""Rebuild the per-wave diagnostics of the NC-E NR100M scaling runs."""
import csv
import gzip
import math
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parent
WAVES = [(p, r, w) for p, rounds, count in [(1, 7, 1), (2, 18, 1), (3, 48, 4)]
         for r in range(rounds) for w in range(count)]
TIMERS = "pull_s pull_local_s pull_comm_s pull_wait_s node_wait_s dp_s static_s static_mpi_s".split()
COUNTS = "rows dp_tasks node_tasks node_helped node_fallback static_sent static_bytes".split()


def require(test, where):
    if not test:
        raise ValueError(where)


def read_run(path, n):
    with (path / "placement.csv").open() as stream:
        hosts = {}
        for row in csv.DictReader(stream):
            hosts.setdefault(row["host"], {})[int(row["local"])] = int(row["rank"])
    pairs = [(r[0], r[1]) for r in hosts.values()]
    ranks = range(n * 2)
    require(sorted(i for pair in pairs for i in pair) == list(ranks), path)
    log = (path / "run.log").read_text()
    require("sync=1 node_dp=1 node_dp_rank0_active=1 static_buckets=1" in log, path)
    waves = [{} for _ in WAVES]
    with gzip.open(path / "sync.log.gz", "rt") as stream:
        for line in stream:
            x = {k: float(v) for k, v in re.findall(r"(\w+)=(\S+)", line)}
            step, i = int(x["step"]), int(x["rank"])
            key = path, step, i
            require(all(math.isfinite(t) and t >= 0 for t in x.values()), key)
            require(i in ranks and i not in waves[step], key)
            p, r, w = WAVES[step]
            require((x["part"], x["round"], x["wave"]) == (0, r, w), key)
            require(x["sync_matched"] == min(x["sync_calls"], 128), key)
            require(abs(x["pull_s"] - x["pull_local_s"] - x["pull_comm_s"] - x["pull_wait_s"]) < 5e-6, key)
            require(x["static_bytes"] <= 1 << 20 and x["static_sent"] <= 128, key)
            require(x["static_mpi_s"] <= x["static_s"] + 1e-6, key)
            require(10 * x["static_after"] >= 9 * x["static_before"], key)
            if p < 3 or n == 1:
                require(x["static_sent"] == x["static_bytes"] == 0, key)
            waves[step][i] = x
    for step, wave in enumerate(waves):
        key = path, step
        require(sorted(wave) == list(ranks), key)
        for i, j in pairs:
            require(wave[i]["node_fallback"] == wave[j]["node_fallback"], key)
            require(wave[i]["node_helped"] <= wave[j]["node_tasks"], key)
            require(wave[j]["node_helped"] <= wave[i]["node_tasks"], key)
        for pre, post in [("static_sent", "static_received"), ("static_before", "static_after")]:
            require(sum(x[pre] - x[post] for x in wave.values()) == 0, key)
    require(sum(x["dp_tasks"] for w in waves for x in w.values()) == 816116187, path)
    return waves, pairs


def summarize(n, waves, pairs, label):
    rows = [x for wave in waves for x in wave.values()]
    times = {k: math.fsum(row[k] for row in rows) / (2*n) for k in TIMERS}
    counts = {k: int(sum(row[k] for row in rows)) for k in COUNTS}
    slowest = sum(max((wave[i]["dp_s"] + wave[j]["dp_s"]) / 2 for i, j in pairs)
                  for wave in waves)
    gap = slowest - times["dp_s"] if n > 1 else 0.0
    return dict(nodes=n, cascade=label, waves=len(waves), **times, dp_between_nodes_gap_s=gap,
                **counts, peak_node_bytes=int(max(row["node_bytes"] for row in rows)))


def main():
    stats = []
    reference = None
    for n in (1, 2, 4, 8):
        waves, pairs = read_run(ROOT / f"runs/n{n}", n)
        work = [(sum(x["rows"] for x in wave.values()), sum(x["dp_tasks"] for x in wave.values()))
                for wave in waves]
        if reference is None:
            reference = work
        require(work == reference, ("different work per wave", n))
        stats.append(summarize(n, waves, pairs, "all"))
        for p in (1, 2, 3):
            group = [wave for wave, (which, _, _) in zip(waves, WAVES) if which == p]
            stats.append(summarize(n, group, pairs, p))
    with (ROOT / "balance.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(stats[0]), lineterminator="\n")
        writer.writeheader()
        for row in stats:
            writer.writerow({k: round(v, 9) if isinstance(v, float) else v for k, v in row.items()})


if __name__ == "__main__":
    main()
