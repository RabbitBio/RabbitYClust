"""Check the old and new 8-node profiles and recompute per-wave and phase tables."""
import csv
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
BASE = HERE.parent / "p18-pull-filter-100m-s50"
profile = runpy.run_path(str(BASE / "analyze.py"))
check, write = profile["check"], profile["write"]


def partners(folder):
    by_host = {}
    with (folder / "runs/n8/placement.csv").open() as f:
        for row in csv.DictReader(f):
            by_host.setdefault(row["host"], {})[int(row["local"])] = int(row["rank"])
    pairs = {}
    for ranks in by_host.values():
        a, b = ranks[0], ranks[1]
        pairs[a], pairs[b] = b, a
    return pairs


def analyze(waves, partner):
    flat = [x for wave in waves for x in wave]
    for wave in waves:
        for i, x in enumerate(wave):
            if "node_wait_s" not in x:  # pre-scheduler reference
                continue
            y = wave[partner[i]]
            wait = sum(max(0., x[k] - y[k]) for k in ("node_start_s", "node_end_s"))
            check(x["node_wait_s"], wait, ("pair", x["step"], i))
            check(x["node_fallback"], y["node_fallback"], ("fallback", x["step"], i))
            if (x["node_helped"] > y["node_tasks"] or wait > x["node_mpi_s"] + 1e-6
                    or wait + x["first_wait_s"] > x["pull_wait_s"] + 1e-6):
                raise ValueError(("accounting", x["step"], i))

    def total(k):
        return sum(x.get(k, 0) for x in flat)

    times = {k: total(k)/16 for k in ("pull_s", "pull_wait_s", "pull_local_s", "pull_comm_s",
             "dp_s", "first_wait_s", "select_wait_s", "node_mpi_s", "node_wait_s", "node_prepare_s")}
    for phase in ("node_start_s", "node_end_s"):
        times[phase[:-2] + "_wait_s"] = sum(
            max(0, x.get(phase, 0) - w[partner[i]].get(phase, 0))
            for w in waves for i, x in enumerate(w)) / 16
    times["global_wait_s"] = times["pull_wait_s"] - times["node_wait_s"]
    times["rank0_wait_s"] = sum(w[0]["pull_wait_s"] for w in waves)
    times["max_pre_s"] = sum(max(x["ready_s"] - x["select_s"] for x in w) for w in waves)
    times["max_dp_s"] = sum(max(x["dp_s"] for x in w) for w in waves)
    times["dp_gap_s"] = times["max_dp_s"] - times["dp_s"]
    # Decompose the per-wave maximum minus the overall mean. These
    # differences concern compute durations, not measured MPI waiting.
    max_pair = sum(max((x["dp_s"] + w[partner[i]]["dp_s"]) / 2
                       for i, x in enumerate(w)) for w in waves)
    times["dp_within_node_gap_s"] = times["max_dp_s"] - max_pair
    times["dp_between_nodes_gap_s"] = max_pair - times["dp_s"]
    counts = {k: int(total(k)) for k in ("dp_tasks", "node_tasks", "node_helped", "node_fallback")}
    counts["peak_decoded_bytes"] = int(max(x.get("node_bytes", 0) for x in flat))
    counts["max_windows"] = int(max(x["windows"] for x in flat))
    counts["shared_waves"] = sum(any(x.get("node_helped", 0) for x in w) for w in waves)
    return dict(waves=len(waves), **times, **counts)


def placement(folder):
    with (folder / "runs/n8/placement.csv").open() as f:
        return [tuple(x[k] for k in ("rank", "host", "local", "threads", "cpus", "physcpubind", "membind"))
                for x in csv.DictReader(f)]


def host_times(case, label, mode, folder, waves):
    hosts = [x[1] for x in placement(folder)]
    for host in dict.fromkeys(hosts):
        rows = [x for w in waves for i, x in enumerate(w) if hosts[i] == host]
        latest = sum(hosts[max(range(16), key=lambda i: w[i]["dp_s"])] == host for w in waves)
        yield dict(comparison=case, cascade=label, node_dp=mode, host=host,
                   tasks=int(sum(x["dp_tasks"] for x in rows)),
                   helped=int(sum(x.get("node_helped", 0) for x in rows)),
                   mean_dp_s=sum(x["dp_s"] for x in rows)/2,
                   mean_wait_s=sum(x["pull_wait_s"] for x in rows)/2,
                   waves_with_max_dp=latest)


def validate(folder, enabled):
    cmd = (folder / "runs/n8/command.txt").read_text().split()
    expected = (BASE / "runs/n8/command.txt").read_text().split()
    if enabled:
        expected.append("--mpi-node-dp")
    if cmd != expected:
        raise ValueError(("command", folder))
    for file in ("parity.txt", "db.sha256"):
        skip = int(file == "parity.txt")  # job ID
        if (folder / file).read_text().splitlines()[skip:] != (BASE / file).read_text().splitlines()[skip:]:
            raise ValueError((file, folder))
    with (folder / "timings.csv").open() as f:
        row, = csv.DictReader(f)
    return {k: float(v) for k, v in row.items() if k.endswith("_s")}


def main():
    phases, changes, steps, hosts = [], [], [], []

    def change(case, label, metric, x, y):
        changes.append(dict(comparison=case, cascade=label, metric=metric, off_s=x, on_s=y,
                            saved_s=x-y, reduction_pct=100*(1-y/x) if x else ""))

    for case, off, on in (("historical", BASE, HERE/"first"),
                          ("outlier", HERE/"outlier/off", HERE/"outlier/on"),
                          ("paired", HERE/"off", HERE/"on")):
        if case == "paired" and placement(off) != placement(BASE):
            raise ValueError("Expected the same hosts and binding as the original 8-node run")
        if case != "historical":
            if placement(off) != placement(on):
                raise ValueError("Paired rank or NUMA placement differs")
            for file in ("binary.sha256", "source.rev", "accounting.txt"):
                if (off/file).read_bytes() != (on/file).read_bytes():
                    raise ValueError((case, file))
                if file != "accounting.txt" and (on/file).read_bytes() != (HERE/"first"/file).read_bytes():
                    raise ValueError(("first", file))
        old, new = validate(off, False), validate(on, True)
        for k in old:
            change(case, "all", k, old[k], new[k])
        before, after = profile["read"](off), profile["read"](on)
        original, pairs = partners(off), partners(on)
        for label, a, b in [("all", sum(before, []), sum(after, [])), *zip(range(1, 4), before, after)]:
            base, node = analyze(a, original), analyze(b, pairs)
            for name, row, folder, waves in (("off", base, off, a), ("on", node, on, b)):
                hosts.extend(host_times(case, label, name, folder, waves))
                phases.append(dict(comparison=case, cascade=label, node_dp=name, **row))
            for k in ("pull_wait_s", "global_wait_s", "first_wait_s", "dp_gap_s", "max_pre_s",
                      "pull_s", "pull_comm_s", "pull_local_s", "dp_s", "max_dp_s",
                      "dp_within_node_gap_s", "dp_between_nodes_gap_s"):
                change(case, label, k, base[k], node[k])
            if label == "all":
                if base["node_tasks"] or base["node_helped"] or not node["node_helped"]:
                    raise ValueError(("node mode", case))
                continue
            for u, v in zip(a, b):
                for x, y in zip(u, v):
                    for k in ("rows", "records", "dp_tasks", "bytes", "windows"):
                        check(x[k], y[k], (case, k, x["step"], x["rank"]))
                s, t = analyze([u], original), analyze([v], pairs)
                steps.append(dict(comparison=case, cascade=label, step=int(u[0]["step"]),
                                  off_wait_s=s["pull_wait_s"], on_wait_s=t["pull_wait_s"],
                                  node_wait_s=t["node_wait_s"], off_max_pre_s=s["max_pre_s"],
                                  on_max_pre_s=t["max_pre_s"], staged=t["node_tasks"],
                                  helped=t["node_helped"], fallback_ranks=t["node_fallback"]))
    write(HERE / "phases.csv", phases)
    write(HERE / "changes.csv", changes)
    write(HERE / "waves.csv", steps)
    write(HERE / "hosts.csv", hosts)
    for row in phases:
        print(row["comparison"], row["cascade"], row["node_dp"], *(f"{k}={row[k]:.4f}" for k in
              ("pull_wait_s", "node_wait_s", "max_pre_s", "dp_gap_s", "node_helped")))


if __name__ == "__main__":
    main()
