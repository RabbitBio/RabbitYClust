"""Rebuild the static bucket comparison from the archived NC-E measurements."""
import csv
import runpy
from pathlib import Path
from statistics import mean
import math

HERE = Path(__file__).resolve().parent
PREV = HERE.parent / "p18-node-dp-100m-s50"
node = runpy.run_path(str(PREV / "compare.py"))
read = node["profile"]["read"]
write = node["write"]


def check_controls(off, on):
    if node["placement"](off) != node["placement"](on):
        raise ValueError("Different hosts or memory bindings")
    for name in ("source.rev", "binary.sha256", "accounting.txt", "parity.txt", "db.sha256"):
        if (off/name).read_bytes() != (on/name).read_bytes():
            raise ValueError(name)
    cmd = "runs/n8/command.txt"
    before = (off/cmd).read_text().split()
    if before != (PREV/"on"/cmd).read_text().split() or (on/cmd).read_text().split() != before + ["--mpi-static-buckets"]:
        raise ValueError("Expected identical node-DP controls")
    if (off/"parity.txt").read_text().splitlines()[1:] != (PREV/"on/parity.txt").read_text().splitlines()[1:]:
        raise ValueError("OpenMP output comparison failed")


def pair_means(wave, key, peer):
    return [(x[key] + wave[peer[i]][key])/2 for i, x in enumerate(wave) if i < peer[i]]


def inspect(before, after, peer):
    for k in ("step", "round", "part", "wave"):
        if any(x[k] != before[0][k] for x in before + after):
            raise ValueError(k)

    def total(wave, k):
        return int(sum(x[k] for x in wave))

    step = int(before[0]["step"])
    if (any(total(before, k) != total(after, k) for k in ("rows", "dp_tasks"))
            or total(after, "static_before") != total(after, "static_after")
            or total(after, "static_sent") != total(after, "static_received")):
        raise ValueError(("conservation", step))
    for w in (before, after):
        for x in w:
            if (x["static_mpi_s"] > x["static_s"] + 1e-6 or x["static_bytes"] > 1 << 20
                    or x["static_sent"] > 128 or (x["wave"] and x["static_s"])
                    or 10 * x["static_after"] < 9 * x["static_before"]):
                raise ValueError(("limits", step, x["rank"]))
            if (w is before or step < 25) and any(v for k, v in x.items() if k.startswith("static_")):
                raise ValueError(("unexpected placement", step, x["rank"]))

    def gap(w, k):
        values = pair_means(w, k, peer)
        return max(values) - mean(values)

    def skew(w, k):
        avg = mean(x[k] for x in w)
        return 100 * gap(w, k)/avg if avg else 0.

    return dict(step=step, round=int(before[0]["round"]), wave=int(before[0]["wave"]),
                sent=total(after, "static_sent"), metadata_bytes=total(after, "static_bytes"),
                forecast_off_pct=skew(after, "static_before"), forecast_on_pct=skew(after, "static_after"),
                actual_off_pct=skew(before, "dp_s"), actual_on_pct=skew(after, "dp_s"),
                off_gap_s=gap(before, "dp_s"), on_gap_s=gap(after, "dp_s"),
                off_tasks_pct=skew(before, "dp_tasks"), on_tasks_pct=skew(after, "dp_tasks"))


def relative_load(waves, key, peer):
    for wave in waves:
        values = pair_means(wave, key, peer)
        avg = mean(values)
        for value in values:
            yield value / avg - 1


def correlation(x, y):
    # Each vector is already centred within each wave.
    x, y = list(x), list(y)
    return sum(u*v for u, v in zip(x, y)) / math.sqrt(sum(v*v for v in x) * sum(v*v for v in y))


def main():
    off, on = HERE/"off", HERE/"on"
    check_controls(off, on)
    peers = node["partners"](on)
    a, b = read(off), read(on)
    rows = [inspect(x, y, peers) for x, y in zip(sum(a, []), sum(b, []))]
    if not any(x["sent"] for x in rows):
        raise ValueError("Expected nonzero transfers")
    write(HERE/"waves.csv", rows)
    phases, changes = [], []

    def change(label, key, x, y):
        changes.append(dict(cascade=label, metric=key, off=x, on=y, saved=x-y,
                            reduction_pct=100*(1-y/x) if x else ""))

    def summary(folder):
        with (folder/"timings.csv").open() as f:
            row, = csv.DictReader(f)
        return {k: float(v) for k, v in row.items() if k.endswith("_s")}

    base, new = summary(off), summary(on)
    for k in base:
        change("all", k, base[k], new[k])
    for label, x, y in [("all", sum(a, []), sum(b, [])), *zip(range(1, 4), a, b)]:
        for mode, w in (("off", x), ("on", y)):
            measured = node["analyze"](w, peers)
            for key in ("static_s", "static_mpi_s", "static_bytes", "static_sent", "bytes", "rows"):
                v = sum(t[key] for wave in w for t in wave)
                measured[key] = v/16 if key.endswith("_s") else int(v)
            phases.append(dict(cascade=label, mode=mode, **measured))
        for k in measured:
            if k.endswith("_s") or k in ("bytes", "node_helped"):
                change(label, k, phases[-2][k], phases[-1][k])
    write(HERE/"phases.csv", phases)
    write(HERE/"changes.csv", changes)
    for waves, key in ((a[2], "rows"), (b[2], "static_before"), (a[2], "dp_tasks")):
        print("Correlation with baseline DP", key,
              correlation(relative_load(waves, key, peers), relative_load(a[2], "dp_s", peers)))
    last = rows[25:]
    for k in ("forecast_off_pct", "forecast_on_pct", "actual_off_pct", "actual_on_pct",
              "off_tasks_pct", "on_tasks_pct"):
        print(k, mean(r[k] for r in last))
    print("Waves with lower DP gap", sum(r["on_gap_s"] < r["off_gap_s"] for r in last))
    print("Transfers", phases[-1]["static_sent"], "bytes", phases[-1]["static_bytes"])
    for r in changes:
        if r["cascade"] in ("all", 3) and r["metric"] in (
                "wall_s", "lsh_s", "final_s", "rounds_p3_s", "static_s", "static_mpi_s",
                "dp_between_nodes_gap_s", "pull_wait_s", "dp_s", "pull_s"):
            print(r["cascade"], r["metric"], *(round(r[k], 4) for k in ("off", "on", "saved")))


if __name__ == "__main__":
    main()
