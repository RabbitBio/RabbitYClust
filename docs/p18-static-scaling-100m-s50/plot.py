"""Render P18 strong-scaling.png from the adjacent four-run timings.csv."""
import csv
import math
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import PercentFormatter


ROOT = Path(__file__).resolve().parent
NODES = (1, 2, 4, 8)
INK, MUTED, GRID = "#122B45", "#526980", "#DCE5EC"
BLUE, TEAL, RUST = "#185AC3", "#007967", "#B85114"
STEP = {"wall_s": ("End-to-end", BLUE, "o"),
        "lsh_s": ("LSH", RUST, "^"),
        "final_s": ("Final", TEAL, "s")}


def read_times():
    with (ROOT / "timings.csv").open(encoding="utf-8-sig", newline="") as stream:
        rows = sorted(csv.DictReader(stream), key=lambda r: int(r["nodes"]))
    if tuple(int(r["nodes"]) for r in rows) != NODES:
        raise ValueError("Expected one run each for 1, 2, 4 and 8 nodes")
    ranks = int(rows[0]["ranks"])
    if ranks < 1 or any(int(r["ranks"]) != ranks * n for r, n in zip(rows, NODES)):
        raise ValueError("Strong scaling requires a constant number of MPI ranks per node")
    times = {key: [float(r[key]) for r in rows] for key in STEP}
    if any(not math.isfinite(t) or t <= 0 for series in times.values() for t in series):
        raise ValueError("All wall_s, lsh_s and final_s measurements must be finite and positive")
    return ranks, times


def endpoint_labels(ax, efficiency):
    # Keep labels distinct even if two phases finish at nearly the same efficiency.
    low, high = ax.get_ylim()
    gap = (high - low) * 0.090
    keys = sorted(STEP, key=lambda k: efficiency[k][-1])
    pos = [efficiency[k][-1] for k in keys]
    for i in range(1, len(pos)):
        pos[i] = max(pos[i], pos[i-1] + gap)
    pos[-1] = min(pos[-1], high - 0.4 * gap)
    for i in range(len(pos) - 2, -1, -1):
        pos[i] = min(pos[i], pos[i+1] - gap)
    for k, y in zip(keys, pos):
        name, col, _ = STEP[k]
        value = efficiency[k][-1]
        ax.plot([8.20, 8.43], [value, y], lw=1.2, color=col, clip_on=False)
        ax.text(8.55, y, f"{name}  {value:.1f}%", va="center", color=col,
                weight="bold", size=10.5)


def main():
    ranks, times = read_times()
    speed = [times["wall_s"][0] / t for t in times["wall_s"]]
    efficiency = {k: [100 * series[0] / (n * t) for n, t in zip(NODES, series)]
                  for k, series in times.items()}
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 11,
                         "text.color": INK, "xtick.color": MUTED, "ytick.color": MUTED})
    fig = plt.figure(figsize=(13.3, 6.6), dpi=160, facecolor="white")
    fig.text(.044, .886, "MPI strong scaling on NR100M", weight="bold", size=21)
    fig.text(.045, .819, f"RabbitYClust P18    /    NC-E    /    s = 0.50    /    cov = 0.80"
             f"    /    {ranks} MPI ranks per node", color=MUTED, size=11)
    wall = times["wall_s"]
    fig.text(.962, .886, f"{wall[0]/60:.2f} → {wall[-1]/60:.2f} min",
             ha="right", size=19, weight="bold", color=BLUE)
    fig.text(.962, .819, "Wall time from 1 to 8 nodes", ha="right", color=MUTED)
    for y in (.774, .114):
        fig.add_artist(Line2D([.045, .962], [y, y], transform=fig.transFigure, lw=1, color=GRID))

    left = fig.add_axes([.073, .235, .365, .425])
    right = fig.add_axes([.560, .235, .272, .425])
    for ax, title in [(left, "End-to-end speedup"), (right, "Parallel efficiency")]:
        ax.set_title(title, loc="left", size=14, weight="bold", pad=16)
        ax.set(xlim=(.72, 8.15), xticks=NODES)
        ax.set_xlabel("Nodes", labelpad=7, color=MUTED)
        ax.set_axisbelow(True)
        ax.grid(axis="y", color=GRID, lw=.8)
        ax.spines[["left", "top", "right"]].set_visible(False)
        ax.spines["bottom"].set_color(GRID)
        ax.tick_params(length=0, pad=7)

    left.set(ylim=(0, max(8, max(speed)) * 1.045), yticks=range(0, 9, 2))
    left.yaxis.set_major_formatter("{x:.0f}×")
    left.plot(NODES, NODES, color="#8297AC", lw=1.7, ls=(0, (4, 3)))
    ideal_y = 14 if abs(speed[-1] - 8) < .65 else 0
    left.annotate("Ideal", (8, 8), (10, ideal_y), textcoords="offset points", va="center", color=MUTED)
    left.plot(NODES, speed, c=BLUE, marker="o", ms=8.5, lw=2.8, mec="white", mew=1.4)
    for n, value in zip(NODES, speed):
        offset = (10, 0) if n == 8 else (9, -14)
        left.annotate(f"{value:.2f}×", (n, value), offset, textcoords="offset points",
                      va="center", ha="left" if n == 8 else "center", weight="bold", color=BLUE)

    lo = min(min(row) for row in efficiency.values())
    hi = max(max(row) for row in efficiency.values())
    floor = max(0, 10 * math.floor((lo - 2) / 10))
    top = 5 * math.ceil((hi + 1) / 5)
    step = 10 if top - floor <= 65 else 20
    right.set(ylim=(floor, top), yticks=range(floor, top + 1, step))
    right.yaxis.set_major_formatter(PercentFormatter(100, decimals=0))
    for k in ("final_s", "lsh_s", "wall_s"):
        _, col, marker = STEP[k]
        right.plot(NODES, efficiency[k], c=col, lw=2.8 if k == "wall_s" else 2,
                   marker=marker, ms=8.5, mec="white", mew=1.4, markevery=[1, 2, 3])
    right.scatter([1], [100], s=76, c=INK, edgecolors="white", linewidths=1.4, zorder=5)
    endpoint_labels(right, efficiency)
    fig.text(.045, .052, "Each series uses its own 1-node MPI time as the baseline.",
             color=MUTED, size=10.5)
    fig.text(.962, .052, "Speedup = T₁ / Tₙ      ·      Efficiency = speedup / nodes",
             color=MUTED, ha="right", size=10.5)
    fig.savefig(ROOT / "strong-scaling.png", facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    main()
