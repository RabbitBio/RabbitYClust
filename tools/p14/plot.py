#!/usr/bin/env python3
"""Plot strong scaling and paired diagnostic rank breakdowns (requires Matplotlib)."""

import argparse
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.ticker import MultipleLocator


# prepare_s is contained in medium_s. Keep all other compute overhead in
# the residual so every bar ends at its own rank's compute_s.
PARTS = [
    ("Medium CC · graph preparation", "#d57332"),
    ("Medium CC · other work", "#12675e"),
    ("Giant CC", "#5873ae"),
    ("Micro CC + overhead", "#aebec9"),
]


def plot(rows, nodes, path):
    pairs = {}
    for row in rows:
        if row["run"] in (f"prof-base{nodes}", f"prof-scan{nodes}"):
            pairs.setdefault(int(row["rank"]), {})[int(row["parallel_scan"])] = row
    order = sorted(pairs, key=lambda r: -float(pairs[r][0]["compute_s"]))
    count = len(order)
    fig, ax = plt.subplots(figsize=(9.0, 2.15 + 0.55 * count))
    fig.subplots_adjust(left=0.145, right=0.96, top=1 - 1.25/fig.get_figheight(),
                        bottom=0.58/fig.get_figheight())
    fig.text(.035, 1 - .08/fig.get_figheight(), f"Final clustering   /   {nodes} nodes, {count} MPI ranks",
             va="top", size=15, weight="bold", color="#102d40")
    fig.text(.035, 1 - .48/fig.get_figheight(),
             "NC-E   ·   NR 100M   ·   24 threads per rank   ·   diagnostic runs   ·   sorted by P13 time",
             size=10, color="#425368")
    fig.legend(handles=[Patch(color=c, label=s) for s, c in PARTS],
               bbox_to_anchor=(.025, 1 - .56/fig.get_figheight()), loc="upper left",
               frameon=False, ncol=4, fontsize=9.3, handlelength=1.1, columnspacing=1.6)
    peak = 0
    for idx, rank in enumerate(order):
        if idx % 2 == 0:
            ax.axhspan(idx - .49, idx + .49, color="#f1f5f7", zorder=0)
        ax.text(-.12, idx, f"R{rank:02}", va="center", weight="bold",
                transform=ax.get_yaxis_transform(), size=10, color="#102d40")
        for flag, name in enumerate(("P13", "P14.1")):
            y = idx + (-.19 if not flag else .19)
            row = pairs[rank][flag]
            sec, prep, medium, giant = (float(row[k]) for k in
                                         ("compute_s", "prepare_s", "medium_s", "giant_s"))
            peak = max(peak, sec)
            ax.text(-.012, y, name, va="center", ha="right",
                    transform=ax.get_yaxis_transform(), size=9, color="#425368")
            left = 0
            for duration, (_, colour) in zip((prep, medium - prep, giant, sec - medium - giant), PARTS):
                ax.barh(y, duration, left=left, height=.32, color=colour)
                left += duration
            ax.annotate(f"{sec:.1f}", (sec, y), xytext=(4, 0), textcoords="offset points",
                        va="center", size=9, color="#102d40")
    ax.set_xlim(0, peak * 1.085)
    ax.set_ylim(count - .5, -.5)
    ax.xaxis.set_major_locator(MultipleLocator(10 if peak < 90 else 20))
    ax.grid(axis="x", color="#dbe2e9", linewidth=.7)
    ax.set_axisbelow(True)
    ax.set_yticks([])
    ax.tick_params(axis="x", labeltop=True, top=False, bottom=False, labelsize=9, colors="#536776")
    ax.set_xlabel("Local refinement time per rank (seconds)", color="#425368")
    for spine in ax.spines.values():
        spine.set_visible(False)
    fig.savefig(path, dpi=175)
    plt.close(fig)


def plot_scaling(rows, path):
    """Strong scaling uses each configuration's own one-node MPI baseline."""
    nodes = (1, 2, 4, 8)
    series = (("p13", "P13", "#a55527", "s"), ("scan", "P14.1", "#006e68", "o"))
    fig, axes = plt.subplots(1, 2, figsize=(10, 5))
    fig.subplots_adjust(left=.08, bottom=.135, top=.72, right=.98, wspace=.2)
    fig.text(.04, .92, "Strong scaling on NR 100M", size=16, color="#102d40", weight="bold")
    fig.text(.04, .856, "NC-E   ·   2 MPI ranks × 24 threads per node   ·   identity 0.90   ·   coverage 0.80",
             size=10.5, color="#425368")
    for ax, (metric, label) in zip(axes, (("final_s", "Final clustering"), ("total_s", "End to end"))):
        ax.set_title(label, loc="left", weight="bold", size=12, color="#102d40")
        ax.set(xlim=(.6, 9.6), ylim=(0, 8.4), xticks=nodes, yticks=(0, 2, 4, 6, 8))
        ax.set_xlabel("Nodes", color="#425368")
        ax.tick_params(colors="#425368", length=0, pad=6)
        ax.grid(axis="y", color="#dee6ec", linewidth=.75)
        ax.set_axisbelow(True)
        for spine in ax.spines.values():
            spine.set_visible(False)
        for key, name, colour, marker in series:
            points = {int(r["nodes"]): float(r["speedup_vs_1"]) for r in rows
                      if r["variant"] == key and r["metric"] == metric}
            ax.plot(nodes, [points[n] for n in nodes], color=colour, lw=2, marker=marker,
                    markerfacecolor="white" if key == "p13" else colour,
                    markeredgewidth=1.5, markersize=6, label=name, zorder=4)
            ax.annotate(f"{points[8]:.2f}×", (8, points[8]), xytext=(7, 0), textcoords="offset points",
                        color=colour, va="center", size=10, weight="bold")
        ax.plot(nodes, nodes, color="#8497a4", lw=1.2, ls="--", label="Ideal", zorder=2)
        ax.plot((2, 8), (1.6, 6.4), color="#526b90", lw=1.5, ls=":", label="80% efficiency", zorder=2)
    axes[0].set_ylabel("Speedup vs. 1 node", color="#425368")
    axes[0].legend(loc="upper left", bbox_to_anchor=(.0, .99), frameon=False,
                   fontsize=9, handlelength=2.1, labelcolor="#253e51")
    fig.savefig(path, dpi=175)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("runs", type=Path)
    runs = parser.parse_args().runs
    with (runs / "ranks.csv").open() as f:
        rows = list(csv.DictReader(f))
    for n in (4, 8):
        plot(rows, n, runs.parent / f"ranks-{n}.png")
    with (runs / "strong.csv").open() as f:
        plot_scaling(list(csv.DictReader(f)), runs.parent / "strong-scaling.png")
