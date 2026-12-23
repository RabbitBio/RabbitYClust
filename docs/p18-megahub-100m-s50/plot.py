"""Recreate strong-scaling.png from the two comparisons in this directory."""
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.ticker import PercentFormatter


root = Path(__file__).resolve().parent


def column(name, key):
    with (root / name).open() as stream:
        return [float(row[key]) for row in csv.DictReader(stream)]


nodes = [int(n) for n in column("comparison.csv", "nodes")]
assert nodes == [1, 2, 4, 8]
ink, grey, teal, rust, line = "#132E46", "#54677D", "#00756C", "#B4551D", "#DDE6EE"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10, "text.color": ink,
                     "xtick.color": grey, "ytick.color": grey, "axes.labelcolor": grey})
fig, axes = plt.subplots(1, 2, figsize=(11.8, 5.45), dpi=170)
fig.subplots_adjust(left=0.068, right=0.971, top=0.715, bottom=0.156, wspace=0.26)
fig.text(0.045, 0.906, "P18 MPI   /   Strong scaling with distributed MegaHubRehome",
         weight="bold", size=16.5)
fig.text(0.045, 0.848, "NC-E   •   NR100M   •   s = 0.50   •   cov = 0.80   •   2 MPI ranks × 24 cores per node",
         color=grey, size=11)
ax, eff = axes
ax.set_title("End-to-end speedup", loc="left", weight="bold", pad=10, size=12)
ax.set(xlim=(0.55, 9.72), ylim=(0, 8.5), xticks=nodes, yticks=[0, 2, 4, 6, 8])
ax.plot(nodes, nodes, color="#91A5B8", lw=1.6, ls=(0, (4, 4)), label="Ideal")
eff.set_title("Parallel efficiency", loc="left", weight="bold", pad=10, size=12)
eff.set(xlim=(-0.20, 3.86), ylim=(0, 107), xticks=list(range(4)), xticklabels=nodes)
eff.yaxis.set_major_formatter(PercentFormatter(100))
eff.axhline(100, color="#91A5B8", lw=1.6, ls=(0, (4, 4)))
for plot, x, metric in ((ax, nodes, "speedup"), (eff, list(range(4)), "eff_pct")):
    plot.spines[["top", "right", "left"]].set_visible(False)
    plot.spines["bottom"].set_color(line)
    plot.grid(axis="y", color=line, lw=0.8)
    plot.set_axisbelow(True)
    plot.tick_params(length=0, pad=7)
    plot.set_xlabel("Nodes", labelpad=6)
    for prefix, col, marker, label in [
            ("old", grey, "s", "Before"),
            ("new", teal, "o", "Distributed (4 & 8 rerun)")]:
        y = column("comparison.csv", prefix + "_" + metric)
        plot.plot(x, y, lw=2.2, c=col, marker=marker, ms=7, mec="white", mew=1.0, label=label)
        mark = f"{y[-1]:.2f}×" if plot is ax else f"{y[-1]:.1f}%"
        plot.annotate(mark, (x[-1], y[-1]), xytext=(9, -4 if prefix == "old" else 0),
                      textcoords="offset points", color=col, weight="bold", va="center")
    first = column("first/comparison.csv", "new_" + metric)
    plot.scatter(x[2:], first[2:], s=33, facecolor="white", edgecolor=rust, linewidth=1.6,
                 marker="D", zorder=5, label="Distributed (4 & 8 first run)")
handles, labels = ax.get_legend_handles_labels()
order = [2, 3, 1, 0]
fig.legend([handles[i] for i in order], [labels[i] for i in order], loc="center left",
           bbox_to_anchor=(0.035, 0.794), ncol=4, frameon=False, columnspacing=1.8)
fig.savefig(root / "strong-scaling.png", facecolor="white")
