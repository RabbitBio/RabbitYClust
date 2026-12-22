#!/usr/bin/env python3
"""Plot the NC-E strong scaling results produced by strong_scaling.py."""

import argparse
import csv
from math import ceil, isfinite
from pathlib import Path


NODES = (1, 2, 4, 8)
SERIES = (
    ("total_s", "End to end", "#165BC1", '<circle r="6"/>'),
    ("core_s", "Core clustering", "#007868", '<rect x="-6" y="-6" width="12" height="12"/>'),
    ("lsh_s", "LSH grouping", "#C14B14", '<path d="M0 -8 L7 6 H-7 Z"/>'),
    ("final_s", "Final clustering", "#8042AB", '<path d="M0 -8 L8 0 L0 8 L-8 0 Z"/>'),
)
INK, MUTED, GRID = "#142C44", "#486077", "#DCE5EE"


def read(path):
    data = {}
    metrics = {s[0] for s in SERIES}
    with path.open(newline="") as stream:
        for row in csv.DictReader(stream):
            if row["metric"] not in metrics:
                continue
            key = row["metric"], int(row["nodes"])
            pair = float(row["speedup_vs_1"]), float(row["efficiency_vs_1_pct"])
            if key in data or not all(isfinite(v) and v > 0 for v in pair):
                raise ValueError(f"Invalid scaling data for {key}")
            data[key] = pair
    for metric, *_ in SERIES:
        for n in NODES:
            speed, efficiency = data[metric, n]
            if (n == 1 and speed != 1) or abs(efficiency - speed * 100 / n) > 5e-5:
                raise ValueError(f"Inconsistent one-node baseline for {metric} at {n} nodes")
    return data


def plot(data):
    svg = ['<svg xmlns="http://www.w3.org/2000/svg" width="1280" height="864" '
           'viewBox="0 0 1280 864" role="img" aria-labelledby="title desc">',
           '<title id="title">YClust P16.3 strong scaling on NC-E</title>',
           '<desc id="desc">Speedup and parallel efficiency relative to one MPI node. '
           'The table gives exact plotted values for all four timing scopes.</desc>',
           '<rect width="1280" height="864" fill="white"/>',
           '<g font-family="Inter, Arial, DejaVu Sans, sans-serif" style="font-variant-numeric:tabular-nums">']
    add = svg.append

    def text(x, y, label, size=18, color=INK, weight=400, anchor="start"):
        add(f'<text x="{x}" y="{y}" font-size="{size}" font-weight="{weight}" '
            f'fill="{color}" text-anchor="{anchor}">{label}</text>')

    def line(x, y, end, color=GRID, width=1, dash="none"):
        add(f'<path d="M{x} {y} H{end}" stroke="{color}" stroke-width="{width}" '
            f'stroke-dasharray="{dash}"/>')

    def marker(x, y, color, shape):
        add(f'<g transform="translate({x} {y})" fill="{color}" stroke="white" '
            f'stroke-width="1.6">{shape}</g>')

    text(54, 59, "YClust strong scaling", 36, weight=700)
    text(1226, 56, "P16.3   /   NC-E", 21, MUTED, 700, "end")
    text(55, 96, "100M sequences   ·   2 MPI ranks × 24 threads per node   ·   s = 0.90   ·   Sharded output",
         20, MUTED)
    for i, (_, label, color, shape) in enumerate(SERIES):
        x = 56 + 302 * i
        line(x, 139, x + 44, color, 3)
        marker(x + 22, 139, color, shape)
        text(x + 57, 146, label, 20, weight=600)
    line(54, 169, 1226)

    for j, (title, target, tick, unit) in enumerate((
            ("Speedup", "Ideal scaling", 2, "×"), ("Parallel efficiency", "80% target", 20, "%"))):
        left, right = 114 + 614 * j, 594 + 614 * j
        top, bottom = 246, 492
        maximum = max(data[m, n][j] for m, *_ in SERIES for n in NODES)
        upper = max(100 if j else 8, tick * ceil(maximum / tick))

        def x(n):
            return round(left + (n - 1) * (right - left) / 7, 2)

        def y(value):
            return round(bottom - value * (bottom - top) / upper, 2)

        text(left - 60, 211, title, 24, weight=700)
        line(right - 175, 204, right - 135, MUTED, 2, "7 5")
        text(right - 122, 210, target, 17, MUTED)
        for value in range(0, upper + 1, tick):
            line(left, y(value), right)
            text(left - 14, y(value) + 6, f"{value}{unit}", 17, MUTED, anchor="end")
        for n in NODES:
            text(x(n), 520, n, 18, MUTED, anchor="middle")
        text((left + right) / 2, 545, "Nodes", 17, MUTED, anchor="middle")
        add(f'<path d="M{left} {y(80 if j else 1)} L{right} {y(80 if j else 8)}" '
            f'stroke="{MUTED}" stroke-width="2" stroke-dasharray="7 5"/>')
        for metric, _, color, shape in reversed(SERIES):
            points = [(x(n), y(data[metric, n][j])) for n in NODES]
            coords = " ".join(f"{a},{b}" for a, b in points)
            add(f'<polyline points="{coords}" fill="none" stroke="{color}" '
                'stroke-width="3.2" stroke-linejoin="round"/>')
            for a, b in points[1:]:
                marker(a, b, color, shape)
        marker(left, y(100 if j else 1), INK, '<circle r="6"/>')

    add('<rect x="54" y="569" width="1172" height="42" fill="#ECF2F8" rx="5"/>')
    text(70, 597, "Speedup / efficiency", 18, weight=700)
    for i, n in enumerate(NODES):
        text(403 + 231 * i, 597, "1 node" if n == 1 else f"{n} nodes", 18, INK, 700, "middle")
    for i, (metric, label, color, shape) in enumerate(SERIES):
        baseline = 640 + 43 * i
        marker(78, baseline - 6, color, shape)
        text(98, baseline, label, 18, weight=600)
        for k, n in enumerate(NODES):
            speed, efficiency = data[metric, n]
            text(403 + 231 * k, baseline, f"{speed:.2f}× / {efficiency:.1f}%", 18, INK,
                 600 if i == 0 else 400, "middle")
        line(54, baseline + 14, 1226)
    text(54, 814, "Speedup uses the one-node MPI time for each stage. Efficiency is speedup divided by node count.",
         17, MUTED)
    text(54, 840, "Core clustering combines LSH grouping and final clustering. End-to-end time includes input and output.",
         17, MUTED)
    return "\n".join(svg + ["</g>", "</svg>", ""])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("runs", type=Path)
    runs = parser.parse_args().runs
    (runs.parent / "strong-scaling.svg").write_text(plot(read(runs / "strong.csv")), encoding="utf-8")
