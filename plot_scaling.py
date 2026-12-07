#!/usr/bin/env python3
"""Scaling figures from octree_bench result CSVs.

  python3 plot_scaling.py --strong results_strong.csv --weak results_weak.csv -o figs

Writes (PDF for Beamer + PNG preview):
  strong_speedup     speedup T(1)/T(p) per distribution, with the ideal line
  strong_efficiency  parallel efficiency T(1)/(p T(p))
  phase_breakdown    stacked time per phase vs threads (one distribution)
  weak_scaling       time vs threads with n/p fixed
  runtime_vs_n       time vs n (log-log) at 1 and max threads, with an n log n guide

Every timing is the MEDIAN over repetitions.
"""
import argparse
import csv
import math
import os
from collections import defaultdict
from statistics import median

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter, NullFormatter

# Validated categorical palette (fixed order). Each series also gets its own
# marker, so identity never relies on colour alone.
COLORS = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac"]
MARKERS = ["o", "s", "^", "D", "v"]
DIST_ORDER = ["gaussian", "uniform", "circle"]
PHASES = [("t_sort", "Sort (Alg. 1)"),
          ("t_construct", "Construct (Alg. 1)"),
          ("t_blocks", "Blocks (Alg. 4)"),
          ("t_local", "Local balance (Alg. 7)"),
          ("t_boundary", "Boundary ripple (Alg. 9)")]
TEXT = "#191919"
TEXT2 = "#666666"
GRID = "#e6e6e6"

plt.rcParams.update({
    "font.size": 11, "axes.edgecolor": TEXT2, "axes.labelcolor": TEXT,
    "xtick.color": TEXT2, "ytick.color": TEXT2, "axes.titlesize": 12,
    "axes.titleweight": "bold", "legend.frameon": False,
    "axes.spines.top": False, "axes.spines.right": False,
})


def load(path):
    """{(dist, n, threads): {column: median value}}"""
    rows = defaultdict(lambda: defaultdict(list))
    with open(path) as f:
        for r in csv.DictReader(f):
            key = (r["dist"], int(r["n"]), int(r["threads"]))
            for k, v in r.items():
                if k.startswith("t_") or k.startswith("leaves") or k in (
                        "boundary_leaves", "ripple_rounds", "ripple_splits"):
                    rows[key][k].append(float(v))
    return {k: {c: median(v) for c, v in cols.items()} for k, cols in rows.items()}


def dists_in(data):
    present = {k[0] for k in data}
    return [d for d in DIST_ORDER if d in present] + sorted(present - set(DIST_ORDER))


def style(ax, xlabel, ylabel, threads=None):
    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)
    ax.grid(True, color=GRID, linewidth=0.8)
    ax.set_axisbelow(True)
    if threads:
        ax.set_xscale("log", base=2)
        ax.set_xticks(threads)
        ax.set_xticklabels([str(t) for t in threads])


def save(fig, outdir, name):
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(outdir, f"{name}.{ext}"), dpi=200, bbox_inches="tight")
    plt.close(fig)
    print("wrote", os.path.join(outdir, name + ".{pdf,png}"))


def strong_plots(data, outdir, n_strong):
    dists = dists_in(data)
    if n_strong is None:
        n_strong = max(k[1] for k in data)
    threads = sorted({k[2] for k in data if k[1] == n_strong})
    if len(threads) < 2:
        print("strong: need >= 2 thread counts for n =", n_strong)
        return

    for kind in ("speedup", "efficiency"):
        fig, ax = plt.subplots(figsize=(5.2, 4))
        if kind == "speedup":
            ax.plot(threads, threads, "--", color=TEXT2, linewidth=1.2, label="Ideal")
        else:
            ax.axhline(1.0, linestyle="--", color=TEXT2, linewidth=1.2, label="Ideal")
        for i, d in enumerate(dists):
            if (d, n_strong, 1) not in data:
                continue
            t1 = data[(d, n_strong, 1)]["t_total"]
            ps = [p for p in threads if (d, n_strong, p) in data]
            sp = [t1 / data[(d, n_strong, p)]["t_total"] for p in ps]
            ys = sp if kind == "speedup" else [s / p for s, p in zip(sp, ps)]
            ax.plot(ps, ys, color=COLORS[i], marker=MARKERS[i], markersize=8,
                    linewidth=2, label=d.capitalize())
            # direct label at the last point
            ax.annotate(f"{ys[-1]:.1f}" + ("x" if kind == "speedup" else ""),
                        (ps[-1], ys[-1]), textcoords="offset points", xytext=(6, 0),
                        va="center", fontsize=9, color=TEXT)
        style(ax, "Threads", "Speedup  T(1) / T(p)" if kind == "speedup"
              else "Efficiency  T(1) / (p·T(p))", threads)
        if kind == "efficiency":
            ax.set_ylim(0, 1.1)
        ax.set_title(f"Strong scaling, n = {n_strong:,} points")
        ax.legend(loc="upper left")
        save(fig, outdir, f"strong_{kind}")


def breakdown_plot(data, outdir, n_strong, dist):
    if n_strong is None:
        n_strong = max(k[1] for k in data)
    threads = sorted(p for (d, n, p) in data if d == dist and n == n_strong)
    if not threads:
        print("breakdown: no data for", dist, n_strong)
        return
    fig, ax = plt.subplots(figsize=(6.2, 4))
    x = list(range(len(threads)))
    bottom = [0.0] * len(threads)
    for i, (col, label) in enumerate(PHASES):
        vals = [data[(dist, n_strong, p)].get(col, 0.0) for p in threads]
        ax.bar(x, vals, bottom=bottom, width=0.6, color=COLORS[i], label=label,
               edgecolor="white", linewidth=1.5)
        bottom = [b + v for b, v in zip(bottom, vals)]
    for xi, tot in zip(x, bottom):
        ax.annotate(f"{tot:.2f} s", (xi, tot), textcoords="offset points", xytext=(0, 3),
                    ha="center", fontsize=9, color=TEXT)
    ax.set_xticks(x)
    ax.set_xticklabels([str(p) for p in threads])
    style(ax, "Threads", "Time (s)")
    ax.grid(axis="x", visible=False)
    ax.set_title(f"Time per phase, {dist}, n = {n_strong:,}")
    handles, labels = ax.get_legend_handles_labels()
    ax.legend(handles[::-1], labels[::-1], loc="upper left", bbox_to_anchor=(1.01, 1.0))
    save(fig, outdir, "phase_breakdown")


def weak_plot(data, outdir):
    dists = dists_in(data)
    threads = sorted({k[2] for k in data})
    fig, ax = plt.subplots(figsize=(5.2, 4))
    for i, d in enumerate(dists):
        pts = sorted((p, v["t_total"], n) for (dd, n, p), v in data.items() if dd == d)
        if not pts:
            continue
        ax.plot([p for p, _, _ in pts], [t for _, t, _ in pts], color=COLORS[i],
                marker=MARKERS[i], markersize=8, linewidth=2, label=d.capitalize())
    per = sorted({n // p for (d, n, p) in data})
    style(ax, "Threads", "Time (s)", threads)
    ax.set_ylim(bottom=0)
    ax.set_title("Weak scaling, " + (f"{per[0]:,} points per thread" if len(per) == 1
                                     else "n/p fixed"))
    ax.legend(loc="upper left")
    save(fig, outdir, "weak_scaling")


def runtime_vs_n(data, outdir, dist):
    ns = sorted({n for (d, n, p) in data if d == dist})
    if len(ns) < 2:
        print("runtime_vs_n: need >= 2 sizes for", dist)
        return
    pmax = max(p for (d, n, p) in data if d == dist)
    fig, ax = plt.subplots(figsize=(5.2, 4))
    series = [(1, 0)] + ([(pmax, 1)] if pmax > 1 else [])
    for p, i in series:
        xs = [n for n in ns if (dist, n, p) in data]
        ys = [data[(dist, n, p)]["t_total"] for n in xs]
        ax.plot(xs, ys, color=COLORS[i], marker=MARKERS[i], markersize=8, linewidth=2,
                label=f"{p} thread" + ("s" if p > 1 else ""))
    # n log n guide through the first 1-thread point
    x0 = ns[0]
    y0 = data[(dist, x0, 1)]["t_total"]
    guide = [y0 * (n * math.log(n)) / (x0 * math.log(x0)) for n in ns]
    ax.plot(ns, guide, ":", color=TEXT2, linewidth=1.5, label="∝ n log n")
    ax.set_xscale("log")
    ax.set_yscale("log")
    style(ax, "Points n", "Time (s)")
    human = lambda v, _: (f"{v/1e6:g}M" if v >= 1e6 else f"{v/1e3:g}k" if v >= 1e3 else f"{v:g}")
    ax.set_xticks(ns)
    ax.xaxis.set_major_formatter(FuncFormatter(human))
    ax.xaxis.set_minor_formatter(NullFormatter())
    ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
    ax.yaxis.set_minor_formatter(NullFormatter())
    ax.set_title(f"Runtime vs problem size, {dist}")
    ax.legend(loc="upper left")
    save(fig, outdir, "runtime_vs_n")


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--strong", help="results CSV of the strong-scaling runs")
    ap.add_argument("--weak", help="results CSV of the weak-scaling runs")
    ap.add_argument("-o", "--outdir", default="figs")
    ap.add_argument("--n", type=int, help="problem size for the strong plots (default: largest)")
    ap.add_argument("--dist", default="gaussian", help="distribution for breakdown / runtime_vs_n")
    args = ap.parse_args()
    os.makedirs(args.outdir, exist_ok=True)

    if args.strong:
        s = load(args.strong)
        strong_plots(s, args.outdir, args.n)
        breakdown_plot(s, args.outdir, args.n, args.dist)
        runtime_vs_n(s, args.outdir, args.dist)
    if args.weak:
        weak_plot(load(args.weak), args.outdir)


if __name__ == "__main__":
    main()
