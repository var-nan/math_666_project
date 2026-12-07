#!/usr/bin/env python3
"""Plot linear quadtrees written by writeTreeCSV().

Examples
--------
  # one tree, coloured by level, with the Z-order curve and the input points
  python3 plot_tree.py tree.csv --points points.csv --curve -o tree.pdf

  # colour by owner thread instead of level
  python3 plot_tree.py tree.csv --color owner -o owners.pdf

  # before / after balancing, side by side, same colour scale
  python3 plot_tree.py unbalanced.csv balanced.csv \
      --titles "Before balancing" "After balancing" -o balance.pdf

  # zoom into a region (fractions of the domain)
  python3 plot_tree.py tree.csv --zoom 0.4 0.6 0.4 0.6 -o zoom.png

Input CSV:  "# dmax=29" comment line, then header x,y,level,owner.
"""
import argparse
import sys

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection
from matplotlib.colors import BoundaryNorm, ListedColormap


def level_cmap(k):
    """k shades of one hue: coarse levels light, fine levels darker but never near-black."""
    base = plt.get_cmap("Blues")
    if k == 1:
        return ListedColormap([base(0.45)])
    return ListedColormap([base(0.08 + 0.67 * i / (k - 1)) for i in range(k)])


def read_csv(path):
    """Return (dmax, structured array with the columns of the file)."""
    dmax = None
    with open(path) as f:
        first = f.readline()
    if first.startswith("#") and "dmax=" in first:
        dmax = int(first.split("dmax=")[1])
    with open(path) as f:
        lines = [ln for ln in f if not ln.startswith("#")]
    names = lines[0].strip().split(",")
    arr = np.loadtxt(lines[1:], delimiter=",", dtype=np.int64, ndmin=2)
    if arr.size == 0:
        arr = np.zeros((0, len(names)), dtype=np.int64)
    data = {name: arr[:, i] for i, name in enumerate(names)}
    if dmax is None:
        sys.exit(f"{path}: missing '# dmax=...' line")
    return dmax, data


def leaf_polygons(data, dmax):
    """Squares as (n, 4, 2) vertex array in unit-square coordinates."""
    scale = float(1 << dmax)
    x = data["x"] / scale
    y = data["y"] / scale
    s = np.exp2(-data["level"].astype(float))      # side = 2^-level
    return np.stack(
        [np.stack([x, y], 1), np.stack([x + s, y], 1),
         np.stack([x + s, y + s], 1), np.stack([x, y + s], 1)], axis=1), x + s / 2, y + s / 2


def draw(ax, path, args, level_range):
    dmax, data = read_csv(path)
    polys, cx, cy = leaf_polygons(data, dmax)
    n = len(data["x"])

    # thin edges for big trees, and rasterize the fill so PDFs stay small
    lw = 0.6 if n < 2000 else (0.25 if n < 50000 else 0.08)
    pc = PolyCollection(polys, edgecolor="#2b2b2b", linewidths=lw,
                        rasterized=(n > 20000))

    if args.color == "level":
        lo, hi = level_range
        bounds = np.arange(lo - 0.5, hi + 1.5)
        cmap = level_cmap(hi - lo + 1)
        pc.set_array(data["level"])
        pc.set_cmap(cmap)
        pc.set_norm(BoundaryNorm(bounds, cmap.N))
    elif args.color == "owner":
        owners = data["owner"]
        if np.all(owners < 0):
            sys.exit(f"{path}: no owner column values (all -1)")
        k = int(owners.max()) + 1
        base = plt.get_cmap("tab10" if k <= 10 else "tab20")
        cmap = ListedColormap([base(i % base.N) for i in range(k)])
        pc.set_array(owners)
        pc.set_cmap(cmap)
        pc.set_norm(BoundaryNorm(np.arange(-0.5, k + 0.5), k))
    else:  # none
        pc.set_facecolor("white")

    ax.add_collection(pc)

    if args.curve:
        ax.plot(cx, cy, color="red", linewidth=0.6 if n < 2000 else 0.3, alpha=0.9)

    if args.points:
        pd, pts = read_csv(args.points)
        ps = float(1 << pd)
        big = len(pts["x"]) > 2000
        ax.plot(pts["x"] / ps, pts["y"] / ps, "o", color="#f47230",
                markeredgecolor="white", markeredgewidth=0.3 if big else 0.6,
                markersize=1.5 if big else 2.5, zorder=3)

    if args.zoom:
        x0, x1, y0, y1 = args.zoom
        ax.set_xlim(x0, x1)
        ax.set_ylim(y0, y1)
    else:
        ax.set_xlim(0, 1)
        ax.set_ylim(0, 1)
    ax.set_aspect("equal")
    ax.set_xticks([])
    ax.set_yticks([])
    return pc, n


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("csv", nargs="+", help="tree CSV file(s); several -> side by side")
    ap.add_argument("-o", "--out", default="tree.pdf", help="output file (.pdf, .png, .svg)")
    ap.add_argument("--color", choices=["level", "owner", "none"], default="level")
    ap.add_argument("--curve", action="store_true", help="draw the Z-order curve")
    ap.add_argument("--points", help="points CSV to overlay")
    ap.add_argument("--titles", nargs="+", help="one title per CSV")
    ap.add_argument("--zoom", nargs=4, type=float, metavar=("X0", "X1", "Y0", "Y1"))
    ap.add_argument("--size", type=float, default=5.0, help="panel size in inches")
    ap.add_argument("--dpi", type=int, default=300)
    args = ap.parse_args()

    # common level range so side-by-side panels share one colour scale
    lo, hi = 10**9, -1
    for p in args.csv:
        _, d = read_csv(p)
        lo, hi = min(lo, int(d["level"].min())), max(hi, int(d["level"].max()))

    k = len(args.csv)
    fig, axes = plt.subplots(1, k, figsize=(args.size * k + 0.8, args.size), squeeze=False)
    pc = None
    for i, (ax, p) in enumerate(zip(axes[0], args.csv)):
        pc, n = draw(ax, p, args, (lo, hi))
        title = args.titles[i] if args.titles and i < len(args.titles) else p
        ax.set_title(f"{title}  ({n:,} leaves)", fontsize=10)

    if args.color != "none":
        cb = fig.colorbar(pc, ax=axes[0].tolist(), fraction=0.03, pad=0.02)
        if args.color == "level":
            cb.set_label("level")
            cb.set_ticks(range(lo, hi + 1, max(1, (hi - lo) // 10)))
        else:
            cb.set_label("owner (thread)")
            cb.set_ticks(range(0, int(round(pc.norm.boundaries[-1] + 0.5))))

    fig.savefig(args.out, dpi=args.dpi, bbox_inches="tight")
    print(f"wrote {args.out}")


if __name__ == "__main__":
    main()