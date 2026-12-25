"""Experiment 33: picture of every measured bend, by the kind of whole number below which it was measured.

    PYTHONPATH=src:experiments ./.venv/bin/python experiments/exp33zx_fig_bend_kinds.py

Reads results/exp33/two_parts.json (made by exp33zy_two_parts.py).  One dot per window: the strength b of the bend below
the whole number k (the part of the curvature that the waves of the large numbers 13 to 600 make, as a part of what
the single-wave law says; F33.76).  Only cut-offs with d = k / conductor of 2.5 and more (below that the measure is
not usable) and a non-zero sign of the character.
Columns: prime, square, third, fourth, fifth power of a prime, composite number.  Dashed marks: mean of the primes divided by 1, 2, 3, 4, 5.
Output: results/exp33/fig_bend_kinds.png
"""
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

OUT = Path(__file__).resolve().parents[1] / "results" / "exp33"
INK, MUTED, GRID = "#1f2328", "#6b7280", "#e5e7eb"
SYS = {"zeta": ("zeta", "#0072B2", "o"), "chi3": ("character mod 3", "#D55E00", "s"), "chi4": ("character mod 4", "#009E73", "^"), "chi5": ("character mod 5", "#7a5195", "D")}
plt.rcParams.update({"font.size": 10, "axes.edgecolor": MUTED, "axes.labelcolor": INK, "xtick.color": INK, "ytick.color": MUTED,
                     "axes.spines.top": False, "axes.spines.right": False, "font.family": "DejaVu Sans"})

rows = [dict(r, rms_ratio=r["b"], correlation=1.0) for r in json.load(open(OUT / "two_parts.json")) if r["d"] >= 2.5]
cols = [("prime", lambda r: r["kind"] == "prime"), ("square of a prime", lambda r: r["kind"] == "prime power" and r["power"] == 2),
        ("third power", lambda r: r["kind"] == "prime power" and r["power"] == 3), ("fourth power", lambda r: r["kind"] == "prime power" and r["power"] == 4),
        ("fifth power", lambda r: r["kind"] == "prime power" and r["power"] == 5),
        ("composite number\n(two or more primes)", lambda r: r["kind"] == "composite")]
fig, ax = plt.subplots(figsize=(10.2, 4.6), dpi=160)
ax.axhline(0, color=MUTED, lw=0.8)
ax.yaxis.grid(True, color=GRID, lw=0.8); ax.set_axisbelow(True)
pm = np.mean([r["rms_ratio"] * np.sign(r["correlation"]) for r in rows if r["kind"] == "prime"])
for i, (name, sel) in enumerate(cols):
    if i < 5:
        ax.plot([i - 0.38, i + 0.38], [pm / (i + 1)] * 2, color=MUTED, lw=1.2, ls=(0, (4, 3)), zorder=1)
    for off, key in zip((-0.3, -0.1, 0.1, 0.3), SYS):
        pts = sorted([r for r in rows if sel(r) and r["system"] == key], key=lambda r: r["rms_ratio"] * np.sign(r["correlation"]))
        clusters = []                                # dots of one system that are close in height are spread sideways
        for r in pts:
            y = r["rms_ratio"] * np.sign(r["correlation"])
            if clusters and abs(y - clusters[-1][-1][0]) < 0.03:
                clusters[-1].append((y, r))
            else:
                clusters.append([(y, r)])
        for cl in clusters:
            for n, (y, r) in enumerate(cl):
                x = i + off + (n - (len(cl) - 1) / 2) * 0.075
                ax.plot(x, y, SYS[key][2], color=SYS[key][1], ms=7.5, mec="white", mew=1.0, zorder=3)
                ax.annotate(str(r["k"]), (x, y), xytext=(0, 7) if len(cl) > 1 else (6, -3), ha="center" if len(cl) > 1 else "left",
                            textcoords="offset points", fontsize=7.5, color=INK, zorder=4)
ax.text(1.0, 0.445, "dashed: the mean of the primes, divided by 1, 2, 3, 4, 5", fontsize=8.5, color=MUTED, ha="left", va="center")
ax.set_xticks(range(len(cols))); ax.set_xticklabels([c[0] for c in cols])
ax.set_xlim(-0.6, len(cols) - 0.4)
ax.set_ylabel("strength of the bend  (1 = what the single-wave law says)")
ax.set_title("How strongly the curve bends just below a whole-number cut-off k   (small numbers at the dots: k)", fontsize=10.5, color=INK, loc="left")
handles = [plt.Line2D([], [], marker=SYS[k][2], color=SYS[k][1], ls="", ms=7.5, mec="white", label=SYS[k][0]) for k in SYS]
ax.legend(handles=handles, frameon=False, loc="upper right", fontsize=9, bbox_to_anchor=(1.0, 1.0))
fig.tight_layout()
fig.savefig(OUT / "fig_bend_kinds.png")
print("written", (OUT / "fig_bend_kinds.png").name)
