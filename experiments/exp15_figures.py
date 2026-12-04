"""Experiment 15: figures.

    PYTHONPATH=src .venv/bin/python experiments/exp15_figures.py

Reads results/exp15/analysis.json, gram.json, reference_curve.json.
fig1_more_lfunctions.png   error against u for four new kinds of L-function, with the random-matrix curve
fig2_fine_structure.png    measured error / random-matrix prediction: (left) against u, by height;
                           (right) against X / (q t / 2 pi), where the steps are
"""

from __future__ import annotations

import json

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from zv import RESULTS

OUT = RESULTS / "exp15"
SURFACE, TEXT, TEXT_2, GRID = "#ffffff", "#191919", "#666666", "#e6e6e6"
BLUE, ORANGE, AQUA, PURPLE = "#257de0", "#f47230", "#00b894", "#8a63d2"


def style():
    plt.rcParams.update(
        {
            "figure.facecolor": SURFACE, "axes.facecolor": SURFACE, "savefig.facecolor": SURFACE,
            "font.family": "sans-serif", "font.sans-serif": ["Helvetica Neue", "Helvetica", "Arial", "DejaVu Sans"],
            "font.size": 11, "text.color": TEXT, "axes.labelcolor": TEXT_2, "axes.edgecolor": GRID,
            "xtick.color": TEXT_2, "ytick.color": TEXT_2, "xtick.major.size": 0, "ytick.major.size": 0,
            "xtick.minor.size": 0, "ytick.minor.size": 0, "axes.grid": True, "grid.color": GRID, "grid.linewidth": 1,
            "axes.spines.top": False, "axes.spines.right": False, "axes.spines.left": False,
            "legend.frameon": False, "legend.fontsize": 10, "axes.axisbelow": True,
        }
    )


def window(a, name, lo):
    for w in a["sets"].get(name, []):
        if w["L_lo"] == lo:
            return w
    return None


def fig1(a, g):
    fig, ax = plt.subplots(figsize=(9.6, 5.8))
    u, e = np.array(g["u"]), np.array(g["rms_error"])
    sel = (u >= 0.1) & (u <= 3.0)
    ax.plot(u[sel], e[sel], color=TEXT_2, lw=2, label="random-matrix prediction (no fitted number)", zorder=2)
    series = []
    w = window(a, "chi3", 8.0)
    if w:
        series.append((w["bins"], BLUE, "o", f"real character mod 3, heights {w['height_lo']:,.0f} to {w['height_hi']:,.0f} ({w['zeros']:,} zeros)"))
    w = window(a, "chi5c_a", 8.0)
    if w:
        series.append((w["bins"], ORANGE, "s", f"complex character mod 5 (order 4), heights {w['height_lo']:,.0f} to {w['height_hi']:,.0f} ({w['zeros']:,} zeros)"))
    for fam, lab in (("q100000", "real characters, modulus near 100,000, heights below 20"), ("q1000", "real characters, modulus near 1000, heights below 93")):
        if fam in a["all_zeros"]:
            b = a["all_zeros"][fam]
            nz = max(x["zeros"] for x in b)
            series.append((b, AQUA, "^", f"{lab} ({nz:,} zeros)"))
            break
    if "delta" in a["all_zeros"]:
        b = a["all_zeros"]["delta"]
        series.append((b, PURPLE, "D", f"Ramanujan Δ (degree 2), heights below 450 ({max(x['zeros'] for x in b)} zeros)"))
    sizes = [10.5, 7.5, 6.0, 5.5]
    for k, (bins, color, marker, label) in enumerate(series):
        ax.plot([b["u"] for b in bins], [b["rms"] for b in bins], marker, ms=sizes[k], color=color, mec=SURFACE, mew=0.9, label=label, zorder=3 + k, ls="none")
    ax.set_yscale("log")
    ax.set_xlim(0, 3.05)
    ax.set_xlabel("u = ln(cut-off X*) / (2π × density of zeros);   for a character: ln X* / ln(q × height / 2π)")
    ax.set_ylabel("typical error, fraction of the gap")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.15), ncol=1)
    ax.set_title("One curve for very different L-functions", loc="left", fontsize=13, fontweight="bold", color=TEXT, pad=24)
    ax.text(0, 1.03, "Error of zeros estimated from primes only: high zeros, complex characters, large moduli and a degree-2 function",
            transform=ax.transAxes, fontsize=10, color=TEXT_2, va="bottom")
    fig.tight_layout()
    fig.savefig(OUT / "fig1_more_lfunctions.png", dpi=160)
    plt.close(fig)


def fig2(a, gr):
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.2, 5.9))
    # left: ratio against u for windows of height, character mod 3 (filled) and zeta at the same L (open)
    colors = {4.0: PURPLE, 6.0: AQUA, 7.0: ORANGE, 8.0: BLUE}
    for lo, color in colors.items():
        w = window(a, "chi3", lo)
        if w:
            b = w["bins"]
            ax1.errorbar([x["u"] for x in b], [x["ratio"] for x in b], yerr=[x["ratio_err"] for x in b], fmt="o", ms=5.5, color=color,
                         mec=SURFACE, mew=0.8, elinewidth=1, label=f"mod 3, heights {w['height_lo']:,.0f}–{w['height_hi']:,.0f}", zorder=3)
        z = window(a, "zeta", lo)
        if z:
            b = z["bins"]
            ax1.plot([x["u"] for x in b], [x["ratio"] for x in b], "-", lw=1.2, color=color, alpha=0.9,
                     label=f"zeta, heights {z['height_lo']:,.0f}–{z['height_hi']:,.0f}", zorder=2)
    ax1.axhline(1.0, color=TEXT_2, lw=2, zorder=1)
    ax1.set_xlim(0.1, 2.35)
    ax1.set_ylim(0.62, 1.2)
    ax1.set_xlabel("u = ln X* / ln(q × height / 2π)")
    ax1.set_ylabel("measured error / random-matrix prediction")
    ax1.legend(loc="upper center", bbox_to_anchor=(0.5, -0.15), ncol=2, fontsize=9,
               title="Same colour = same ln(q × height / 2π): 4–6, 6–7, 7–8, 8–9. Gray line: the random-matrix curve", title_fontsize=9)
    ax1.set_title("Approach to the curve with height", loc="left", fontsize=12, fontweight="bold", color=TEXT, pad=10)
    # right: ratio against X / (q t / 2 pi)
    names = [("zeta", BLUE, "zeta  (q/φ(q) = 1)"), ("chi3", ORANGE, "real character mod 3  (1.5)"),
             ("chi4", AQUA, "real character mod 4  (2)"), ("chi5c_a", PURPLE, "complex character mod 5  (1.25)")]
    for name, color, label in names:
        rows = [r for r in gr["steps"].get(name, []) if r["L_lo"] == 8.0]
        if not rows:
            continue
        r = rows[0]
        ax2.plot(np.exp(r["v"]), r["ratio"], "-o", ms=3.5, lw=1.2, color=color, label=label, zorder=3)
    ax2.axhline(1.0, color=TEXT_2, lw=2, zorder=1)
    for m, lab in ((0.5, "½"), (1, "1"), (2, "2"), (3, "3")):
        ax2.axvline(m, color=TEXT_2, lw=0.8, ls=":", zorder=1)
    ax2.set_xscale("log")
    from matplotlib.ticker import NullFormatter
    ax2.xaxis.set_minor_formatter(NullFormatter())
    ax2.set_xticks([0.25, 0.5, 1, 2, 3, 4])
    ax2.set_xticklabels(["¼", "½", "1", "2", "3", "4"])
    ax2.set_xlim(0.2, 5)
    ax2.set_ylim(0.62, 1.2)
    ax2.set_xlabel("X / (q × height / 2π)      (X = largest prime used)")
    ax2.legend(loc="upper center", bbox_to_anchor=(0.5, -0.15), ncol=2, fontsize=9,
               title="Zeros with ln(q × height / 2π) between 8 and 9. Gray line: the random-matrix curve", title_fontsize=9)
    ax2.set_title("Steps where X passes a multiple of q × height / 2π", loc="left", fontsize=12, fontweight="bold", color=TEXT, pad=10)
    fig.suptitle("At the level of a few per cent the curve has a fine structure; its size depends on the function",
                 x=0.012, ha="left", fontsize=13, fontweight="bold", color=TEXT)
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    fig.savefig(OUT / "fig2_fine_structure.png", dpi=160)
    plt.close(fig)


def main():
    style()
    a = json.loads((OUT / "analysis.json").read_text())
    g = json.loads((OUT / "reference_curve.json").read_text())
    gr = json.loads((OUT / "gram.json").read_text())
    fig1(a, g)
    fig2(a, gr)


if __name__ == "__main__":
    main()
