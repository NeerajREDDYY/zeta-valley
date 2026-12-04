"""Figures for experiment 1. Run after exp1_reproduce.py:

    PYTHONPATH=src .venv/bin/python experiments/exp1_figures.py
"""

from __future__ import annotations

import json

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from zv import RESULTS

OUT = RESULTS / "exp1"

SURFACE = "#ffffff"
TEXT = "#191919"
TEXT_2 = "#666666"
GRID = "#e6e6e6"
BLUE = "#257de0"  # series 1
ORANGE = "#f47230"  # series 2

plt.rcParams.update(
    {
        "figure.facecolor": SURFACE,
        "axes.facecolor": SURFACE,
        "savefig.facecolor": SURFACE,
        "font.family": "sans-serif",
        "font.sans-serif": ["Helvetica Neue", "Helvetica", "Arial", "DejaVu Sans"],
        "font.size": 11,
        "text.color": TEXT,
        "axes.labelcolor": TEXT_2,
        "axes.edgecolor": GRID,
        "axes.linewidth": 1,
        "xtick.color": TEXT_2,
        "ytick.color": TEXT_2,
        "xtick.major.size": 0,
        "ytick.major.size": 0,
        "axes.grid": True,
        "grid.color": GRID,
        "grid.linewidth": 1,
        "grid.linestyle": "-",
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.spines.left": False,
        "lines.linewidth": 2,
        "lines.solid_capstyle": "round",
        "lines.solid_joinstyle": "round",
        "legend.frameon": False,
        "legend.fontsize": 10,
        "axes.axisbelow": True,
    }
)


def title(ax, main, sub=None):
    ax.set_title(main, loc="left", fontsize=13, fontweight="bold", color=TEXT, pad=22 if sub else 10)
    if sub:
        ax.text(0, 1.03, sub, transform=ax.transAxes, fontsize=10, color=TEXT_2, va="bottom")


def mirror(x, v):
    return np.concatenate([-x[::-1], x]), np.concatenate([v[::-1], v])


def main():
    d = np.load(OUT / "valleys.npz")
    s = json.loads((OUT / "summary.json").read_text())
    x, Vs, Vf = d["x"], d["V_smooth"], d["V_fit"]
    xd, Vd = d["x_dress"], d["V_dress"]
    zeros = d["zeros"]
    x_turn = s["smooth"]["turning_point_of_level_N"]
    N = s["N"]
    lev = np.genfromtxt(OUT / "levels.csv", delimiter=",", names=True)

    # ------------------------------------------------------------ figure 1: the valley
    fig, (a, b) = plt.subplots(1, 2, figsize=(12, 4.8), gridspec_kw={"width_ratios": [1.15, 1]})
    xm, Vfm = mirror(x, Vf)
    _, Vsm = mirror(x, Vs)
    a.plot(xm, Vfm, color=BLUE, lw=1.2, label="Fitted valley (levels = first 500 zeros)")
    a.plot(xm, Vsm, color=ORANGE, lw=2, label="Smooth valley (formula only)")
    a.set_xlim(-42, 42)
    a.set_ylim(0, 900)
    a.set_xlabel("position x")
    a.set_ylabel("height of the valley, V(x)")
    a.legend(loc="upper center", ncol=1)
    title(a, "The whole valley", "At this scale the two curves almost coincide")

    sel = (x >= 4) & (x <= 9)
    b.plot(x[sel], Vf[sel], color=BLUE, label="Fitted valley")
    b.plot(x[sel], Vs[sel], color=ORANGE, label="Smooth valley")
    b.set_xlim(4, 9.6)
    b.set_xlabel("position x")
    b.annotate("fitted", (x[sel][-1], Vf[sel][-1]), xytext=(6, 0), textcoords="offset points", va="center", color=TEXT)
    b.annotate("smooth", (x[sel][-1], Vs[sel][-1]), xytext=(6, 0), textcoords="offset points", va="center", color=TEXT)
    b.legend(loc="upper left")
    title(b, "Zoom on one small stretch", "The fitted valley wiggles around the smooth one")
    fig.tight_layout()
    fig.savefig(OUT / "fig1_valley.png", dpi=160)
    plt.close(fig)

    # ------------------------------------------------------------ figure 2: the wiggle
    fig, ax = plt.subplots(figsize=(12, 4.2))
    ax.plot(x, Vf - Vs, color=BLUE, lw=1)
    ax.axvline(x_turn, color=TEXT_2, lw=1)
    ax.annotate(
        "edge of the region the\n500th level can reach",
        (x_turn, 34),
        xytext=(-8, 0),
        textcoords="offset points",
        ha="right",
        va="center",
        fontsize=10,
        color=TEXT_2,
    )
    ax.set_xlim(0, 44)
    ax.set_xlabel("position x")
    ax.set_ylabel("fitted valley minus smooth valley")
    title(
        ax,
        "The wiggle: what must be added to the smooth valley to hit all 500 zeros",
        "Largest near the centre; it fades to zero beyond the reach of the fitted levels",
    )
    fig.tight_layout()
    fig.savefig(OUT / "fig2_wiggle.png", dpi=160)
    plt.close(fig)

    # ------------------------------------------------------------ figure 3: two methods
    fig, (a, b) = plt.subplots(1, 2, figsize=(12, 4.6), gridspec_kw={"width_ratios": [1, 1.15]})
    sel = (x >= 14) & (x <= 16)
    seld = (xd >= 14) & (xd <= 16)
    a.plot(x[sel], Vf[sel], color=BLUE, label="Method A: least-squares fit")
    a.plot(xd[seld], Vd[seld], color=ORANGE, lw=1.6, label="Method B: dressing")
    a.set_xlabel("position x")
    a.set_ylabel("height of the valley, V(x)")
    a.legend(loc="upper left")
    title(a, "Two methods, same stretch of valley", "The two curves agree to about 1 unit")

    m = len(x)
    inside = x <= x_turn
    b.plot(x[inside], (Vf - Vd[:m])[inside], color=BLUE, lw=1)
    b.set_xlim(0, 40)
    b.set_ylim(-5, 5)
    b.set_xlabel("position x (up to the reach of the 500th level)")
    b.set_ylabel("method A minus method B")
    title(b, "Difference between the two valleys", "About 1 unit, against a wiggle of about 10 units")
    fig.tight_layout()
    fig.savefig(OUT / "fig3_two_methods.png", dpi=160)
    plt.close(fig)

    # ------------------------------------------------------------ figure 4: smooth-valley errors
    fig, ax = plt.subplots(figsize=(12, 4.2))
    err = lev["level_smooth_valley"] - lev["zero"]
    ax.axhline(0, color=TEXT_2, lw=1)
    ax.scatter(lev["n"], err, s=14, color=BLUE, edgecolor=SURFACE, linewidth=0.6)
    ax.set_xlim(0, N + 5)
    ax.set_xlabel("zero number n")
    ax.set_ylabel("smooth-valley level minus true zero")
    rms = s["smooth"]["rms_error_all"]
    title(
        ax,
        "How far the smooth valley misses each zero",
        f"Typical miss {rms:.2f} (root mean square). After fitting, every miss is below 0.000000001.",
    )
    fig.tight_layout()
    fig.savefig(OUT / "fig4_smooth_errors.png", dpi=160)
    plt.close(fig)
    print("figures written to", OUT)


if __name__ == "__main__":
    main()
