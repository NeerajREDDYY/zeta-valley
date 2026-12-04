"""Experiment 12: figures (made from the files in results/exp12/, nothing is recomputed).

    PYTHONPATH=src .venv/bin/python experiments/exp12_figures.py

  fig1_second_order_term.png   the measured second-order part of the valley against the formula
  fig2_combination_bumps.png   travel-time spectrum of the residual, and the product rule
  fig3_drift.png               drift of the blurred valley with N, measured against the formula
"""

from __future__ import annotations

import json

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.ndimage import gaussian_filter1d

from zv import RESULTS

OUT = RESULTS / "exp12"
SURFACE, TEXT, TEXT_2, GRID = "#ffffff", "#191919", "#666666", "#e6e6e6"
BLUE, ORANGE, AQUA, GRAY = "#257de0", "#f47230", "#00b894", "#8a8a8a"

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
        "xtick.color": TEXT_2,
        "ytick.color": TEXT_2,
        "xtick.major.size": 0,
        "ytick.major.size": 0,
        "xtick.minor.size": 0,
        "ytick.minor.size": 0,
        "axes.grid": True,
        "grid.color": GRID,
        "grid.linewidth": 1,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.spines.left": False,
        "lines.linewidth": 2,
        "legend.frameon": False,
        "legend.fontsize": 10,
        "axes.axisbelow": True,
    }
)


def title(ax, main, sub=None):
    ax.set_title(main, loc="left", fontsize=13, fontweight="bold", color=TEXT, pad=24 if sub else 10)
    if sub:
        ax.text(0, 1.03, sub, transform=ax.transAxes, fontsize=10, color=TEXT_2, va="bottom")


def legend_below(fig, ax, ncol=3, y=-0.02):
    handles, labels = ax.get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", ncol=ncol, bbox_to_anchor=(0.5, y))


# ------------------------------------------------------------------------------------------------
def fig1():
    N = 5000 if (OUT / "orders_zeros_5000.npz").exists() else 2000
    cases = [("zeros", "Zeta zeros", BLUE), ("guefast", "Random-matrix levels, long waves removed (control)", GRAY)]
    cases = [c for c in cases if (OUT / f"orders_{c[0]}_{N}.npz").exists()]
    fig, axes = plt.subplots(len(cases), 1, figsize=(12, 3.6 * len(cases) + 1.2), sharex=True)
    axes = np.atleast_1d(axes)
    blur, lo, hi = 0.05, 14.0, 22.0
    for ax, (kind, name, color) in zip(axes, cases):
        d = np.load(OUT / f"orders_{kind}_{N}.npz")
        s = json.loads((OUT / f"orders_{kind}_{N}.json").read_text())
        x = d["x"]
        dx = x[1] - x[0]
        f = lambda y: gaussian_filter1d(y.astype(float), blur / dx)  # noqa: E731
        sel = (x >= lo) & (x <= hi)
        ax.plot(x[sel], f(d["W2"])[sel], color=color, lw=2.4, label=f"Measured second-order part ({'zeta' if kind == 'zeros' else 'control'})")
        ax.plot(x[sel], f(d["W2_F"])[sel], color=ORANGE, lw=1.3, label="Formula (no fitted number)")
        row = next(r for r in s["rows"] if r["window"] == "abs" and r["x_from"] == 10.0 and r["blur"] == blur)
        ax.text(0.005, 0.95, f"{name}:  correlation {row['W2_formula_F']['corr']:.3f},  share explained {100 * row['W2_formula_F']['share_ms']:.1f}%  (x from 10 to 30)",
                transform=ax.transAxes, ha="left", va="top", fontsize=11, fontweight="bold", color=TEXT)
        ax.set_ylabel("second-order part of the valley")
        ax.set_ylim(*(np.array(ax.get_ylim()) * np.array([1.0, 1.25])))
    axes[-1].set_xlabel("position x")
    title(axes[0], "The second-order part of the valley follows the formula", f"Valleys of {N:,} levels, blur width {blur}. Measured by building valleys with scaled level shifts")
    handles = [plt.Line2D([], [], color=BLUE, lw=2.4), plt.Line2D([], [], color=GRAY, lw=2.4), plt.Line2D([], [], color=ORANGE, lw=1.3)]
    fig.legend(handles, ["Measured, zeta zeros", "Measured, control levels", "Second-order formula"], loc="lower center", ncol=3, bbox_to_anchor=(0.5, 0.0))
    fig.tight_layout(rect=(0, 0.05, 1, 1))
    fig.savefig(OUT / "fig1_second_order_term.png", dpi=160)
    plt.close(fig)


# ------------------------------------------------------------------------------------------------
def fig2():
    N = 50000
    sp = np.load(OUT / f"spectra_N{N}.npz")
    bj = json.loads((OUT / f"bumps_N{N}.json").read_text())
    fig, axes = plt.subplots(2, 1, figsize=(12, 9.4), gridspec_kw={"height_ratios": [1.15, 1.0]})
    ax = axes[0]
    tau, base = sp["zeros__tau"], float(sp["zeros__base"])
    ax.plot(tau, sp["zeros__residual"] / base, color=BLUE, lw=1.8, label="Zeta valley minus first-order law (measured)", zorder=3)
    ax.plot(tau, sp["zeros__second_order_formula"] / base, color=ORANGE, lw=1.4, label="Second-order formula", zorder=4)
    if "gue__tau" in sp:
        ax.plot(sp["gue__tau"], sp["gue__true"] / float(sp["gue__base"]), color=GRAY, lw=1.0, alpha=0.75, label="Random-matrix valley (control, its own median = 1)", zorder=2)
    top = 1.42
    combos = [(np.log(1.5), "3/2"), (np.log(5 / 3), "5/3"), (np.log(2.5), "5/2"), (np.log(3.5), "7/2"), (np.log(6), "6"), (np.log(10), "10"), (np.log(14), "14"), (np.log(15), "15")]
    for t, lab in combos:
        ax.axvline(t, color=TEXT_2, lw=0.8, ls=(0, (2, 3)), zorder=1)
        ax.text(t, top * 0.985, lab, ha="center", va="top", fontsize=10, color=TEXT, fontweight="bold", bbox={"facecolor": SURFACE, "edgecolor": "none", "pad": 1.5}, zorder=5)
    for n in (2, 3, 4, 5, 7, 8, 9, 11, 13, 16):
        ax.text(np.log(n), top * 0.895, f"({n})", ha="center", va="top", fontsize=9, color=TEXT_2, bbox={"facecolor": SURFACE, "edgecolor": "none", "pad": 1.0}, zorder=5)
    ax.set_xlim(0.2, 2.95)
    ax.set_ylim(0, top)
    ax.grid(axis="x", visible=False)
    ax.set_xlabel("travel time tau")
    ax.set_ylabel("ripple strength\n(median of the full zeta spectrum = 1)")
    title(ax, "What is left after the first-order law has bumps at ln p \u00b1 ln q", f"N = {N:,}. Dotted lines: combination lines (3/2 means tau = ln 3 \u2212 ln 2, 6 means ln 2 + ln 3). Numbers in brackets: the prime powers themselves")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.16), ncol=3)

    ax = axes[1]
    u = json.loads((OUT / "summary.json").read_text())[f"bumps_{N}"]["zeros"]["refined_rule"]["mean_of_1_over_pi_density"]
    pred = lambda q: q["product_rule"] * (1 - q["freq"] * u)  # noqa: E731
    for kind, color, name, z in (("gue", GRAY, "Random-matrix levels (control)", 2), ("transplant", AQUA, "Zeros 50,001+ moved down (control)", 2), ("zeros", BLUE, "Zeta zeros", 3)):
        if kind not in bj["amplitudes"]:
            continue
        rows = [q for q in bj["amplitudes"][kind]["lines"] if not q["is_prime_power_frequency"]]
        ax.plot([pred(q) for q in rows], [q["measured"] for q in rows], "o", ms=5.5 if kind == "zeros" else 4, color=color, label=name, zorder=z, alpha=0.9)
    lim = 0.2
    ax.plot([-lim, 0.13], [-lim, 0.13], color=ORANGE, lw=1.4, label="Measured = predicted", zorder=1)
    rows = [q for q in bj["amplitudes"]["zeros"]["lines"] if not q["is_prime_power_frequency"]]
    offsets = {"3/2": (9, -4, "left"), "5/2": (-9, -12, "right"), "5/3": (9, 6, "left"), "2x3": (-9, 6, "right"), "2x5": (9, -12, "left")}
    for q in rows:
        if q["pairs"][0] not in offsets:
            continue
        ox, oy, ha = offsets[q["pairs"][0]]
        a, b = q["pairs"][0].replace("/", "x").split("x")
        lab = f"ln {a} + ln {b}" if q["type"] == "sum" else f"ln {a} \u2212 ln {b}"
        ax.annotate(lab, (pred(q), q["measured"]), textcoords="offset points", xytext=(ox, oy), ha=ha, fontsize=10, color=TEXT)
    ax.set_xlim(-lim, 0.13)
    ax.set_ylim(-0.16, 0.10)
    ax.set_xlabel("predicted amplitude:  \u00b1 (1/2) \u00d7 amplitude of p \u00d7 amplitude of q \u00d7 (1 \u2212 tau / (\u03c0 \u00d7 level density));  minus sign for differences")
    ax.set_ylabel("amplitude read from the valley")
    title(ax, "Height of each combination line against the product of the two prime amplitudes", "One point per pair of prime powers (142 pairs). Second-order part of the levels 5,000 to 30,000 of the 50,000-level valleys")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.17), ncol=4)
    fig.tight_layout()
    fig.savefig(OUT / "fig2_combination_bumps.png", dpi=160)
    plt.close(fig)


# ------------------------------------------------------------------------------------------------
def fig3():
    dj = json.loads((OUT / "drift.json").read_text())
    kj = json.loads((OUT / "kapitza.json").read_text())
    fig, axes = plt.subplots(1, 2, figsize=(13.5, 6.0))
    ax = axes[0]
    styles = {"zeros": (BLUE, "o", "Zeta zeros"), "transplant": (AQUA, "^", "Zeros 50,001+ moved down (control)"), "guefast": (GRAY, "s", "Random-matrix levels (control)")}
    pick = lambda r: next(q for q in r["windows"] if q["x_from"] == 2.0 and q["blur"] == 0.2)  # noqa: E731
    hi = 0.0
    for kind, (color, marker, name) in styles.items():
        fam = kj["families"].get(kind)
        if not fam:
            continue
        w = [pick(r) for r in fam["steps"]]
        ax.plot([q["squares_mean"] for q in w], [q["measured_mean"] for q in w], marker, ms=8, mfc="none", mec=color, mew=1.6, ls="none", zorder=3)
        ax.plot([q["full_mean"] for q in w], [q["measured_mean"] for q in w], marker, ms=8, color=color, ls="none", label=name, zorder=4)
        hi = max([hi] + [q["squares_mean"] for q in w] + [q["measured_mean"] for q in w])
    pk = dj["families"].get("picket")
    if pk:
        w = [pick(r) for r in pk["steps"]]
        ax.plot([q["formula_mean"] for q in w], [q["measured_mean"] for q in w], "D", ms=8, color=TEXT_2, ls="none", label="Evenly spaced levels (no shifts): no rise", zorder=4)
    hi *= 1.08
    ax.plot([0, hi], [0, hi], color=ORANGE, lw=1.4, label="Measured = predicted", zorder=1)
    ax.plot([], [], "o", ms=8, mfc="none", mec=TEXT_2, mew=1.6, ls="none", label="Hollow: squares only.  Filled: pair terms kept")
    ax.set_xlim(-0.003, hi)
    ax.set_ylim(-0.003, hi)
    ax.set_xlabel("predicted rise")
    ax.set_ylabel("measured rise of the blurred valley")
    title(ax, "Each time levels are added, the valley rises", "One point per step in N (for example 10,000 to 20,000). x from 2 to 10, blur width 0.2")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.15), ncol=2)

    ax = axes[1]
    fam = dj["families"]["zeros"]
    Ns = np.array([h["N"] for h in fam["heights"]], dtype=float)
    hs = np.array([h["mean_blurred_wiggle_x_2_10"] for h in fam["heights"]])
    steps = [pick(r)["full_mean"] for r in kj["families"]["zeros"]["steps"]]
    pred = hs[0] + np.concatenate([[0.0], np.cumsum(steps)])
    ax.plot(Ns[: len(pred)], pred, "-", color=ORANGE, lw=1.8, label="Second order with pair terms (started at the first point)", zorder=2)
    ext = [q for q in kj["how_far"]["extrapolation"] if q["log10_N"] <= 22]
    ref = kj["how_far"]["reference_N"]
    h_ref = float(hs[list(Ns).index(ref)])
    ax.plot([ref] + [10.0 ** q["log10_N"] for q in ext], [h_ref] + [h_ref + q["extra_rise_after_reference_N"] for q in ext], ls=(0, (4, 3)), color=ORANGE, lw=1.6,
            label="Extrapolation: same law, if the pair strength stays constant", zorder=1)
    ax.plot(Ns, hs, "o", ms=8, color=BLUE, label="Measured height of the blurred zeta valley (x from 2 to 10)", zorder=3)
    for q in ext:
        ax.annotate(f"{h_ref + q['extra_rise_after_reference_N']:.2f}", (10.0 ** q["log10_N"], h_ref + q["extra_rise_after_reference_N"]), textcoords="offset points", xytext=(0, 8), ha="center", fontsize=10, color=TEXT_2)
    ax.set_xscale("log")
    ax.set_xlim(250, 3e22)
    ax.set_ylim(0.1, 0.75)
    ax.set_xticks([1e3, 1e6, 1e9, 1e12, 1e15, 1e18, 1e21])
    ax.set_xlabel("number of levels N")
    ax.set_ylabel("mean height above the smooth valley")
    title(ax, "The rise does not stop, but it is extremely slow", "Mean of the blurred wiggle near the centre against the number of levels")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.15), ncol=1)
    fig.tight_layout()
    fig.savefig(OUT / "fig3_drift.png", dpi=160)
    plt.close(fig)


if __name__ == "__main__":
    import sys

    which = sys.argv[1:] or ["1", "2", "3"]
    if "1" in which:
        fig1()
    if "2" in which:
        fig2()
    if "3" in which:
        fig3()
