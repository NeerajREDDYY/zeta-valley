"""Experiment 13: figures, from the saved numbers only (no new computation).

    PYTHONPATH=src .venv/bin/python experiments/exp13_figures.py

fig1_formula_vs_mc.png    the error curve E(u): Monte Carlo, the closed formula, the corrected formula
fig2_best_weight.png      the optimised weight and its hold-out test on real primes
fig3_low_zeros.png        low zeros: measured deficit against the Bogomolny-Keating pair-correlation prediction
                          (sharp cut and optimised weight)
"""

from __future__ import annotations

import json

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from zv import RESULTS
from zv import rmt_curve as rc

OUT = RESULTS / "exp13"
SURFACE, TEXT, TEXT_2, GRID, GRAY = "#ffffff", "#191919", "#666666", "#e6e6e6", "#9a9a9a"
BLUE, ORANGE, AQUA = "#257de0", "#f47230", "#00b894"


def style():
    plt.rcParams.update(
        {
            "figure.facecolor": SURFACE, "axes.facecolor": SURFACE, "savefig.facecolor": SURFACE,
            "font.family": "sans-serif", "font.sans-serif": ["Helvetica Neue", "Helvetica", "Arial", "DejaVu Sans"],
            "font.size": 11, "text.color": TEXT, "axes.labelcolor": TEXT_2, "axes.edgecolor": GRID,
            "xtick.color": TEXT_2, "ytick.color": TEXT_2, "xtick.major.size": 0, "ytick.major.size": 0,
            "xtick.minor.size": 0, "ytick.minor.size": 0, "axes.grid": True, "grid.color": GRID, "grid.linewidth": 1,
            "axes.spines.top": False, "axes.spines.right": False, "axes.spines.left": False,
            "legend.frameon": False, "legend.fontsize": 9.5, "axes.axisbelow": True,
        }
    )


def fig1():
    mc = json.loads((OUT / "montecarlo.json").read_text())
    fo = json.loads((OUT / "formula.json").read_text())
    u = np.array(mc["u"])
    name = "gue8000" if "gue8000" in mc["sets"] else "gue2000"
    E, Eerr = np.array(mc["sets"][name]["E"]), np.array(mc["sets"][name]["E_err"])
    uu = np.geomspace(0.08, 11, 400)
    lin = rc.E_lin_sharp(uu)
    c = fo["pair"]["c"]
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(12.5, 5.8))
    ax.plot(uu, lin, color=BLUE, lw=2, label="Formula (linear response, closed form)", zorder=3)
    ax.plot(uu[uu >= 1], lin[uu >= 1] * np.sqrt(1 + c / uu[uu >= 1]), color=AQUA, lw=2, ls=(0, (5, 2)), label="Formula with the close-pair correction (u ≥ 1)", zorder=4)
    ax.plot(uu[uu >= 0.7], rc.E_asymptotic_large_u(uu[uu >= 0.7], order=1), color=GRAY, lw=1.2, ls=(0, (2, 2)), label="Large-u law  1/(4√3 π u²)", zorder=2)
    ax.plot(uu[uu <= 0.4], np.sqrt((-np.log(uu[uu <= 0.4]) + 1 - np.pi**2 / 6) / rc.TWO_PI2), color=GRAY, lw=1.2, ls=(0, (6, 2, 1, 2)), label="Small-u law  √((ln(1/u) + 1 − π²/6)/2π²)", zorder=2)
    ax.plot(u, E, "o", ms=6.5, color=ORANGE, mec=SURFACE, mew=1.0, label=f"Monte Carlo, random-matrix levels ({int(mc['sets'][name]['levels'][0]):,} levels)", zorder=5)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("u = ln(prime cut-off) / ln(height / 2π)")
    ax.set_ylabel("typical error, fraction of the gap")
    ax.set_title("The error curve", loc="left", fontsize=10.5, color=TEXT_2)
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.15), ncol=1)

    ref = rc.E_lin_sharp(u)
    bx.axhline(1, color=BLUE, lw=2, label="Formula (linear response)", zorder=2)
    bx.plot(uu[uu >= 1], np.sqrt(1 + c / uu[uu >= 1]), color=AQUA, lw=2, ls=(0, (5, 2)), label="Close-pair correction  √(1 − 0.0532/u)", zorder=3)
    styles = {"gue8000": ("o", ORANGE, "GUE, 8000 levels per sample"), "cue1000": ("s", GRAY, "CUE, 1000 × 1000 unitary matrices (control)")}
    for key, (marker, color, lab) in styles.items():
        if key not in mc["sets"]:
            continue
        s = mc["sets"][key]
        bx.errorbar(u, np.array(s["E"]) / ref, yerr=np.array(s["E_err"]) / ref, fmt=marker, ms=6 if key == "gue8000" else 4.5, color=color, mec=SURFACE, mew=0.9,
                    elinewidth=1.2, label="Monte Carlo: " + lab, zorder=5 if key == "gue8000" else 4)
    bx.set_xscale("log")
    bx.set_ylim(0.90, 1.035)
    bx.set_xlabel("u")
    bx.set_ylabel("Monte Carlo error divided by the formula")
    bx.set_title("What the formula misses", loc="left", fontsize=10.5, color=TEXT_2)
    bx.legend(loc="upper center", bbox_to_anchor=(0.5, -0.15), ncol=1)
    fig.suptitle("A closed formula reproduces the random-matrix error curve of “zeros from primes”", x=0.045, y=0.985, ha="left", fontsize=13, fontweight="bold", color=TEXT)
    fig.tight_layout(rect=(0, 0, 1, 0.965))
    fig.savefig(OUT / "fig1_formula_vs_mc.png", dpi=160)
    plt.close(fig)


def fig2():
    bw = json.loads((OUT / "best_weight.json").read_text())
    ho = json.loads((OUT / "holdout.json").read_text())
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(12.5, 5.8))
    r = np.linspace(0, 1.08, 600)
    e = bw["by_u_max"]["1.6"]
    opt = rc.PLWeight(np.array(e["knots"]) / 1.6, e["weights"]["monotone_jump"]["w_at_knots"])
    zero_end = rc.PLWeight(np.array(e["knots"]) / 1.6, e["weights"]["monotone_zero"]["w_at_knots"])
    ax.plot(r, (r <= 1).astype(float), color=GRAY, lw=2, label="Sharp cut")
    ax.plot(r, rc.linear_family(0.25, 1.0)(r), color=BLUE, lw=2, label="Best of the old family (flat, then linear; a = 0.25)")
    ax.plot(r, opt(r), color=ORANGE, lw=2, label="Optimised weight (10 pieces, free end value)")
    ax.plot(r, zero_end(r), color=AQUA, lw=2, ls=(0, (5, 2)), label="Optimised weight forced to end at zero")
    ax.set_xlim(0, 1.08)
    ax.set_ylim(-0.02, 1.05)
    ax.set_xlabel("ln n / ln X   (n = prime power, X = largest prime power used)")
    ax.set_ylabel("weight of the prime power n")
    ax.set_title("Weights optimised with random-matrix formulas only (u_max = 1.6)", loc="left", fontsize=10.5, color=TEXT_2)
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.15), ncol=1)

    names = [("a=0.5", "Gonek's taper\n(a = 0.5)"), ("a=0.25", "old family\n(a = 0.25)"), ("monotone_zero", "optimised,\nends at zero"), ("monotone_jump", "optimised,\nfree end")]
    width = 0.19
    for k, (x_max, lab_x) in enumerate(((10**6, "$10^6$"), (10**8, "$10^8$"))):
        rows = {rw["weight"]: rw for rw in ho["rows"] if rw["X_max"] == x_max}
        sharp = rows["a=1"]
        for i, (key, _) in enumerate(names):
            rw = rows[key]
            pred = rw["predicted_mc"] / sharp["predicted_mc"]
            meas = rw["measured"] / sharp["measured"]
            x0 = i + (k - 0.5) * 2.2 * width
            bx.bar(x0 - width / 2, pred, width=width * 0.92, color=BLUE, label="Predicted (random matrices, no primes)" if (i == 0 and k == 0) else None, zorder=3)
            bx.bar(x0 + width / 2, meas, width=width * 0.92, color=ORANGE, label="Measured (real primes, 1000 zeros near zero number $10^6$)" if (i == 0 and k == 0) else None, zorder=3)
            bx.errorbar(x0 + width / 2, meas, yerr=rw["gain_boot_err"], color=TEXT, lw=1.1, capsize=2.5, zorder=4)
            bx.text(x0, max(pred, meas + rw["gain_boot_err"]) + 0.02, f"X = {lab_x}", ha="center", va="bottom", fontsize=8.5, color=TEXT_2)
    bx.axhline(1, color=GRAY, lw=1.2, ls=(0, (4, 3)), label="Sharp cut", zorder=2)
    bx.set_xticks(range(len(names)))
    bx.set_xticklabels([n[1] for n in names])
    bx.set_ylim(0, 1.2)
    bx.grid(axis="x", visible=False)
    bx.set_ylabel("error relative to the sharp cut (same primes)")
    bx.set_title("Hold-out test on real primes", loc="left", fontsize=10.5, color=TEXT_2)
    bx.legend(loc="upper center", bbox_to_anchor=(0.5, -0.15), ncol=1)
    fig.suptitle("A better way to cut the prime sum: about 40 % less error from the same primes", x=0.045, y=0.985, ha="left", fontsize=13, fontweight="bold", color=TEXT)
    fig.tight_layout(rect=(0, 0, 1, 0.965))
    fig.savefig(OUT / "fig2_best_weight.png", dpi=160)
    plt.close(fig)


def fig3():
    lz = json.loads((OUT / "low_zeros.json").read_text())
    lt = json.loads((OUT / "low_zeros_tapers.json").read_text())["rows"]
    rows = [r for r in lz["rows"] if r["window"] != "GUE control"]
    ctrl = [r for r in lz["rows"] if r["window"] == "GUE control"]
    windows = list(dict.fromkeys(r["window"] for r in rows))
    height = {w: 2 * np.pi * np.exp(2 * np.pi * np.mean(lz["bk"][w]["rho"])) for w in windows}
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(12.5, 6.0))
    # left: the diagonal (pair) term, measured against the prediction, in units of the random-matrix variance
    pred = np.array([r["diag_bk_minus_gue"] / r["var_R_gue"] for r in rows])
    meas = np.array([(r["diag"] - r["diag_gue"]) / r["var_R_gue"] for r in rows])
    err = np.array([r["diag_err"] / r["var_R_gue"] for r in rows])
    lim = [min(meas.min(), pred.min()) - 0.03, 0.04]
    ax.plot(lim, lim, color=GRAY, lw=1.2, ls=(0, (4, 3)), label="Perfect agreement", zorder=2)
    ax.errorbar(pred, meas, yerr=err, fmt="o", ms=6, color=ORANGE, mec=SURFACE, mew=0.9, elinewidth=1.1, label="True zeros: one point per window of zeros and per u (49 points)", zorder=3)
    ax.plot(np.zeros(len(ctrl)), [(r["diag"] - r["diag_gue"]) / r["var_R_gue"] for r in ctrl], "s", ms=5, color=GRAY, mec=SURFACE, mew=0.8, label="Control: random-matrix levels", zorder=3)
    ax.set_xlim(lim)
    ax.set_ylim(lim)
    ax.set_xlabel("predicted from the pair formula of Bogomolny and Keating")
    ax.set_ylabel("measured on the true zeros")
    ax.set_title("Pair term of the variance: change relative to random matrices", loc="left", fontsize=10.5, color=TEXT_2)
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.15), ncol=1)

    # right: the error itself against height, three cases
    def series(label, color, pick, key_pred, source, marker):
        hs, m, e, p = [], [], [], []
        for w in windows:
            g = [r for r in source if r["window"] == w and pick(r)]
            if not g:
                continue
            hs.append(height[w])
            m.append(np.mean([r["E_ratio"] for r in g]))
            e.append(np.sqrt(np.sum([r["E_ratio_err"] ** 2 for r in g])) / len(g))
            p.append(np.mean([r[key_pred] for r in g]))
        bx.plot(hs, p, color=color, lw=2, label=f"{label}: prediction", zorder=3)
        bx.errorbar(hs, m, yerr=e, fmt=marker, ms=6, color=color, mec=SURFACE, mew=0.9, elinewidth=1.1, label=f"{label}: true zeros", zorder=4)

    series("Sharp cut, u = 1.5, 2, 3", BLUE, lambda r: r["u"] >= 1.5, "E_ratio_predicted_bk_diag_only", rows, "o")
    series("Sharp cut, u = 1", ORANGE, lambda r: r["u"] == 1.0, "E_ratio_predicted_bk_diag_only", rows, "s")
    series("Optimised weight, u_max = 1.6, 2, 3", AQUA, lambda r: r["weight"] == "monotone_jump", "E_ratio_predicted_bk", lt, "D")
    bx.axhline(1, color=GRAY, lw=1.2, ls=(0, (4, 3)), label="Random matrices", zorder=2)
    bx.set_xscale("log")
    bx.set_ylim(0.6, 1.08)
    bx.set_xlabel("height of the zeros")
    bx.set_ylabel("error divided by the random-matrix error")
    bx.set_title("Error of the zeros, relative to random matrices", loc="left", fontsize=10.5, color=TEXT_2)
    bx.legend(loc="upper center", bbox_to_anchor=(0.5, -0.15), ncol=2)
    fig.suptitle("Low zeros beat the random-matrix curve: explained by their pair statistics for u ≥ 1.5, not at u = 1", x=0.045, y=0.985, ha="left", fontsize=13, fontweight="bold", color=TEXT)
    fig.tight_layout(rect=(0, 0, 1, 0.965))
    fig.savefig(OUT / "fig3_low_zeros.png", dpi=160)
    plt.close(fig)


if __name__ == "__main__":
    style()
    for f in (fig1, fig2, fig3):
        try:
            f()
            print("drawn", f.__name__)
        except FileNotFoundError as err:
            print("skipped", f.__name__, err)
