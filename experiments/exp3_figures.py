"""Figures for experiment 3, including the comparison with the classical prime sums of experiment 6.

    PYTHONPATH=src .venv/bin/python experiments/exp3_figures.py
"""

from __future__ import annotations

import csv
import json

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from zv import RESULTS

OUT = RESULTS / "exp3"
SURFACE, TEXT, TEXT_2, GRID = "#ffffff", "#191919", "#666666", "#e6e6e6"
BLUE, ORANGE, AQUA = "#257de0", "#f47230", "#00b894"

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
        "legend.fontsize": 9,
        "axes.axisbelow": True,
    }
)


def title(ax, main, sub=None):
    ax.set_title(main, loc="left", fontsize=13, fontweight="bold", color=TEXT, pad=22 if sub else 10)
    if sub:
        ax.text(0, 1.03, sub, transform=ax.transAxes, fontsize=10, color=TEXT_2, va="bottom")


def read_table(path):
    with open(path) as f:
        rows = list(csv.reader(f))
    head = rows[0][1:]
    data = np.array([[float(v) if v else np.nan for v in r[1:]] for r in rows[1:]])
    return head, data


def main():
    head, err = read_table(OUT / "errors_by_cutoff.csv")  # N = 120
    head_big, err_big = read_table(OUT / "errors_by_cutoff_largeN.csv")
    cut = np.array([float(h.split("=")[1]) for h in head])
    cut_big = np.array([float(h.split("=")[1].split()[0]) for h in head_big])
    pred = np.load(RESULTS / "exp6" / "predictions_1-100.npz")
    pole = np.load(RESULTS / "exp6" / "predictions_pole_1-100.npz")
    zero = pred["zero"][:50]
    k = np.arange(1, 51)
    classical = {
        "Prime sum, primes up to 13": np.abs(pred["sharp_13"][:50] - zero),
        "Tapered prime sum, primes up to 169": np.abs(pred["gonek_13"][:50] - zero),
        "Prime sum + pole term, primes up to 10 million": np.abs(pole["sharp_pole_10000000"][:50] - zero),
    }
    summary = {
        "first_50_zeros": {
            "weil_form_cutoff_13_N120": {"zero_1": float(err[0, list(cut).index(13.0)]), "zero_25": float(err[24, list(cut).index(13.0)]), "zero_50": float(err[49, list(cut).index(13.0)])},
            **{name: {"zero_1": float(v[0]), "zero_25": float(v[24]), "zero_50": float(v[49]), "median": float(np.median(v))} for name, v in classical.items()},
        }
    }
    # from which zero on is the classical tapered sum (same cut-off 13) better than the Weil-form method?
    c13 = err[:, list(cut).index(13.0)]
    better = [int(i + 1) for i in range(50) if classical["Tapered prime sum, primes up to 169"][i] < c13[i]]
    summary["zeros_where_tapered_sum_beats_weil_form_at_cutoff_13"] = better
    better2 = [int(i + 1) for i in range(50) if classical["Prime sum, primes up to 13"][i] < c13[i]]
    summary["zeros_where_plain_sum_beats_weil_form_at_cutoff_13"] = better2
    # digits per unit of cutoff
    good = np.isfinite(err_big[0]) & (err_big[0] > 0)  # errors below 1e-308 are stored as 0 in float
    summary["first_zero_digits_per_unit_cutoff_large_N"] = float(-np.polyfit(cut_big[good], np.log10(err_big[0][good]), 1)[0])
    summary["cutoffs_in_that_fit"] = [float(c) for c in cut_big[good]]
    (OUT / "comparison_with_prime_sums.json").write_text(json.dumps(summary, indent=1))
    print(json.dumps(summary, indent=1))

    # figure 1: error of each of the first 50 zeros
    fig, ax = plt.subplots(figsize=(11.5, 5.4))
    for c, color in ((5.0, "#84b9f3"), (13.0, BLUE), (30.0, "#0e3d7e")):
        col = list(cut).index(c)
        ax.plot(k, err[:, col], color=color, label=f"Weil-form method, primes up to cut-off {c:g}")
    for (name, v), color, ls in zip(classical.items(), (ORANGE, ORANGE, AQUA), ("-", (0, (4, 2)), "-")):
        ax.plot(k, v, color=color, lw=1.6, ls=ls, label=name)
    ax.set_yscale("log")
    ax.set_ylim(1e-150, 1e3)
    ax.set_xlabel("zero number")
    ax.set_ylabel("error of the zero (absolute)")
    ax.legend(loc="lower right")
    title(ax, "Two very different ways to get zeros from primes", "Blue: the Weil-form method (matrix size 241). Orange and green: classical sums over primes")
    fig.tight_layout()
    fig.savefig(OUT / "fig1_two_regimes.png", dpi=160)
    plt.close(fig)

    # figure 2: first zero against the cut-off
    fig, ax = plt.subplots(figsize=(10.5, 4.8))
    ax.plot(cut[err[0] > 0], err[0][err[0] > 0], "-o", ms=4, color=ORANGE, label="Matrix size fixed (N = 120, as in the published table)")
    ax.plot(cut_big[good], err_big[0][good], "-o", ms=5, color=BLUE, label="Matrix size grown with the cut-off (N about 8 x cut-off)")
    ax.set_yscale("log")
    ax.set_xlabel("cut-off (the method uses prime powers below it)")
    ax.set_ylabel("error of the first zero")
    ax.legend(loc="upper right")
    title(ax, "Weil-form method: about 5 more digits for each unit of cut-off", "Error of the first zero. With a fixed matrix size the gain stops")
    fig.tight_layout()
    fig.savefig(OUT / "fig2_first_zero_vs_cutoff.png", dpi=160)
    plt.close(fig)


if __name__ == "__main__":
    main()
