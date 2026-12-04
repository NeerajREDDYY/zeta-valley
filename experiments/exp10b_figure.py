"""Experiment 10b: the smoothed potential from primes only, recomputed for the paper figure.

Repeats the part of experiments/exp10_limit_valley.py that the figure needs (N = 2000, dressing
method, Gaussian smoothing with standard deviation sigma = 0.05) and stores the shares again, so
that the figure and its numbers come from one script:

  * potential built from the true zeros;
  * potentials built from levels estimated from primes only, p <= 2, 5, 13
    (sharp prime sum of experiment 6, results/exp6/predictions_*.npz);
  * the closed first-order formula  sum_n 2 d_n sin(theta_n(x)) exp(-2 (E_n - V_s(x)) sigma^2)
    with the same primes-only shifts d_n, and with the true shifts.

share = 1 - sum (model - target)^2 / sum (target - mean of target)^2  in three windows of x.

    PYTHONPATH=src:experiments .venv/bin/python experiments/exp10b_figure.py

Output: results/exp10b/summary.json, fig_smoothed_potential_from_primes.png
"""

from __future__ import annotations

import json

import numpy as np
from scipy.ndimage import gaussian_filter1d

import exp7b_common as C
from zv import RESULTS, smooth
from zv.dress_ode import dressing_valley_parallel
from zv.zeros import load_zeros_float

DX, N, SIGMA = 0.001, 2000, 0.05
WINDOWS = [(2.0, 10.0), (10.0, 30.0), (30.0, 60.0)]


def build(levels, grid, Vs):
    k_max = np.sqrt(levels[-1])
    h = min((1e-3 / (0.0115 * len(levels) ** 2)) ** 0.25 / k_max, np.pi / k_max / 100)
    L = float(smooth.x_of_V(levels[-1])) + 14.0 / np.sqrt(max(levels[-1] - levels[-2], 0.05)) + 5.0
    x, V = dressing_valley_parallel(levels, L, h)
    return np.interp(grid, x, V) - Vs


def primes_only_levels(X):
    parts = [np.load(RESULTS / "exp6" / f"predictions_{w}.npz") for w in ("1-100", "101-1000", "1001-2000")]
    return np.concatenate([p[f"sharp_{X}"] for p in parts])[:N]


def main():
    plt = C.style()
    grid = np.arange(DX / 2, 62.0, DX)
    Vs = smooth.V_of_x_fast(grid)
    zeros = load_zeros_float(100000)[:N]
    E_s = C.smooth_levels(N)
    blur = lambda y: gaussian_filter1d(y, SIGMA / DX)  # noqa: E731
    target = blur(build(zeros, grid, Vs))

    def first_order(shifts):
        out = np.zeros_like(grid)
        for j in range(N):
            k = np.sqrt(np.maximum(E_s[j] - Vs, 0.0))
            theta = np.pi * smooth.smooth_count(E_s[j]) - 2 * (np.cumsum(k) * DX - 0.5 * k * DX)
            out += np.where(E_s[j] > Vs, 2 * shifts[j] * np.sin(theta) * np.exp(-2 * np.maximum(E_s[j] - Vs, 0.0) * SIGMA**2), 0.0)
        return out

    rows, keep = [], {}
    stored = json.loads((RESULTS / "exp10" / "summary.json").read_text())
    worst = 0.0
    cases = [(f"primes up to {X}", primes_only_levels(X), X) for X in (2, 5, 13)] + [("true zeros", zeros, None)]
    for name, lev, X in cases:
        fo = first_order(lev - E_s)
        bw = blur(build(lev, grid, Vs)) if X is not None else target
        keep[name] = (bw, fo)
        for lo, hi in WINDOWS:
            sel = (grid >= lo) & (grid <= hi)
            row = {"levels": name, "x_from": lo, "x_to": hi, "share_closed_formula": C.share(fo[sel], target[sel])}
            if X is not None:
                row["share_built_potential"] = C.share(bw[sel], target[sel])
                old_b = next(q["share_explained"] for q in stored["B_valley_built_from_primes_only"] if q["method"] == "sharp" and q["X"] == X and q["blur"] == SIGMA and q["x_from"] == lo)
                old_c = next(q["share_explained"] for q in stored["C_closed_first_order_formula_primes_only"] if q["method"] == "sharp" and q["X"] == X and q["blur"] == SIGMA and q["x_from"] == lo)
                worst = max(worst, abs(old_b - row["share_built_potential"]), abs(old_c - row["share_closed_formula"]))
            else:
                row["rms_of_smoothed_potential"] = float(target[sel].std())
            rows.append(row)
        print(name, [(r["x_from"], round(r.get("share_built_potential", float("nan")), 4), round(r["share_closed_formula"], 4)) for r in rows[-3:]], flush=True)
    print("largest difference from results/exp10/summary.json:", worst)
    C.dump(C.OUT10B / "summary.json", {"N": N, "sigma": SIGMA, "grid_step": DX, "rows": rows, "largest_difference_from_stored_exp10": worst})

    fig, axes = plt.subplots(3, 1, figsize=(6.3, 5.0), sharex=True, sharey=True)
    sel = (grid >= 3.0) & (grid <= 8.0)
    label = {2: "$p=2$ only", 5: r"$p\leq 5$", 13: r"$p\leq 13$"}
    for ax, X, lab in zip(axes, (2, 5, 13), "abc"):
        bw, fo = keep[f"primes up to {X}"]
        ax.plot(grid[sel], target[sel], color=C.BLUE, lw=1.8, label="built from the zeros")
        ax.plot(grid[sel], bw[sel], color=C.ORANGE, lw=1.0, label="built from primes only")
        ax.plot(grid[sel], fo[sel], color=C.AQUA, lw=1.0, ls=(0, (4, 1.5)), label="closed first-order formula, primes only")
        ax.text(0.01, 0.94, f"({lab}) {label[X]}", transform=ax.transAxes, ha="left", va="top", fontsize=9, bbox={"facecolor": "white", "edgecolor": "none", "pad": 1.5})
        ax.set_ylabel(r"$W^{\sigma}$")
    axes[-1].set_xlabel("position $x$")
    C.legend_below(axes[-1], ncol=3, y=-0.38)
    fig.tight_layout()
    fig.savefig(C.OUT10B / "fig_smoothed_potential_from_primes.png")
    plt.close(fig)


if __name__ == "__main__":
    main()
