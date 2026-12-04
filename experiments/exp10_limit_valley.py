"""Experiment 10 (added after experiments 5 and 7): the blurred valley and a primes-only formula for it.

Experiment 7 found that the valley has no limit as a plain curve when zeros are added,
but its blurred version settles. This experiment asks what that limit is.

  A. Is the blurred valley the same for both building methods (fit and dressing)?  (N = 500)
  B. Build valleys from levels estimated from primes only (experiment 6), blur them, and
     compare with the blurred valley of the true zeros. How many primes are needed, as a
     function of the blur width and of the position in the valley?  (N = 2000)
  C. A closed first-order formula with no fitting at all:
         W(x) = sum_n 2 d_n sin(theta_n(x)) exp(-2 (E_n - V(x)) s^2)
     E_n = smooth level n, d_n = primes-only shift of level n, theta_n(x) = phase from x to
     the turning point of level n in the smooth valley, s = blur width.
     Also its integral form, where the sum over levels is replaced by an integral.

    PYTHONPATH=src .venv/bin/python experiments/exp10_limit_valley.py

Outputs go to results/exp10/.
"""

from __future__ import annotations

import json

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.ndimage import gaussian_filter1d

from zv import RESULTS, smooth
from zv import primesum as ps
from zv.dress_ode import dressing_valley_parallel
from zv.zeros import load_zeros_float

OUT = RESULTS / "exp10"
DX = 0.001
N = 2000
WINDOWS = [(2.0, 10.0), (10.0, 30.0), (30.0, 60.0)]
BLURS = [0.05, 0.1, 0.2]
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


def explained(a, b):
    return float(1.0 - np.sum((a - b) ** 2) / np.sum((b - b.mean()) ** 2))


def blur(y, width):
    return gaussian_filter1d(y, width / DX)


def smooth_levels(count):
    n = np.arange(1, count + 1, dtype=float)
    E = 2 * np.pi * np.maximum(n, 2.0) / np.log(np.maximum(n, 3.0)) + 10.0
    for _ in range(80):
        E -= (smooth.smooth_count(E) - (n - 0.5)) / (np.log(E / (2 * np.pi)) / (2 * np.pi))
    return E


def build(levels, grid, V_smooth_grid):
    """Wiggle (valley minus smooth valley) on the grid, from a list of levels, by the dressing method."""
    k_max = np.sqrt(levels[-1])
    h = min((1e-3 / (0.0115 * len(levels) ** 2)) ** 0.25 / k_max, np.pi / k_max / 100)
    L = float(smooth.x_of_V(levels[-1])) + 14.0 / np.sqrt(max(levels[-1] - levels[-2], 0.05)) + 5.0
    x, V = dressing_valley_parallel(levels, L, h)
    return np.interp(grid, x, V) - V_smooth_grid


def primes_only_levels(method, X):
    parts = [np.load(RESULTS / "exp6" / f"predictions_{w}.npz") for w in ("1-100", "101-1000", "1001-2000")]
    return np.concatenate([p[f"{method}_{X}"] for p in parts])[:N]


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    summary = {}

    # ------------------------------------------------------------- A: two methods, N = 500
    d = np.load(RESULTS / "exp1" / "valleys.npz")
    g = np.arange(1.0, 11.0, DX)
    Vs = smooth.V_of_x_fast(g)
    fit = np.interp(g, d["x"], d["V_fit"] - d["V_smooth"])
    dress = np.interp(g, d["x_dress"], d["V_dress"]) - Vs
    inner = (g >= 2) & (g <= 10)
    rows = []
    for width in (0.0, 0.02, 0.05, 0.1, 0.2, 0.5):
        a = fit if width == 0 else blur(fit, width)
        b = dress if width == 0 else blur(dress, width)
        rows.append({"blur": width, "rms_fit": float(a[inner].std()), "rms_dressing": float(b[inner].std()), "rms_difference": float(np.std((a - b)[inner])), "correlation": float(np.corrcoef(a[inner], b[inner])[0, 1])})
        print("A", rows[-1], flush=True)
    summary["A_two_methods_N500_x_2_to_10"] = rows

    # ------------------------------------------------------------- B and C: N = 2000
    grid = np.arange(DX / 2, 62.0, DX)
    Vs = smooth.V_of_x_fast(grid)
    zeros = load_zeros_float(100000)[:N]
    E_s = smooth_levels(N)
    true_wiggle = build(zeros, grid, Vs)
    blurred_true = {w: blur(true_wiggle, w) for w in BLURS}

    def theta(E):  # phase from x to the turning point, in the smooth valley
        k = np.sqrt(np.maximum(E - Vs, 0.0))
        return np.pi * smooth.smooth_count(E) - 2 * (np.cumsum(k) * DX - 0.5 * k * DX)

    def first_order(shifts, width):
        out = np.zeros_like(grid)
        for j in range(N):
            damp = np.exp(-2 * np.maximum(E_s[j] - Vs, 0.0) * width**2)
            if damp.max() < 1e-12:
                continue
            out += np.where(E_s[j] > Vs, 2 * shifts[j] * np.sin(theta(E_s[j])) * damp, 0.0)
        return out

    cases = [("sharp", X) for X in (2, 3, 5, 7, 13, 30, 100, 1000)] + [("gonek", X) for X in (2, 3, 5, 13, 100)]
    rows_b, rows_c = [], []
    keep = {}
    for method, X in cases:
        lev = primes_only_levels(method, X)
        if not np.all(np.isfinite(lev)) or np.any(np.diff(lev) <= 0.01):
            print("skip", method, X, flush=True)
            continue
        wig = build(lev, grid, Vs)
        largest_prime = X if method == "sharp" else X * X
        for width in BLURS:
            bw = blur(wig, width)
            fo = first_order(lev - E_s, width)
            for lo, hi in WINDOWS:
                sel = (grid >= lo) & (grid <= hi)
                rows_b.append({"method": method, "X": X, "largest_prime_used": largest_prime, "blur": width, "x_from": lo, "x_to": hi, "share_explained": explained(bw[sel], blurred_true[width][sel]), "correlation": float(np.corrcoef(bw[sel], blurred_true[width][sel])[0, 1])})
                rows_c.append({"method": method, "X": X, "largest_prime_used": largest_prime, "blur": width, "x_from": lo, "x_to": hi, "share_explained": explained(fo[sel], blurred_true[width][sel]), "correlation": float(np.corrcoef(fo[sel], blurred_true[width][sel])[0, 1])})
            if method == "sharp" and X in (2, 5, 13) and width == 0.05:
                keep[X] = (bw, fo)
        r = [q for q in rows_b if q["method"] == method and q["X"] == X and q["blur"] == 0.05]
        c = [q for q in rows_c if q["method"] == method and q["X"] == X and q["blur"] == 0.05]
        print(f"{method} X={X}: blur 0.05, built valley explains " + " ".join(f"{q['share_explained']:.3f}" for q in r) + " | closed formula " + " ".join(f"{q['share_explained']:.3f}" for q in c), flush=True)
    # reference: the closed formula with the true shifts (zero minus smooth level)
    rows_ref = []
    for width in BLURS:
        fo = first_order(zeros - E_s, width)
        for lo, hi in WINDOWS:
            sel = (grid >= lo) & (grid <= hi)
            rows_ref.append({"blur": width, "x_from": lo, "x_to": hi, "share_explained": explained(fo[sel], blurred_true[width][sel]), "rms_blurred_valley": float(blurred_true[width][sel].std())})
            print("closed formula with true shifts", rows_ref[-1], flush=True)
    summary["B_valley_built_from_primes_only"] = rows_b
    summary["C_closed_first_order_formula_primes_only"] = rows_c
    summary["C_closed_first_order_formula_true_shifts"] = rows_ref

    # integral form (no levels at all): W(x) = -2 * integral S_X(E) sin(theta(x,E)) damp dE
    rows_int = []
    n_pp, p_pp, _ = ps.prime_power_terms(1000)
    width = 0.05
    sel = (grid >= 2) & (grid <= 10)
    E_grid = np.arange(9.0, Vs[sel].max() + 12 / (2 * width**2), 0.01)
    for X in (2, 3, 5, 13, 100):
        S = np.zeros_like(E_grid)
        for nn, pp in zip(n_pp[n_pp <= X], p_pp[n_pp <= X]):
            S -= np.log(pp) / (np.pi * np.sqrt(nn) * np.log(nn)) * np.sin(E_grid * np.log(nn))
        out = np.zeros(sel.sum())
        Vloc = Vs[sel]
        k_all = lambda E: np.sqrt(np.maximum(E - Vs, 0.0))  # noqa: E731
        for i, E in enumerate(E_grid):
            k = k_all(E)
            th = (np.pi * smooth.smooth_count(E) - 2 * (np.cumsum(k) * DX - 0.5 * k * DX))[sel]
            out += np.where(E > Vloc, -2 * S[i] * np.sin(th) * np.exp(-2 * (E - Vloc) * width**2), 0.0) * 0.01
        rows_int.append({"primes_up_to": X, "blur": width, "x_from": 2.0, "x_to": 10.0, "share_explained": explained(out, blurred_true[width][sel]), "correlation": float(np.corrcoef(out, blurred_true[width][sel])[0, 1])})
        print("integral form", rows_int[-1], flush=True)
    summary["C_integral_form"] = rows_int
    (OUT / "summary.json").write_text(json.dumps(summary, indent=1))

    # ------------------------------------------------------------- figures
    fig, axes = plt.subplots(3, 1, figsize=(12, 7.6), sharex=True, sharey=True)
    sel = (grid >= 3.0) & (grid <= 8.0)
    for ax, X in zip(axes, (2, 5, 13)):
        bw, fo = keep[X]
        ax.plot(grid[sel], blurred_true[0.05][sel], color=BLUE, lw=2.2, label="Valley built from the true zeros (blurred)")
        ax.plot(grid[sel], bw[sel], color=ORANGE, lw=1.4, label="Valley built from primes only (blurred)")
        ax.plot(grid[sel], fo[sel], color=AQUA, lw=1.2, ls=(0, (4, 2)), label="Closed formula, primes only")
        names = {2: "prime 2 only", 5: "primes 2, 3, 5", 13: "primes up to 13"}
        ax.text(0.005, 0.93, names[X], transform=ax.transAxes, ha="left", va="top", fontsize=11, fontweight="bold", color=TEXT)
        ax.set_ylabel("wiggle")
    axes[0].legend(loc="upper right", ncol=3)
    axes[-1].set_xlabel("position x")
    title(axes[0], "The blurred valley can be written with a few primes", "Blur width 0.05. Valley of 2000 levels, shown between x = 3 and x = 8")
    fig.tight_layout()
    fig.savefig(OUT / "fig1_blurred_valley_from_primes.png", dpi=160)
    plt.close(fig)

    fig, axes = plt.subplots(1, 3, figsize=(14, 4.6), sharey=True)
    for ax, (lo, hi) in zip(axes, WINDOWS):
        for width, color in zip(BLURS, ("#0e3d7e", "#257de0", "#84b9f3")):
            pts = sorted((q["X"], q["share_explained"]) for q in rows_b if q["method"] == "sharp" and q["blur"] == width and q["x_from"] == lo)
            ax.plot([p[0] for p in pts], [max(p[1], -0.05) for p in pts], "-o", ms=5, color=color, label=f"blur width {width}")
        ax.set_xscale("log")
        ax.set_ylim(-0.05, 1.03)
        ax.set_xlabel("primes used: all up to X")
        title(ax, f"x from {lo:g} to {hi:g}")
    axes[0].set_ylabel("share of the blurred valley reproduced")
    axes[0].legend(loc="lower right")
    fig.suptitle("How many primes fix the blurred valley, by position and blur width", x=0.01, ha="left", fontsize=14, fontweight="bold")
    fig.tight_layout(rect=(0, 0, 1, 0.94))
    fig.savefig(OUT / "fig2_primes_needed.png", dpi=160)
    plt.close(fig)


if __name__ == "__main__":
    main()
