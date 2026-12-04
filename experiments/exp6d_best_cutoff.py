"""Experiment 6d (dig B): use the random-matrix picture to choose the best way to cut the prime sum.

Experiment 6c showed: the error of "zeros from primes up to X" is what one gets by removing the
fast waves from the staircase of random-matrix levels. So different ways of cutting the prime sum
(sharp, tapered, ...) can be compared on random-matrix levels alone, without primes or zeros, and
the winner can then be checked on real primes.

A cut is a weight w(f) between 0 and 1 for the wave of frequency f (in cycles per gap), zero above
u_max. In prime language: the term of the prime power n gets the weight w(ln n / ln(t/2pi)), and
the largest prime power used is X_max with u_max = ln X_max / ln(t/2pi).

Shapes tested:
  flat-then-linear(a): 1 up to a*u_max, then straight down to 0 at u_max
      a = 1 is the sharp cut, a = 0.5 is Gonek's taper, a = 0 is a triangle
  cosine: cos^2(pi f / (2 u_max))

Part 1: prediction from random-matrix levels for every shape and u_max.
Part 2: Gonek's taper, measured with real primes in experiment 6, against the prediction.
Part 3: every shape checked with real primes, on zeros 1001-2000 and on 1000 zeros near number 10^6.

`python exp6d_best_cutoff.py figure` redraws the figure from the saved numbers.

    PYTHONPATH=src .venv/bin/python experiments/exp6d_best_cutoff.py

Outputs: results/exp6/best_cutoff.json, results/exp6/fig6_best_cutoff.png
"""

from __future__ import annotations

import json

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from numba import njit, prange

from zv import RESULTS, surrogate
from zv import primesum as ps

OUT = RESULTS / "exp6"
U_MAX = [0.25, 0.5, 0.75, 1.0, 1.5, 2.0, 3.0, 4.0, 5.0]
FINE, EDGE = 64, 0.15
A_GRID = [1.0, 0.875, 0.75, 0.625, 0.5, 0.375, 0.25, 0.125, 0.0]
SHAPES = {f"a = {a:g}": ("lin", a) for a in A_GRID}
SHAPES["cosine"] = ("cos", None)
SHARP, GONEK = "a = 1", "a = 0.5"


def weight(shape, f, u_max):
    """Weight of the wave of frequency f (array) for a cut that ends at u_max."""
    kind, a = SHAPES[shape] if isinstance(shape, str) else shape
    r = np.asarray(f, dtype=float) / u_max
    if kind == "cos":
        return np.where(r < 1, np.cos(0.5 * np.pi * np.minimum(r, 1)) ** 2, 0.0)
    if a >= 1:
        return (r <= 1).astype(float)
    return np.clip((1 - r) / (1 - a), 0, 1)


def crossing_errors(x: np.ndarray, cuts) -> list:
    """x: sorted points with mean gap 1. cuts: list of (shape, u_max). Returns rms error per cut (in gaps)."""
    x = x - x[0] + 0.5
    N = len(x)
    L = x[-1] + 0.5
    top = max(u for _, u in cuts)
    m = np.arange(1, int(np.floor(top * L)) + 1)
    c = np.exp(-2j * np.pi * np.outer(m, x) / L).sum(axis=1) / (np.pi * m)
    n_grid = int(2 ** np.ceil(np.log2(FINE * L)))
    y = np.arange(n_grid) * (L / n_grid)
    lo, hi = int(EDGE * N), int((1 - EDGE) * N)
    out = []
    for shape, u_max in cuts:
        spec = np.zeros(n_grid, dtype=complex)
        spec[1 : len(m) + 1] = c * weight(shape, m / L, u_max)
        count = N * y / L - x.sum() / L + N / 2 + np.imag(np.fft.ifft(spec) * n_grid)
        err = []
        for n in range(lo, hi):
            a = int((x[n] - 1.5) / L * n_grid)
            b = int((x[n] + 1.5) / L * n_grid)
            seg = count[a:b] - (n + 0.5)
            cross = np.nonzero((seg[:-1] < 0) & (seg[1:] >= 0))[0]
            if len(cross) == 0:
                continue
            i = cross[len(cross) // 2]
            err.append(y[a + i] + (L / n_grid) * (-seg[i]) / (seg[i + 1] - seg[i]) - x[n])
        out.append(float(np.sqrt(np.mean(np.square(err)))))
    return out


@njit(cache=True, parallel=True)
def _weighted_sums(t, log_n, coef):
    """coef: (shapes, terms). Returns (shapes, len(t)): sum_j coef[s, j] sin(t log_n[j])."""
    out = np.zeros((coef.shape[0], t.shape[0]))
    for i in prange(t.shape[0]):
        acc = np.zeros(coef.shape[0])
        for j in range(log_n.shape[0]):
            v = np.sin(t[i] * log_n[j])
            for k in range(coef.shape[0]):
                acc[k] += coef[k, j] * v
        out[:, i] = acc
    return out


def real_prime_errors(zero: np.ndarray, index: np.ndarray, shapes, x_max: float):
    """rms error (in gaps) of the zeros estimated with weighted prime sums, one per shape; the weight of
    the prime power n is w(ln n / ln X_max). Zero number k is where the count passes k - 1/2."""
    n, p, m = ps.prime_power_terms(int(x_max))
    log_n = np.log(n.astype(float))
    base = -(1 / np.pi) * np.log(p.astype(float)) / (np.sqrt(n.astype(float)) * log_n)
    coef = np.array([base * weight(s, log_n / np.log(x_max), 1.0) for s in shapes])
    gaps = ps.mean_spacing(zero)
    step = float(gaps.min()) / 60
    t = np.arange(zero[0] - 3.0, zero[-1] + 3.0, step)
    counts = ps.smooth_count(t)[None, :] + _weighted_sums(t, log_n, coef)
    out = []
    for count in counts:
        err = []
        for i, z in enumerate(zero):
            a = np.searchsorted(t, z - 1.5 * gaps[i])
            b = np.searchsorted(t, z + 1.5 * gaps[i])
            seg = count[a:b] - (index[i] - 0.5)
            cross = np.nonzero((seg[:-1] < 0) & (seg[1:] >= 0))[0]
            if len(cross) == 0:
                continue
            j = cross[len(cross) // 2]
            pos = t[a + j] + step * (-seg[j]) / (seg[j + 1] - seg[j])
            err.append((pos - z) / gaps[i])
        out.append((float(np.sqrt(np.mean(np.square(err)))), len(err)))
    return out


def interp(curve, u):
    return float(np.exp(np.interp(u, U_MAX, np.log(curve))))


def main():
    result = {"u_max": U_MAX, "random_matrix": {}, "gonek_check": [], "real_primes_check": []}
    names = list(SHAPES)

    # ------------------------------------------------ part 1: random-matrix prediction
    cuts = [(s, u) for s in names for u in U_MAX]
    per_seed = np.array([crossing_errors(surrogate.gue_unfolded(2000, seed), cuts) for seed in range(1, 13)])
    mean = np.sqrt(np.mean(per_seed**2, axis=0)).reshape(len(names), len(U_MAX))
    spread = (np.std(per_seed, axis=0) / np.sqrt(per_seed.shape[0])).reshape(len(names), len(U_MAX))
    for i, s in enumerate(names):
        result["random_matrix"][s] = [float(v) for v in mean[i]]
        print(f"{s:12s}", " ".join(f"{v:.4f}" for v in mean[i]), flush=True)
    result["random_matrix_standard_error"] = {s: [float(v) for v in spread[i]] for i, s in enumerate(names)}
    best = [names[int(np.argmin(mean[:, j]))] for j in range(len(U_MAX))]
    result["best_shape_by_u_max"] = dict(zip(map(str, U_MAX), best))
    result["gain_of_best_over_sharp"] = {str(u): float(1 - mean[:, j].min() / mean[0, j]) for j, u in enumerate(U_MAX)}
    print("best:", result["best_shape_by_u_max"], flush=True)
    print("gain over sharp:", result["gain_of_best_over_sharp"], flush=True)

    # ------------------------------------------------ part 2: Gonek's taper measured in experiment 6
    summary = json.loads((OUT / "summary.json").read_text())
    heights = {w["window"]: w["mean_height"] for w in summary["windows"]}
    windows = ("101-1000", "1001-2000", "1e4", "1e5", "1e6", "1e8", "1e10")
    for label in windows:
        d = np.load(OUT / f"predictions_{label}.npz")
        zero = d["zero"]
        gaps = ps.mean_spacing(zero)
        todo = []
        for key in d.files:
            if not key.startswith("gonek_"):
                continue
            X = int(key.split("_")[1])
            u_max = 2 * np.log(X) / np.log(heights[label] / (2 * np.pi))
            if U_MAX[0] <= u_max <= U_MAX[-1]:
                e = (d[key] - zero) / gaps
                e = e[np.isfinite(e)]
                todo.append((X, float(u_max), float(np.sqrt(np.mean(e**2)))))
        # the same taper applied to the true zeros of this window (no random matrices, no primes)
        own = crossing_errors(ps.smooth_count(zero), [(GONEK, u) for _, u, _ in todo])
        for (X, u_max, measured), from_zeros in zip(todo, own):
            r = {"window": label, "X": X, "u_max": u_max, "measured": measured,
                 "random_matrix_prediction": interp(result["random_matrix"][GONEK], u_max), "same_taper_on_true_zeros": from_zeros}
            result["gonek_check"].append(r)
            print(f"gonek {label:10s} X={X:5d} u_max={u_max:.2f} measured {measured:.4f} random matrices {r['random_matrix_prediction']:.4f} true zeros {from_zeros:.4f}", flush=True)
    (OUT / "best_cutoff.json").write_text(json.dumps(result, indent=1))

    # ------------------------------------------------ part 3: all shapes with real primes
    for label, x_list in (("1001-2000", (10**3, 10**4, 10**5)), ("1e6", (10**4, 10**6, 10**8))):
        d = np.load(OUT / f"predictions_{label}.npz")
        zero, index = d["zero"], d["n"]
        for x_max in x_list:
            u_max = float(np.log(x_max) / np.log(heights[label] / (2 * np.pi)))
            measured = real_prime_errors(zero, index, names, x_max)
            own = crossing_errors(ps.smooth_count(zero), [(s, u_max) for s in names])
            for s, (m, used), z in zip(names, measured, own):
                r = {"window": label, "X_max": x_max, "u_max": u_max, "shape": s, "measured": m,
                     "random_matrix_prediction": interp(result["random_matrix"][s], u_max), "same_cut_on_true_zeros": z, "zeros_used": used}
                result["real_primes_check"].append(r)
                print(f"real primes {label:10s} X_max={x_max:10d} u_max={u_max:.2f} {s:10s} measured {m:.4f} random matrices {r['random_matrix_prediction']:.4f} true zeros {z:.4f}", flush=True)
            (OUT / "best_cutoff.json").write_text(json.dumps(result, indent=1))


def figure():
    """Figure from the saved numbers (no new computation)."""
    d = json.loads((OUT / "best_cutoff.json").read_text())
    SURFACE, TEXT, TEXT_2, GRID = "#ffffff", "#191919", "#666666", "#e6e6e6"
    BLUE, ORANGE, AQUA = "#257de0", "#f47230", "#00b894"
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
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(12, 5.6))

    # left: error relative to the sharp cut, as a function of the shape, zeros near number 10^6
    rows = [r for r in d["real_primes_check"] if r["window"] == "1e6" and r["shape"].startswith("a =")]
    for (x_max, color) in zip(sorted({r["X_max"] for r in rows}), (BLUE, ORANGE, AQUA)):
        rr = sorted([r for r in rows if r["X_max"] == x_max], key=lambda r: float(r["shape"].split("=")[1]))
        a = [float(r["shape"].split("=")[1]) for r in rr]
        sharp = rr[-1]
        ax.plot(a, [r["random_matrix_prediction"] / sharp["random_matrix_prediction"] for r in rr], color=color, lw=2,
                label=f"primes up to $10^{{{int(round(np.log10(x_max)))}}}$  (u_max = {rr[0]['u_max']:.1f})")
        ax.plot(a, [r["measured"] / sharp["measured"] for r in rr], "o", ms=7, color=color, mec=SURFACE, mew=1.2)
    ax.axhline(1, color=TEXT_2, lw=1, ls=(0, (4, 3)))
    ax.set_ylim(0.75, 1.75)
    ax.set_xlabel("shape a  (0 = triangle, 0.5 = Gonek's taper, 1 = sharp cut)")
    ax.set_ylabel("error relative to the sharp cut")
    ax.set_title("Lines: random-matrix prediction. Dots: real primes, zeros near number 10⁶", loc="left", fontsize=10, color=TEXT_2)
    ax.legend(loc="upper right")

    # right: every measured number against its prediction
    low = ("101-1000", "1001-2000", "1e4", "1e5")
    pts = [(r["random_matrix_prediction"], r["measured"], r["window"] in low) for r in d["gonek_check"]]
    pts += [(r["random_matrix_prediction"], r["measured"], r["window"] in low) for r in d["real_primes_check"]]
    pts = np.array(pts)
    lim = [pts[:, :2].min() * 0.8, pts[:, :2].max() * 1.25]
    bx.plot(lim, lim, color=TEXT_2, lw=1, ls=(0, (4, 3)), zorder=1)
    for flag, color, label in ((1, ORANGE, "zeros 101 to 10⁵"), (0, BLUE, "zeros near 10⁶, 10⁸ and 10¹⁰")):
        s = pts[:, 2] == flag
        bx.plot(pts[s, 0], pts[s, 1], "o", ms=5.5, color=color, mec=SURFACE, mew=0.8, label=label, zorder=3 - flag)
    bx.set_xscale("log")
    bx.set_yscale("log")
    bx.set_xlim(lim)
    bx.set_ylim(lim)
    bx.set_xlabel("predicted from random matrices (fraction of the gap)")
    bx.set_ylabel("measured with real primes (fraction of the gap)")
    bx.set_title(f"All {len(pts)} tests; dashed line = perfect prediction", loc="left", fontsize=10, color=TEXT_2)
    bx.legend(loc="upper left")
    fig.suptitle("Random matrices tell how to cut the prime sum", x=0.055, y=0.985, ha="left", fontsize=13, fontweight="bold", color=TEXT)
    fig.tight_layout(rect=(0, 0, 1, 0.985))
    fig.savefig(OUT / "fig6_best_cutoff.png", dpi=160)
    plt.close(fig)


if __name__ == "__main__":
    import sys

    if len(sys.argv) < 2 or sys.argv[1] != "figure":
        main()
    figure()
