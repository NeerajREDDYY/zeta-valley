"""Experiment 6c: why do the errors of the prime sums fall on one curve? A test of an explanation.

Explanation to test. By the explicit formula, cutting the prime sum at X is the same as keeping
only the slow waves of the staircase "number of zeros below t": the waves with frequency below
ln X. In units of the mean gap (unfolded zeros x_j, mean gap 1) these are the frequencies below

    u = ln X / ln(t / 2 pi)     (cycles per gap).

So the model count is the true staircase with its fast waves removed (each unit step replaced by
a smoothed step), and the estimate of zero n is where this smoothed staircase crosses n - 1/2.
Nothing in this recipe knows the height: only u and the local pattern of the unfolded zeros
enter. The local pattern is the same at all heights (random-matrix statistics), hence one curve.

Tests.
  A. Do the recipe on the true zeros of each window (no primes used at all) and compare with the
     errors measured in experiment 6 with the real prime sums. If the explanation is right the
     two agree for u below 2 (above 2 the pole of zeta spoils the prime sum, experiment 6b).
  B. Do the recipe on random-matrix levels. This gives a curve with no free parameter. If the
     zeros follow it, the one-curve law is a consequence of random-matrix statistics.

    PYTHONPATH=src .venv/bin/python experiments/exp6c_universal_curve.py

Outputs: results/exp6/universal_curve.json, results/exp6/fig5_universal_curve.png
"""

from __future__ import annotations

import json

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from zv import RESULTS, surrogate
from zv import primesum as ps

OUT = RESULTS / "exp6"
U_GRID = [0.1, 0.15, 0.2, 0.25, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0, 1.1, 1.25, 1.5, 1.75, 2.0, 2.5, 3.0]
FINE = 64  # grid points per mean gap when looking for the crossing
EDGE = 0.15  # share of the points dropped at each end of a window

SURFACE, TEXT, TEXT_2, GRID = "#ffffff", "#191919", "#666666", "#e6e6e6"
BLUE, ORANGE, AQUA = "#257de0", "#f47230", "#00b894"
RAMP = ["#b9d7f8", "#84b9f3", "#5a9eeb", "#257de0", "#1a66c2", "#14509c", "#0e3d7e", "#092a5c"]


def smoothed_staircase_errors(x: np.ndarray, u_values) -> dict:
    """x: sorted points with mean gap about 1. Returns {u: errors of the central points, in gaps}.

    The points are put on a circle of length L. The staircase "number of points below y" is then
        N y / L - sum(x) / L + N / 2 + sum over m >= 1 of Im[c_m exp(2 pi i m y / L)] / (pi m),
    with c_m = sum_j exp(-2 pi i m x_j / L). Keeping m / L <= u removes the fast waves.
    """
    x = x - x[0] + 0.5
    N = len(x)
    L = x[-1] + 0.5
    m_max = int(np.floor(max(u_values) * L))
    m = np.arange(1, m_max + 1)
    c = np.exp(-2j * np.pi * np.outer(m, x) / L).sum(axis=1) / (np.pi * m)
    n_grid = int(2 ** np.ceil(np.log2(FINE * L)))
    y = np.arange(n_grid) * (L / n_grid)
    lo, hi = int(EDGE * N), int((1 - EDGE) * N)
    out = {}
    for u in u_values:
        keep = int(np.floor(u * L))
        spec = np.zeros(n_grid, dtype=complex)
        spec[1 : keep + 1] = c[:keep]
        wave = np.imag(np.fft.ifft(spec) * n_grid)  # sum_m Im[c_m exp(2 pi i m y / L)] / (pi m)
        count = N * y / L - x.sum() / L + N / 2 + wave
        err = np.full(N, np.nan)
        for n in range(lo, hi):
            target = n + 0.5  # point number n + 1 (1-based) sits where the count passes n + 1/2
            a = int((x[n] - 1.5) / L * n_grid)
            b = int((x[n] + 1.5) / L * n_grid)
            seg = count[a:b] - target
            cross = np.nonzero((seg[:-1] < 0) & (seg[1:] >= 0))[0]
            if len(cross) == 0:
                continue
            i = cross[len(cross) // 2]
            pos = y[a + i] + (L / n_grid) * (-seg[i]) / (seg[i + 1] - seg[i])
            err[n] = pos - x[n]
        out[u] = err[lo:hi]
    return out


def rms(v):
    v = v[np.isfinite(v)]
    return float(np.sqrt(np.mean(v**2)))


def main():
    summary = json.loads((OUT / "summary.json").read_text())
    measured = {}
    for r in summary["collapse_sharp"]:
        measured.setdefault(r["window"], []).append((r["u"], r["rms"]))
    pole = {}
    for r in summary["pole_correction"]:
        if r["method"] == "sharp_pole":
            pole.setdefault(r["window"], []).append((r["X"], r["rms_error_in_spacings"], r["mean_height"]))

    result = {"u": U_GRID, "true_zeros_smoothed_staircase": {}, "random_matrix": {}, "measured_with_primes_interpolated": {}}

    # ------------------------------------------------ A: recipe on the true zeros of each window
    for label in ("101-1000", "1001-2000", "1e4", "1e5", "1e6", "1e8", "1e10"):
        zero = np.load(OUT / f"predictions_{label}.npz")["zero"]
        x = ps.smooth_count(zero)
        # u is defined with the height of the window; inside the window the density changes a little,
        # so the points are rescaled to mean gap exactly 1
        x = (x - x[0]) * (len(x) - 1) / (x[-1] - x[0])
        errs = smoothed_staircase_errors(x, U_GRID)
        result["true_zeros_smoothed_staircase"][label] = [rms(errs[u]) for u in U_GRID]
        mu = np.array(sorted(measured[label]))
        result["measured_with_primes_interpolated"][label] = [float(np.interp(u, mu[:, 0], mu[:, 1])) if mu[0, 0] <= u <= mu[-1, 0] else None for u in U_GRID]
        print(label, "recipe on true zeros:", " ".join(f"{v:.4f}" for v in result["true_zeros_smoothed_staircase"][label]), flush=True)
        print(label, "measured with primes:", " ".join("  --  " if v is None else f"{v:.4f}" for v in result["measured_with_primes_interpolated"][label]), flush=True)

    # ------------------------------------------------ B: recipe on random-matrix levels
    per_seed = []
    for seed in range(1, 13):
        x = surrogate.gue_unfolded(2000, seed)
        errs = smoothed_staircase_errors(x, U_GRID)
        per_seed.append([rms(errs[u]) for u in U_GRID])
    per_seed = np.array(per_seed)
    result["random_matrix"] = {
        "samples": int(len(per_seed)),
        "points_per_sample": 2000,
        "rms_error": [float(v) for v in np.sqrt(np.mean(per_seed**2, axis=0))],
        "spread_between_samples": [float(v) for v in per_seed.std(axis=0)],
    }
    print("random matrix      :", " ".join(f"{v:.4f}" for v in result["random_matrix"]["rms_error"]), flush=True)
    print("   spread          :", " ".join(f"{v:.4f}" for v in result["random_matrix"]["spread_between_samples"]), flush=True)
    (OUT / "universal_curve.json").write_text(json.dumps(result, indent=1))

    # ------------------------------------------------ figure
    plt.rcParams.update(
        {
            "figure.facecolor": SURFACE, "axes.facecolor": SURFACE, "savefig.facecolor": SURFACE,
            "font.family": "sans-serif", "font.sans-serif": ["Helvetica Neue", "Helvetica", "Arial", "DejaVu Sans"],
            "font.size": 11, "text.color": TEXT, "axes.labelcolor": TEXT_2, "axes.edgecolor": GRID,
            "xtick.color": TEXT_2, "ytick.color": TEXT_2, "xtick.major.size": 0, "ytick.major.size": 0,
            "xtick.minor.size": 0, "ytick.minor.size": 0, "axes.grid": True, "grid.color": GRID, "grid.linewidth": 1,
            "axes.spines.top": False, "axes.spines.right": False, "axes.spines.left": False,
            "legend.frameon": False, "legend.fontsize": 9, "axes.axisbelow": True,
        }
    )
    fig, ax = plt.subplots(figsize=(10.5, 5.6))
    labels = ["1-100", "101-1000", "1001-2000", "1e4", "1e5", "1e6", "1e8", "1e10"]
    for color, label in zip(RAMP, labels):
        mu = np.array(sorted(measured[label]))
        ok = mu[:, 0] <= 1.9
        ax.plot(mu[ok, 0], mu[ok, 1], "o", ms=3.5, color=color, label=f"zeros {label}")
    first = True
    for color, label in zip(RAMP, labels):
        if label not in pole:
            continue
        rows = [(np.log(X) / np.log(h / (2 * np.pi)), e) for X, e, h in pole[label]]
        rows = np.array([r for r in rows if r[0] > 1.9])
        if len(rows):
            ax.plot(rows[:, 0], rows[:, 1], "o", ms=5, mfc="none", mec=color, mew=1.3, label="with the pole term added (experiment 6b)" if first else None)
            first = False
    ax.plot(U_GRID, result["random_matrix"]["rms_error"], color=ORANGE, lw=2.2, label="Prediction from random-matrix levels (no primes, no free parameter)")
    ax.set_yscale("log")
    ax.set_xlim(0, 3.05)
    ax.set_xlabel("u = ln(prime cut-off) / ln(height / 2π)")
    ax.set_ylabel("typical error, fraction of the gap")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.16), ncol=3, title="Dots: measured with real prime sums (experiment 6), by window of zeros", title_fontsize=9)
    ax.set_title("The one-curve law follows from random-matrix statistics", loc="left", fontsize=13, fontweight="bold", color=TEXT, pad=22)
    ax.text(0, 1.03, "Error of zeros estimated from primes up to X, against the cut-off as a power of the height", transform=ax.transAxes, fontsize=10, color=TEXT_2, va="bottom")
    fig.tight_layout()
    fig.savefig(OUT / "fig5_universal_curve.png", dpi=160)
    plt.close(fig)


if __name__ == "__main__":
    main()
