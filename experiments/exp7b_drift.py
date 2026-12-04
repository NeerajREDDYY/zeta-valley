"""Experiment 7b, part 1: how much does the smoothed potential change when zeros are added?

For every pair of successive stored sizes N_a < N_b (zeta zeros, dressing method) the fluctuating
parts W = V_N - V_s are put on a common grid, convolved with a Gaussian of standard deviation sigma,
and compared in fixed windows of x:

  mean_difference      mean of (W_b - W_a): the uniform part of the change ("drift")
  rms_difference       root mean square of (W_b - W_a), mean included
  std_difference       the same with the mean removed (change of shape)
  per_doubling         mean_difference / log2(N_b / N_a)

A window is used only if it lies well inside both potentials (upper end below 0.8 of the turning
point of the smaller one). Also stored:

  * the agreement between different reconstruction methods after smoothing: fit against dressing
    (experiment 1, N = 500) and smallest-change against smoothest-change fit (experiment 2,
    N = 250 to 2000), and the mean of the smoothed fit potentials (the offset seen with the other method);
  * the same stretch of the potential at three sizes, raw and smoothed (figure).

    PYTHONPATH=src:experiments .venv/bin/python experiments/exp7b_drift.py

Output: results/exp7b/drift.json, fig_successive_differences.png, fig_same_stretch.png
"""

from __future__ import annotations

import json

import numpy as np
from scipy.interpolate import CubicSpline
from matplotlib.ticker import NullFormatter
from scipy.ndimage import gaussian_filter1d

import exp7b_common as C
from zv import RESULTS, smooth

DX = 0.0005
SIGMAS = (0.02, 0.05, 0.1, 0.2, 0.5)
WINDOWS = ((2.0, 10.0), (10.0, 20.0), (20.0, 40.0))


def smoothed(y, sigma, dx=DX):
    """Gaussian of standard deviation sigma; the grid starts at x = 0 and the potential is even ("mirror")."""
    return y if sigma == 0 else gaussian_filter1d(y, sigma / dx, mode="mirror")


def main():
    plt = C.style()
    sizes = sorted(n for k, n, s in C.have_valleys() if k == "zeros")
    grid = np.arange(0.0, 45.0, DX)
    W, xt = {}, {}
    for n in sizes:
        v = C.load("zeros", n, 0)
        W[n] = np.interp(grid, v["x"], v["w"])
        xt[n] = v["meta"]["x_turn"]
    out = {
        "sizes": sizes,
        "grid_step": DX,
        "note": "sigma is the standard deviation of the Gaussian; rms_difference includes the mean, std_difference does not",
        "pairs": [],
        "mean_of_smoothed_W": [],
    }

    for sigma in (0.0,) + SIGMAS:
        B = {n: smoothed(W[n], sigma) for n in sizes}
        for lo, hi in WINDOWS:
            sel = (grid >= lo) & (grid <= hi)
            for n in sizes:
                if hi <= 0.8 * xt[n]:
                    out["mean_of_smoothed_W"].append({"sigma": sigma, "x_from": lo, "x_to": hi, "N": n, "mean": float(B[n][sel].mean()), "std": float(B[n][sel].std()), "rms": C.rms(B[n][sel])})
            for a, b in zip(sizes[:-1], sizes[1:]):
                if hi > 0.8 * xt[a]:
                    continue
                d = (B[b] - B[a])[sel]
                out["pairs"].append(
                    {
                        "sigma": sigma,
                        "x_from": lo,
                        "x_to": hi,
                        "N_small": a,
                        "N_large": b,
                        "factor": b / a,
                        "mean_difference": float(d.mean()),
                        "per_doubling": float(d.mean() / np.log2(b / a)),
                        "rms_difference": C.rms(d),
                        "std_difference": float(d.std()),
                        "rms_large": C.rms(B[b][sel]),
                        "std_large": float(B[b][sel].std()),
                        "relative_rms": float(C.rms(d) / C.rms(B[b][sel])),
                        "relative_std": float(d.std() / B[b][sel].std()),
                        "correlation": float(np.corrcoef(B[a][sel], B[b][sel])[0, 1]),
                    }
                )

    # ---------------------------------------------------- different methods, same levels (N = 500, experiment 1)
    d = np.load(RESULTS / "exp1" / "valleys.npz")
    m = len(d["x"])
    native = (d["x"] >= 2) & (d["x"] <= 10)
    raw = (d["V_fit"] - d["V_dress"][:m])[native]
    g = np.arange(0.0, 13.0, 0.001)
    inner = (g >= 2) & (g <= 10)
    # both potentials are stored on the same grid of step 0.02 (5.5 points per finest wavelength): cubic splines
    fit = CubicSpline(d["x"], d["V_fit"] - d["V_smooth"])(np.maximum(g, d["x"][0]))
    dress = CubicSpline(d["x_dress"], d["V_dress"] - smooth.V_of_x_fast(d["x_dress"]))(np.maximum(g, d["x_dress"][0]))
    rows = []
    for sigma in (0.0,) + SIGMAS:
        a, b = smoothed(fit, sigma, 0.001), smoothed(dress, sigma, 0.001)
        df = (a - b)[inner]
        rows.append(
            {
                "sigma": sigma,
                "std_fit": float(a[inner].std()),
                "std_dressing": float(b[inner].std()),
                "mean_fit": float(a[inner].mean()),
                "mean_dressing": float(b[inner].mean()),
                "mean_difference": float(df.mean()),
                "rms_difference": C.rms(df),
                "std_difference": float(df.std()),
                "relative_std": float(df.std() / b[inner].std()),
                "correlation": float(np.corrcoef(a[inner], b[inner])[0, 1]),
            }
        )
    out["fit_against_dressing_N500_x_2_to_10"] = {
        "note": "experiment 1; stored grid step 0.02, cubic-spline interpolation to step 0.001 before smoothing",
        "raw_on_stored_grid": {"rms_difference": C.rms(raw), "std_difference": float(raw.std()), "mean_difference": float(raw.mean())},
        "rows": rows,
    }

    # ---------------------------------------------------- two fit regularisers (experiment 2)
    rows = []
    for f in sorted((RESULTS / "exp2" / "parts").glob("N*.npz"), key=lambda p: int(p.stem[1:])):
        N = int(f.stem[1:])
        p = np.load(f)
        if float(smooth.x_of_V(C.smooth_levels(N)[-1])) * 0.8 < 10.0:
            continue
        xg = np.maximum(g, p["x"][0])
        a = CubicSpline(p["x"], p["smallest"] - p["smooth"])(xg)
        b = CubicSpline(p["x"], p["smoothest"] - p["smooth"])(xg)
        for sigma in (0.0, 0.05, 0.1, 0.2, 0.5):
            A, B_ = smoothed(a, sigma, 0.001), smoothed(b, sigma, 0.001)
            df = (A - B_)[inner]
            rows.append(
                {
                    "N": N,
                    "sigma": sigma,
                    "std_smallest": float(A[inner].std()),
                    "mean_smallest": float(A[inner].mean()),
                    "mean_smoothest": float(B_[inner].mean()),
                    "rms_difference": C.rms(df),
                    "std_difference": float(df.std()),
                    "relative_std": float(df.std() / A[inner].std()),
                }
            )
    out["smallest_against_smoothest_fit_x_2_to_10"] = {"note": "fit potentials of experiment 2 (grid step 0.014 to 0.03), cubic-spline interpolation to step 0.001", "rows": rows}
    C.dump(C.OUT7B / "drift.json", out)

    # ---------------------------------------------------- figure 1: successive differences against N
    fig, axes = plt.subplots(1, 2, figsize=(6.3, 3.1))
    ax = axes[0]
    marks = {0.05: "o", 0.1: "s", 0.2: "^", 0.5: "D"}
    shades = {0.05: C.RAMP[1], 0.1: C.RAMP[4], 0.2: C.RAMP[6], 0.5: C.RAMP[8]}
    for sigma in (0.05, 0.1, 0.2, 0.5):
        rows = [r for r in out["pairs"] if r["sigma"] == sigma and r["x_from"] == 2.0]
        ax.plot([r["N_large"] for r in rows], [100 * r["relative_std"] for r in rows], marker=marks[sigma], ms=4, color=shades[sigma], label=rf"$\sigma={sigma}$")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel(r"larger number of zeros of the pair")
    ax.set_ylabel("change of shape (% of smoothed size)")
    ax.set_yticks([0.5, 1, 2, 5, 10], ["0.5", "1", "2", "5", "10"])
    ax.yaxis.set_minor_formatter(NullFormatter())
    C.legend_below(ax, ncol=2, y=-0.26)
    C.panel_label(ax, "(a)")
    ax = axes[1]
    for (lo, hi), ls, mk, col in zip(WINDOWS, ("-", (0, (4, 1.5)), (0, (1, 1))), ("o", "s", "^"), (C.BLUE, C.ORANGE, C.AQUA)):
        rows = [r for r in out["pairs"] if r["sigma"] == 0.2 and r["x_from"] == lo]
        ax.plot([r["N_large"] for r in rows], [r["per_doubling"] for r in rows], marker=mk, ms=4, ls=ls, color=col, label=rf"${lo:g}<x<{hi:g}$")
    ax.set_xscale("log")
    ax.set_ylim(0, None)
    ax.set_xlabel(r"larger number of zeros of the pair")
    ax.set_ylabel("rise of the mean per doubling of $N$")
    C.legend_below(ax, ncol=2, y=-0.26)
    C.panel_label(ax, "(b)")
    fig.tight_layout()
    fig.savefig(C.OUT7B / "fig_successive_differences.png")
    plt.close(fig)

    # ---------------------------------------------------- figure 2: one stretch at three sizes, raw and smoothed
    show = [n for n in (500, 5000, 50000) if n in sizes]
    sel = (grid >= 5.0) & (grid <= 5.6)
    fig, axes = plt.subplots(2, 1, figsize=(6.3, 4.2), sharex=True)
    for n, col, ls, lw in zip(show, (C.AQUA, C.ORANGE, C.BLUE), ("-", "-", "-"), (1.3, 1.0, 0.6)):
        axes[0].plot(grid[sel], W[n][sel], color=col, lw=lw, ls=ls, label=f"$N={C.n_label(n)}$".replace(",", "{,}"))
    for n, col, ls, lw in zip(show, (C.AQUA, C.ORANGE, C.BLUE), ("-", (0, (4, 2)), (0, (1, 1.5))), (2.4, 1.6, 1.4)):
        axes[1].plot(grid[sel], smoothed(W[n], 0.05)[sel], color=col, lw=lw, ls=ls, label=f"$N={C.n_label(n)}$".replace(",", "{,}"))
    axes[0].set_ylabel(r"fluctuating part $W_N$")
    axes[1].set_ylabel(r"smoothed, $\sigma=0.05$")
    axes[1].set_xlabel("position $x$")
    C.panel_label(axes[0], "(a)")
    C.panel_label(axes[1], "(b)")
    C.legend_below(axes[1], ncol=3, y=-0.3)
    fig.tight_layout()
    fig.savefig(C.OUT7B / "fig_same_stretch.png")
    plt.close(fig)

    # ---------------------------------------------------- report
    for sigma in (0.0,) + SIGMAS:
        print(f"sigma = {sigma}")
        for lo, hi in WINDOWS:
            rows = [r for r in out["pairs"] if r["sigma"] == sigma and r["x_from"] == lo]
            print(f"  {lo:g} < x < {hi:g}:")
            for r in rows:
                print(
                    f"    {r['N_small']:6d} -> {r['N_large']:6d}: mean {r['mean_difference']:+.4f} (per doubling {r['per_doubling']:+.4f})  rms {r['rms_difference']:.4f}"
                    f" = {100 * r['relative_rms']:.2f}%  std {r['std_difference']:.4f} = {100 * r['relative_std']:.2f}% of {r['std_large']:.3f}  corr {r['correlation']:.5f}"
                )
    print("mean of smoothed W (sigma 0.2, 2<x<10):", [(r["N"], round(r["mean"], 4)) for r in out["mean_of_smoothed_W"] if r["sigma"] == 0.2 and r["x_from"] == 2.0])
    print("fit against dressing, N = 500:", json.dumps(out["fit_against_dressing_N500_x_2_to_10"]["raw_on_stored_grid"]))
    for r in out["fit_against_dressing_N500_x_2_to_10"]["rows"]:
        print("  ", json.dumps({k: (round(v, 6) if isinstance(v, float) else v) for k, v in r.items()}))
    print("smallest against smoothest fit:")
    for r in out["smallest_against_smoothest_fit_x_2_to_10"]["rows"]:
        print(f"   N={r['N']:5d} sigma={r['sigma']}: std diff {r['std_difference']:.5f} ({100 * r['relative_std']:.3f}%), rms diff {r['rms_difference']:.5f}, mean of smoothed fit {r['mean_smallest']:+.4f} / {r['mean_smoothest']:+.4f}")


if __name__ == "__main__":
    main()
