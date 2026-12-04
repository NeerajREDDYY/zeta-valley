"""Experiment 7b, part 2: roughness ("effective dimension") with the window-width bias fixed.

The box-type estimator of experiment 7 (zv.fractal.oscillation) assigned a window of w grid points
to the scale w steps; it covers w - 1 steps. zv.fractal2 corrects this. This script

  A. recomputes the effective dimensions of every stored potential with the old and the corrected
     box-type estimator and with the madogram, in the four scale ranges of experiment 7
     (fine 0.02-0.2, crossover 0.15-1.5, coarse 2-100, whole 0.02-100 finest wavelengths;
     window 0.1 to 0.5 of the turning point), and checks that the old numbers are reproduced;
  B. sanity check on a smooth curve (a sine sampled like the potentials): dimension must be 1;
  C. test curves of known dimension 1.8, 1.5, 1.2 (fractional Brownian motion), 8 seeds;
  D. dependence of the single-line fit on the fit range (N = 500, 10^4 and the largest N);
  E. phase-scrambled fluctuating part and random walks on the grid of the potential, 8 seeds each.

    PYTHONPATH=src:experiments .venv/bin/python experiments/exp7b_roughness.py

Output: results/exp7b/roughness.json, fig_roughness.png
"""

from __future__ import annotations

import json

import numpy as np

import exp7b_common as C
from zv import fractal, fractal2

RANGES = (("fine_0.02_to_0.2", 0.02, 0.2), ("crossover_0.15_to_1.5", 0.15, 1.5), ("coarse_2_to_100", 2.0, 100.0), ("whole_0.02_to_100", 0.02, 100.0))
SEEDS = range(8)


def lags_for(n_points: int, dx: float, lam: float) -> np.ndarray:
    """The lags of experiment 7 (in grid steps)."""
    return np.unique(np.round(np.geomspace(1, min(n_points // 8, 400 * lam / dx), 70)).astype(int))


def measure(y, dx, lam):
    lags = lags_for(len(y), dx, lam)
    r = lags * dx / lam
    return {
        "r": r,
        "mad": fractal.madogram(y, lags),
        "osc_new": fractal2.oscillation(y, lags),  # span = lag steps, scale = lag * dx
        "r_old": r[lags >= 2],
        "osc_old": fractal.oscillation(y, lags[lags >= 2]),  # window of w points, assigned the scale w * dx
    }


def dims(res):
    row = {}
    for name, lo, hi in RANGES:
        row[f"madogram_{name}"] = float(fractal.fitted_dimension(res["r"], res["mad"], lo, hi))
        row[f"box_corrected_{name}"] = float(fractal.fitted_dimension(res["r"], res["osc_new"], lo, hi))
        row[f"box_old_{name}"] = float(fractal.fitted_dimension(res["r_old"], res["osc_old"], max(lo, res["r_old"][0]), hi))
    return row


def central(v):
    sel = C.mid_window(v)
    y = v["w"][sel] - v["w"][sel].mean()
    return y, float(v["x"][1] - v["x"][0]), float(np.pi / np.sqrt(v["meta"]["top_level"]))


def scrambled(y, seed):
    Y = np.fft.rfft(y)
    rng = np.random.default_rng(seed)
    return np.fft.irfft(np.abs(Y) * np.exp(2j * np.pi * rng.random(len(Y))), len(y))


def spread(rows, key):
    a = np.array([r[key] for r in rows])
    return {"mean": float(a.mean()), "std": float(a.std(ddof=1)), "min": float(a.min()), "max": float(a.max())}


def main():
    plt = C.style()
    out = {"ranges_in_finest_wavelengths": {n: [lo, hi] for n, lo, hi in RANGES}, "window": "0.1 to 0.5 of the turning point of the top level"}
    have = C.have_valleys()

    # ------------------------------------------------------------ A: all stored potentials
    stored = {(r["kind"], r["N"], r["seed"]): r for r in json.loads((C.EXP7 / "summary.json").read_text())["dimension_by_scale_range"]}
    rows, curves, worst = [], {}, 0.0
    for kind, N, seed in have:
        v = C.load(kind, N, seed)
        y, dx, lam = central(v)
        res = measure(y, dx, lam)
        curves[(kind, N, seed)] = res
        row = {"kind": kind, "N": N, "seed": seed, "points_per_finest_wavelength": lam / dx, **dims(res)}
        s = stored.get((kind, N, seed))
        if s is not None:  # the old numbers must come out again
            for name, _, _ in RANGES:
                old_name = name.replace("whole", "everything")
                worst = max(worst, abs(row[f"box_old_{name}"] - s[f"dimension_oscillation_{old_name}"]), abs(row[f"madogram_{name}"] - s[f"dimension_madogram_{old_name}"]))
        rows.append(row)
        print(
            f"{kind:10s} N={N:6d} seed={seed}  madogram {row['madogram_fine_0.02_to_0.2']:.3f} {row['madogram_crossover_0.15_to_1.5']:.3f} {row['madogram_coarse_2_to_100']:.3f} {row['madogram_whole_0.02_to_100']:.3f}"
            f" | box old {row['box_old_fine_0.02_to_0.2']:.3f} {row['box_old_crossover_0.15_to_1.5']:.3f} {row['box_old_coarse_2_to_100']:.3f} {row['box_old_whole_0.02_to_100']:.3f}"
            f" | box corrected {row['box_corrected_fine_0.02_to_0.2']:.3f} {row['box_corrected_crossover_0.15_to_1.5']:.3f} {row['box_corrected_coarse_2_to_100']:.3f} {row['box_corrected_whole_0.02_to_100']:.3f}",
            flush=True,
        )
    out["A_potentials"] = rows
    out["A_largest_difference_from_stored_exp7_numbers"] = worst
    print("largest difference between recomputed old numbers and results/exp7/summary.json:", worst)

    # ------------------------------------------------------------ B: a smooth curve
    lam, dx = 1.0, 1.0 / 60.0  # 60 points per wavelength, as for the stored potentials
    x = np.arange(0, 2000.0, dx)
    sine = np.sin(2 * np.pi * x / lam) + 0.5 * np.sin(2 * np.pi * x / (1.618 * lam) + 1.0)
    res = measure(sine, dx, lam)
    out["B_smooth_curve"] = {
        "curve": "sum of two sines, wavelengths 1 and 1.618, 60 points per unit, scales 0.02 to 0.2",
        "madogram": float(fractal.fitted_dimension(res["r"], res["mad"], 0.02, 0.2)),
        "box_corrected": float(fractal.fitted_dimension(res["r"], res["osc_new"], 0.02, 0.2)),
        "box_old": float(fractal.fitted_dimension(res["r_old"], res["osc_old"], max(0.02, res["r_old"][0]), 0.2)),
    }
    print("smooth curve:", out["B_smooth_curve"])

    # ------------------------------------------------------------ C: test curves of known dimension
    n = 2**18
    lags = np.unique(np.round(np.geomspace(1, n // 8, 70)).astype(int))
    rows = []
    for true_dim in (1.8, 1.5, 1.2):
        per_seed = []
        for seed in SEEDS:
            y = fractal.fractional_noise_curve(n, 2.0 - true_dim, seed=seed)
            mad, osc_new, osc_old = fractal.madogram(y, lags), fractal2.oscillation(y, lags), fractal.oscillation(y, lags[lags >= 2])
            row = {"seed": seed}
            for label, lo, hi in (("lags_1_to_100", 1, 100), ("lags_2_to_1000", 2, 1000), ("lags_10_to_10000", 10, 10000)):
                row[f"madogram_{label}"] = float(fractal.fitted_dimension(lags, mad, lo, hi))
                row[f"box_corrected_{label}"] = float(fractal.fitted_dimension(lags, osc_new, lo, hi))
                row[f"box_old_{label}"] = float(fractal.fitted_dimension(lags[lags >= 2], osc_old, max(lo, 2), hi))
            per_seed.append(row)
        entry = {"true_dimension": true_dim, "points": n, "seeds": len(per_seed)}
        for key in per_seed[0]:
            if key != "seed":
                entry[key] = spread(per_seed, key)
        rows.append(entry)
        print(f"test curve D={true_dim}: " + "  ".join(f"{k} {entry[k]['mean']:.3f}+-{entry[k]['std']:.3f}" for k in entry if isinstance(entry[k], dict)))
    out["C_test_curves_known_dimension"] = rows

    # ------------------------------------------------------------ D: dependence on the fit range
    sizes = sorted(n for k, n, s in have if k == "zeros")
    table = []
    for N in sorted({500, 10000, sizes[-1]} & set(sizes)):
        res = curves[("zeros", N, 0)]
        for lo in (0.02, 0.05, 0.1, 0.2, 0.5):
            for hi in (10.0, 20.0, 50.0, 100.0):
                if hi > res["r"][-1]:
                    continue
                table.append(
                    {
                        "N": N,
                        "from": lo,
                        "to": hi,
                        "madogram": float(fractal.fitted_dimension(res["r"], res["mad"], lo, hi)),
                        "box_corrected": float(fractal.fitted_dimension(res["r"], res["osc_new"], lo, hi)),
                        "box_old": float(fractal.fitted_dimension(res["r_old"], res["osc_old"], max(lo, res["r_old"][0]), hi)),
                    }
                )
        sub = [t for t in table if t["N"] == N]
        print(f"fit-range dependence N={N}: " + "  ".join(f"{k} {min(t[k] for t in sub):.2f}-{max(t[k] for t in sub):.2f}" for k in ("madogram", "box_corrected", "box_old")))
    out["D_fit_range_dependence"] = table

    # ------------------------------------------------------------ E: scrambled phases and random walks, several seeds
    tests, test_curves = [], {}
    for N in sorted({10000, sizes[-1]} & set(sizes)):
        y, dx, lam = central(C.load("zeros", N, 0))
        for name, make in (
            ("fluctuating part with scrambled Fourier phases", lambda s: scrambled(y, s)),
            ("random walk on the same grid", lambda s: fractal.fractional_noise_curve(len(y), 0.5, seed=s)),
        ):
            per_seed = []
            for seed in SEEDS:
                res = measure(make(seed), dx, lam)
                per_seed.append(dims(res))
                if seed == 0:
                    test_curves[(name, N)] = res
            entry = {"curve": name, "N": N, "seeds": len(per_seed)}
            for key in per_seed[0]:
                if not key.startswith("box_old"):
                    entry[key] = spread(per_seed, key)
            tests.append(entry)
            print(f"N={N} {name}: madogram " + " ".join(f"{entry['madogram_' + r[0]]['mean']:.3f}+-{entry['madogram_' + r[0]]['std']:.3f}" for r in RANGES) + "  box corrected whole " + f"{entry['box_corrected_whole_0.02_to_100']['mean']:.3f}+-{entry['box_corrected_whole_0.02_to_100']['std']:.3f}")
    out["E_test_curves_on_the_grid_of_the_potential"] = tests
    C.dump(C.OUT7B / "roughness.json", out)

    # ------------------------------------------------------------ figure
    big = sizes[-1]
    n_ctrl = max(n for n in sizes if ("gue", n, 1) in curves and ("transplant", n, 0) in curves)
    fig, axes = plt.subplots(1, 2, figsize=(6.3, 3.9), sharey=True)
    ax = axes[0]
    for kind, seed in (("zeros", 0), ("gue", 1), ("transplant", 0)):
        res = curves[(kind, n_ctrl, seed)]
        ax.plot(*fractal2.sliding_dimension(res["r"], res["mad"]), color=C.COLOR[kind], ls=C.LINESTYLE[kind], lw=1.4, label=C.NAME[kind])
    res = curves[("zeros", n_ctrl, 0)]
    ax.plot(*fractal2.sliding_dimension(res["r"], res["osc_new"]), color=C.BLUE, lw=0.8, ls=(0, (5, 1, 1, 1)), label="zeta zeros, box-type estimator")
    res = test_curves[("random walk on the same grid", n_ctrl)]
    ax.plot(*fractal2.sliding_dimension(res["r"], res["mad"]), color=C.GRAY, lw=1.0, ls="-", label="random walk (dimension 1.5)")
    ax.set_xscale("log")
    ax.set_ylim(0.9, 2.45)
    ax.set_xlabel(r"scale / finest wavelength $\pi/\sqrt{E_N}$")
    ax.set_ylabel("effective dimension")
    C.legend_below(ax, ncol=1, y=-0.3)
    C.panel_label(ax, "(a)")
    ax = axes[1]
    ramp = C.RAMP[-len(sizes):] if len(sizes) <= len(C.RAMP) else C.RAMP
    for color, n in zip(ramp, sizes):
        res = curves[("zeros", n, 0)]
        ax.plot(*fractal2.sliding_dimension(res["r"], res["mad"]), color=color, lw=1.2, label=f"$N={C.n_label(n)}$".replace(",", "{,}"))
    ax.set_xscale("log")
    ax.set_xlabel(r"scale / finest wavelength $\pi/\sqrt{E_N}$")
    C.legend_below(ax, ncol=2, y=-0.3)
    C.panel_label(ax, "(b)")
    fig.tight_layout()
    fig.savefig(C.OUT7B / "fig_roughness.png")
    plt.close(fig)
    print("figure: controls at N =", n_ctrl, "; largest N =", big)


if __name__ == "__main__":
    main()
