"""Experiment 7 analysis: how the valley changes with size, and the "fractal dimension" question.

Uses whatever valleys exp7_build.py has finished (results/exp7/valley_*.npz).

    PYTHONPATH=src .venv/bin/python experiments/exp7_analysis.py

Parts
  1. table of valleys and their checked accuracy
  2. size of the wiggle against N, with the first-order prediction sqrt(2 * sum of squared level shifts)
  3. roughness at every scale (local dimension), for zeros, surrogates and test curves of known dimension
  4. does the valley settle when more zeros are added? (compare after blurring)
  5. power spectrum of the wiggle in a fixed stretch of the valley
"""

from __future__ import annotations

import json

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.ndimage import gaussian_filter1d

from zv import RESULTS, fractal, smooth

OUT = RESULTS / "exp7"
SURFACE, TEXT, TEXT_2, GRID = "#ffffff", "#191919", "#666666", "#e6e6e6"
COLOR = {"zeros": "#257de0", "gue": "#f47230", "transplant": "#00b894", "picket": "#8a8a8a"}
NAME = {
    "zeros": "Zeta zeros",
    "gue": "Random-matrix levels (no primes)",
    "transplant": "Zeros 50,001+ moved down",
    "picket": "Evenly spaced levels",
}
RAMP = ["#84b9f3", "#6aabf1", "#519ced", "#338ced", "#257de0", "#1b64be", "#0f4a96", "#0e3d7e"]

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


def rms(v):
    return float(np.sqrt(np.mean(np.asarray(v) ** 2)))


def load(kind, N, seed):
    d = np.load(OUT / f"valley_{kind}_{N}_{seed}.npz")
    meta = json.loads(str(d["meta"]))
    return {"x": d["x"], "w": d["V"] - d["V_smooth"], "Vs": d["V_smooth"], "levels": d["levels"], "err": d["checked_errors"], "meta": meta}


def smooth_levels(n_levels: int) -> np.ndarray:
    """Levels of the smooth valley in the WKB approximation: smooth count = n - 1/2."""
    n = np.arange(1, n_levels + 1, dtype=float)
    E = 2 * np.pi * np.maximum(n, 2.0) / np.log(np.maximum(n, 3.0)) + 10.0
    for _ in range(80):
        f = smooth.smooth_count(E) - (n - 0.5)
        E = E - f / (np.log(E / (2 * np.pi)) / (2 * np.pi))
    return E


def roughness(y, dx, lam):
    """Local dimension against scale (in units of the finest wavelength lam)."""
    lags = np.unique(np.round(np.geomspace(1, min(len(y) // 8, 400 * lam / dx), 70)).astype(int))
    mad = fractal.madogram(y, lags)
    osc = fractal.oscillation(y, lags[lags >= 2])
    r = lags * dx / lam
    # local slope from a straight-line fit over a factor of about 2.7 in scale (less noisy than point-to-point)
    ln_r, ln_m = np.log(r), np.log(mad)
    r_mid = np.geomspace(r[0] * 1.3, r[-1] / 1.3, 80)
    D = np.array([2.0 - np.polyfit(ln_r[np.abs(ln_r - c) <= 0.5], ln_m[np.abs(ln_r - c) <= 0.5], 1)[0] if np.sum(np.abs(ln_r - c) <= 0.5) >= 3 else np.nan for c in np.log(r_mid)])
    return {"r": r, "mad": mad, "r_osc": r[lags >= 2], "osc": osc, "D": D, "r_mid": r_mid}


def band_limited(curve, dx, lam):
    """Remove everything finer than the wavelength lam / 2 ... (wavenumber above 2 k_max = 2 pi / lam)."""
    Y = np.fft.rfft(curve)
    q = 2 * np.pi * np.fft.rfftfreq(len(curve), dx)
    Y[q > 2 * np.pi / lam] = 0
    return np.fft.irfft(Y, len(curve))


def main():
    files = sorted(OUT.glob("valley_*.npz"))
    have = []
    for f in files:
        kind, N, seed = f.stem.split("_")[1:]
        have.append((kind, int(N), int(seed)))
    summary = {}

    # ------------------------------------------------------------ 1 and 2: table, size of the wiggle
    table = []
    for kind, N, seed in sorted(have, key=lambda t: (t[0], t[2], t[1])):
        v = load(kind, N, seed)
        m = v["meta"]
        x, w = v["x"], v["w"]
        xt = m["x_turn"]
        mid = (x >= 0.1 * xt) & (x < 0.5 * xt)
        E_s = smooth_levels(N)
        shift = v["levels"] - E_s
        table.append(
            {
                "kind": kind,
                "N": N,
                "seed": seed,
                "grid_points": m["grid_points"],
                "step_h": m["h"],
                "build_seconds": m["build_seconds"],
                "levels_checked": m["levels_checked"],
                "max_level_error": m["max_abs_level_error"],
                "rms_level_error": m["rms_level_error"],
                "x_turn": xt,
                "finest_wavelength": float(np.pi / np.sqrt(m["top_level"])),
                "rms_wiggle_mid": rms(w[mid] - w[mid].mean()),
                "mean_wiggle_mid": float(w[mid].mean()),
                "rms_level_shift": rms(shift),
                "predicted_rms_wiggle": float(np.sqrt(2 * np.sum(shift**2))),
            }
        )
    summary["valleys"] = table
    zeros_rows = [r for r in table if r["kind"] == "zeros"]
    if len(zeros_rows) >= 3:
        slope = np.polyfit(np.log([r["N"] for r in zeros_rows]), np.log([r["rms_wiggle_mid"] for r in zeros_rows]), 1)[0]
        summary["wiggle_growth_exponent_zeros"] = float(slope)

    # ------------------------------------------------------------ 3: roughness at every scale
    rough = {}
    rough_rows = []
    for kind, N, seed in have:
        v = load(kind, N, seed)
        x, w = v["x"], v["w"]
        xt = v["meta"]["x_turn"]
        lam = np.pi / np.sqrt(v["meta"]["top_level"])
        sel = (x >= 0.1 * xt) & (x < 0.5 * xt)
        y = w[sel] - w[sel].mean()
        dx = x[1] - x[0]
        res = roughness(y, dx, lam)
        rough[(kind, N, seed)] = res
        row = {"kind": kind, "N": N, "seed": seed}
        for name, lo, hi in (("fine_0.02_to_0.2", 0.02, 0.2), ("crossover_0.15_to_1.5", 0.15, 1.5), ("coarse_2_to_100", 2.0, 100.0), ("everything_0.02_to_100", 0.02, 100.0)):
            row[f"dimension_madogram_{name}"] = float(fractal.fitted_dimension(res["r"], res["mad"], lo, hi))
            row[f"dimension_oscillation_{name}"] = float(fractal.fitted_dimension(res["r_osc"], res["osc"], max(lo, res["r_osc"][0]), hi))
        rough_rows.append(row)
    summary["dimension_by_scale_range"] = rough_rows

    # test curves on the same grid as the largest zeros valley
    big = max(n for k, n, s in have if k == "zeros")
    v = load("zeros", big, 0)
    xt = v["meta"]["x_turn"]
    lam = np.pi / np.sqrt(v["meta"]["top_level"])
    sel = (v["x"] >= 0.1 * xt) & (v["x"] < 0.5 * xt)
    y = v["w"][sel] - v["w"][sel].mean()
    dx = v["x"][1] - v["x"][0]
    tests = {}
    brown = fractal.fractional_noise_curve(len(y), 0.5, seed=1)
    tests["Random walk (dimension 1.5 at all scales)"] = roughness(brown, dx, lam)
    tests["Random walk with waves finer than the valley's removed"] = roughness(band_limited(brown, dx, lam / 2), dx, lam)
    Y = np.fft.rfft(y)
    rng = np.random.default_rng(5)
    shuffled = np.fft.irfft(np.abs(Y) * np.exp(2j * np.pi * rng.random(len(Y))), len(y))
    tests["Valley wiggle with scrambled phases"] = roughness(shuffled, dx, lam)
    test_rows = []
    for name, res in tests.items():
        row = {"curve": name}
        for label, lo, hi in (("fine_0.02_to_0.2", 0.02, 0.2), ("crossover_0.15_to_1.5", 0.15, 1.5), ("coarse_2_to_100", 2.0, 100.0)):
            row[f"dimension_madogram_{label}"] = float(fractal.fitted_dimension(res["r"], res["mad"], lo, hi))
        test_rows.append(row)
    summary["test_curves"] = test_rows

    # ------------------------------------------------------------ 4: does the valley settle?
    sizes = sorted(n for k, n, s in have if k == "zeros")
    grid = np.arange(1.0, 11.0, 0.0005)
    inner = (grid >= 2) & (grid <= 10)
    on_grid = {}
    for n in sizes:
        v = load("zeros", n, 0)
        on_grid[n] = np.interp(grid, v["x"], v["w"])
    settle = []
    for a, b in zip(sizes[:-1], sizes[1:]):
        row = {"N_small": a, "N_large": b}
        for width in (0.0, 0.02, 0.05, 0.1, 0.2, 0.5):
            fa = on_grid[a] if width == 0 else gaussian_filter1d(on_grid[a], width / 0.0005)
            fb = on_grid[b] if width == 0 else gaussian_filter1d(on_grid[b], width / 0.0005)
            row[f"blur_{width}"] = {
                "rms_small": rms(fa[inner]),
                "rms_large": rms(fb[inner]),
                "rms_difference": rms((fb - fa)[inner]),
                "correlation": float(np.corrcoef(fa[inner], fb[inner])[0, 1]),
            }
        settle.append(row)
    summary["settling_between_x_2_and_10"] = settle

    # ------------------------------------------------------------ 5: power spectrum in a fixed stretch
    spectra = {}
    for n in sizes:
        yy = on_grid[n][inner]
        yy = (yy - yy.mean()) * np.hanning(len(yy))
        P = np.abs(np.fft.rfft(yy)) ** 2 / np.sum(np.hanning(len(yy)) ** 2) * 0.0005 / np.pi  # density per unit wavenumber
        q = 2 * np.pi * np.fft.rfftfreq(len(yy), 0.0005)
        edges = np.geomspace(2.0, 2000.0, 90)
        qc, Pc = [], []
        for lo, hi in zip(edges[:-1], edges[1:]):
            s = (q >= lo) & (q < hi)
            if s.sum() >= 2:
                qc.append(np.sqrt(lo * hi))
                Pc.append(P[s].mean())
        spectra[n] = (np.array(qc), np.array(Pc))
    (OUT / "summary.json").write_text(json.dumps(summary, indent=2))

    # ============================================================ figures
    # fig 1: local dimension against scale
    n_common = max(n for n in sizes if all((k, n, s) in have for k, s in (("gue", 1),))) if any(k == "gue" for k, _, _ in have) else big
    fig, axes = plt.subplots(1, 2, figsize=(14, 6), sharey=True)
    ax = axes[0]
    for kind, seed in (("zeros", 0), ("gue", 1), ("transplant", 0)):
        ns = [n for k, n, s in have if k == kind and s == seed and n <= n_common]
        if not ns:
            continue
        res = rough[(kind, max(ns), seed)]
        ax.plot(res["r_mid"], res["D"], color=COLOR[kind], lw=2, label=f"{NAME[kind]}, N = {max(ns):,}")
    styles = [(0, (1, 1.5)), (0, (5, 2)), (0, (3, 1, 1, 1))]
    for (name, res), ls in zip(tests.items(), styles):
        ax.plot(res["r_mid"], res["D"], color=TEXT_2, lw=1.4, ls=ls, label=name)
    ax.set_xscale("log")
    ax.set_ylim(0.9, 2.3)
    ax.set_xlabel("scale, in units of the finest wavelength in the valley")
    ax.set_ylabel("local dimension (1 = smooth line, 2 = fills the plane)")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.16), ncol=2, fontsize=8.5)
    title(ax, "Roughness at each scale", "A fractal would give a flat line between 1 and 2 over a wide range of scales")
    ax = axes[1]
    for color, n in zip(RAMP[-len(sizes):] if len(sizes) <= len(RAMP) else RAMP, sizes):
        res = rough[("zeros", n, 0)]
        ax.plot(res["r_mid"], res["D"], color=color, lw=1.6, label=f"N = {n:,}")
    ax.set_xscale("log")
    ax.set_xlabel("scale, in units of the finest wavelength in the valley")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.16), ncol=4, title="Zeta zeros, valley size", title_fontsize=9)
    title(ax, "Same curve for every valley size", "Zeta zeros only")
    fig.tight_layout()
    fig.savefig(OUT / "fig1_roughness_by_scale.png", dpi=150)
    plt.close(fig)

    # fig 2: size of the wiggle against N
    fig, ax = plt.subplots(figsize=(10.5, 4.8))
    for kind, seed in (("zeros", 0), ("gue", 1), ("transplant", 0), ("picket", 0)):
        rows = sorted((r for r in table if r["kind"] == kind and r["seed"] == seed), key=lambda r: r["N"])
        if not rows:
            continue
        ax.plot([r["N"] for r in rows], [r["rms_wiggle_mid"] for r in rows], "-o", ms=6, mec=SURFACE, color=COLOR[kind], label=NAME[kind])
        if kind != "picket":  # evenly spaced levels have zero shifts, so the prediction is zero
            ax.plot([r["N"] for r in rows], [r["predicted_rms_wiggle"] for r in rows], ls=(0, (2, 2)), lw=1.3, color=COLOR[kind])
    ax.plot([], [], ls=(0, (2, 2)), lw=1.3, color=TEXT_2, label="Prediction: sqrt(2 x sum of squared level shifts)")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("number of levels N built into the valley")
    ax.set_ylabel("typical size of the wiggle")
    ax.set_ylim(0.1, 400)
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.2), ncol=3)
    title(ax, "The wiggle keeps growing as zeros are added", "Root-mean-square of (valley minus smooth valley) in the middle part of the valley")
    fig.tight_layout()
    fig.savefig(OUT / "fig2_wiggle_size.png", dpi=160)
    plt.close(fig)

    # fig 3: power spectrum in a fixed stretch
    fig, ax = plt.subplots(figsize=(10.5, 4.8))
    for color, n in zip(RAMP[-len(sizes):] if len(sizes) <= len(RAMP) else RAMP, sizes):
        qc, Pc = spectra[n]
        keep = Pc > 1e-6
        ax.plot(qc[keep], Pc[keep], color=color, lw=1.6, label=f"N = {n:,}")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_ylim(1e-4, None)
    ax.set_xlabel("wavenumber of the ripple (larger = finer)")
    ax.set_ylabel("strength of ripples at that wavenumber")
    ax.legend(loc="lower left", ncol=2, title="valley size", title_fontsize=9)
    title(ax, "More zeros add finer ripples and leave the coarse ones as they were", "Power spectrum of the wiggle between x = 2 and x = 10")
    fig.tight_layout()
    fig.savefig(OUT / "fig3_spectrum_fixed_stretch.png", dpi=160)
    plt.close(fig)

    # fig 4: the same stretch at three sizes, raw and blurred
    show = [n for n in (500, 5000, 50000) if n in sizes] or sizes[:3]
    fig, axes = plt.subplots(2, 1, figsize=(11, 6.4), sharex=True)
    sel = (grid >= 5.0) & (grid <= 5.6)
    for color, n in zip(("#84b9f3", "#257de0", "#0e3d7e"), show):
        axes[0].plot(grid[sel], on_grid[n][sel], color=color, lw=1.2, label=f"N = {n:,}")
        axes[1].plot(grid[sel], gaussian_filter1d(on_grid[n], 0.05 / 0.0005)[sel], color=color, lw=1.8, label=f"N = {n:,}")
    axes[0].legend(loc="upper right", ncol=3)
    axes[1].set_xlabel("position x")
    axes[0].set_ylabel("wiggle")
    axes[1].set_ylabel("wiggle, blurred")
    title(axes[0], "A short stretch of the valley at three sizes", "Top: as built. Bottom: the same curves blurred over a width of 0.05")
    fig.tight_layout()
    fig.savefig(OUT / "fig4_same_stretch.png", dpi=160)
    plt.close(fig)

    # ------------------------------------------------------------ print a compact report
    print("valleys")
    for r in table:
        print(
            f"  {r['kind']:10s} N={r['N']:6d} seed={r['seed']} points={r['grid_points']:.2e} max level err={r['max_level_error']:.1e} "
            f"rms wiggle={r['rms_wiggle_mid']:8.3f} predicted={r['predicted_rms_wiggle']:8.3f} rms shift={r['rms_level_shift']:.3f}"
        )
    print("wiggle growth exponent (zeros):", summary.get("wiggle_growth_exponent_zeros"))
    print("dimension by scale range (madogram | oscillation)")
    for r in rough_rows:
        print(
            f"  {r['kind']:10s} N={r['N']:6d} fine {r['dimension_madogram_fine_0.02_to_0.2']:.3f}|{r['dimension_oscillation_fine_0.02_to_0.2']:.3f}"
            f"  crossover {r['dimension_madogram_crossover_0.15_to_1.5']:.3f}|{r['dimension_oscillation_crossover_0.15_to_1.5']:.3f}"
            f"  coarse {r['dimension_madogram_coarse_2_to_100']:.3f}|{r['dimension_oscillation_coarse_2_to_100']:.3f}"
            f"  everything {r['dimension_madogram_everything_0.02_to_100']:.3f}|{r['dimension_oscillation_everything_0.02_to_100']:.3f}"
        )
    for r in test_rows:
        print("  test:", r)
    print("settling")
    for r in settle:
        print(f"  N {r['N_small']} -> {r['N_large']}: " + "  ".join(f"blur {w}: diff {r[f'blur_{w}']['rms_difference']:.3f} of {r[f'blur_{w}']['rms_large']:.3f} (corr {r[f'blur_{w}']['correlation']:.3f})" for w in (0.0, 0.05, 0.2, 0.5)))


if __name__ == "__main__":
    main()
