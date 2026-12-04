"""Analysis and figures for experiment 2. Run after exp2_prediction.py:

    PYTHONPATH=src .venv/bin/python experiments/exp2_analysis.py
"""

from __future__ import annotations

import json

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.ndimage import gaussian_filter1d

from zv import RESULTS

OUT = RESULTS / "exp2"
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
    ax.set_title(main, loc="left", fontsize=13, fontweight="bold", color=TEXT, pad=22 if sub else 10)
    if sub:
        ax.text(0, 1.03, sub, transform=ax.transAxes, fontsize=10, color=TEXT_2, va="bottom")


def rms(v):
    return float(np.sqrt(np.mean(np.asarray(v) ** 2)))


def bootstrap_skill(err_fit, err_base, groups, n_boot=4000, seed=0):
    """Skill = 1 - MSE(fit)/MSE(baseline), with a 95% interval from resampling whole valleys."""
    rng = np.random.default_rng(seed)
    ids = np.unique(groups)
    sums = np.array([[np.sum(err_fit[groups == g] ** 2), np.sum(err_base[groups == g] ** 2)] for g in ids])
    point = 1 - sums[:, 0].sum() / sums[:, 1].sum()
    draws = rng.integers(0, len(ids), size=(n_boot, len(ids)))
    boot = 1 - sums[draws, 0].sum(axis=1) / sums[draws, 1].sum(axis=1)
    return float(point), [float(np.quantile(boot, 0.025)), float(np.quantile(boot, 0.975))]


def main():
    d = np.genfromtxt(OUT / "per_level.csv", delimiter=",", names=True)
    info = json.loads((OUT / "per_N.json").read_text())
    N, k = d["N"].astype(int), d["k"].astype(int)
    e_s = d["level_smooth"] - d["zero"]
    e_a = d["level_fit_smallest"] - d["zero"]
    e_b = d["level_fit_smoothest"] - d["zero"]
    n_values = np.unique(N)
    summary = {"valley_sizes": [int(v) for v in n_values], "levels_examined_per_valley": int(info["K"]), "total_predictions": int(len(d))}

    # ---------------------------------------------------------- overall
    summary["rms_error"] = {"smooth_baseline": rms(e_s), "fit_smallest_change": rms(e_a), "fit_smoothest_change": rms(e_b)}
    for name, e in (("fit_smallest_change", e_a), ("fit_smoothest_change", e_b)):
        point, ci = bootstrap_skill(e, e_s, N)
        summary[f"skill_{name}"] = {"skill": point, "ci95": ci}
    # Does the fit move the next levels in the right direction at all?
    needed = d["zero"] - d["level_smooth"]
    for name, col in (("smallest", "level_fit_smallest"), ("smoothest", "level_fit_smoothest")):
        moved = d[col] - d["level_smooth"]
        summary[f"shift_{name}"] = {
            "rms_shift_applied_by_fit": rms(moved),
            "rms_shift_needed": rms(needed),
            "correlation_applied_vs_needed": float(np.corrcoef(moved, needed)[0, 1]),
        }

    # ---------------------------------------------------------- by distance beyond N
    bands = [(1, 1), (2, 2), (3, 5), (6, 10), (11, 25), (26, 50)]
    by_k = []
    for lo, hi in bands:
        sel = (k >= lo) & (k <= hi)
        point, ci = bootstrap_skill(e_a[sel], e_s[sel], N[sel])
        moved = d["level_fit_smallest"][sel] - d["level_smooth"][sel]
        by_k.append(
            {
                "levels_beyond_N": f"{lo}" if lo == hi else f"{lo}-{hi}",
                "rms_smooth": rms(e_s[sel]),
                "rms_fit_smallest": rms(e_a[sel]),
                "rms_fit_smoothest": rms(e_b[sel]),
                "skill_smallest": point,
                "skill_smallest_ci95": ci,
                "correlation_applied_vs_needed_smallest": float(np.corrcoef(moved, needed[sel])[0, 1]),
            }
        )
    summary["by_distance_beyond_N"] = by_k

    # ---------------------------------------------------------- per valley size
    per_N = []
    for n in n_values:
        sel = N == n
        per_N.append({"N": int(n), "rms_smooth": rms(e_s[sel]), "rms_fit_smallest": rms(e_a[sel]), "rms_fit_smoothest": rms(e_b[sel])})
    summary["per_valley_size"] = per_N

    # ---------------------------------------------------------- does the valley settle as N grows?
    def load(n):
        p = np.load(OUT / "parts" / f"N{n}.npz")
        return p["x"], p["smallest"] - p["smooth"]

    common = np.arange(2.0, 10.0, 0.002)
    settle = []
    pairs = [(a, b) for a, b in ((250, 500), (500, 1000), (1000, 2000), (500, 550), (1000, 1250)) if a in n_values and b in n_values]
    for a, b in pairs:
        xa, fa = load(a)
        xb, fb = load(b)
        ya, yb = CubicSpline(xa, fa)(common), CubicSpline(xb, fb)(common)
        row = {"N_small": a, "N_large": b, "rms_wiggle_small": rms(ya), "rms_wiggle_large": rms(yb)}
        for width in (0.0, 0.1, 0.3, 1.0):
            sa = ya if width == 0 else gaussian_filter1d(ya, width / 0.002)
            sb = yb if width == 0 else gaussian_filter1d(yb, width / 0.002)
            row[f"blur_{width}"] = {"rms_change": rms(sb - sa), "rms_small": rms(sa), "rms_large": rms(sb), "correlation": float(np.corrcoef(sa, sb)[0, 1])}
        settle.append(row)
    summary["valley_between_x_2_and_10"] = settle
    (OUT / "summary.json").write_text(json.dumps(summary, indent=2))

    # ---------------------------------------------------------- figure 1: error against valley size
    fig, ax = plt.subplots(figsize=(11, 4.6))
    xs = [r["N"] for r in per_N]
    ax.plot(xs, [r["rms_smooth"] for r in per_N], "-o", color=ORANGE, ms=6, mec=SURFACE, label="Smooth valley (baseline, no fitting)")
    ax.plot(xs, [r["rms_fit_smallest"] for r in per_N], "-o", color=BLUE, ms=6, mec=SURFACE, label="Fitted valley, smallest change")
    ax.set_ylim(0, 0.6)
    ax.set_xlabel("number of zeros N used to build the valley")
    ax.set_ylabel("typical error on the next 50 zeros")
    ax.legend(loc="lower left")
    title(ax, "Fitting a valley to N zeros does not help predict the next ones", "Root-mean-square error of levels N+1 to N+50, in the same units as the zeros")
    fig.tight_layout()
    fig.savefig(OUT / "fig1_prediction_error.png", dpi=160)
    plt.close(fig)

    # ---------------------------------------------------------- figure 2: error against distance beyond N
    fig, ax = plt.subplots(figsize=(11, 4.6))
    labels = [r["levels_beyond_N"] for r in by_k]
    pos = np.arange(len(labels))
    w = 0.24
    for off, key, color, lab in ((-w, "rms_smooth", ORANGE, "Smooth valley (baseline)"), (0, "rms_fit_smallest", BLUE, "Fitted, smallest change"), (w, "rms_fit_smoothest", AQUA, "Fitted, smoothest change")):
        ax.bar(pos + off, [r[key] for r in by_k], width=w - 0.02, color=color, label=lab)
    ax.set_xticks(pos, labels)
    ax.set_xlabel("how many levels beyond the last fitted one")
    ax.set_ylabel("typical error")
    ax.grid(axis="x", visible=False)
    ax.legend(loc="upper right", ncol=3)
    ax.set_ylim(0, max(r["rms_fit_smoothest"] for r in by_k) * 1.25)
    title(ax, "Error by distance beyond the fitted levels", "Pooled over all valley sizes")
    fig.tight_layout()
    fig.savefig(OUT / "fig2_error_by_distance.png", dpi=160)
    plt.close(fig)

    # ---------------------------------------------------------- figure 3: the valley keeps changing
    show = [n for n in (250, 500, 1000, 2000) if n in n_values]
    fig, axes = plt.subplots(len(show), 1, figsize=(11, 1.9 * len(show) + 0.8), sharex=True, sharey=True)
    for ax, n in zip(np.atleast_1d(axes), show):
        x, f = load(n)
        sel = (x >= 4) & (x <= 6)
        ax.plot(x[sel], f[sel], color=BLUE, lw=1.3)
        ax.text(0.995, 0.88, f"N = {n}", transform=ax.transAxes, ha="right", va="top", fontsize=11, color=TEXT)
    np.atleast_1d(axes)[-1].set_xlabel("position x")
    np.atleast_1d(axes)[len(show) // 2].set_ylabel("wiggle (fitted minus smooth)")
    title(np.atleast_1d(axes)[0], "The same stretch of valley, built from more and more zeros", "The wiggle does not settle: it gets finer and larger as N grows")
    fig.tight_layout()
    fig.savefig(OUT / "fig3_valley_vs_N.png", dpi=160)
    plt.close(fig)
    print(json.dumps(summary, indent=1)[:6000])


if __name__ == "__main__":
    main()
