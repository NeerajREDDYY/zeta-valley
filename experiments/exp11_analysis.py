"""Experiment 11, part 3: tables and figure from the sensitivity scan and the tipping points.

    PYTHONPATH=src .venv/bin/python experiments/exp11_analysis.py

Reads results/exp11/sensitivity.json and thresholds.json.
Writes results/exp11/summary.json and results/exp11/fig1_sensitivity.png
"""

from __future__ import annotations

import json
import re

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from mpmath import mp, mpf

from zv import RESULTS

OUT = RESULTS / "exp11"
mp.dps = 30


def value(text: str):
    return mpf(re.match(r"\[?([-+0-9.e]+)", text).group(1))


def main():
    scan = json.loads((OUT / "sensitivity.json").read_text())
    thr = json.loads((OUT / "thresholds.json").read_text())
    summary = {"size_check": thr["size_check"], "cases": [], "scan_cutoff_13_N_80": {}}

    # ---- the decade scan at cut-off 13, N = 80: slope of the eigenvalue and error of the first zero
    true = [r for r in scan if r["target"] == "true"][0]
    lam0, zero0 = value(true["lowest_eigenvalue_str"]), value(true["error_of_first_zero_str"])
    summary["scan_cutoff_13_N_80"]["lowest_eigenvalue"] = mp.nstr(lam0, 8)
    summary["scan_cutoff_13_N_80"]["error_of_first_zero"] = mp.nstr(zero0, 6)
    for target in ("p2", "p3", "p5", "p7", "p11", "all"):
        rows = sorted([r for r in scan if r["target"] == target and r["sign"] == 1], key=lambda r: -r["k"])
        slope = zero_slope = None
        for r in rows:  # first point (from small errors up) where the eigenvalue has moved by 2% to 60%
            d = value(r["lowest_eigenvalue_str"]) - lam0
            if 0.02 * lam0 < abs(d) < 0.6 * lam0:
                slope = -d / mpf(10) ** (-r["k"])
                break
        for r in rows:  # first point where the zero error is clearly above the undamaged one, but still tiny
            ez = value(r["error_of_first_zero_str"])
            if 30 * zero0 < ez < mpf("1e-6"):
                zero_slope = ez / mpf(10) ** (-r["k"])
                break
        destroyed = [r["k"] for r in rows if value(r["error_of_first_zero_str"]) > mpf("0.01")]
        summary["scan_cutoff_13_N_80"][target] = {
            "eigenvalue_drop_per_unit_error": float(slope) if slope is not None else None,
            "predicted_tipping_error_(eigenvalue/slope)": float(lam0 / slope) if slope is not None else None,
            "first_zero_error_per_unit_error": float(zero_slope) if zero_slope is not None else None,
            "first_zero_destroyed_from_error": 10.0 ** (-max(destroyed)) if destroyed else None,
        }
        print(target, summary["scan_cutoff_13_N_80"][target], flush=True)

    # ---- tipping points
    cases = sorted({(r["cutoff"], r["N"]) for r in thr["thresholds"]})
    for cutoff, N in cases:
        lam = [s["lowest_eigenvalue"] for s in thr["size_check"] if s["cutoff"] == cutoff and s["N"] == N]
        case = {"cutoff": cutoff, "N": N, "lowest_eigenvalue": lam[0] if lam else None, "primes": {}}
        for r in thr["thresholds"]:
            if (r["cutoff"], r["N"]) != (cutoff, N) or "problem" in r:
                continue
            key = "all" if r["prime"] is None else str(r["prime"])
            side = "weight_too_large" if r["sign"] > 0 else "weight_too_small"
            case["primes"].setdefault(key, {})[side] = {"tipping_error": r["tipping_error"], "digits": r["digits_fixed"], "negative_state": r["parity_of_negative_state"]}
        summary["cases"].append(case)
        print(cutoff, N, case["lowest_eigenvalue"])
        for key, v in case["primes"].items():
            print("   ", key, {s: (f"{x['tipping_error']:.3g}", x["negative_state"]) for s, x in v.items()}, flush=True)
    (OUT / "summary.json").write_text(json.dumps(summary, indent=1))

    # ---- figure
    SURFACE, TEXT, TEXT_2, GRID = "#ffffff", "#191919", "#666666", "#e6e6e6"
    BLUE, ORANGE = "#257de0", "#f47230"
    plt.rcParams.update(
        {
            "figure.facecolor": SURFACE, "axes.facecolor": SURFACE, "savefig.facecolor": SURFACE,
            "font.family": "sans-serif", "font.sans-serif": ["Helvetica Neue", "Helvetica", "Arial", "DejaVu Sans"],
            "font.size": 11, "text.color": TEXT, "axes.labelcolor": TEXT_2, "axes.edgecolor": GRID,
            "xtick.color": TEXT_2, "ytick.color": TEXT_2, "xtick.major.size": 0, "ytick.major.size": 0,
            "axes.grid": True, "grid.color": GRID, "grid.linewidth": 1,
            "axes.spines.top": False, "axes.spines.right": False, "axes.spines.left": False,
            "legend.frameon": False, "legend.fontsize": 10, "axes.axisbelow": True,
        }
    )
    shown = [c for c in summary["cases"] if (c["cutoff"], c["N"]) in ((8, 60), (13, 80), (20, 120))]
    widths = [len([k for k in c["primes"] if k != "all"]) for c in shown]
    fig, axes = plt.subplots(1, len(shown), figsize=(11.5, 5.6), sharey=True, gridspec_kw={"width_ratios": widths})
    for ax, c in zip(axes, shown):
        primes = sorted((k for k in c["primes"] if k != "all"), key=int)
        xs = range(len(primes))
        up = [c["primes"][p]["weight_too_large"]["digits"] for p in primes]
        down = [c["primes"][p]["weight_too_small"]["digits"] for p in primes]
        for x, a, b in zip(xs, up, down):
            ax.plot([x, x], [a, b], color=GRID, lw=3, zorder=1, solid_capstyle="round")
        ax.plot(xs, up, "o", ms=9, color=BLUE, mec=SURFACE, mew=1.5, label="weight too large", zorder=3)
        ax.plot(xs, down, "o", ms=9, color=ORANGE, mec=SURFACE, mew=1.5, label="weight too small", zorder=3)
        ax.set_xticks(list(xs))
        ax.set_xticklabels(primes)
        ax.set_xlim(-0.6, len(primes) - 0.4)
        ax.grid(axis="x", visible=False)
        ax.set_xlabel("prime")
        ax.set_title(f"cut-off {c['cutoff']}", loc="left", fontsize=11, color=TEXT)
        ax.annotate(f"{up[0]:.0f}", (0, up[0]), textcoords="offset points", xytext=(11, 2), fontsize=9.5, color=TEXT)
        ax.annotate(f"{up[-1]:.0f}", (len(primes) - 1, up[-1]), textcoords="offset points", xytext=(-11, 6), ha="right", fontsize=9.5, color=TEXT)
    axes[0].set_ylabel("correct digits of ln p that positivity demands")
    axes[0].set_ylim(0, None)
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", ncol=2, bbox_to_anchor=(0.5, 0.0))
    fig.suptitle("How exactly must the matrix know each prime?", x=0.065, y=0.985, ha="left", fontsize=13, fontweight="bold", color=TEXT)
    fig.text(0.065, 0.925, "The weight ln p of one prime is changed by a relative error; the dots show the smallest error (as a number of digits)\nthat makes the lowest eigenvalue negative. Small primes are pinned almost to the full accuracy of the method.", fontsize=10, color=TEXT_2, va="top")
    fig.tight_layout(rect=(0, 0.06, 1, 0.87))
    fig.savefig(OUT / "fig1_sensitivity.png", dpi=160)
    plt.close(fig)


if __name__ == "__main__":
    main()
