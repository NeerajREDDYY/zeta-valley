"""Experiment 8: tables and figure from the symbolic regression runs and the Fourier baseline.

    PYTHONPATH=src .venv/bin/python experiments/exp8_analysis.py
"""

from __future__ import annotations

import json

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from zv import RESULTS

OUT = RESULTS / "exp8"
SURFACE, TEXT, TEXT_2, GRID = "#ffffff", "#191919", "#666666", "#e6e6e6"
BLUE, ORANGE = "#257de0", "#f47230"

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
        "legend.frameon": False,
        "legend.fontsize": 9,
        "axes.axisbelow": True,
    }
)


def prime_power(n: int):
    p = next(d for d in range(2, n + 1) if n % d == 0)
    r = n
    while r % p == 0:
        r //= p
    return r == 1


def hits(freqs, resolution):
    """Frequencies that sit on ln(prime power), within a quarter of the frequency resolution."""
    good, other = [], []
    for w in freqs:
        n = int(round(np.exp(w)))
        if n >= 2 and prime_power(n) and abs(np.log(n) - w) <= 0.25 * resolution:
            good.append(n)
        else:
            other.append(w)
    return sorted(set(good)), other


def significant_terms(front, resolution):
    """Walk the list of formulas from simple to complex; keep the frequencies of the last formula
    that improved the fit by at least 2% of the variance over the previous one kept."""
    kept = None
    last = 0.0
    for row in sorted(front, key=lambda r: r["complexity"]):
        if row["share_of_variance_explained"] >= last + 0.02:
            kept = row
            last = row["share_of_variance_explained"]
    return kept


def main():
    runs = json.loads((OUT / "symbolic.json").read_text())
    base = json.loads((OUT / "baseline.json").read_text())
    table = []
    for key, r in runs.items():
        if not key.startswith("A/"):
            continue
        kept = significant_terms(r["front"], r["frequency_resolution"])
        good, other = hits(kept["frequencies"], r["frequency_resolution"]) if kept else ([], [])
        table.append(
            {
                "case": r["case"],
                "seed": r["seed"],
                "points": r["points"],
                "share_of_variance_explained": kept["share_of_variance_explained"] if kept else 0.0,
                "complexity": kept["complexity"] if kept else 0,
                "prime_powers_found": good,
                "other_frequencies": [round(w, 4) for w in other],
                "equation": kept["equation"] if kept else "",
            }
        )
    summary = {"direct_search": table, "two_stage": runs.get("B"), "residual_search": runs.get("C")}
    summary["fourier_baseline"] = {
        k: {kk: v[kk] for kk in ("zeros", "peaks_found", "peaks_at_prime_powers", "peaks_elsewhere", "prime_powers_expected_above_floor", "expected_and_found", "max_frequency_error_at_prime_powers", "median_amplitude_ratio_to_theory")}
        for k, v in base.items()
        if k.startswith(("staircase", "at_zeros"))
    }
    summary["fourier_on_random_matrix_levels"] = {k: v for k, v in base.items() if k.startswith("gue")}
    (OUT / "summary.json").write_text(json.dumps(summary, indent=1))

    print(f"{'case':38s} seed  explained  prime powers found            other frequencies")
    for r in table:
        print(f"{r['case']:38s} {r['seed']}     {r['share_of_variance_explained']:6.3f}    {str(r['prime_powers_found']):28s}  {r['other_frequencies'][:5]}")
    if runs.get("B"):
        for k, v in runs["B"].items():
            print("B", k, "|", v["picked_by_pysr"]["equation"], "| loss", f"{v['picked_by_pysr']['loss']:.3g}", "| true law loss", f"{v['loss_of_true_law_exp(-w/2)/pi']:.3g}")
    if runs.get("C"):
        print("C", json.dumps(runs["C"], indent=1))

    # figure: Fourier baseline spectrum (first 10,000 zeros) with the theory amplitudes
    sp = np.load(OUT / "spectrum_staircase_first_10000.npz")
    fig, ax = plt.subplots(figsize=(12, 4.6))
    ax.plot(sp["w"], sp["amplitude"], color=BLUE, lw=1.2, label="Measured from the first 10,000 zeros")
    ns = [n for n in range(2, 60) if prime_power(n)]

    def theory(n):
        p = next(d for d in range(2, n + 1) if n % d == 0)
        m = round(np.log(n) / np.log(p))
        return 1 / (np.pi * m * np.sqrt(n))

    ax.plot([np.log(n) for n in ns], [theory(n) for n in ns], "o", ms=6, mfc="none", mec=ORANGE, mew=1.6, label="Theory: 1 / (π m p^(m/2)) at ln p^m")
    for n in (2, 3, 4, 5, 7, 8, 9, 11, 13, 16, 17, 19, 23, 25, 27, 29, 31, 32, 37, 41, 43, 47, 49, 53, 59):
        ax.text(np.log(n), theory(n) + 0.008, str(n), ha="center", va="bottom", fontsize=8, color=TEXT_2)
    ax.set_xlim(0.4, 4.15)
    ax.set_ylim(0, 0.26)
    ax.set_xlabel("frequency w")
    ax.set_ylabel("amplitude of the wave sin(w t)")
    ax.legend(loc="upper right")
    ax.set_title("Plain Fourier analysis of the zeros finds every prime power", loc="left", fontsize=13, fontweight="bold", color=TEXT, pad=22)
    ax.text(0, 1.03, "Wave content of the count of zeros minus its smooth part. Labels are the integers p^m.", transform=ax.transAxes, fontsize=10, color=TEXT_2)
    fig.tight_layout()
    fig.savefig(OUT / "fig1_fourier_baseline.png", dpi=160)
    plt.close(fig)


if __name__ == "__main__":
    main()
