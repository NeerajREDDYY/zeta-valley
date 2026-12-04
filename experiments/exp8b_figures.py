"""Experiment 8b: figures (from results/exp8b/summary.json, greedy.json, fourier.json and the stored spectra).

    PYTHONPATH=src .venv/bin/python experiments/exp8b_figures.py

  fig1_spectrum.png    Fourier spectrum of the first 10,000 zeros (log scale, up to w = 5), theory, a random-matrix
                       sample, and which prime powers each method finds from the first 1000 zeros.
  fig2_size_time.png   Prime powers found by symbolic regression against the size limit and the time.
  fig3_residual.png    Residual search: held-out share explained, real residual against shuffles and planted waves.
"""

from __future__ import annotations

import json

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import exp8b_common as c

OUT = c.OUT
BLUE, ORANGE, GREEN, GRAY, DARK, GRID = "#257de0", "#f47230", "#00b894", "#9a9a9a", "#191919", "#e6e6e6"

plt.rcParams.update(
    {
        "figure.facecolor": "white",
        "axes.facecolor": "white",
        "savefig.facecolor": "white",
        "font.family": "sans-serif",
        "font.sans-serif": ["Helvetica Neue", "Helvetica", "Arial", "DejaVu Sans"],
        "font.size": 9,
        "axes.labelsize": 9,
        "xtick.labelsize": 8.5,
        "ytick.labelsize": 8.5,
        "legend.fontsize": 8.5,
        "text.color": DARK,
        "axes.labelcolor": DARK,
        "axes.edgecolor": "#888888",
        "xtick.color": "#444444",
        "ytick.color": "#444444",
        "axes.grid": True,
        "grid.color": GRID,
        "grid.linewidth": 0.6,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "legend.frameon": False,
        "axes.axisbelow": True,
    }
)


def envelope(w, a, bins=2600):
    """Largest value in each of `bins` stretches of the frequency axis (keeps every peak, makes the picture light)."""
    edges = np.linspace(w[0], w[-1], bins + 1)
    idx = np.clip(np.searchsorted(edges, w, side="right") - 1, 0, bins - 1)
    out = np.zeros(bins)
    np.maximum.at(out, idx, a)
    return 0.5 * (edges[:-1] + edges[1:]), out


def fig_spectrum(summary, greedy):
    sp = np.load(OUT / "spectrum_staircase_first_10000.npz")
    gue = np.load(OUT / "spectrum_staircase_gue_10000_seed1.npz")
    fig, (top, ax) = plt.subplots(2, 1, figsize=(7.4, 4.6), sharex=True, gridspec_kw={"height_ratios": [1, 3.4], "hspace": 0.06})
    gw, ga = envelope(gue["w"], gue["amplitude"])
    ax.plot(gw, ga, color=GRAY, lw=0.6, label="random-matrix levels (no primes), 10,000 levels")
    zw, za = envelope(sp["w"], sp["amplitude"])
    ax.plot(zw, np.maximum(za, 1e-5), color=BLUE, lw=0.9, label="zeta zeros, first 10,000")
    ns = c.PRIME_POWERS
    ax.plot([np.log(n) for n in ns], [c.theory_amplitude(n) for n in ns], "o", ms=4.2, mfc="none", mec=ORANGE, mew=1.1, label=r"theory: $1/(\pi\,m\,p^{m/2})$ at $w=\ln p^m$")
    ax.axhline(c.FLOOR, color=DARK, lw=0.7, ls=(0, (4, 3)))
    ax.text(0.08, c.FLOOR * 1.12, "floor 0.003", fontsize=7.5, color=DARK, va="bottom")
    for n in (2, 3, 4, 5, 7, 8, 9, 11, 13, 16, 32):
        ax.text(np.log(n), c.theory_amplitude(n) * 1.25, str(n), ha="center", va="bottom", fontsize=7, color="#444444")
    ax.set_yscale("log")
    ax.set_ylim(3e-4, 0.6)
    ax.set_xlim(0, 5.05)
    ax.set_xlabel(r"frequency $w$")
    ax.set_ylabel("amplitude (gaps)")
    fig.legend(*ax.get_legend_handles_labels(), loc="lower center", bbox_to_anchor=(0.5, 0.0), ncol=2, columnspacing=1.6, handlelength=1.6)

    rows = []
    grid = summary.get("zeta_1000_grid", {})
    base = grid.get("sin_size30_180s")
    if base:
        rows.append((f"formula search, {base['runs']} short runs together", base["union"], GREEN))
    singles = [(len(a["prime_powers"]), key, a) for key, rr in summary["direct"].items() if key.startswith("zeta_N1000__sin_size") for a in rr]
    if singles:
        _, key, a = max(singles, key=lambda q: q[0])
        size, secs = key.split("__")[1].split("_")[1][4:], key.split("__")[1].split("_")[2]
        rows.append(("formula search, best single run", a["prime_powers"], GREEN))
    if summary.get("iterated"):
        best = max(summary["iterated"], key=lambda r: r["count"])
        rows.append(("formula search, 10 rounds", best["prime_powers_union"], GREEN))
    if "zeta_N1000" in greedy:
        rows.append(("classical greedy fit", greedy["zeta_N1000"]["prime_powers"], DARK))
    for i, (label, found, color) in enumerate(rows):
        yy = len(rows) - 1 - i
        top.plot([np.log(n) for n in found], [yy] * len(found), "|", ms=7, mew=1.3, color=color)
        top.text(-0.02, yy, f"{label} ({len(found)})", transform=top.get_yaxis_transform(), ha="right", va="center", fontsize=8.5, color=DARK)
    top.set_ylim(-0.6, len(rows) - 0.4)
    top.set_yticks([])
    top.grid(False)
    top.spines["left"].set_visible(False)
    top.spines["bottom"].set_visible(False)
    top.tick_params(axis="x", length=0)
    top.set_title("Prime powers found from the first 1000 zeros (one mark each)", fontsize=8.5, loc="left", pad=3)
    fig.subplots_adjust(left=0.33, right=0.985, top=0.94, bottom=0.215)
    fig.savefig(OUT / "fig1_spectrum.png", dpi=220)
    plt.close(fig)


def fig_size_time(summary, greedy, fourier):
    """Prime powers found by each run against the processor time it used, by size limit of the formula."""
    fig, ax = plt.subplots(figsize=(5.6, 3.9))
    style = {30: (BLUE, "o"), 60: (ORANGE, "s"), 100: (GREEN, "^")}
    rng = np.random.default_rng(0)
    for size, (color, marker) in style.items():
        xs, ys = [], []
        for key, rows in summary["direct"].items():
            if not key.startswith(f"zeta_N1000__sin_size{size}_"):
                continue
            for a in rows:
                cpu = a.get("cpu_seconds_used") or 250.0  # three early runs have no record; 250 s is the estimate from the process table
                xs.append(cpu * rng.uniform(0.97, 1.03))
                ys.append(len(a["prime_powers"]) + rng.uniform(-0.25, 0.25))
        if xs:
            ax.plot(xs, ys, marker, ms=5, mfc="none", mec=color, mew=1.2, ls="none", label=f"symbolic regression, size limit {size}")
    if summary.get("iterated"):
        xs = [sum_cpu for sum_cpu in (r.get("cpu_seconds_used") for r in summary["iterated"]) if sum_cpu]
        ys = [r["count"] for r in summary["iterated"] if r.get("cpu_seconds_used")]
        if xs:
            ax.plot(xs, ys, "D", ms=5.5, mfc=DARK, mec=DARK, ls="none", label="symbolic regression, size limit 30, 10 rounds\n(fit, subtract, fit again; 2 runs, both 22)")
    ref = len(greedy["zeta_N1000"]["prime_powers"]) if "zeta_N1000" in greedy else None
    if ref:
        ax.axhline(ref, color=DARK, lw=1.0, ls=(0, (5, 3)), label=f"classical greedy fit, same points and rules: {ref} (50 s on one core)")
    for size, (color, _) in style.items():
        k = (size - 1) // 5  # k waves with one common factor need 5k + 1 symbols
        ax.axhline(k, color=color, lw=0.8, ls=(0, (1, 2)))
        ax.text(1.005, k, f"limit {size}", transform=ax.get_yaxis_transform(), fontsize=7.5, color=color, va="center")
    ax.plot([], [], color=GRAY, lw=0.8, ls=(0, (1, 2)), label="most waves that fit in the size limit")
    ax.set_xscale("log")
    ax.set_xticks([200, 500, 1000, 2000, 4000])
    ax.set_xticklabels(["200", "500", "1000", "2000", "4000"])
    ax.minorticks_off()
    ax.set_ylim(0, 47)
    ax.set_yticks([0, 5, 10, 20, 30, 40, 47])
    ax.set_xlabel("processor time of the run (seconds, all threads)")
    ax.set_ylabel("prime powers found (of 47 below $e^5$)")
    ax.legend(loc="upper center", bbox_to_anchor=(0.46, -0.17), ncol=1, handlelength=2.2)
    fig.subplots_adjust(left=0.11, right=0.9, top=0.97, bottom=0.45)
    fig.savefig(OUT / "fig2_size_time.png", dpi=220)
    plt.close(fig)


def fig_residual(summary):
    resid = summary.get("residual", {})
    if not resid:
        return
    fig, ax = plt.subplots(figsize=(5.6, 2.9))
    groups = [("real residual (3 runs)", ["resid_real"], BLUE), ("shuffled (10 runs)", [f"resid_shuf{k}" for k in range(1, 11)], GRAY), ("shuffled + wave 0.0013", ["resid_plantA"], ORANGE), ("shuffled + wave 0.0026", ["resid_plantB"], ORANGE), ("shuffled + wave 0.0052", ["resid_plantC"], ORANGE)]
    labels = []
    for i, (label, names, color) in enumerate(groups):
        vals = [a["held_out_share_selected"] for n in names for a in resid.get(n, [])]
        if not vals:
            continue
        ax.plot(100 * np.array(vals), [len(labels)] * len(vals), "o", ms=5, mfc="none", mec=color, mew=1.2)
        labels.append(label)
    ax.set_yticks(range(len(labels)))
    ax.set_yticklabels(labels)
    ax.invert_yaxis()
    ax.axvline(0, color=DARK, lw=0.7)
    ax.set_xlabel("held-out variance explained by the chosen formula (%)")
    fig.subplots_adjust(left=0.34, right=0.97, top=0.97, bottom=0.18)
    fig.savefig(OUT / "fig3_residual.png", dpi=220)
    plt.close(fig)


def main():
    summary = json.loads((OUT / "summary.json").read_text())
    greedy = json.loads((OUT / "greedy.json").read_text()) if (OUT / "greedy.json").exists() else {}
    fourier = json.loads((OUT / "fourier.json").read_text()) if (OUT / "fourier.json").exists() else {}
    fig_spectrum(summary, greedy)
    fig_size_time(summary, greedy, fourier)
    fig_residual(summary)


if __name__ == "__main__":
    main()
