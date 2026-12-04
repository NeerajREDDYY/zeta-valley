"""Experiment 16: figures for the prime-sum paper (print size, error bars, no titles).

    PYTHONPATH=src:experiments .venv/bin/python experiments/exp16_figures.py

Reads the json files of experiment 16 and writes results/exp16/fig_*.png:
    fig_collapse      error against u for the windows from zero 10^4 upward, with the random-matrix curve
    fig_limit         large u: random matrices, the limit 1/(4 sqrt(3) pi u^2), and the true zeros 1-2000
    fig_pole          low zeros: prime sum with and without the pole term; ratio against X / X_b
    fig_shapes        the shape test
    fig_lfunctions    Dirichlet L-functions (data of experiment 6e with error bars)
"""

from __future__ import annotations

import json

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import exp16_common as c

BLUE, ORANGE, GREEN, PURPLE = "#257de0", "#f47230", "#00b894", "#8a63d2"
INK, GRAY, LIGHT = "#191919", "#7a7a7a", "#d9d9d9"
LIMIT = 1 / (4 * np.sqrt(3) * np.pi)

plt.rcParams.update({
    "figure.facecolor": "white", "axes.facecolor": "white", "savefig.facecolor": "white",
    "font.size": 9, "axes.labelsize": 9, "xtick.labelsize": 8, "ytick.labelsize": 8, "legend.fontsize": 8,
    "axes.edgecolor": INK, "axes.labelcolor": INK, "xtick.color": INK, "ytick.color": INK, "text.color": INK,
    "axes.linewidth": 0.7, "lines.linewidth": 1.1, "lines.markersize": 3.5, "errorbar.capsize": 1.5,
    "axes.spines.top": False, "axes.spines.right": False, "font.family": "DejaVu Sans", "savefig.dpi": 300,
})

COLL = json.loads((c.OUT / "collapse.json").read_text())
RMT = json.loads((c.OUT / "rmt.json").read_text())


def legend_below(fig, ax, ncol, y=-0.02, **kw):
    h, l = ax.get_legend_handles_labels()
    fig.legend(h, l, loc="upper center", bbox_to_anchor=(0.5, y), ncol=ncol, frameon=False, handlelength=1.8, columnspacing=1.4, **kw)


def fine_curve():
    pts = sorted((v["u"], v["rms"]) for v in RMT["cuts"].values() if v["a"] == 1 and abs(v["u"] * 20 - round(v["u"] * 20)) < 1e-9)
    return np.array([p[0] for p in pts]), np.array([p[1] for p in pts])


def fig_collapse():
    series = [("1e4", "exp6", "zero $10^4$ (1000 zeros)", BLUE, "o"), ("1e5", "exp6", "zero $10^5$ (1000)", ORANGE, "s"),
              ("1e6", "exp16", "zero $10^6$ (10000)", GREEN, "^"), ("1e8", "exp6", "zero $10^8$ (1000)", PURPLE, "D"),
              ("1e10", "exp16", "zero $10^{10}$ (2000)", INK, "v")]
    gu, ge = fine_curve()
    fig, (a1, a2) = plt.subplots(2, 1, figsize=(6.2, 5.6), sharex=True, gridspec_kw={"height_ratios": [1.5, 1], "hspace": 0.08})
    sel = gu <= 2.4
    a1.plot(gu[sel], ge[sel], color=GRAY, lw=1.6, label="random matrices (no primes)", zorder=1)
    for w, src, lab, col, mk in series:
        rows = sorted((r for r in COLL["high"] if r["window"] == w and r["source"] == src and r["a"] == 1), key=lambda r: r["u"])
        u = np.array([r["u"] for r in rows])
        a1.errorbar(u, [r["rms"] for r in rows], yerr=[r["rms_se"] for r in rows], fmt=mk, color=col, mfc="white" if w in ("1e4", "1e5", "1e8") else col,
                    mew=0.9, lw=0.7, label=lab, zorder=3)
        a2.errorbar(u, [r["ratio_rmt"] for r in rows], yerr=[r["ratio_rmt_se"] for r in rows], fmt=mk, color=col,
                    mfc="white" if w in ("1e4", "1e5", "1e8") else col, mew=0.9, lw=0.7, zorder=3)
    a1.set_yscale("log")
    a1.set_ylabel("rms error of a zero (mean gaps)")
    a1.set_ylim(0.007, 0.4)
    a2.axhline(1, color=GRAY, lw=1.6, zorder=1)
    a2.axhline(1.05, color=LIGHT, lw=0.8, zorder=0)
    a2.axhline(0.95, color=LIGHT, lw=0.8, zorder=0)
    a2.set_ylim(0.84, 1.12)
    a2.set_ylabel("measured / random matrices")
    a2.set_xlabel(r"$u=\ln X^{*}/\ln(t/2\pi)$")
    a2.set_xlim(0.03, 2.3)
    legend_below(fig, a1, 3, y=0.03)
    fig.savefig(c.OUT / "fig_collapse.png", bbox_inches="tight")
    plt.close(fig)


def fig_limit():
    gu = np.array(sorted(v["u"] for v in RMT["cuts"].values() if v["a"] == 1 and abs(v["u"] * 20 - round(v["u"] * 20)) < 1e-9))
    cut = [RMT["cuts"][f"1|{c.ukey(u)}"] for u in gu]
    fig, ax = plt.subplots(figsize=(6.2, 3.3))
    ax.axhline(LIMIT, color=GRAY, lw=1.0, ls="--", label=r"limit $1/(4\sqrt{3}\,\pi)$")
    ax.plot(gu, [r["rms"] * u * u for r, u in zip(cut, gu)], color=GRAY, lw=1.6, label="random matrices")
    big = gu >= 3.4
    ax.errorbar(gu[big], [r["rms"] * u * u for r, u in zip(cut, gu) if u >= 3.4], yerr=[r["rms_se"] * u * u for r, u in zip(cut, gu) if u >= 3.4],
                fmt="o", color=GRAY, ms=3)
    for w, lab, col, mk in (("1-100", "zeros 1-100", BLUE, "o"), ("101-1000", "zeros 101-1000", ORANGE, "s"), ("1001-2000", "zeros 1001-2000", GREEN, "^")):
        rows = [r for r in COLL["low"] if r["window"] == w and r["u_lo"] >= 0.5 and r["zeros_involved"] >= 50]
        u = np.array([r["u_mean"] for r in rows])
        # the rms over a bin of u^2 e is approximated by <u>^2 times the rms; the prediction is treated the same way
        y = np.array([r["ratio_zeros_only_rmt"] for r in rows]) * np.array([r["rmt"] for r in rows]) * u**2
        ax.errorbar(u, y, yerr=np.array([r["ratio_zeros_only_rmt_se"] for r in rows]) * np.array([r["rmt"] for r in rows]) * u**2,
                    fmt=mk, color=col, mew=0.9, lw=0.7, label=lab)
    ax.set_xscale("log")
    ax.set_xlim(0.45, 22)
    ax.set_ylim(0.015, 0.06)
    ax.set_xlabel(r"$u$")
    ax.set_ylabel(r"rms error $\times\,u^{2}$")
    ax.set_xticks([0.5, 1, 2, 4, 8, 16])
    ax.set_xticklabels(["0.5", "1", "2", "4", "8", "16"])
    legend_below(fig, ax, 3, y=0.0)
    fig.savefig(c.OUT / "fig_limit.png", bbox_inches="tight")
    plt.close(fig)


def fig_pole():
    pole = json.loads((c.OUT / "pole.json").read_text())
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(6.2, 2.9), gridspec_kw={"wspace": 0.32})
    for w, lab, col, mk in (("1-100", "zeros 1-100", BLUE, "o"), ("101-1000", "zeros 101-1000", ORANGE, "s"), ("1001-2000", "zeros 1001-2000", GREEN, "^")):
        s = c.stored(w)
        ex = np.load(c.OUT / f"explicit_{w}.npz")
        a1.plot(c.CUTS, [c.rms(s[f"sharp_{X}"]) for X in c.CUTS], marker=mk, color=col, label=lab + ", prime sum")
        a1.plot(c.CUTS, [c.rms(ex[f"recipe_{X}"]) for X in c.CUTS], marker=mk, color=col, mfc="white", ls="--", label=lab + ", pole term removed")
        b = next(r for r in pole["window_minimum"] if r["window"] == w)
        a1.plot([b["X_break_at_geometric_mean_height"]], [0.0011], marker="|", ms=9, mew=1.6, color=col)
    a1.set_xscale("log")
    a1.set_yscale("log")
    a1.set_ylim(0.001, 0.4)
    a1.set_xlabel(r"cut-off $X$")
    a1.set_ylabel("rms error (mean gaps)")
    bins = pole["breakdown_bins"]
    x = [10 ** (0.5 * (b["lo"] + b["hi"])) for b in bins]
    xx = np.logspace(-5, 2, 200)
    a2.plot(xx, np.sqrt(1 + xx), color=GRAY, lw=1.6, label=r"$\sqrt{1+X/X_b}$")
    a2.plot(x, [b["ratio"] for b in bins], "o", color=PURPLE, label="rms ratio")
    a2.plot(x, [b["median_ratio"] for b in bins], "s", color=PURPLE, mfc="white", label="ratio of medians")
    a2.set_xscale("log")
    a2.set_yscale("log")
    a2.set_ylim(0.8, 60)
    a2.set_xlabel(r"$X/X_b(t)$")
    a2.set_ylabel("prime sum / pole term removed")
    h1, l1 = a1.get_legend_handles_labels()
    h2, l2 = a2.get_legend_handles_labels()
    fig.legend(h1 + h2, l1 + l2, loc="upper center", bbox_to_anchor=(0.5, -0.03), ncol=3, frameon=False, handlelength=2.2, columnspacing=1.2)
    fig.savefig(c.OUT / "fig_pole.png", bbox_inches="tight")
    plt.close(fig)


def fig_shapes():
    sh = json.loads((c.OUT / "shapes.json").read_text())
    want = [("1e6", 1e4), ("1e6", 1e6), ("1e6", 1e8), ("1e10", 1e6), ("1e10", 1e7), ("1e10", 1e8)]
    fig, axes = plt.subplots(2, 3, figsize=(6.2, 4.3), sharex=True, gridspec_kw={"wspace": 0.38, "hspace": 0.28})
    for ax, (w, X) in zip(axes.ravel(), want):
        case = next(q for q in sh["cases"] if q["window"] == w and q["X"] == X)
        a = np.array([r["a"] for r in case["rows"]])
        pr = np.array([r["rmt_rms"] for r in case["rows"]])
        ps_ = np.array([r["rmt_rms_se"] for r in case["rows"]])
        ax.fill_between(a, pr - 2 * ps_, pr + 2 * ps_, color=LIGHT, lw=0)
        ax.plot(a, pr, color=GRAY, lw=1.6, label="random matrices, rms")
        ax.plot(a, [r["rmt_median"] for r in case["rows"]], color=GRAY, lw=1.2, ls="--", label="random matrices, median")
        ax.errorbar(a, [r["rms"] for r in case["rows"]], yerr=[r["rms_se"] for r in case["rows"]], fmt="o", color=BLUE, lw=0.7, label="prime sum, rms")
        ax.errorbar(a, [r["median"] for r in case["rows"]], yerr=[r["median_se"] for r in case["rows"]], fmt="s", color=ORANGE, mfc="white", mew=0.9, lw=0.7,
                    label="prime sum, median of |error|")
        zero = r"10^{6}" if w == "1e6" else r"10^{10}"
        ax.text(0.5, 0.96, rf"zero ${zero}$, $X=10^{{{int(round(np.log10(X)))}}}$" + "\n" + rf"$u_{{\max}}={case['u_max']:.2f}$",
                transform=ax.transAxes, ha="center", va="top", fontsize=8)
        lo = min(r["median"] for r in case["rows"])
        hi = max(r["rms"] for r in case["rows"])
        ax.set_ylim(lo * 0.8, hi * 1.25)
        ax.set_xticks([0, 0.25, 0.5, 0.75, 1])
        ax.set_xticklabels(["0", ".25", ".5", ".75", "1"])
    fig.supxlabel(r"shape parameter $a$  (0: triangle, 1: sharp cut)", fontsize=9, y=0.03)
    for ax in axes[:, 0]:
        ax.set_ylabel("error (mean gaps)")
    legend_below(fig, axes[0, 0], 2, y=0.0)
    fig.savefig(c.OUT / "fig_shapes.png", bbox_inches="tight")
    plt.close(fig)


def fig_lfunctions():
    lf = json.loads((c.OUT / "lfunctions.json").read_text())
    fig, ax = plt.subplots(figsize=(6.2, 3.0))
    ax.axhline(1, color=GRAY, lw=1.6, label="random matrices")
    ax.axhline(1.05, color=LIGHT, lw=0.8, zorder=0)
    ax.axhline(0.95, color=LIGHT, lw=0.8, zorder=0)
    style = {"zeta": ("zeta", BLUE, "o", -0.012), "chi3": ("character mod 3", ORANGE, "s", -0.004), "chi4": ("character mod 4", GREEN, "^", 0.004),
             "chi5": ("character mod 5", PURPLE, "D", 0.012)}
    for name, (lab, col, mk, dx) in style.items():
        b = lf["families"][name]["bins"]
        ax.errorbar([r["u"] + dx for r in b], [r["ratio"] for r in b], yerr=[r["ratio_se"] for r in b], fmt=mk, color=col, lw=0.7, label=lab)
    ax.set_xlabel(r"$u=\ln X^{*}/\ln(qt/2\pi)$")
    ax.set_ylabel("measured / random matrices")
    ax.set_ylim(0.7, 1.3)
    legend_below(fig, ax, 5, y=-0.03)
    fig.savefig(c.OUT / "fig_lfunctions.png", bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    fig_collapse()
    fig_limit()
    fig_pole()
    fig_shapes()
    fig_lfunctions()
    print("figures written")
