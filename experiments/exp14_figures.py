"""Experiment 14: the two figures.

    results/exp14/fig1_law.png          (a) c*/q against the height of the first off-line zero
                                        (b) gamma/(c*/q) against the distance from the line
    results/exp14/fig2_eigenvalue.png   |lowest eigenvalue| against the cut-off for several theta

Reads results/exp14/summary.json (written by exp14_analysis.py) and results/exp14/runs/.

    PYTHONPATH=src ./.venv/bin/python experiments/exp14_figures.py
"""
from __future__ import annotations

import json
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "exp14"
BLUE, ORANGE, GREEN, GRAY = "#257de0", "#f47230", "#00b894", "#8a8a8a"


def fig_law(S):
    fam = []
    for r in S["family_q7"]:
        if not r["c_star"]:
            continue
        if r.get("carrier"):
            g, d = r["carrier"][1], r["carrier"][0] - 0.5
        else:
            g, d = r["gamma1"], r["delta1"]
        fam.append({"g": g, "d": d, "cq": r["c_star"] / 7, "ratio": g / (r["c_star"] / 7)})
    syn = [r for r in S["designed_fakes"] if r["base"] == "q7"]
    best = {}
    for r in syn:
        key = (r["j"], r["delta"])
        if key not in best or r["N"] > best[key]["N"]:
            best[key] = r
    syn = [r for r in best.values()
           if 2 * math.pi * r["N"] / math.log(r["c_star"]) > 1.2 * r["gamma"]]
    hole = [r for r in syn if 62 <= r["j"] <= 75 and r["j"] != 68]
    main = [r for r in syn if not (62 <= r["j"] <= 75 and r["j"] != 68)]
    others = []
    for r in S.get("other_functions", []):
        g = r["gamma_carrier"] or r["gamma1"]
        d = r["delta_carrier"] if r["gamma_carrier"] else r["delta1"]
        others.append({"g": g, "d": d, "cq": r["c_star"] / r["q"], "ratio": g / (r["c_star"] / r["q"])})
    fig, (a, b) = plt.subplots(1, 2, figsize=(13, 6.4), facecolor="white")

    # (a) c*/q against gamma, log-log
    xs = [4, 800]
    a.plot(xs, [x / 13.5 for x in xs], color=GRAY, lw=1.2, ls="--",
           label="gamma/13.5 (read off Davenport-Heilbronn, Exp. 4)")
    a.plot(xs, [x / 10.5 for x in xs], color=GRAY, lw=1.2, ls=":",
           label="gamma/10.5 (height resolved to 1e-3, Exp. 4)")
    for d, ls, mk, lab in ((0.1, "-", "s", "designed fake, delta = 0.1"),
                           (1e-6, ":", "^", "designed fake, delta = 1e-6")):
        sel = sorted([r for r in main if abs(r["delta"] - d) < 1e-12], key=lambda r: r["gamma"])
        a.plot([r["gamma"] for r in sel], [r["c_over_q"] for r in sel], color=ORANGE, ls=ls,
               marker=mk, ms=4.5, lw=1.3, label=lab)
    small = [r for r in fam if r["d"] <= 0.2]
    large = [r for r in fam if r["d"] > 0.2]
    a.plot([r["g"] for r in small], [r["cq"] for r in small], "o", color=BLUE, ms=6,
           label="family mod 7, responsible zero with delta <= 0.2")
    a.plot([r["g"] for r in large], [r["cq"] for r in large], "o", mfc="white",
           mec=BLUE, ms=6, mew=1.4, label="family mod 7, delta > 0.2")
    if others:
        a.plot([r["g"] for r in others], [r["cq"] for r in others], "D",
               color=GREEN, ms=6.5, label="other fakes (Davenport-Heilbronn mod 5, mod 11, mod 13)")
    a.set_xscale("log")
    a.set_yscale("log")
    a.set_xlim(4, 800)
    a.set_ylim(0.3, 70)
    a.set_xlabel("height gamma of the off-line zero that carries the negative eigenvalue")
    a.set_ylabel("critical cut-off / conductor,  c*/q")
    a.set_title("(a) where positivity fails")
    a.grid(alpha=0.25, which="both")
    a.legend(loc="upper center", bbox_to_anchor=(0.5, -0.14), ncol=1, frameon=False, fontsize=8.5)

    # (b) ratio against delta
    b.axhline(13.5, color=GRAY, lw=1.2, ls="--", label="13.5 (Exp. 4)")
    b.axhline(10.5, color=GRAY, lw=1.2, ls=":", label="10.5 (resolution rule)")
    first = True
    for j in sorted({r["j"] for r in main}):
        sel = sorted([r for r in main if r["j"] == j and r["delta"] <= 0.31],
                     key=lambda r: r["delta"])
        if len(sel) < 3:
            continue
        b.plot([r["delta"] for r in sel], [r["ratio"] for r in sel], color=ORANGE, marker="s",
               ms=3.5, lw=1.2,
               label="designed fakes, one line per height (number at the left end)" if first else None)
        dy = {150: 6, 113: 1, 86: -5}.get(round(sel[0]["gamma"]), 0)
        b.annotate("%.0f" % sel[0]["gamma"], (sel[0]["delta"], sel[0]["ratio"]),
                   textcoords="offset points", xytext=(-6, dy), ha="right", va="center",
                   fontsize=8, color=ORANGE)
        first = False
    b.plot([r["delta"] for r in hole], [r["ratio"] for r in hole], "s", mfc="white", mec=ORANGE,
           ms=5, mew=1.2, label="designed fakes, seven other pairs of zeros near height 113")
    b.plot([r["d"] for r in fam], [r["ratio"] for r in fam], "o", color=BLUE, ms=6,
           label="family mod 7 (responsible zero)")
    if others:
        b.plot([r["d"] for r in others], [r["ratio"] for r in others], "D", color=GREEN, ms=6.5,
               label="other fakes (mod 5, 11, 13)")
    b.set_xscale("log")
    b.set_xlim(1e-7, 2)
    b.set_ylim(3, 26)
    b.set_xlabel("distance delta = beta - 1/2 of that zero from the line")
    b.set_ylabel("gamma / (c*/q)")
    b.set_title("(b) the 'constant' depends on the distance from the line")
    b.grid(alpha=0.25)
    b.legend(loc="upper center", bbox_to_anchor=(0.5, -0.14), ncol=1, frameon=False, fontsize=8.5)
    fig.tight_layout()
    fig.savefig(OUT / "fig1_law.png", dpi=150, facecolor="white", bbox_inches="tight")
    plt.close(fig)


def fig_eigen():
    runs = []
    for p in sorted((OUT / "runs").glob("fam7_1_t*_N120.json")):
        runs.append(json.loads(p.read_text()))
    series = [("0", GRAY, "theta = 0: genuine L(s, chi_-7) (control)"),
              ("1", ORANGE, "tan(theta) = 1  (first off-line zero 0.738 + 112.9 i)"),
              ("-1/50", GREEN, "tan(theta) = -1/50  (0.586 + 51.14 i)"),
              ("inf", BLUE, "theta = pi/2: pure fake g  (1.036 + 31.58 i)")]
    cst = {}
    for t, _, _ in series:
        p = OUT / "cstar" / ("fam7_1_t%s_N120.json" % t.replace("-", "m").replace("/", "_"))
        if p.exists():
            cst[t] = json.loads(p.read_text())["c_neg_float"]
    fig, ax = plt.subplots(figsize=(9.5, 6.2), facecolor="white")
    for t, col, lab in series:
        sel = sorted([r for r in runs if r["t"] == t], key=lambda r: r["cutoff_float"])
        if not sel:
            continue
        x = [r["cutoff_float"] for r in sel]
        y = [abs(float(r["lowest_eigenvalue"])) for r in sel]
        ax.plot(x, y, color=col, lw=1.0, alpha=0.6)
        pos = [(r["cutoff_float"], abs(float(r["lowest_eigenvalue"]))) for r in sel if r["sign"] == "+"]
        neg = [(r["cutoff_float"], abs(float(r["lowest_eigenvalue"]))) for r in sel if r["sign"] == "-"]
        ax.plot([p[0] for p in pos], [p[1] for p in pos], "o", color=col, ms=5.5, label=lab)
        if neg:
            ax.plot([p[0] for p in neg], [p[1] for p in neg], "o", mfc="white", mec=col, ms=6.5,
                    mew=1.6)
        if cst.get(t):
            ax.axvline(cst[t], color=col, lw=0.9, ls=":")
    ax.plot([], [], "o", color="k", ms=5.5, label="filled: lowest eigenvalue positive")
    ax.plot([], [], "o", mfc="white", mec="k", ms=6.5, mew=1.6,
            label="open: lowest eigenvalue negative (absolute value shown)")
    ax.plot([], [], color="k", lw=0.9, ls=":", label="dotted: critical cut-off c* (N = 120)")
    ax.set_yscale("log")
    ax.set_xlabel("cut-off c")
    ax.set_ylabel("| lowest eigenvalue |")
    ax.set_title("Lowest eigenvalue of the Weil-form matrix, family mod 7 (N = 120)")
    ax.grid(alpha=0.25)
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.12), ncol=2, frameon=False, fontsize=8.5)
    fig.tight_layout()
    fig.savefig(OUT / "fig2_eigenvalue.png", dpi=150, facecolor="white", bbox_inches="tight")
    plt.close(fig)


def main():
    S = json.loads((OUT / "summary.json").read_text())
    fig_law(S)
    fig_eigen()
    print("figures written")


if __name__ == "__main__":
    main()
