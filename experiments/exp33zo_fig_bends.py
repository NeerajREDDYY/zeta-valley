"""Experiment 33: picture of the bends just below whole-number cut-offs (point 24 of the summary page).

    PYTHONPATH=src:experiments ./.venv/bin/python experiments/exp33zo_fig_bends.py

Top row: zeta near the cut-offs 5, 6, 7.  Bottom row: the character mod 4 near the true cut-offs 13, 14, 15.
Dots: curvature of the measured ln eps (second difference in steps of 1/64, times 64^2).
Line: curvature of the wave law summed over the whole numbers 2..600 (single waves only), times one common factor per row
(0.4 for zeta, 0.45 for the character; the factors are read off at the primes, not fitted per panel).
Grey band: at the whole number and to its right the values depend on the matrix size (F33.56); only the left part counts.
Reads only stored results (bends.json, chirp_prediction.json, char_bends.json, char_bends_prediction_chi4.json).
Output: results/exp33/fig_bends.png
"""
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

OUT = Path(__file__).resolve().parents[1] / "results" / "exp33"
INK, MUTED, GRID, BLUE, ORANGE = "#1f2328", "#6b7280", "#e5e7eb", "#2563a8", "#b45309"
plt.rcParams.update({"font.size": 10, "axes.edgecolor": MUTED, "axes.labelcolor": INK, "xtick.color": MUTED,
                     "ytick.color": MUTED, "axes.spines.top": False, "axes.spines.right": False,
                     "font.family": "DejaVu Sans"})


def curv(rows):
    v = np.array([r[1] for r in sorted(rows)])
    return (v[2:] - 2 * v[1:-1] + v[:-2]) * 64 ** 2


zb = json.load(open(OUT / "bends.json")); zp = json.load(open(OUT / "chirp_prediction.json"))
cb = json.load(open(OUT / "char_bends.json")); cp = json.load(open(OUT / "char_bends_prediction_chi4.json"))
j = np.arange(-17, 10)
panels = [
    [(m, curv([(v["j"], v["ln_eps"]) for v in zb.values() if v["m"] == m]), 0.4 * np.array(zp[str(m)]["law_d2"])) for m in (5, 6, 7)],
    [(m, curv([(v["j"], v["ln_eps"]) for v in cb.values() if v["name"] == "chi4" and v["m"] == m]), 0.45 * np.array(cp[str(m)]["law_d2"])) for m in (13, 14, 15)],
]
titles = [["zeta, below the prime 5", "zeta, below 6 (not a prime power)", "zeta, below the prime 7"],
          ["mod 4, below the prime 13 (character +1)", "mod 4, below 14 (character 0)", "mod 4, below 15 = 3 x 5 (character -1)"]]
fig, axs = plt.subplots(2, 3, figsize=(10.6, 6.2), dpi=160, sharey="row")
for r in range(2):
    for k in range(3):
        ax = axs[r][k]
        m, meas, law = panels[r][k]
        x = m + j / 64
        ax.axhline(0, color=GRID, lw=0.9, zorder=1)
        ax.axvline(m, color=MUTED, lw=0.8, ls=(0, (2, 3)), zorder=1)
        ax.axvspan(m - 0.004, m + 10 / 64, color="#f3f4f6", lw=0, zorder=0)   # at and right of m the values depend on the matrix size (F33.56)
        ax.plot(x, law, color=ORANGE, lw=1.6, zorder=2)
        ax.plot(x, meas, color=BLUE, lw=0.8, marker="o", ms=3.4, zorder=3)
        ax.set_title(titles[r][k], fontsize=9.5, color=INK, loc="left")
        ax.grid(True, axis="y", color=GRID, lw=0.6)
        ax.set_xticks([m - 0.25, m - 0.125, m, m + 0.125])
        ax.set_xlim(m - 18.5 / 64, m + 10 / 64)
        ax.set_xticklabels(["%g" % (m - 0.25), "", "%d" % m, ""])
        if k == 0:
            ax.set_ylabel("curvature of ln(lowest eigenvalue)")
        if r == 1:
            ax.set_xlabel("true cut-off c")
ymax = axs[0][0].get_ylim()[1]
axs[0][0].text(4.735, ymax * 0.95, "measured", color=BLUE, fontsize=9, va="top")
axs[0][0].text(4.735, ymax * 0.80, "summed waves,\ntimes 0.4", color=ORANGE, fontsize=9, va="top")
ymax = axs[1][0].get_ylim()[1]
axs[1][0].text(12.735, ymax * 0.95, "measured", color=BLUE, fontsize=9, va="top")
axs[1][0].text(12.735, ymax * 0.80, "summed waves with the\ncharacter's signs,\ntimes 0.45", color=ORANGE, fontsize=9, va="top")
axs[0][1].text(6.012, axs[0][1].get_ylim()[0] * 0.92, "grey: depends on\nthe matrix size,\nnot judged", color=MUTED, fontsize=8, va="bottom")
fig.suptitle("Just below a prime cut-off the curve bends as the summed waves say; below 6 and 15 it does not", fontsize=11, color=INK, x=0.01, ha="left")
fig.tight_layout(rect=(0, 0, 1, 0.96))
fig.savefig(OUT / "fig_bends.png")
print("written", OUT / "fig_bends.png")
