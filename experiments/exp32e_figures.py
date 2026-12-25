"""Experiment 32: two pictures for the summary page.

    PYTHONPATH=src ./.venv/bin/python experiments/exp32e_figures.py

fig_plateau_c8.png     how far ln eps is above its final value, against the matrix size, cut-off 8,
                       with the places N_k that the level formula predicts (results/exp32/dips.json)
fig_prime_wave_c7.png  the waves in the new coefficient when the matrix grows row by row, cut-off 7
Reads only stored results (results/exp32).  Nothing is fitted except the final value of ln eps at
c = 8, which is the limit of the three largest sizes (480, 960, 1920; F32.9).
"""
import json
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import mpmath as mp
import numpy as np

ROOT = Path(__file__).resolve().parents[1] / "results"
INK, MUTED, GRID, BLUE, ORANGE = "#1f2328", "#6b7280", "#e5e7eb", "#2563a8", "#b45309"
plt.rcParams.update({"font.size": 10, "axes.edgecolor": MUTED, "axes.labelcolor": INK, "xtick.color": MUTED,
                     "ytick.color": MUTED, "axes.spines.top": False, "axes.spines.right": False,
                     "font.family": "DejaVu Sans"})
mp.mp.dps = 40

# ---------------------------------------------------------------- figure 1
c = 8
vals = {}
for folder in ("exp32/scan", "exp24/theory_helper", "exp19/runs"):
    for p in (ROOT / folder).glob("*c%d_N*.json" % c):
        N = int(p.stem.split("_N")[1])
        if N not in vals:
            vals[N] = float(mp.log(mp.mpf(json.load(open(p))["smallest_eigenvalue"])))
LIMIT = -74.61205                       # limit of the sizes 480, 960, 1920 (F32.9)
Ns = np.array(sorted(n for n in vals if n >= 60))
ex = np.array([vals[n] - LIMIT for n in Ns])
pred = json.load(open(ROOT / "exp32" / "dips.json"))["predicted"][str(c)]
fig, ax = plt.subplots(figsize=(7.6, 4.2), dpi=160)
ax.plot(Ns, ex, color=BLUE, lw=1.8)
ax.set_xscale("log")
ax.set_yscale("log")
ax.set_xlim(55, 2100)
ax.set_ylim(8e-4, 0.5)
for k in ("2", "1"):
    x = pred[k]
    ax.axvline(x, color=ORANGE, lw=1.0, ls=(0, (4, 3)))
    ax.text(x * 1.03, 0.40, "no weight here\n(formula: N = %.0f)" % x, color=ORANGE, fontsize=8.5, va="top")
ax.annotate("false plateau", xy=(150, vals[150] - LIMIT), xytext=(105, 0.035), color=INK, fontsize=9,
            arrowprops=dict(arrowstyle="-", color=MUTED, lw=0.8))
ax.annotate("steady fall only from here", xy=(420, vals[420] - LIMIT), xytext=(520, 0.075), color=INK, fontsize=9,
            arrowprops=dict(arrowstyle="-", color=MUTED, lw=0.8))
ax.set_xticks([60, 100, 200, 400, 800, 1600])
ax.set_xticklabels(["60", "100", "200", "400", "800", "1600"])
ax.grid(True, which="major", color=GRID, lw=0.7)
ax.set_xlabel("matrix size N")
ax.set_ylabel("ln(eigenvalue) minus its final value")
ax.set_title("Cut-off 8: the lowest eigenvalue pauses, then falls again", color=INK, fontsize=11, loc="left")
fig.tight_layout()
fig.savefig(ROOT / "exp32" / "fig_plateau_c8.png")
plt.close(fig)

# ---------------------------------------------------------------- figure 2
c = 7
d = json.load(open(ROOT / "exp32" / ("size_wave_c%d.json" % c)))
nn = np.array(d["N"], float)
y = np.array(d["signed_last_coefficient_times_N2"])
C = np.vstack([np.log(nn) ** k for k in range(5)]).T
yr = y - C @ np.linalg.lstsq(C, y, rcond=None)[0]
fs = np.linspace(0.0, 0.5, 2501)[1:]
amp = np.array([abs(np.sum(yr * np.exp(-2j * np.pi * f * nn))) for f in fs]) * 2 / len(nn) / math.sqrt(np.mean(y ** 2))
fig, ax = plt.subplots(figsize=(7.6, 4.2), dpi=160)
ax.plot(fs, amp, color=BLUE, lw=1.4)
ax.set_xlim(0, 0.5)
ax.set_ylim(0, 0.27)
L = math.log(c)
for n, name in ((2, "2"), (3, "3"), (4, "4 = 2x2"), (5, "5")):
    f = math.log(n) / L % 1.0
    f = min(f, 1 - f)
    a = amp[np.abs(fs - f) <= 0.004].max()
    ax.text(f, a + 0.008, name, color=INK, ha="center", fontsize=9.5, fontweight="bold")
f6 = 1 - math.log(6) / L
ax.annotate("6 = 2x3 is not a prime power:\nonly a small bump", xy=(f6, amp[np.abs(fs - f6) <= 0.004].max() + 0.004), xytext=(0.02, 0.15),
            color=ORANGE, fontsize=9, arrowprops=dict(arrowstyle="-", color=ORANGE, lw=0.8))
ax.grid(True, axis="y", color=GRID, lw=0.7)
ax.set_xlabel("frequency of the wave (cycles per added row)")
ax.set_ylabel("size of the wave")
ax.set_title("Cut-off 7: growing the matrix row by row shows the prime powers below 7", color=INK, fontsize=11, loc="left")
fig.tight_layout()
fig.savefig(ROOT / "exp32" / "fig_prime_wave_c7.png")
plt.close(fig)
print("wrote fig_plateau_c8.png and fig_prime_wave_c7.png")
