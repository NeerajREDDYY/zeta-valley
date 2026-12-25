"""Experiment 33: two pictures for the summary page.

    PYTHONPATH=src ./.venv/bin/python experiments/exp33j_figures.py

fig_waves_rho.png       the ratio rho = lowest eigenvalue / reference value (infinite matrix) against the cut-off,
                        with the two-wave curve of the frequency law (frequencies fixed at 1.5 and 0.8333; fitted on
                        4 to 10 and the whole cut-offs 11, 12, 13; continued ahead to 12)
fig_wave_spectrum.png   which rhythms the waves of rho contain (share of the wave that one frequency explains),
                        with the places r - 1/r of the law and the places 2 ln n of the failed first guess
Reads only stored results (results/exp33/limits.json).
"""
import json
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[1] / "results"
INK, MUTED, GRID, BLUE, ORANGE = "#1f2328", "#6b7280", "#e5e7eb", "#2563a8", "#b45309"
plt.rcParams.update({"font.size": 10, "axes.edgecolor": MUTED, "axes.labelcolor": INK, "xtick.color": MUTED,
                     "ytick.color": MUTED, "axes.spines.top": False, "axes.spines.right": False,
                     "font.family": "DejaVu Sans"})
lim = json.load(open(ROOT / "exp33" / "limits.json"))
allc = np.array(sorted(float(k) for k in lim))
fine = np.array([c for c in allc if 4 <= c <= 10 and abs(c * 16 - round(c * 16)) < 1e-9])
ahead = np.array([c for c in allc if 10 < c <= 13 and abs(c * 8 - round(c * 8)) < 1e-9])
rho = lambda cs: np.array([lim["%g" % c]["rho_inf"] for c in cs])
PAIR = [1.5, 5.0 / 6.0]


def design(c, fs):
    return np.vstack([np.ones(len(c)), np.log(c)] + [f(2 * np.pi * q * c) for q in fs for f in (np.cos, np.sin)]).T


fit_c = np.concatenate([fine, [11.0, 12.0, 13.0]])
co = np.linalg.lstsq(design(fit_c, PAIR), rho(fit_c), rcond=None)[0]

# ---------------------------------------------------------------- figure 1
fig, ax = plt.subplots(figsize=(8.4, 4.2), dpi=160)
cc = np.linspace(4, 10, 600)
ax.plot(cc, design(cc, PAIR) @ co, color=ORANGE, lw=1.6, zorder=2)
ca = np.linspace(10, 12.05, 200)
ax.plot(ca, design(ca, PAIR) @ co, color=ORANGE, lw=1.6, ls=(0, (4, 3)), zorder=2)
ax.plot(fine, rho(fine), color=BLUE, lw=1.0, marker="o", ms=3.2, zorder=3)
new = np.array([c for c in ahead if c <= 12.05 and c not in (11.0, 12.0)])
if len(new):
    ax.plot(new, rho(new), color=BLUE, lw=0, marker="o", ms=4.2, mfc="white", mew=1.2, zorder=4)
old = np.array([c for c in (11.0, 12.0) if "%g" % c in lim])
ax.plot(old, rho(old), color=BLUE, lw=0, marker="o", ms=3.2, zorder=4)
ax.axvline(10, color=MUTED, lw=0.8, ls=(0, (2, 3)))
ax.text(10.06, 5.75, "ahead of the fit" if len(new) else "ahead (not yet measured)", color=MUTED, fontsize=8.5, va="bottom")
ax.text(4.05, 9.55, "measured (infinite matrix)", color=BLUE, fontsize=9, va="center")
ax.text(4.05, 9.25, "two waves with fixed rhythm: 1.5 and 0.83 swings per unit", color=ORANGE, fontsize=9, va="center")
ax.set_xlim(3.9, 12.15)
ax.set_ylim(5.6, 9.8)
ax.grid(True, which="major", color=GRID, lw=0.7)
ax.set_xlabel("cut-off c")
ax.set_ylabel("lowest eigenvalue / reference value")
ax.set_title("The key ratio of the lowest state is a wave in the cut-off; the prime 2 sets its main rhythm", color=INK, fontsize=10.5, loc="left")
fig.tight_layout()
fig.savefig(ROOT / "exp33" / "fig_waves_rho.png")
plt.close(fig)

# ---------------------------------------------------------------- figure 2
y = rho(fine)
y = y - np.polyval(np.polyfit(fine, y, 2), fine)
grid = np.arange(0.3, 4.201, 0.01)
pg = []
for f in grid:
    A = np.vstack([np.cos(2 * np.pi * f * fine), np.sin(2 * np.pi * f * fine), np.ones(len(fine))]).T
    c1 = np.linalg.lstsq(A, y, rcond=None)[0]
    pg.append(100 * (1 - np.var(y - A @ c1) / np.var(y)))
fig, ax = plt.subplots(figsize=(8.4, 4.0), dpi=160)
ax.plot(grid, pg, color=BLUE, lw=1.8, zorder=3)
for r, name, yy in ((1.5, "3/2", 44), (2.0, "2", 55), (2.5, "5/2", 44), (3.0, "3", 44), (4.0, "4", 44)):
    f = r - 1.0 / r
    ax.axvline(f, color=ORANGE, lw=1.0, ls=(0, (4, 3)), zorder=2)
    ax.text(f + 0.03, yy, "r = %s\n%.2f" % (name, f), color=ORANGE, fontsize=8.5, va="top")
for n in (2, 3, 4):
    f = 2 * math.log(n)
    ax.axvline(f, color=MUTED, lw=0.9, ls=(0, (1, 3)), zorder=1)
ax.text(2 * math.log(2) - 0.03, 30, "first guess\n2 ln n\n(failed)", color=MUTED, fontsize=8, va="top", ha="right")
ax.set_xlim(0.3, 4.2)
ax.set_ylim(0, 58)
ax.grid(True, which="major", color=GRID, lw=0.7)
ax.set_xlabel("rhythm (swings per unit of cut-off)")
ax.set_ylabel("share of the wave explained by one rhythm (%)")
ax.set_title("Rhythms in the wave of the key ratio (cut-offs 4 to 10); the law puts them at r - 1/r", color=INK, fontsize=10.5, loc="left")
fig.tight_layout()
fig.savefig(ROOT / "exp33" / "fig_wave_spectrum.png")
plt.close(fig)
print("written: fig_waves_rho.png, fig_wave_spectrum.png")

# ---------------------------------------------------------------- figure 3: zeta and its relatives
# fig_wave_spectrum_characters.png: the same picture for zeta and for characters in which one or two primes are
# switched off.  ln eps at one matrix size (2.4 times the last no-weight place), cubic trend removed.
CH = ROOT / "exp33" / "char_waves"
panels = [("zeta: all primes present", fine, np.array([lim["%g" % c]["ln_eps"][0] for c in fine]), {2: 1, 3: 1, 4: 1, 5: 1, 7: 1})]
for name, title, on in (("chi3", "character mod 3: the prime 3 is switched off", {2: 1, 3: 0, 4: 1, 5: 1, 7: 1}),
                        ("chi4", "character mod 4: the prime 2 is switched off", {2: 0, 3: 1, 4: 0, 5: 1, 7: 1}),
                        ("chi12", "character mod 12: the primes 2 and 3 are switched off", {2: 0, 3: 0, 4: 0, 5: 1, 7: 1})):
    f = CH / (name + ".json")
    if f.exists():
        res = json.load(open(f))
        rows = sorted((v["d"], v["ln_eps"]) for v in res.values() if "ln_eps" in v)
        if len(rows) >= 81:
            panels.append((title, np.array([r[0] for r in rows]), np.array([r[1] for r in rows]), on))
grid3 = np.arange(0.3, 5.201, 0.01)
fig, axes = plt.subplots(len(panels), 1, figsize=(8.4, 2.1 * len(panels) + 0.6), dpi=160, sharex=True)
axes = np.atleast_1d(axes)
for ax, (title, d, le, on) in zip(axes, panels):
    x = (d - d.mean()) / (d.max() - d.min())
    yy = le - np.polyval(np.polyfit(x, le, 3), x)
    pg3 = []
    for f in grid3:
        A = np.vstack([np.cos(2 * np.pi * f * d), np.sin(2 * np.pi * f * d), np.ones(len(d))]).T
        c1 = np.linalg.lstsq(A, yy, rcond=None)[0]
        pg3.append(100 * (1 - np.var(yy - A @ c1) / np.var(yy)))
    for q in (2, 3, 4, 5):
        f = q - 1.0 / q
        ax.axvline(f, color=ORANGE if on[q] else MUTED, lw=1.0, ls=(0, (4, 3)) if on[q] else (0, (1, 3)), zorder=1)
        ax.text(f + 0.04, 76, ("%d" % q) if on[q] else ("%d off" % q), color=ORANGE if on[q] else MUTED, fontsize=8.5, va="top")
    for (q1, q2), ha, dx in (((7, 5), "right", -0.04), ((3, 2), "left", 0.04)):      # the two strongest pair waves
        f = q1 / q2 - q2 / q1
        ok = on[q1] and on[q2]
        ax.axvline(f, color=ORANGE if ok else MUTED, lw=0.9, ls=(0, (4, 3)) if ok else (0, (1, 3)), zorder=1)
        ax.text(f + dx, 76, ("%d/%d" % (q1, q2)) if ok else ("%d/%d off" % (q1, q2)), color=ORANGE if ok else MUTED, fontsize=8.5, va="top", ha=ha)
    ax.plot(grid3, pg3, color=BLUE, lw=1.6, zorder=3)
    ax.set_xlim(0.3, 5.2)
    ax.set_ylim(0, 80)
    ax.set_yticks([0, 25, 50, 75])
    ax.grid(True, which="major", color=GRID, lw=0.7)
    ax.set_title(title + "   (size of the wave: %.3f)" % float(yy.std()), color=INK, fontsize=9.5, loc="left")
axes[-1].set_xlabel("rhythm (swings per unit of cut-off / conductor)\ndashed lines: the law, q - 1/q for the prime powers 2, 3, 4, 5 and r - 1/r for the pairs 3/2 and 7/5")
fig.supylabel("share of the wave explained by one rhythm (%)", fontsize=10, color=INK)
fig.tight_layout()
fig.savefig(ROOT / "exp33" / "fig_wave_spectrum_characters.png")
plt.close(fig)
print("written: fig_wave_spectrum_characters.png (%d panels)" % len(panels))

# ---------------------------------------------------------------- figure 4: the formula against the measurement
# fig_wave_formula.png: the measured wave (ln of the lowest eigenvalue, slow trend removed) and the formula of F33.21
# (frequencies, phases and sizes from the primes; one common factor 0.70; nothing else fitted).
import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))
import exp33p_wave_formula as wf

rows4 = [("zeta", "zeta (infinite matrix)", 4, 12, True)]
for name, title in (("chi3", "character mod 3 (odd)"), ("chi4", "character mod 4 (odd)"), ("chi7", "character mod 7 (odd)"),
                    ("chi8m", "character mod 8 (odd)"), ("chi5", "character mod 5 (even)"), ("chi8p", "character mod 8 (even)"),
                    ("chi12", "character mod 12 (even)")):
    f = CH / (name + ".json")
    if f.exists() and len([1 for v in json.load(open(f)).values() if "ln_eps" in v]) >= 81:
        rows4.append((name, title, None, None, False))
nrow = (len(rows4) + 1) // 2
fig, axes = plt.subplots(nrow, 2, figsize=(11.6, 1.9 * nrow + 1.0), dpi=160)
axes = np.atleast_2d(axes)
flat = [axes[i % nrow][i // nrow] for i in range(2 * nrow)]          # fill the left column first
for i, ax in enumerate(flat):
    if i >= len(rows4):
        ax.axis("off")
        continue
    fam, title, lo, hi, inf = rows4[i]
    d, y, res = wf.compare(fam, lo, hi, inf)
    dd = np.linspace(d[0], d[-1], 1200)
    # the formula on a fine grid, with the trend that the same cubic removes on the measured grid
    xg = (d - d.mean()) / (d.max() - d.min())
    tr = np.polyfit(xg, wf.formula(fam, d), 3)
    ax.plot(dd, wf.formula(fam, dd) - np.polyval(tr, (dd - d.mean()) / (d.max() - d.min())), color=ORANGE, lw=1.2, zorder=2)
    ax.plot(d, y, color=BLUE, lw=0, marker="o", ms=2.4, zorder=3)
    top = 1.25 * max(np.abs(y).max(), 0.02)
    ax.set_ylim(-top, top)
    ax.set_xlim(3.9, 12.1 if fam == "zeta" else 9.1)
    ax.axhline(0, color=GRID, lw=0.8, zorder=1)
    ax.grid(True, which="major", axis="x", color=GRID, lw=0.7)
    ax.set_title("%s:   correlation %.2f" % (title, res["single + pair waves"][0]), color=INK, fontsize=9.5, loc="left")
for ax in axes[-1]:
    ax.set_xlabel("cut-off (zeta)  or  cut-off / conductor (characters)")
fig.supylabel("wave of ln(lowest eigenvalue)", fontsize=10, color=INK)
fig.suptitle("Dots: measured.   Line: the formula built from the primes (nothing fitted but one common factor)",
             fontsize=10, color=INK, x=0.012, ha="left")
fig.tight_layout()
fig.savefig(ROOT / "exp33" / "fig_wave_formula.png")
plt.close(fig)
print("written: fig_wave_formula.png (%d panels)" % len(rows4))
