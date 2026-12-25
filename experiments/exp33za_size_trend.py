"""Experiment 33, part 27: how the size of the main waves, as a part of the law's size, changes with the cut-off.

    PYTHONPATH=src:experiments ./.venv/bin/python experiments/exp33za_size_trend.py

Stored data only (exploration).  Sliding windows of width 2 in d; cubic trend removed; joint fit of the strong waves of
the family; size of each single wave divided by the law's size (weight chi(n)/sqrt(n), NO common factor).
zeta: values for an infinite matrix (c = 1.25 to 12).  chi4: small scan (size 180, d = 1 to 4) and the scan d = 4 to 9
(one size, 2.4 N_1).  chi3, chi5, chi7, chi8m, chi8p: the scans d = 4 to 9.
Output: results/exp33/size_trend.txt
"""
import json
import math
from pathlib import Path

import numpy as np

import exp33p_wave_formula as wf
import exp33y_which_cutoff as y
import exp33z_char_small as z

OUT = Path(__file__).resolve().parents[1] / "results" / "exp33"
out = []


def pr(s=""):
    out.append(s)
    print(s)


def table(fam, d, v, ns, extra, width=2.0, step=1.0, grid=None):
    pr("%s: waves of %s (joint fit with the rhythms %s)" % (fam, ", ".join(map(str, ns)), ", ".join("%.3f" % f for f in extra)))
    lo = math.ceil(d.min() * 2) / 2
    while lo + width <= d.max() + 1e-9:
        m = (d >= lo - 1e-9) & (d <= lo + width + 1e-9)
        if grid:
            m &= np.abs(d * grid - np.round(d * grid)) < 1e-9
        yy = wf.detr(d[m], v[m])
        got = y.joint_fit(d[m], yy, [n - 1 / n for n in ns] + list(extra))
        cells = []
        for i, n in enumerate(ns):
            pm, am = y.model_wave(fam, n, d[m])
            cells.append("n = %d: %.2f (%+.3f)" % (n, got[i][1] / am, (got[i][0] - pm + 0.5) % 1 - 0.5))
        pr("   d = %4.1f to %4.1f (%2d points):  %s" % (lo, lo + width, int(m.sum()), ";  ".join(cells)))
        lo += step
    pr()


pr("Size of single waves as a part of the law's size (in brackets: phase minus the law's phase, in cycles).  Exploration on stored data.")
pr()
c, v = y.zeta_all()
m = c <= 4.0001
table("zeta", c[m], v[m], [2, 3, 4, 5], [5 / 6, 35 / 6], step=0.5)
m = c >= 3.9999
table("zeta", c[m], v[m], [2, 3, 4, 5], [5 / 6, 35 / 6, 7 / 5 - 5 / 7])
res = json.load(open(z.OUT / "chi4.json"))
rows = sorted((r["d"], r["ln_eps"]) for r in res.values() if r["N"] == 180)
table("chi4", np.array([r[0] for r in rows]), np.array([r[1] for r in rows]), [3, 5, 7], [5 / 3 - 3 / 5, 7 / 3 - 3 / 7], step=0.5)
for fam, ns, extra in (("chi4", [3, 5, 7], [5 / 3 - 3 / 5, 7 / 3 - 3 / 7]), ("chi3", [2, 4, 5], [5 / 2 - 2 / 5, 7 / 5 - 5 / 7]), ("chi5", [2, 3, 4], [5 / 6, 7 / 3 - 3 / 7]),
                       ("chi7", [2, 3, 4], [5 / 6, 5 / 3 - 3 / 5]), ("chi8m", [3, 5, 7], [5 / 3 - 3 / 5, 7 / 3 - 3 / 7]), ("chi8p", [3, 5, 7], [5 / 3 - 3 / 5, 7 / 5 - 5 / 7])):
    d, vv = wf.measured(fam)
    table(fam, d, vv, ns, extra)
(OUT / "size_trend.txt").write_text("\n".join(out) + "\n")

# ---- second table: zeta only, the size ratio against (cut-off at the middle of the window) / n
pr("zeta, values for an infinite matrix: size ratio of the wave of n against c/n (c at the middle of a window of width 2)")
c, v = y.zeta_all()
pts = []
for part, extra, grid in ((c <= 4.0001, [5 / 6, 35 / 6], None), (c >= 3.9999, [5 / 6, 35 / 6, 7 / 5 - 5 / 7], None)):
    cc, vv = c[part], v[part]
    lo = math.ceil(cc.min() * 2) / 2
    while lo + 2 <= cc.max() + 1e-9:
        m = (cc >= lo - 1e-9) & (cc <= lo + 2 + 1e-9)
        got = y.joint_fit(cc[m], wf.detr(cc[m], vv[m]), [n - 1 / n for n in (2, 3, 4, 5)] + extra)
        for i, n in enumerate((2, 3, 4, 5)):
            pm, am = y.model_wave("zeta", n, cc[m])
            pts.append(((lo + 1) / n, n, lo + 1, got[i][1] / am, (got[i][0] - pm + 0.5) % 1 - 0.5))
        lo += 1.0 if lo >= 4 else 0.5
pts.sort()
for lo_, hi_ in ((0, 0.8), (0.8, 1.2), (1.2, 1.8), (1.8, 2.6), (2.6, 3.6), (3.6, 4.6), (4.6, 6)):
    sel = [p for p in pts if lo_ <= p[0] < hi_]
    if sel:
        pr("   c/n from %.1f to %.1f: %2d values, mean size ratio %.2f (lowest %.2f, highest %.2f); mean |phase off| %.3f;  n used: %s"
           % (lo_, hi_, len(sel), np.mean([p[3] for p in sel]), min(p[3] for p in sel), max(p[3] for p in sel), np.mean([abs(p[4]) for p in sel]), sorted({p[1] for p in sel})))
x = np.array([p[0] for p in pts]); k = np.array([p[3] for p in pts])
for name, f in (("K = t/(t + a)", lambda t, a: t / (t + a)), ("K = 0.75 t/(t + a)", lambda t, a: 0.75 * t / (t + a)), ("K = 1 - a/sqrt(t)", lambda t, a: 1 - a / np.sqrt(t))):
    best = min(((float(np.sqrt(np.mean((f(x, a) - k) ** 2))), a) for a in np.arange(0.05, 3.0, 0.01)))
    pr("   one-number curve %s with t = c/n: best a = %.2f, rms error %.3f" % (name, best[1], best[0]))
pr("   (for comparison: one constant K = %.2f has the rms error %.3f)" % (k.mean(), k.std()))
(OUT / "size_trend.txt").write_text("\n".join(out) + "\n")
