"""Experiment 33, part 31: the size of the wave of 2 of zeta on c = 12 to 14, against three predictions.

    PYTHONPATH=src:experiments ./.venv/bin/python experiments/exp33ze_size_ahead.py old      (windows up to c = 12 only)
    PYTHONPATH=src:experiments ./.venv/bin/python experiments/exp33ze_size_ahead.py new      (adds c = 12 to 14)

Data: ln eps at ONE matrix size (2.4 times the last no-weight place), as in exp33v.  On each window: cubic trend removed,
joint fit of the waves of 2, 3, 4, 5, 6 and of the pairs 3/2 and 7/5; size = fitted size / law (weight 1/sqrt(n), no factor).
Predictions for the wave of 2 at c = 13 (F33.43): kappa_2 = 0.574 (theory helper, nothing fitted);
size curve of F33.37: t/(t + 1.74) with t = c/2: 0.79.
Output: results/exp33/size_ahead.txt
"""
import math
import sys

import numpy as np

import exp33p_wave_formula as wf
import exp33v_ahead_12_14 as v
import exp33y_which_cutoff as y

out = []


def pr(s=""):
    out.append(s)
    print(s)


def kappa(n, c, nmax=3000):
    tot = math.log(4 * c)
    for k in range(2, nmax + 1):
        Xk = k * k / (2 * math.sqrt(k * k - 1))
        u = math.acosh(Xk) + np.linspace(0, 40, 20001)
        f = (2 / math.pi) * np.log(2 * c * np.cosh(u) / k ** 2) / np.cosh(u)
        tot += 0.5 / k * float(np.sum((f[1:] + f[:-1]) / 2) * (u[1] - u[0]))
    return math.log(c * (1 + n ** -2)) / tot


hi = 12 if sys.argv[1] == "old" else 14
r = v.rows(4, hi)
c = np.array([x[0] for x in r]); le = np.array([x[1] for x in r])
ns = [2, 3, 4, 5, 6]
fr = [n - 1 / n for n in ns] + [5 / 6, 7 / 5 - 5 / 7]
pr("zeta, one matrix size (2.4 N_1): size of single waves as a part of the law (in brackets: phase minus the law's phase)")
wins = [(4, 6), (6, 8), (8, 10), (10, 12)] + ([(12, 14)] if hi == 14 else [])
for lo, up in wins:
    m = (c >= lo - 1e-9) & (c <= up + 1e-9)
    got = y.joint_fit(c[m], wf.detr(c[m], le[m]), fr)
    cells = []
    for i, n in enumerate(ns[:4]):
        pm, am = y.model_wave("zeta", n, c[m])
        cells.append("n = %d: %.2f (%+.3f)" % (n, got[i][1] / am, (got[i][0] - pm + 0.5) % 1 - 0.5))
    mid = (lo + up) / 2
    pr("   c = %2d to %2d (%2d points):  %s    | wave of 2: kappa %.3f, size curve %.3f" % (lo, up, int(m.sum()), ";  ".join(cells), kappa(2, mid), (mid / 2) / (mid / 2 + 1.74)))
open(v.OUT / ("size_ahead_%s.txt" % sys.argv[1]), "w").write("\n".join(out) + "\n")
