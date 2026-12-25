"""Exploration AFTER the outcome of F33.50 was read: how much does the fitted size of zeta's main wave depend on the window?

Same fit as exp33ze_size_ahead.py / exp33zm_ahead_14_16.py (one matrix size, cubic trend removed inside the window, joint fit
of the waves of 2, 3, 4, 5, 6 and of the pairs 3/2 and 7/5), on every window of 2 units from c = 4 to 15.5 in steps of 0.5, and
on windows of 3 and 4 units.  Output: results/exp33/size_windows.txt
Run: PYTHONPATH=src:experiments ./.venv/bin/python experiments/exp33zz_size_windows.py
"""
import math

import numpy as np

import exp33p_wave_formula as wf
import exp33v_ahead_12_14 as v
import exp33y_which_cutoff as y

r = v.rows(4, 15.5)
c = np.array([x[0] for x in r]); le = np.array([x[1] for x in r])
ns = [2, 3, 4, 5, 6]
fr = [n - 1 / n for n in ns] + [5 / 6, 7 / 5 - 5 / 7]
out = []


def pr(s=""):
    print(s); out.append(s)


def kappa(n, c, nmax=3000):
    """the no-fit size formula (copied from exp33ze_size_ahead.py, which cannot be imported: it runs on import)"""
    tot = math.log(4 * c)
    for k in range(2, nmax + 1):
        Xk = k * k / (2 * math.sqrt(k * k - 1))
        u = math.acosh(Xk) + np.linspace(0, 40, 20001)
        f = (2 / math.pi) * np.log(2 * c * np.cosh(u) / k ** 2) / np.cosh(u)
        tot += 0.5 / k * float(np.sum((f[1:] + f[:-1]) / 2) * (u[1] - u[0]))
    return math.log(c * (1 + n ** -2)) / tot


def size2(lo, up):
    m = (c >= lo - 1e-9) & (c <= up + 1e-9)
    got = y.joint_fit(c[m], wf.detr(c[m], le[m]), fr)
    pm, am = y.model_wave("zeta", 2, c[m])
    return got[0][1] / am, (got[0][0] - pm + 0.5) % 1 - 0.5, int(m.sum())


pr("zeta, size of the wave of 2 as a part of the law, by window (in brackets: phase minus the law's phase); size curve t/(t+1.74) at the middle")
for width in (2, 3, 4):
    pr("   windows of %d units:" % width)
    vals = []
    for lo in np.arange(4, 15.5 - width + 1e-9, 0.5):
        s, p, n = size2(lo, lo + width)
        vals.append(s)
        mid = lo + width / 2
        pr("      c = %4.1f to %4.1f (%2d points): %.2f (%+.3f)   size curve %.2f%s" % (lo, lo + width, n, s, p, (mid / 2) / (mid / 2 + 1.74),
                                                                                      "   no-fit formula %.3f" % kappa(2, mid) if width == 4 else ""))
    pr("      smallest %.2f, largest %.2f, mean %.2f" % (min(vals), max(vals), float(np.mean(vals))))
open(v.OUT / "size_windows.txt", "w").write("\n".join(out) + "\n")
