"""Experiment 33, part 13: the boundary value of the lowest state, the slope of the eigenvalue, and the second key number.

    PYTHONPATH=src ./.venv/bin/python experiments/exp33l_boundary.py [cmin cmax]

A lead from prior work (Chekmachev, Zenodo 10.5281/zenodo.24399903, known to us through a helper's report): the slope
of the lowest eigenvalue against the logarithm of the cut-off is minus twice the square of the boundary coefficient of
the eigenvector.  In our variables the natural candidate is
    H(c) = 2 (sum_j xi_j)^2 / (eps * sum_j xi_j^2)          (all j from -N to N; the far tail of F is (sum_j xi_j) sin(tL/2)/t),
to be compared with  - d ln eps / d ln c  (numerical slope of the infinite-matrix values on the 1/16 grid).
Then: is the strength delta of the extra factor (second key number) a function of H?
Output: results/exp33/boundary.txt, .json
"""
import glob
import json
import math
import sys
from pathlib import Path

import mpmath as mp
import numpy as np

ROOT = Path(__file__).resolve().parents[1] / "results"
mp.mp.dps = 60
out = []


def pr(s=""):
    print(s, flush=True)
    out.append(s)


cmin = float(sys.argv[1]) if len(sys.argv) > 1 else 4.0
cmax = float(sys.argv[2]) if len(sys.argv) > 2 else 10.0
lim = json.load(open(ROOT / "exp33" / "limits.json"))
cs = np.array(sorted(float(k) for k in lim if cmin - 1e-9 <= float(k) <= cmax + 1e-9 and abs(float(k) * 16 - round(float(k) * 16)) < 1e-9))


def label(c):
    return ("%g" % c).replace(".", "p")


H = {}
for c in cs:
    row = []
    for N in lim["%g" % c]["sizes"]:
        f = None
        for pat in ("exp33/runs/c%s_N%d.json", "exp25/runs/c%s_N%d.json", "exp24/theory_helper/extraN_c%s_N%d.json", "exp32/scan/c%s_N%d.json", "exp19/runs/c%s_N%d.json"):
            g = ROOT / (pat % (label(c), N))
            if g.exists() and "xi" in json.load(open(g)):
                f = g
                break
        if f is None:
            continue
        d = json.load(open(f))
        xi = [mp.mpf(x) for x in d["xi"]]
        s1 = xi[0] + 2 * mp.fsum(xi[1:])
        s2 = xi[0] ** 2 + 2 * mp.fsum(x * x for x in xi[1:])
        row.append((N, float(2 * s1 * s1 / (mp.mpf(d["smallest_eigenvalue"]) * s2))))
    H[c] = row
le = np.array([lim["%g" % c]["limit"] for c in cs])
dl = np.array([lim["%g" % c]["delta_inf"] for c in cs])
h = cs[1] - cs[0]
slope = -(le[2:] - le[:-2]) / (2 * h) * cs[1:-1]            # - d ln eps / d ln c, central difference
ci = cs[1:-1]
Hbig = np.array([H[c][-1][1] for c in ci])
Hsmall = np.array([H[c][0][1] for c in ci])
pr("Cut-offs %g to %g (%d inner points).  H = 2 (sum xi)^2 / (eps sum xi^2) at the largest and the smallest stored size; slope = - d ln eps / d ln c (infinite matrix, central difference)." % (cs[0], cs[-1], len(ci)))
pr("")
pr("      c      H(largest N)  H(smallest N)   slope    H/slope")
for i in range(0, len(ci), 4):
    pr("  %7.4f   %9.3f     %9.3f    %8.3f   %6.4f" % (ci[i], Hbig[i], Hsmall[i], slope[i], Hbig[i] / slope[i]))
r = Hbig / slope
pr("")
pr("H(largest N) / slope: mean %.4f, rms scatter %.4f, smallest %.4f, largest %.4f" % (r.mean(), r.std(), r.min(), r.max()))
pr("correlation of H with the slope: %.4f;   after removing a quadratic trend from both: %.4f"
   % (float(np.corrcoef(Hbig, slope)[0, 1]),
      float(np.corrcoef(Hbig - np.polyval(np.polyfit(ci, Hbig, 2), ci), slope - np.polyval(np.polyfit(ci, slope, 2), ci))[0, 1])))
# the second key number against H / (4 pi c)
u = Hbig / (4 * math.pi * ci)
di = dl[1:-1]
A = np.vstack([u, np.ones(len(u))]).T
co = np.linalg.lstsq(A, di, rcond=None)[0]
pr("")
pr("u = H / (4 pi c): mean %.4f, smallest %.4f, largest %.4f" % (u.mean(), u.min(), u.max()))
pr("delta against u (no trend removed): correlation %+.4f;  straight line delta = %.3f %+.3f u explains %.1f%% of the variance of delta; rms left %.4f"
   % (float(np.corrcoef(u, di)[0, 1]), co[1], co[0], 100 * (1 - np.var(di - A @ co) / np.var(di)), float(np.std(di - A @ co))))
(ROOT / "exp33" / "boundary.json").write_text(json.dumps({"c": ci.tolist(), "H_largest": Hbig.tolist(), "H_smallest": Hsmall.tolist(), "slope": slope.tolist(), "delta": di.tolist()}, indent=1))
(ROOT / "exp33" / "boundary.txt").write_text("\n".join(out) + "\n")
