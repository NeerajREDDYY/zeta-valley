"""Experiment 33, part 29: two side checks at small cut-offs.

    PYTHONPATH=src:experiments ./.venv/bin/python experiments/exp33zc_no_primes.py

(a) Zeta's form with the prime sum left out, matrix size 120, plain certified program at 256 bits.  Below cut-off 2 it
    must be the same matrix as zeta's (no prime power is below 2).  Above 2 it is not the form of any L-function.
(b) The curvature (second difference) of ln eps of zeta near the cut-offs 2, 3 and 4, from the stored small scan
    (matrix size 180, step 1/32).
Output: results/exp33/no_primes.txt
"""
import glob
import json
from fractions import Fraction
from pathlib import Path

import numpy as np

from zv import ccm
from zv import ccm_general as cg

OUT = Path(__file__).resolve().parents[1] / "results" / "exp33"
out = []


def pr(s=""):
    out.append(s)
    print(s)


def label(cq):
    s = ("%.5f" % float(cq)).rstrip("0").rstrip(".")
    return s.replace(".", "p")


pr("(a) zeta's form without the prime sum (size 120): lowest eigenvalue of the even and of the odd block; zeta's own lowest eigenvalue at the same size")
spec = cg.LSpec("zeta_noprimes", 0, 1, 1, lambda cutoff: [], values=None, description="zeta's form with the prime sum left out")
for cs in ("3/2", "7/4", "63/32", "2", "17/8", "9/4", "5/2", "3"):
    cq = Fraction(cs)
    with ccm.working_precision(256):
        tab = cg.general_tables(spec, cq, 120)
        gs = ccm.ground_state(None, 120, tab)
    f = OUT / "runs" / ("c%s_N120.json" % label(cq))
    z = float(json.load(open(f))["smallest_eigenvalue"]) if f.exists() else float("nan")
    pr("   c = %-6s without primes: even %+.9e, odd %+.9e;   zeta: %.9e" % (cs, float(gs["even_eigs"][0].mid()), float(gs["odd_eigs"][0].mid()), z))
pr()
pr("(b) zeta, ln eps at matrix size 180, step 1/32: second difference times 32^2 (the curvature) near whole-number cut-offs")
rows = []
for line in open(OUT / "small_cutoffs.txt"):
    t = line.split()
    if len(t) == 7 and t[0][0].isdigit():
        rows.append((float(t[0]), float(t[1])))
c = np.array([r[0] for r in rows]); v = np.array([r[1] for r in rows])
d2 = (v[2:] - 2 * v[1:-1] + v[:-2]) * 32 ** 2
pr("   median |curvature| over the whole scan: %.1f" % np.median(np.abs(d2)))
for m in (2, 3, 4):
    sel = [(c[i + 1], d2[i]) for i in range(len(d2)) if m - 0.16 <= c[i + 1] <= m + 0.1]
    pr("   near c = %d:  " % m + ";  ".join("%.3f: %+.0f" % s for s in sel))
(OUT / "no_primes.txt").write_text("\n".join(out) + "\n")
