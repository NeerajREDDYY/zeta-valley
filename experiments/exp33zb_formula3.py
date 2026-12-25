"""Experiment 33, part 28: "formula 3" = formula 1 (F33.21) with the constant factor 0.70 of the SINGLE waves replaced by
the size curve seen in F33.37:  K(n) = t/(t + A), t = (true cut-off)/n, A = 1.74.  Pair waves keep 0.70.

    PYTHONPATH=src:experiments ./.venv/bin/python experiments/exp33zb_formula3.py insample
    PYTHONPATH=src:experiments ./.venv/bin/python experiments/exp33zb_formula3.py outcome12_14

Output: results/exp33/formula3_insample.txt, formula3_12_14.txt
"""
import json
import sys
from pathlib import Path

import numpy as np

import exp33o_phase_law as ph
import exp33p_wave_formula as wf

OUT = Path(__file__).resolve().parents[1] / "results" / "exp33"
A = 1.74


def formula3(fam, d, a=A, pair_curve=False):
    d = np.asarray(d, dtype=float)
    cond = ph.FAM[fam][0]
    c = d * cond
    W = np.zeros(len(d))
    qs = [q for q in wf.PP if q <= wf.QMAX and ph.chi(fam, q)]
    for q in qs:
        t = c / q
        W += (t / (t + a)) * ph.chi(fam, q) * wf.a_of(q) * wf.term(fam, q, d)
    for q1 in qs:
        for q2 in qs:
            if q1 > q2 and q1 / q2 - q2 / q1 >= 0.4:
                k = (c / q1) / (c / q1 + a) if pair_curve else wf.K
                W -= k * ph.chi(fam, q1) * ph.chi(fam, q2) * wf.a_of(q1) * wf.a_of(q2) * wf.term(fam, q1 / q2, d)
    return W


def corr(a, b):
    return float(np.corrcoef(a, b)[0, 1])


def insample():
    out = []

    def pr(s=""):
        out.append(s)
        print(s)

    pr("Formula 3 against formula 1 on scans that were already read (not blind).  Correlation with the measured wave; rms of the formula / rms measured")
    pr("%-7s %8s %8s %10s    %s" % ("family", "form. 1", "form. 3", "3, pairs*", "rms ratio 1, 3"))
    for fam, lo, hi, inf in (("zeta", 4, 10, True), ("zeta", 4, 12, True), ("chi3", 0, 0, False), ("chi4", 0, 0, False), ("chi5", 0, 0, False), ("chi7", 0, 0, False),
                             ("chi8m", 0, 0, False), ("chi8p", 0, 0, False), ("chi12", 0, 0, False)):
        d, v = wf.measured(fam, lo, hi, inf) if fam == "zeta" else wf.measured(fam)
        y = wf.detr(d, v)
        f1 = wf.detr(d, wf.formula(fam, d))
        f3 = wf.detr(d, formula3(fam, d))
        f3p = wf.detr(d, formula3(fam, d, pair_curve=True))
        pr("%-7s %8.3f %8.3f %10.3f    %.2f, %.2f%s" % (fam, corr(y, f1), corr(y, f3), corr(y, f3p), f1.std() / y.std(), f3.std() / y.std(), "   (c = %g to %g)" % (lo, hi) if fam == "zeta" else ""))
    pr("* pairs with the curve taken at the larger number of the pair")
    (OUT / "formula3_insample.txt").write_text("\n".join(out) + "\n")


def outcome12_14():
    import exp33v_ahead_12_14 as v
    raise SystemExit("see exp33v_ahead_12_14.py outcome; formula 3 is added there by hand")


if __name__ == "__main__":
    {"insample": insample, "outcome12_14": outcome12_14}[sys.argv[1]]()
