"""Experiment 33, part 32: the law summed over ALL whole numbers, against the curvature of the measured curve.

    PYTHONPATH=src:experiments ./.venv/bin/python experiments/exp33zg_chirp.py stored
    PYTHONPATH=src:experiments ./.venv/bin/python experiments/exp33zg_chirp.py predict      (windows near 5, 6, 7; reads no data)
    PYTHONPATH=src:experiments ./.venv/bin/python experiments/exp33zg_chirp.py outcome

If every whole number n makes a wave with the rhythm n - 1/n and the weight 1/sqrt(n), the waves of the large n all
come into step just below a whole-number cut-off m: stationary phase in n gives a term that swings like
cos(4 pi sqrt(m (m - c)) + const) for c below m, faster and faster as c comes up to m, and nothing of the kind above m.
Here: W(c) = sum over n = 2..NMAX of (1/sqrt n) A(x*_n, c) cos(2 pi (c (n - 1/n) + phi_n)) (exp33p term, no factor),
its second difference on the grid of the data, compared with the second difference of the measured ln eps.
Output: results/exp33/chirp_stored.txt, chirp_prediction.json, chirp_outcome.txt
"""
import json
import sys
from pathlib import Path

import numpy as np

import exp33p_wave_formula as wf

OUT = Path(__file__).resolve().parents[1] / "results" / "exp33"
NMAX = 600


def law_sum(c, nmax=NMAX, nmin=2):
    c = np.asarray(c, dtype=float)
    W = np.zeros(len(c))
    for n in range(nmin, nmax + 1):
        W += wf.term("zeta", n, c) / np.sqrt(n)
    return W


def d2(v, h):
    return (v[2:] - 2 * v[1:-1] + v[:-2]) / h ** 2


def corr(a, b):
    return float(np.corrcoef(a, b)[0, 1])


def stored():
    out = []

    def pr(s=""):
        out.append(s)
        print(s)

    rows = []
    for line in open(OUT / "small_cutoffs.txt"):
        t = line.split()
        if len(t) == 7 and t[0][0].isdigit():
            rows.append((float(t[0]), float(t[1])))
    c = np.array([r[0] for r in rows]); v = np.array([r[1] for r in rows])
    m2 = d2(v, 1 / 32); cc = c[1:-1]
    pr("zeta, small scan (size 180, step 1/32; read before, so NOT blind): curvature of ln eps against the curvature of the law summed over all whole numbers")
    for nmax in (5, 16, 100, NMAX):
        w2 = d2(law_sum(c, nmax), 1 / 32)
        cells = []
        for lo, hi in ((1.5, 4), (1.75, 2.1), (2.7, 3.1), (3.7, 4.0), (2.1, 2.7), (3.1, 3.7)):
            m = (cc >= lo - 1e-9) & (cc <= hi + 1e-9)
            # a straight line is taken out of both (the smooth trend of ln eps has a curvature of its own)
            a = m2[m] - np.polyval(np.polyfit(cc[m], m2[m], 1), cc[m]); b = w2[m] - np.polyval(np.polyfit(cc[m], w2[m], 1), cc[m])
            cells.append("c = %g to %g: %+.3f (size ratio %.2f)" % (lo, hi, corr(a, b), a.std() / b.std()))
        pr("   numbers 2 to %3d:  %s" % (nmax, ";  ".join(cells)))
    w2 = d2(law_sum(c), 1 / 32)
    for m0 in (2, 3, 4):
        sel = (cc >= m0 - 0.16) & (cc <= m0 + 0.07)
        pr("   near %d:  measured  %s" % (m0, "  ".join("%+5.0f" % x for x in m2[sel])))
        pr("            law sum   %s" % "  ".join("%+5.0f" % x for x in w2[sel]))
    (OUT / "chirp_stored.txt").write_text("\n".join(out) + "\n")


def grid(m):
    return np.array([m + j / 64 for j in range(-18, 11)])


def predict():
    res = {}
    for m in (5, 6, 7):
        c = grid(m)
        res[str(m)] = {"c": c.tolist(), "law_d2": d2(law_sum(c), 1 / 64).tolist()}
        print("m = %d: curvature of the law sum from m - 12/64 to m + 6/64:  %s" % (m, "  ".join("%+.0f" % x for x in d2(law_sum(c), 1 / 64)[5:24])))
    (OUT / "chirp_prediction.json").write_text(json.dumps(res, indent=1))


def outcome():
    res = json.load(open(OUT / "bends.json"))
    pred = json.load(open(OUT / "chirp_prediction.json"))
    out = []

    def pr(s=""):
        out.append(s)
        print(s)

    pr("zeta near the cut-offs 5, 6, 7 (size 240, step 1/64): curvature of the measured ln eps against the curvature of the law summed over the whole numbers 2 to %d" % NMAX)
    for m in (5, 6, 7):
        rows = sorted((v["j"], v["ln_eps"]) for v in res.values() if v["m"] == m)
        if len(rows) < 29:
            pr("   m = %d: only %d of 29 cut-offs yet" % (m, len(rows)))
            continue
        v = np.array([r[1] for r in rows]); c = grid(m)
        m2 = d2(v, 1 / 64); w2 = np.array(pred[str(m)]["law_d2"]); cc = c[1:-1]
        a = m2 - np.polyval(np.polyfit(cc, m2, 1), cc); b = w2 - np.polyval(np.polyfit(cc, w2, 1), cc)
        lo = cc < m - 1e-9
        pr("   m = %d: correlation on the whole window %+.3f; on the part below m %+.3f; size ratio measured / law %.2f" % (m, corr(a, b), corr(a[lo], b[lo]), a.std() / b.std()))
        pr("        measured  %s" % "  ".join("%+5.0f" % x for x in m2[5:24]))
        pr("        law sum   %s" % "  ".join("%+5.0f" % x for x in w2[5:24]))
    (OUT / "chirp_outcome.txt").write_text("\n".join(out) + "\n")


if __name__ == "__main__":
    {"stored": stored, "predict": predict, "outcome": outcome}[sys.argv[1]]()
