"""Experiment 33, part 16: the whole wave from one formula (frequencies, phases and sizes; one common factor K).

    PYTHONPATH=src:experiments ./.venv/bin/python experiments/exp33p_wave_formula.py insample
    PYTHONPATH=src:experiments ./.venv/bin/python experiments/exp33p_wave_formula.py predict  zeta 10.125 11.875 0.125
    PYTHONPATH=src:experiments ./.venv/bin/python experiments/exp33p_wave_formula.py outcome [names]

W(d) = K * [ sum over prime powers q <= QMAX of   chi(q) a_q A(x*_q, d) cos(2 pi (d (q - 1/q) + phi(x*_q)))
           - sum over pairs q1 > q2 of            chi(q1) chi(q2) a_q1 a_q2 A(x*_r, d) cos(2 pi (d (r - 1/r) + phi(x*_r))) ],
r = q1/q2,  x* = (q + 1/q)/2,  a_q = 1/(m p^(m/2)) for q = p^m,
A(x, d) = (sqrt(2)/pi) / (sqrt(d) x (x^2 - 1)^(1/4)),   phi(x) = -C + (C + 1/4)(2/pi) arcsin(1/x) - r0 - 1/8   (F33.19).
Only pairs with r - 1/r >= 0.4 are kept (slower ones are taken out with the trend anyway, and the formula for A is
poor close to the end).  K = 0.70 (the common factor seen on four waves before this script was written); the
correlation with the measurement does not depend on K.
Output: results/exp33/wave_formula*.txt
"""
import json
import math
import sys
from pathlib import Path

import numpy as np

import exp33n_second_wave as sw
import exp33o_phase_law as ph

ROOT = Path(__file__).resolve().parents[1] / "results"
OUT = ROOT / "exp33"
K = 0.70
QMAX = 16
PP = {2: (2, 1), 3: (3, 1), 4: (2, 2), 5: (5, 1), 7: (7, 1), 8: (2, 3), 9: (3, 2), 11: (11, 1), 13: (13, 1), 16: (2, 4)}


def a_of(q):
    p, m = PP[q]
    return 1 / (m * p ** (m / 2.0))


def term(fam, r, d):
    cond, C, vals, rng = ph.FAM[fam]
    xs = (r + 1 / r) / 2
    r0 = np.arctan(math.pi / (2 * np.log(2 * cond * d * xs))) / (2 * math.pi)
    phi = -C + (C + 0.25) * (2 / math.pi) * math.asin(1 / xs) - r0 - 0.125
    A = (math.sqrt(2) / math.pi) / (np.sqrt(d) * xs * (xs * xs - 1) ** 0.25)
    return A * np.cos(2 * np.pi * (d * (r - 1 / r) + phi))


def formula(fam, d, pairs=True, qmax=QMAX):
    d = np.asarray(d, dtype=float)
    W = np.zeros(len(d))
    qs = [q for q in PP if q <= qmax and ph.chi(fam, q)]
    for q in qs:
        W += ph.chi(fam, q) * a_of(q) * term(fam, q, d)
    if pairs:
        for q1 in qs:
            for q2 in qs:
                if q1 > q2 and q1 / q2 - q2 / q1 >= 0.4:
                    W -= ph.chi(fam, q1) * ph.chi(fam, q2) * a_of(q1) * a_of(q2) * term(fam, q1 / q2, d)
    return K * W


def detr(d, v, order=3):
    x = (d - d.mean()) / (d.max() - d.min())
    return v - np.polyval(np.polyfit(x, v, order), x)


def measured(fam, lo=None, hi=None, inf=False):
    if fam == "zeta" and inf:
        lim = json.load(open(OUT / "limits.json"))
        cs = np.array(sorted(float(k) for k in lim if lo - 1e-9 <= float(k) <= hi + 1e-9 and abs(float(k) * 16 - round(float(k) * 16)) < 1e-9))
        return cs, np.log(np.array([lim["%g" % v]["rho_inf"] for v in cs]))
    rows = sw.zeta_rows(lo, hi) if fam == "zeta" else sw.char_rows(fam)
    return np.array([r[0] for r in rows]), np.array([r[1] for r in rows])


def compare(fam, lo=None, hi=None, inf=False):
    d, le = measured(fam, lo, hi, inf)
    y = detr(d, le)
    res = {}
    for name, kw in (("single waves only", {"pairs": False}), ("single + pair waves", {})):
        w = detr(d, formula(fam, d, **kw))
        res[name] = (float(np.corrcoef(w, y)[0, 1]), float(w.std()), float(y.std()),
                     float(1 - np.var(y - w) / np.var(y)), float(np.dot(w, y) / np.dot(w, w)))
    return d, y, res


if __name__ == "__main__":
    out = []

    def pr(s=""):
        print(s, flush=True)
        out.append(s)

    mode = sys.argv[1]
    if mode == "insample":
        pr("The formula against scans that were already read (NOT a blind test).  K = %.2f, prime powers up to %d." % (K, QMAX))
        for fam, lo, hi, inf in (("zeta", 4, 10, True), ("zeta", 4, 10, False), ("chi3", None, None, False), ("chi4", None, None, False)):
            d, y, res = compare(fam, lo, hi, inf)
            pr("%s%s: %d points" % (fam, " (infinite matrix, ln rho)" if inf else " (one matrix size, ln eps)", len(d)))
            for name, (cc, sw_, sy, ex, kbest) in res.items():
                pr("    %-20s correlation %.3f;  rms formula %.4f, measured %.4f;  explained with K = %.2f as it is: %.1f%%;  best factor on top of K: %.2f"
                   % (name + ":", cc, sw_, sy, K, 100 * ex, kbest))
        (OUT / "wave_formula_insample.txt").write_text("\n".join(out) + "\n")
    elif mode == "predict":
        fam, lo, hi, step = sys.argv[2], float(sys.argv[3]), float(sys.argv[4]), float(sys.argv[5])
        d = np.arange(lo, hi + 1e-9, step)
        w = formula(fam, d)
        pr("Formula for %s at %d cut-offs from %g to %g (before any trend is removed), K = %.2f:" % (fam, len(d), lo, hi, K))
        pr("   " + "  ".join("%g: %+.4f" % (a, b) for a, b in zip(d, w)))
        (OUT / ("wave_formula_prediction_%s.json" % fam)).write_text(json.dumps({"d": d.tolist(), "W": w.tolist(), "K": K, "QMAX": QMAX}, indent=1))
        (OUT / ("wave_formula_prediction_%s.txt" % fam)).write_text("\n".join(out) + "\n")
    else:
        names = sys.argv[2:]
        for fam in names:
            if fam == "zeta":
                d, y, res = compare("zeta", 4, 12, True)
                new = (d > 10.0001) & (np.abs(d - np.round(d)) > 1e-6)      # the 14 cut-offs of the new scan (11 and 12 were seen before)
                w = detr(d, formula("zeta", d))
                cc_new = float(np.corrcoef(w[new], y[new])[0, 1])
                pr("zeta, ln rho for an infinite matrix, c = 4 to 12 (%d points; %d NEW ones above 10):" % (len(d), int(new.sum())))
                pr("    correlation of the formula with the measurement on the NEW points only: %.3f   (all points: %.3f)" % (cc_new, res["single + pair waves"][0]))
                pr("    REGISTERED (at least 0.7 HELD, below 0.4 FAILED)  ->  %s" % ("HELD" if cc_new >= 0.7 else ("FAILED" if cc_new < 0.4 else "weak")))
            else:
                d, y, res = compare(fam)
                cc = res["single + pair waves"][0]
                pr("%s (%d points): correlation of the formula with the measured wave %.3f (single waves only: %.3f);  rms formula %.4f, measured %.4f"
                   % (fam, len(d), cc, res["single waves only"][0], res["single + pair waves"][1], res["single + pair waves"][2]))
                hi_, lo_ = (0.7, 0.4) if fam in ("chi7", "chi5") else (0.5, 0.25)
                pr("    REGISTERED (at least %.2f HELD, below %.2f FAILED)  ->  %s" % (hi_, lo_, "HELD" if cc >= hi_ else ("FAILED" if cc < lo_ else "weak")))
        (OUT / ("wave_formula_outcome_%s.txt" % "_".join(names))).write_text("\n".join(out) + "\n")
