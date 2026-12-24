"""Experiment 28b: two closed forms tested on the numbers stored by experiment 28.

Run (one second):

    PYTHONPATH=src ./.venv/bin/python experiments/exp28b_closed_form.py

Input: results/exp28/summary.json.  Output: results/exp28/closed_form_check.json and a printed table.

(a) Where the lowest eigenvalue comes from.  By the sum rule the lowest eigenvalue eps is the sum of
    F(gamma)^2 over the zeta zeros.  Claim: the share carried by the zeros below the height t is
        (2/pi) arcsec( t / (4 pi c) )     for t > 4 pi c,    and nothing below 4 pi c.
    So two thirds come from the zeros between 4 pi c and 8 pi c and one third from above.
(b) The constant of the zero-error law.  Experiment 28 proved C_k = I_k + T_k, where T_k is a sum
    over the other zeros.  With (a) the sum becomes an integral that can be done:
        T_k = 1/sqrt(1 - x_k^2) - 1,      x_k = gamma_k / (4 pi c).
    So C_k = I_k + 1/sqrt(1 - x_k^2) - 1, and I_k tends to 1 for zeros that are not the lowest ones.

Reason (heuristic, FINDINGS F29.7 and F28.8): above 4 pi c the transform F is a plain wave whose
squared size falls like 1/sinh(2w), x = cosh w; if the zeros sample it evenly in t, the share in dw
is (2/pi) dw / cosh w, which is the arcsec law.
"""
import json
import math
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
s = json.loads((ROOT / "results" / "exp28" / "summary.json").read_text())
out = {"a_share_below_x": {}, "b_constant": {}}
cs = ("5", "8", "13", "20", "30", "40", "50")

xs = s["A_curve_x"]
law = [(2 / math.pi) * math.acos(1 / x) if x > 1 else 0.0 for x in xs]
print("(a) share of eps carried by the zeros below x * 4 pi c")
print("   x:           " + " ".join("%6.2f" % v for v in xs))
print("   arcsec law   " + " ".join("%6.3f" % v for v in law))
for c in cs:
    cur = s["A_curve_share_below_x"][c]
    worst = max(abs(a - b) for a, b, x in zip(cur, law, xs) if x >= 1.5)
    out["a_share_below_x"][c] = {"x": xs, "measured": cur, "law": law, "worst_difference_x_from_1.5": worst, "share_below_4pic": s["A"][c]["share_below_4pic"]}
    print("   c=%2s         " % c + " ".join("%6.3f" % v for v in cur) + "   worst difference for x >= 1.5: %.3f" % worst)

print("\n(b) T_k against 1/sqrt(1-x^2) - 1 and C_k against I_k + 1/sqrt(1-x^2) - 1, every zero below 4 pi c")
bins = ((0, .3), (.3, .5), (.5, .7), (.7, .8), (.8, .9), (.9, .95))
print("  c  zeros | median of T/formula for x in " + "  ".join("%.1f-%.2f" % b for b in bins) + " | worst |C/(I+formula) - 1| for x < 0.5, 0.7, 0.8, 0.9")
for c in cs:
    rows = s["B"][c]["rows"]
    x = np.array([float(r["x"]) for r in rows]); T = np.array([float(r["T"]) for r in rows])
    I = np.array([float(r["I"]) for r in rows]); C = np.array([float(r["C_exact"]) for r in rows])
    ok = x < 0.999
    x, T, I, C = x[ok], T[ok], I[ok], C[ok]
    f = 1 / np.sqrt(1 - x * x) - 1
    med = [float(np.median(T[(x >= lo) & (x < hi)] / f[(x >= lo) & (x < hi)])) if ((x >= lo) & (x < hi)).sum() else None for lo, hi in bins]
    worst = [float(np.max(np.abs(C[x < hi] / (I[x < hi] + f[x < hi]) - 1))) if (x < hi).sum() else None for hi in (0.5, 0.7, 0.8, 0.9)]
    out["b_constant"][c] = {"zeros": int(len(x)), "median_T_over_formula": dict(zip(["%g-%g" % b for b in bins], med)),
                            "worst_relative_error_of_C": dict(zip(["x<0.5", "x<0.7", "x<0.8", "x<0.9"], worst))}
    print(" %2s  %5d | %s | %s" % (c, len(x), "  ".join("%8.3f" % v if v is not None else "     -  " for v in med), "  ".join("%.4f" % v for v in worst)))
(ROOT / "results" / "exp28" / "closed_form_check.json").write_text(json.dumps(out, indent=1))
print("\nwrote results/exp28/closed_form_check.json")
