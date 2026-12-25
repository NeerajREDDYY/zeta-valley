"""Experiment 33, part 6: how good are the limits read off with the common curve?  A direct check.

    PYTHONPATH=src:experiments ./.venv/bin/python experiments/exp33d_limit_check.py

For cut-offs where large matrices are stored (largest size at least 10 times the last no-weight place N_1) the
limit of ln eps is taken DIRECTLY: the last stretch of the tail is a power law N^-p with p measured between 2.0 and
2.25 (printed below for every cut-off), so limit = value at the largest size - (fall from the second largest) /
((ratio of sizes)^p - 1), p = 2.1, and the range p = 1.95 to 2.25 as the error.
This is compared with the limit that the common curve gives from the three small sizes nearest z = 2.4, 3.5, 4.7
(the recipe used for the scan of experiment 33).  Outside values: Echt's upper values at c = 4, 6.25, 9.
Output: results/exp33/limit_check.txt, .json
"""
import json
import math
from fractions import Fraction

import numpy as np

import exp33_limits as lm        # runs the limits table once (prints it); we use its loaders and reference curves

ROOT = lm.ROOT
out = []


def pr(s=""):
    print(s, flush=True)
    out.append(s)


ECHT = {"4": math.log(7.5187e-13), "6.25": math.log(4.7414e-24), "9": math.log(2.470e-38)}
pr("")
pr("=" * 100)
pr("Direct check of the limits (exp33d).")
res = {}
for cs in ("4", "5", "6", "25/4", "7", "8", "9", "13"):
    cq = Fraction(cs)
    c = float(cq)
    pts, s1, ld4 = lm.load(cq)
    N1 = lm.n1(c)
    ns = sorted(pts)
    key = "%g" % c
    pr("")
    pr("c = %s (N_1 = %.1f); largest size %d (z = %.1f)" % (key, N1, ns[-1], ns[-1] / N1))
    # local power of the tail from consecutive triples of large sizes (ratio of sizes at least 1.3)
    lad = [ns[-1]]
    for n in reversed(ns[:-1]):
        if lad[-1] / n >= 1.3 and n / N1 > 3.0:
            lad.append(n)
    lad = lad[::-1]
    for i in range(len(lad) - 2):
        a, b, d = lad[i], lad[i + 1], lad[i + 2]
        va, vb, vd = pts[a][0], pts[b][0], pts[d][0]
        g = lambda p: (va - vb) / (vb - vd) - (a ** -p - b ** -p) / (b ** -p - d ** -p)
        lo, hi = 0.5, 6.0
        if g(lo) * g(hi) > 0:
            continue
        for _ in range(80):
            mid = 0.5 * (lo + hi)
            lo, hi = (mid, hi) if g(lo) * g(mid) > 0 else (lo, mid)
        p = 0.5 * (lo + hi)
        A = (vb - vd) / (b ** -p - d ** -p)
        pr("    sizes %5d %5d %5d (z = %5.1f to %5.1f): local power %.2f, limit %.6f" % (a, b, d, a / N1, d / N1, p, vd - A * d ** -p))
    direct = None
    if ns[-1] / N1 >= 10 and len(lad) >= 2:
        a, b = lad[-2], lad[-1]
        est = {p: pts[b][0] - (pts[a][0] - pts[b][0]) / ((b / a) ** p - 1.0) for p in (1.95, 2.1, 2.25)}
        direct = (est[2.1], est[2.25], est[1.95])
        pr("    DIRECT limit (sizes %d, %d; power 2.1, range 1.95 to 2.25): %.6f  (%.6f to %.6f)" % (a, b, direct[0], direct[2], direct[1]))
    # the scan recipe: three small sizes nearest z = 2.4, 3.5, 4.7, both reference curves
    small = sorted({min((n for n in ns if 1.6 < n / N1 < 6), key=lambda n: abs(n / N1 - z)) for z in (2.4, 3.5, 4.7)})
    lims = []
    for ref in (5, 8):
        if ref == cq:
            continue
        for i in range(len(small)):
            for j in range(i + 1, len(small)):
                a, b = small[i], small[j]
                fa, fb = lm.f(ref, a / N1), lm.f(ref, b / N1)
                X = (pts[a][0] - pts[b][0]) / (fa - fb)
                lims.append(pts[a][0] - X * fa)
    cc = float(np.median(lims))
    left = pts[small[-1]][0] - cc
    pr("    common curve from sizes %s (z = %s): limit %.6f (pairs %.6f to %.6f); left at the largest of them %.5f"
       % (small, ", ".join("%.1f" % (n / N1) for n in small), cc, min(lims), max(lims), left))
    row = {"N1": N1, "common_curve_limit": cc, "left": left}
    if direct:
        bias = cc - direct[0]
        pr("    common curve minus direct: %+.6f = %+.1f%% of what was left  (range %+.1f%% to %+.1f%%);  in rho: %+.2f%%"
           % (bias, 100 * bias / (pts[small[-1]][0] - direct[0]), 100 * (cc - direct[1]) / (pts[small[-1]][0] - direct[1]),
              100 * (cc - direct[2]) / (pts[small[-1]][0] - direct[2]), 100 * (math.exp(bias) - 1)))
        row.update({"direct_limit": direct[0], "direct_lo": direct[2], "direct_hi": direct[1], "bias": bias})
    if key in ECHT:
        pr("    Echt's upper value: %.6f;  our %s limit minus his: %+.6f" % (ECHT[key], "direct" if direct else "common-curve", (direct[0] if direct else cc) - ECHT[key]))
        row["echt"] = ECHT[key]
    res[key] = row
(ROOT / "exp33" / "limit_check.json").write_text(json.dumps(res, indent=1))
(ROOT / "exp33" / "limit_check.txt").write_text("\n".join(out) + "\n")
