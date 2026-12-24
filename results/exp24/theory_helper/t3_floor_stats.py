"""T3: beyond the turning point (12.6 < s < 16): do the measured coefficients and the prolate guess
agree in sign and size? Uses t3_compare.json (ring modes)."""
import json
import math

import numpy as np

HERE = "results/exp24/theory_helper"
C = json.load(open(HERE + "/t3_compare.json"))
print("   c   modes with 12.6<s<16   same sign meas/B   same sign meas/A   median |ln|G_meas/G_B||   median |ln|G_meas/G_A||")
for c in sorted(C, key=int):
    r = [x for x in C[c] if 12.6 < x["s"] < 16]
    n = len(r)
    sB = sum(1 for x in r if x["sm"] == x["sB"]); sA = sum(1 for x in r if x["sm"] == x["sA"])
    mB = np.median([abs(x["lm"] - x["lB"]) for x in r]); mA = np.median([abs(x["lm"] - x["lA"]) for x in r])
    print(" %3s        %4d              %4d (%.0f%%)        %4d (%.0f%%)          %.2f                     %.2f" % (
        c, n, sB, 100 * sB / n, sA, 100 * sA / n, mB, mA))
print()
print("smooth range: first ring mode where |ln G_meas - ln G_B - trend| > 0.05 (trend = running median of the previous 5 modes)")
for c in sorted(C, key=int):
    r = C[c]
    d = [x["lm"] - x["lB"] for x in r]
    hit = None
    for i in range(6, len(r)):
        if r[i]["sm"] < 0 or abs(d[i] - np.median(d[i - 5:i])) > 0.05:
            hit = r[i]
            break
    th = math.acos(min(1, hit["s"] / (4 * math.pi)))
    lam = 2 * math.pi * int(c) * (math.sin(th) - th * math.cos(th))
    print(" c = %3s: smooth up to s = %.2f (t = %.1f, %.3f x 4 pi c, Lambda = %.1f)" % (c, hit["s"], hit["t"], hit["s"] / (4 * math.pi), lam))
