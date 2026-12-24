"""T1: extract F(s) = A2 s^2 + A4 s^4 + ... from the stored data alone (no theory input),
and repeat the old (b, q) fit for the measured data and for the prolate guess."""
import json
import math
import sys

import mpmath as mp
import numpy as np

HERE = "results/exp24/theory_helper"
G = json.load(open(HERE + "/t1_G.json"))
CMP = json.load(open(HERE + "/t3_compare.json"))

keys = {}
for k in G:
    c, N = map(int, k.split("_"))
    keys.setdefault(c, []).append(N)

print("theory: A2 = 1/(16 pi) = %.7f   A4 = 1/(3072 pi^3) = %.4e   A6 = 1/(163840 pi^5) = %.3e" % (
    1 / (16 * math.pi), 1 / (3072 * math.pi ** 3), 1 / (163840 * math.pi ** 5)))
print()
print("fit of ln G / c = A2 s^2 + A4 s^4 + A6 s^6 + A8 s^8 on s <= smax (largest N)")
res = {}
for smax in (6.0, 8.0):
    print(" smax = %g" % smax)
    for c in sorted(keys):
        N = max(keys[c])
        r = G["%d_%d" % (c, N)]
        s = np.array(r["t"]) / c
        y = np.array(r["lnabsG"]) / c
        sel = s <= smax
        if sel.sum() < 6:
            continue
        A = np.vstack([s[sel] ** 2, s[sel] ** 4, s[sel] ** 6, s[sel] ** 8]).T
        co = np.linalg.lstsq(A / s[sel][:, None] ** 2, y[sel] / s[sel] ** 2, rcond=None)[0]
        res[(smax, c)] = co
        print("   c = %2d  points %3d   A2 = %.7f   A4 = %.4e   A6 = %.2e" % (c, sel.sum(), co[0], co[1], co[2]))
    cs = np.array([c for c in sorted(keys) if (smax, c) in res and c >= 13], float)
    for idx, name, th in ((0, "A2", 1 / (16 * math.pi)), (1, "A4", 1 / (3072 * math.pi ** 3))):
        v = np.array([res[(smax, int(c))][idx] for c in cs])
        # extrapolation in 1/c: linear through all, and through the last three
        p_all = np.polyfit(1 / cs, v, 1)
        p_last = np.polyfit(1 / cs[-3:], v[-3:], 1)
        p_quad = np.polyfit(1 / cs, v, 2)
        print("   %s: c -> infinity:  %.7g (linear, c >= 13)  %.7g (linear, last three)  %.7g (quadratic)   theory %.7g ;  slope in 1/c: %.5g" % (
            name, p_all[1], p_last[1], p_quad[2], th, p_all[0]))
print("   theory for the 1/c slope of A2: prolate part 13/(256 pi^2) = %.6f, plus kappa_c (measured minus prolate, about 3e-4 to 1e-3)" % (
    13 / (256 * math.pi ** 2)))
print()
print("old fit  ln G = b x + q x^2  (x = t^2/(16 pi c), x < 4):  measured  |  prolate guess (model B)  | theory: b - 1 = 13/(16 pi c) = 0.2586/c (prolate part), q = 1/(12 pi c) = 0.02653/c")
for c in sorted(keys):
    rec = CMP[str(c)]
    t = np.array([r["t"] for r in rec]); lm = np.array([r["lm"] for r in rec]); lB = np.array([r["lB"] for r in rec])
    x = t ** 2 / (16 * math.pi * c)
    sel = x < 4
    A = np.vstack([x[sel], x[sel] ** 2]).T
    bm, qm = np.linalg.lstsq(A, lm[sel], rcond=None)[0]
    bB, qB = np.linalg.lstsq(A, lB[sel], rcond=None)[0]
    print("   c = %2d   measured: (b-1) c = %.4f  q c = %.4f   |  prolate guess: (b-1) c = %.4f  q c = %.4f" % (
        c, (bm - 1) * c, qm * c, (bB - 1) * c, qB * c))
