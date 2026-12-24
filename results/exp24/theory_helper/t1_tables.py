"""T1 tables: phi_c(s) = (1/c) ln G_c(s c); first sign change; comparison with the candidate
F(s) = 2 pi (cos p - 1 + p sin p), sin p = s / (4 pi)."""
import json
import math
import sys

import numpy as np
from scipy.interpolate import CubicSpline

HERE = "results/exp24/theory_helper"
G = json.load(open(HERE + "/t1_G.json"))


def F(s):
    u = np.minimum(np.asarray(s, float) / (4 * math.pi), 1.0)
    p = np.arcsin(u)
    return 2 * math.pi * (np.cos(p) - 1 + p * np.sin(p))


S = [1, 2, 4, 6, 8, 10, 11, 12]
keys = {}
for k in G:
    c, N = map(int, k.split("_"))
    keys.setdefault(c, []).append(N)
print("phi_c(s) = ln G_c(s c) / c   (largest N; value in brackets = smaller N where it differs)")
print("   c     N  " + "".join("   s=%-7g" % s for s in S) + "  first s with G<0   (t)   s where |xi_j| is smallest")
rows = {}
for c in sorted(keys):
    for N in sorted(keys[c]):
        r = G["%d_%d" % (c, N)]
        t = np.array(r["t"]); sg = np.array(r["sign"]); lg = np.array(r["lnabsG"])
        s = t / c
        neg = np.where(sg < 0)[0]
        jneg = neg[0] if len(neg) else len(s)
        cs = CubicSpline(s[:jneg], lg[:jneg] / s[:jneg] ** 2 / c)
        vals = [float(cs(x) * x * x) if x <= s[jneg - 1] else float("nan") for x in S]
        lx = np.array(r["lnabs_xi"])
        jmin = int(np.argmin(lx))
        rows[(c, N)] = vals
        print("%4d %5d  " % (c, N) + "".join(" %10.5f" % v for v in vals) +
              "   %8.3f  (%7.1f)   %8.3f   ln|xi|min=%.1f  0.5 ln eps=%.1f" % (
                  s[jneg] if jneg < len(s) else float("nan"), t[jneg] if jneg < len(s) else float("nan"),
                  s[jmin], lx[jmin], 0.5 * math.log(float(r["eps"]))))
print("F(s) candidate  " + "".join(" %10.5f" % v for v in F(S)))
print("s^2/(16 pi)     " + "".join(" %10.5f" % (x * x / 16 / math.pi) for x in S))
print()
print("c * (phi_c(s) - F(s)) = ln G - c F   (the O(1) part), largest N")
for c in sorted(keys):
    N = max(keys[c])
    print("%4d %5d  " % (c, N) + "".join(" %10.5f" % (c * (v - f)) for v, f in zip(rows[(c, N)], F(S))))
