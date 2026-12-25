"""Experiment 33, part 35: bends below 5, 6, 7 with the pair waves added (Moebius weights, denominators up to 30).

    PYTHONPATH=src:experiments ./.venv/bin/python experiments/exp33zj_bends_with_pairs.py

EXPLORATION AFTER THE OUTCOMES of F33.41 and F33.44. Singles: every whole number n, weight 1/sqrt(n). Pairs: n > m, m squarefree,
no common factor, r = n/m up to 600, r - 1/r at least 0.4, weight mu(m)/sqrt(n m). Printed per window: correlation below m /
size ratio measured : law below m / the same on the last 4 steps. Output is printed only (copied into results/exp33/bends_with_pairs.txt).
"""
import json, math, sys
from pathlib import Path
import numpy as np

import exp33p_wave_formula as wf
from exp33zg_chirp import corr, d2, grid
from exp33zi_bend_weights import factor
OUT = Path("results/exp33")
res = json.load(open(OUT / "bends.json"))
RMAX = 600
def mu(m):
    f = factor(m)
    if any(k > 1 for k in f.values()): return 0
    return (-1) ** len(f)
def ll_sum(c, mmax):
    W = np.zeros(len(c))
    for m in range(1, mmax + 1):
        mm = mu(m) if m > 1 else 1
        if mm == 0: continue
        n = np.arange(m + 1, RMAX * m + 1)
        n = n[np.gcd(n, m) == 1]
        r = n / m
        keep = (r - 1 / r) >= 0.4
        n = n[keep]; r = r[keep]
        xs = (r + 1 / r) / 2
        for i, cc in enumerate(c):
            r0 = np.arctan(math.pi / (2 * np.log(2 * cc * xs))) / (2 * math.pi)
            phi = -0.875 + (0.875 + 0.25) * (2 / math.pi) * np.arcsin(1 / xs) - r0 - 0.125
            A = (math.sqrt(2) / math.pi) / (np.sqrt(cc) * xs * (xs * xs - 1) ** 0.25)
            W[i] += mm * np.sum(A * np.cos(2 * np.pi * (cc * (r - 1 / r) + phi)) / np.sqrt(n * m))
    return W
# check against wf.term for a single
c = grid(5)
chk = sum(wf.term("zeta", n, c) / np.sqrt(n) for n in range(2, 601))
print("check singles (max diff):", np.abs(ll_sum(c, 1) - chk).max())
for mmax in (1, 2, 3, 6, 10, 30):
    line = "pairs with denominators up to %2d:" % mmax
    for m in (5, 6, 7):
        c = grid(m)
        rows = sorted((v["j"], v["ln_eps"]) for v in res.values() if v["m"] == m)
        v = np.array([r[1] for r in rows]); cc = c[1:-1]
        m2 = d2(v, 1 / 64); a = m2 - np.polyval(np.polyfit(cc, m2, 1), cc)
        w2 = d2(ll_sum(c, mmax), 1 / 64); b = w2 - np.polyval(np.polyfit(cc, w2, 1), cc)
        lo = cc < m - 1e-9; last = (cc > m - 4.5 / 64) & lo
        line += "   m = %d: %+.3f / %.2f / %.2f" % (m, corr(a[lo], b[lo]), a[lo].std() / b[lo].std(), np.abs(a[last]).mean() / np.abs(b[last]).mean())
        if mmax == 30:
            print("   m = %d law+pairs: %s" % (m, "  ".join("%+5.0f" % x for x in w2[5:24])))
            print("   m = %d measured:  %s" % (m, "  ".join("%+5.0f" % x for x in m2[5:24])))
    print(line)
