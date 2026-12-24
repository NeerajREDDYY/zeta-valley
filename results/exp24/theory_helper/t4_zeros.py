"""T4 (i): up to which height does the Weil ground state reproduce the zeta zeros?

Input: full-precision ground states written by t1_extraN.py (files extraN_c{c}_N{N}.json).
For every true zero g_k the nearest zero of S(z) = xi_0/z + sum_n xi_n 2 z/(z^2 - t_n^2) is found by
Newton steps from g_k. A zero is "right" if the error is below 1% of the mean gap 2 pi / ln(g/2 pi)
(the rule of experiment 18). Reported: height of the last right zero before the first miss.

Prediction tested (see report): t_z = 4 pi c cos(theta), with 2 pi c (sin theta - theta cos theta) = Lambda.
"""
import json
import math
import sys

import mpmath as mp
from scipy.optimize import brentq

HERE = "results/exp24/theory_helper"
ZEROS = "data/zeros_3000.txt"
zeros = [line.split()[1] for line in open(ZEROS) if line.strip() and not line.startswith("#")]


def theta_of(c, lam):
    g = 2 * math.pi * c
    f = lambda th: g * (math.sin(th) - th * math.cos(th)) - lam
    return brentq(f, 1e-9, math.pi / 2) if f(math.pi / 2) > 0 else math.pi / 2


def lam_of(c, t):
    g = 2 * math.pi * c
    th = math.acos(min(1.0, t / (2 * g)))
    return g * (math.sin(th) - th * math.cos(th))


jobs = [(5, 240), (8, 240), (13, 240), (20, 240), (30, 280), (40, 400), (50, 520)]
out = {}
for c, N in jobs:
    try:
        d = json.load(open(HERE + "/extraN_c%d_N%d.json" % (c, N)))
    except FileNotFoundError:
        print("c = %d: file missing" % c)
        continue
    digits = max(len(x) for x in d["xi"][:3]) - 5
    mp.mp.dps = digits
    xi = [mp.mpf(x) for x in d["xi"]]
    L = mp.log(c)
    tn = [2 * mp.pi * n / L for n in range(len(xi))]
    tn2 = [t * t for t in tn]

    def S(z):
        tot = xi[0] / z
        z2 = z * z
        for n in range(1, len(xi)):
            tot += xi[n] * 2 * z / (z2 - tn2[n])
        return tot

    last_good, first_bad, recs = None, None, []
    for k, gz in enumerate(zeros):
        g = mp.mpf(gz)
        if g > 4.4 * math.pi * c:
            break
        gap = 2 * mp.pi / mp.log(g / (2 * mp.pi))
        z = g
        ok = True
        for _ in range(4):
            h = gap * mp.mpf(10) ** -12
            f0 = S(z)
            df = (S(z + h) - S(z - h)) / (2 * h)
            step = f0 / df
            if abs(step) > gap:
                ok = False
                break
            z = z - step
        err = abs(z - g) / gap if ok else mp.mpf(1)
        recs.append((float(g), float(mp.log10(err + mp.mpf(10) ** -300))))
        if err < mp.mpf("0.01") and first_bad is None:
            last_good = (k + 1, float(g))
        elif first_bad is None:
            first_bad = (k + 1, float(g))
    out[c] = {"N": N, "last_good": last_good, "first_bad": first_bad, "recs": recs}
    tg = last_good[1]
    print("c = %2d N = %4d: zeros right up to number %d, height %.1f = %.3f x 2 pi c = %.4f x 4 pi c ; first miss at %.1f ; Lambda(height) = %.2f" % (
        c, N, last_good[0], tg, tg / (2 * math.pi * c), tg / (4 * math.pi * c), first_bad[1] if first_bad else float("nan"),
        lam_of(c, tg)), flush=True)
    # how the error grows: height where error first exceeds 1e-20, 1e-10, 1e-6, 1e-2 of a gap
    line = "        error first above 10^-k of a gap at s = t/c: "
    for kk in (40, 20, 10, 6, 2):
        hit = next((g for g, e in recs if e > -kk), None)
        line += " k=%d: %s (Lambda %.1f) " % (kk, "%.2f" % (hit / c) if hit else "-", lam_of(c, hit) if hit else float("nan"))
    print(line)
json.dump(out, open(HERE + "/t4_zeros.json", "w"))
print()
print("prediction t_z = 4 pi c cos(theta), 2 pi c (sin theta - theta cos theta) = Lambda:")
for lam in (2.0, 3.0, 4.0):
    print("  Lambda = %.1f: " % lam + "  ".join("c=%d: %.1f (%.3f x 2 pi c)" % (
        c, 4 * math.pi * c * math.cos(theta_of(c, lam)), 2 * math.cos(theta_of(c, lam))) for c, _ in jobs + [(100, 0), (250, 0)]))
