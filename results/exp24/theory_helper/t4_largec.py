"""T4: the prolate guess at larger cut-offs (no Weil matrix needed): check of the two-term formula,
first sign change, and the mode count n* where the squared tail falls below eps = rho * delta_4."""
import json
import math
import sys

import mpmath as mp
import numpy as np
from scipy.interpolate import CubicSpline

sys.path.insert(0, "results/exp24/theory_helper")
from common import HERE, Xi

mp.mp.dps = 60
Xi0 = Xi(0)
S = [1, 2, 4, 6, 8, 10, 11, 11.5, 12]


def F(s):
    p = np.arcsin(np.minimum(np.asarray(s, float) / (4 * math.pi), 1.0))
    return 2 * math.pi * (np.cos(p) - 1 + p * np.sin(p))


def f1(s):
    p = np.arcsin(np.minimum(np.asarray(s, float) / (4 * math.pi), 1.0))
    return -4.5 * np.log(np.cos(p / 2)) - 0.5 * np.log(np.cos(p))


CONST = 26.5371
for c in [int(x) for x in sys.argv[1:]] or [50, 100, 200]:
    try:
        T = json.load(open(HERE / ("t3_c%d.json" % c)))
    except FileNotFoundError:
        print("c = %d: not ready" % c)
        continue
    sub = T["sub"]
    rows = [r for r in T["rows"] if r["j"] % sub == 0]
    L = mp.log(c)
    d4 = mp.mpf(T["delta4"])
    lead = (2 ** 14 * mp.sqrt(2) * mp.pi ** 5 / 3) * mp.mpf(c) ** 4.5 * mp.exp(-4 * mp.pi * c)
    b = [mp.mpf(r["B_re"]) for r in rows]
    s, lg = [], []
    first_neg = None
    for j in range(1, len(b)):
        t = 2 * mp.pi * j / L
        g = b[j] / b[0] / (Xi(t) / Xi0)
        if g <= 0:
            first_neg = float(t) / c
            break
        s.append(float(t) / c); lg.append(float(mp.log(g)))
    s = np.array(s); lg = np.array(lg)
    cs = CubicSpline(s, (lg - c * F(s) - f1(s)) * c)
    print("c = %d: delta_4 = %s  (delta_4 / Fuchs leading term = %.4f);  first negative ring mode of the prolate guess at s = %.3f (4 pi = 12.566)" % (
        c, mp.nstr(d4, 8), float(d4 / lead), first_neg))
    print("    c (ln G_B - c F - f1) at s = %s:  %s" % (S, "  ".join("%.4f" % float(cs(x)) for x in S if x < s[-1])))
    sq = [v * v for v in b]
    N = len(b) - 1
    norm = sq[0] + 2 * sum(sq[1:])
    tail = [mp.mpf(0)] * (N + 2)
    for j in range(N, 0, -1):
        tail[j] = tail[j + 1] + 2 * sq[j] / norm
    sN = float(2 * mp.pi * N / L) / c
    extra = CONST / sN * d4
    j4 = int(math.ceil(4 * math.pi * c * float(L) / (2 * math.pi)))
    print("    squared tail of the prolate guess beyond s = 4 pi:  T(4 pi)/delta_4 = %.2f" % float((tail[j4 + 1] + extra) / d4))
    for rho in (5, 7, 10, 12.3, 15, 19):
        eps = rho * d4
        nstar = max(j for j in range(1, N + 1) if tail[j] + extra > eps)
        print("    eps = %5.1f delta_4:  n* = %5d   n*/(2 c ln c) = %.4f   height = %.4f x 4 pi c" % (
            rho, nstar, nstar / (2 * c * math.log(c)), float(2 * mp.pi * nstar / L) / (4 * math.pi * c)))
