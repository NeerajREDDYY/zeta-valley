"""T4 (ii): the neglected squared tail of the eigenvector, T(n) = 2 sum_{j>n} xi_j^2 / sum_all xi_j^2,
against the smallest eigenvalue eps and the leakage delta_4.

Floor law derived in the report (boundary term of the window function, s > 4 pi):
    T(s) = (8 a4^2 / (K2 s)) delta_4,  a4^2 = 3 / 2^5.5,  K2 = int k(u)^2 du/u  (k = Riemann's kernel E(h)).
"""
import json
import math
import sys

import mpmath as mp
import numpy as np

sys.path.insert(0, "results/exp24/theory_helper")
from common import HERE, load_runs

mp.mp.dps = 40


def k_riemann(v):
    u = mp.exp(v)
    tot = mp.mpf(0)
    for n in range(1, 40):
        x = n * u
        term = (mp.pi / 2) * x * x * (2 * mp.pi * x * x - 3) * mp.exp(-mp.pi * x * x)
        tot += term
        if n > 3 and abs(term) < mp.mpf(10) ** -45:
            break
    return mp.sqrt(u) * tot


K2 = 2 * mp.quad(lambda v: k_riemann(v) ** 2, [0, 0.5, 1, 2, 4])
K1 = 2 * mp.quad(lambda v: k_riemann(v), [0, 0.5, 1, 2, 4])
a4sq = 3 / mp.mpf(2) ** 5.5
CONST = float(8 * a4sq / K2)
print("K2 = int k^2 dv = %s   int k dv = %s  (Xi(0)/... check: 4 int k = %s)" % (mp.nstr(K2, 12), mp.nstr(K1, 12), mp.nstr(4 * K1, 12)))
print("floor constant 8 a4^2 / K2 = %.4f ; at s = 4 pi the floor tail is %.3f delta_4" % (CONST, CONST / (4 * math.pi)))

runs = load_runs()
print()
print("   c     N   eps/delta_4 | count n* (T<eps)  s*      s*/4pi  n*/(2 c ln c) | T(4pi)/eps | T(s)/delta_4 / (1/s - 1/s_N) at s = 13, 14, 16, 20, 30   [law: %.2f]" % CONST)
for c in sorted(runs):
    T3 = json.load(open(HERE / ("t3_c%d.json" % c)))
    d4 = mp.mpf(T3["delta4"])
    for N in sorted(runs[c]):
        d = runs[c][N]
        xi, L, eps = d["xi"], d["L"], d["eps"]
        sq = [v * v for v in xi]
        norm = sq[0] + 2 * sum(sq[1:])
        tail = [mp.mpf(0)] * (N + 2)
        for j in range(N, 0, -1):
            tail[j] = tail[j + 1] + 2 * sq[j] / norm      # tail[j] = 2 sum_{i>=j}
        nstar = max(j for j in range(1, N + 1) if tail[j] > eps)
        sN = float(2 * mp.pi * N / L) / c
        def T_at(s):
            j = int(math.ceil(s * c * float(L) / (2 * math.pi)))
            return (tail[j + 1], float(2 * mp.pi * j / L) / c) if j < N else (None, None)
        vals = []
        for s in (13, 14, 16, 20, 30):
            Tv, sj = T_at(s)
            vals.append(float(Tv / d4) / (1 / sj - 1 / sN) if Tv is not None and sj < 0.8 * sN else float("nan"))
        T4pi, _ = T_at(4 * math.pi)
        sstar = float(2 * mp.pi * nstar / L) / c
        print("%4d %5d   %8.3f   |   %5d         %7.3f  %6.3f   %6.3f     |  %8.3f  | %s" % (
            c, N, float(eps / d4), nstar, sstar, sstar / (4 * math.pi), nstar / (2 * c * math.log(c)),
            float(T4pi / eps) if T4pi is not None else float("nan"), "  ".join("%7.2f" % v for v in vals)))
print()
print("same for the prolate guess (model B, modes up to s = 16 only), with the measured eps")
for c in sorted(runs):
    T3 = json.load(open(HERE / ("t3_c%d.json" % c)))
    d4 = mp.mpf(T3["delta4"])
    sub = T3["sub"]
    rows = [r for r in T3["rows"] if r["j"] % sub == 0]
    b = [mp.mpf(r["B_re"]) for r in rows]
    N = len(b) - 1
    L = mp.log(c)
    eps = runs[c][max(runs[c])]["eps"]
    sq = [v * v for v in b]
    norm = sq[0] + 2 * sum(sq[1:])
    tail = [mp.mpf(0)] * (N + 2)
    for j in range(N, 0, -1):
        tail[j] = tail[j + 1] + 2 * sq[j] / norm
    sN = float(2 * mp.pi * N / L) / c
    vals = []
    for s in (12.6, 13, 13.5, 14):
        j = int(math.ceil(s * c * float(L) / (2 * math.pi)))
        sj = float(2 * mp.pi * j / L) / c
        vals.append(float(tail[j + 1] / d4) / (1 / sj - 1 / sN))
    # count with the floor beyond s_N added by the law
    extra = CONST / sN * d4
    nstar = max(j for j in range(1, N + 1) if tail[j] + extra > eps)
    print("%4d  n* = %5d  n*/(2 c ln c) = %.3f |  T(s)/delta_4/(1/s-1/s_N) at s = 12.6, 13, 13.5, 14: %s" % (
        c, nstar, nstar / (2 * c * math.log(c)), "  ".join("%7.2f" % v for v in vals)))
