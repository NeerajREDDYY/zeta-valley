"""Experiment 28d (copy of results/exp24/theory_helper/t4_acl_check.py with the closed form of C_k, FINDINGS F28.8, switched on by CLOSED = True).

T4 (i): test of the zero-error law against numbers PUBLISHED by Andrews, Connes, La Gatta
(arXiv:2611.13129, Section 7.3; cut-off lambda^2 = 250, N = 4000), which we did not compute.

Law (derived in the report):
    t_j - g_j = 16 K2 eps C_j / ( g_j G(g_j)^2 Xi'(g_j)^2 ),
    G = exp(c F(s) + f1(s)),  s = g_j / c,  K2 = int k^2 du/u = 0.0199845,
    C_j = 1 + <t^2>/g_j^2  (+ a term that grows near 4 pi c, not included here).
Published values used: -log10 eps = 1345.94 (N = 4000);  digits of agreement D_j = -log10|t_j - g_j|:
    D_1 = 1341.86 (t_1 - g_1 = 1.39e-1342), D_200 = 1099.48 (3.31e-1100),
    D_649 = 749.07, D_1000 = 535.23, D_1700 = 213.96, "about 12" at t = 3000, "about 6" at t = 3050.
Also the table D_10 = 1320.69, D_50 = 1261.17, D_100 = 1200.94, D_150 = 1148.52 (N = 4000 column).
"""
import math
import sys

import mpmath as mp

sys.path.insert(0, "results/exp24/theory_helper")
from common import Xi

mp.mp.dps = 50
ZEROS = "data/zeros_3000.txt"
zeros = [mp.mpf(line.split()[1]) for line in open(ZEROS) if line.strip() and not line.startswith("#")]


def k_riemann(v, der=False):
    u = mp.exp(v)
    f = lambda vv: mp.sqrt(mp.exp(vv)) * mp.nsum(
        lambda n: (mp.pi / 2) * (n * mp.exp(vv)) ** 2 * (2 * mp.pi * (n * mp.exp(vv)) ** 2 - 3) * mp.exp(-mp.pi * (n * mp.exp(vv)) ** 2),
        [1, mp.inf])
    return mp.diff(f, v) if der else f(v)


mp.mp.dps = 25
K2 = 2 * mp.quad(lambda v: k_riemann(v) ** 2, [0, 0.5, 1, 2, 4])
T2 = 2 * mp.quad(lambda v: k_riemann(v, True) ** 2, [0, 0.5, 1, 2, 4]) / K2
mp.mp.dps = 50
print("K2 = %s   16 K2 = %s   <t^2> = %s" % (mp.nstr(K2, 10), mp.nstr(16 * K2, 8), mp.nstr(T2, 8)))


def F(s):
    p = math.asin(s / (4 * math.pi))
    return 2 * math.pi * (math.cos(p) - 1 + p * math.sin(p))


def f1(s):
    p = math.asin(s / (4 * math.pi))
    return -4.5 * math.log(math.cos(p / 2)) - 0.5 * math.log(math.cos(p))


def dXi(g):
    h = mp.mpf(10) ** -20
    return (Xi(g + h, 60) - Xi(g - h, 60)) / (2 * h)


def predict(c, log10eps, j, gauss=False):
    g = zeros[j - 1]
    s = float(g) / c
    lnG = float(g) ** 2 / (16 * math.pi * c) if gauss else c * F(s) + f1(s)
    x = float(g) / (4 * math.pi * c); C = 1 + float(T2) / float(g) ** 2 + (1 / math.sqrt(1 - x * x) - 1 if CLOSED else 0.0)
    D = -log10eps - math.log10(16 * float(K2)) + math.log10(float(g)) + 2 * lnG / math.log(10) \
        + 2 * float(mp.log10(abs(dXi(g)))) - math.log10(C)
    return float(g), s, D


CLOSED = True
c = 250
log10eps = -1345.94
pub = {1: 1341.86, 10: 1320.69, 50: 1261.17, 100: 1200.94, 150: 1148.52, 200: 1099.48, 649: 749.07, 1000: 535.23, 1700: 213.96}
print("cut-off 250, N = 4000 (published values of ACL)")
print("    j       g_j       s     D published   D law (F, f1)   difference |  D with plain Gauss factor   D with no factor G")
for j, Dp in pub.items():
    g, s, D = predict(c, log10eps, j)
    _, _, Dg = predict(c, log10eps, j, gauss=True)
    D0 = D - 2 * (c * F(s) + f1(s)) / math.log(10)
    print(" %5d  %9.3f  %6.3f   %9.2f     %9.2f      %+6.2f     |   %9.2f (%+.2f)      %9.2f (%+.2f)" % (
        j, g, s, Dp, D, D - Dp, Dg, Dg - Dp, D0, D0 - Dp))
print("constant in front of eps for the first zero: law gives %.4g  (ACL: about 1.2e4)" % (
    10 ** (-(predict(c, 0.0, 1)[2]))))
print("near the breakdown (ACL: about 12 digits at t = 3000, about 6 at t = 3050, agreement disappears near t = 3110; 4 pi c = %.1f):" % (4 * math.pi * c))
for j in range(2300, 2600):
    g = float(zeros[j - 1])
    if any(abs(g - x) < 0.6 for x in (2900, 2950, 3000, 3025, 3050, 3075, 3100, 3110, 3120)):
        g, s, D = predict(c, log10eps, j)
        print("    j = %d  g = %.2f  s = %.3f  D law = %.1f" % (j, g, s, D))
