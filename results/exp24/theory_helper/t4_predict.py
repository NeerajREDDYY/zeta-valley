"""T4 (i): predicted height up to which the zeros are right (error below 1% of the mean gap),
from the zero-error law with the two-term formula for G. No eigenvector is used; inputs are the
cut-off c and the smallest eigenvalue eps (measured, or rho * delta_4).

    err_k = 16 K2 eps C / ( g_k G(g_k)^2 Xi'(g_k)^2 ),  G = exp(c F + f1),
    C = 1 + 10.2/g_k^2 + s^2/(S^2 - s^2),  S = 16  (the last term is an empirical fit, see report).
"""
import json
import math
import sys

import mpmath as mp

sys.path.insert(0, "results/exp24/theory_helper")
from common import HERE, Xi

mp.mp.dps = 50
ZEROS = "data/zeros_3000.txt"
zeros = [mp.mpf(line.split()[1]) for line in open(ZEROS) if line.strip() and not line.startswith("#")]
K2 = 0.01998448825


def F(s):
    p = math.asin(s / (4 * math.pi))
    return 2 * math.pi * (math.cos(p) - 1 + p * math.sin(p))


def f1(s):
    p = math.asin(s / (4 * math.pi))
    return -4.5 * math.log(math.cos(p / 2)) - 0.5 * math.log(math.cos(p))


def dXi(g):
    h = mp.mpf(10) ** -20
    return (Xi(g + h, 60) - Xi(g - h, 60)) / (2 * h)


def predict(c, log10eps, tol=0.01, growth=True):
    last = None
    for k, g in enumerate(zeros):
        gf = float(g)
        s = gf / c
        if s >= 4 * math.pi:
            break
        C = 1 + 10.2 / gf ** 2 + (s * s / (256 - s * s) if growth else 0.0)
        log10err = log10eps + math.log10(16 * K2 * C / gf) - 2 * (c * F(s) + f1(s)) / math.log(10) \
            - 2 * float(mp.log10(abs(dXi(g))))
        gap = 2 * math.pi / math.log(gf / (2 * math.pi))
        if log10err > math.log10(tol * gap):
            return last, (k + 1, gf)
        last = (k + 1, gf)
    return last, None


obs = {5: (9, 48.0), 8: (23, 84.7), 13: (52, 147.4), 20: (96, 229.3), 30: (173, 356.0), 40: (257, 481.8), 50: (347, 608.4)}
eps_meas = {}
for c, N in ((5, 240), (8, 240), (13, 240), (20, 240), (30, 280), (40, 400), (50, 520)):
    d = json.load(open(HERE / ("extraN_c%d_N%d.json" % (c, N))))
    eps_meas[c] = float(mp.log10(mp.mpf(d["smallest_eigenvalue"])))
print("   c   log10 eps   predicted: zeros right up to number, height (x 2 pi c)   |  observed number, height (x 2 pi c)")
for c in sorted(obs):
    last, miss = predict(c, eps_meas[c])
    print(" %3d  %9.2f     %4d   %7.1f  (%.3f)                               |   %4d   %7.1f  (%.3f)" % (
        c, eps_meas[c], last[0], last[1], last[1] / (2 * math.pi * c), obs[c][0], obs[c][1], obs[c][1] / (2 * math.pi * c)))
# larger cut-offs: eps = rho * delta_4 (delta_4 from our prolate code for c = 100; ACL's eps for c = 250)
T = json.load(open(HERE / "t3_c100.json"))
l100 = float(mp.log10(12.3 * mp.mpf(T["delta4"])))
for c, le, note in ((100, l100, "eps = 12.3 delta_4 (ratio from ACL)"), (250, -1345.94, "eps from ACL, N = 4000")):
    last, miss = predict(c, le)
    print(" %3d  %9.2f     %4d   %7.1f  (%.3f)   %s" % (c, le, last[0], last[1], last[1] / (2 * math.pi * c), note))
    for tol, name in ((1e-6, "6 digits"), (1e-12, "12 digits")):
        last, miss = predict(c, le, tol)
        print("                     error below %s of a gap up to height %.1f" % (name, last[1]))
