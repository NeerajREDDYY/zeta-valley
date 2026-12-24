"""Referee check 4 for noteD (independent code; mpmath; reads stored project runs, no matrix work):
 (a) Table 4: the law (7) at lambda^2 = 250 against the nine values printed by ACL,
 (b) the lambda^2 = 256 comparison of Section 6.3 (simplest form, K = 0.345, no f1),
 (c) the exact limit of J_1 (c -> infinity) and the limit of the first-zero ratio,
 (d) first-zero ratio (z_1 - gamma_1)/eps of the stored runs against the law, with and without
     the two corrections recorded in FINDINGS (exact C_1; norm factor 1 + <t^2>/(8 pi c)),
 (e) the full law with the measured C_k at c = 50 near x = 0.8."""
import json
import math
import mpmath as mp

mp.mp.dps = 40
pi = mp.pi


def Xi(t):
    s = mp.mpf(1) / 2 + 1j * mp.mpf(t)
    return mp.re(s * (s - 1) / 2 * pi ** (-s / 2) * mp.gamma(s / 2) * mp.zeta(s))


def dXi(t):
    h = mp.mpf(10) ** (-12)
    return (Xi(t + h) - Xi(t - h)) / (2 * h)


def g(x):
    return 2 * pi * (x * mp.asin(x) + mp.sqrt(1 - x * x) - 1)


def f1(x):
    p = mp.asin(x)
    return -mp.mpf(9) / 2 * mp.log(mp.cos(p / 2)) - mp.log(mp.cos(p)) / 2


K16 = mp.mpf("0.319751812")
T2 = mp.mpf("10.20756475")

print("== (a) lambda^2 = 250, -log10 eps = 1345.94 (ACL, N = 4000); law (7) with C_k = 1 + <t^2>/gamma_k^2")
acl = {1: 1341.86, 10: 1320.69, 50: 1261.17, 100: 1200.94, 150: 1148.52, 200: 1099.48, 649: 749.07, 1000: 535.23, 1700: 213.96}
c = 250
zeros = {}
for k, Dp in acl.items():
    gk = mp.im(mp.zetazero(k))
    zeros[k] = gk
    x = gk / (4 * pi * c)
    lg = 2 * mp.log10(abs(dXi(gk)))
    C = 1 + T2 / gk ** 2
    D = 1345.94 - mp.log10(K16) + mp.log10(gk) + 2 * (c * g(x) + f1(x)) / mp.log(10) + lg - mp.log10(C)
    Dg = 1345.94 - mp.log10(K16) + mp.log10(gk) + 2 * (gk ** 2 / (16 * pi * c)) / mp.log(10) + lg - mp.log10(C)
    D0 = D - 2 * (c * g(x) + f1(x)) / mp.log(10)
    print("k = %4d gamma = %9.3f x = %.4f  ACL %8.2f  law %8.2f (diff %+.3f)  first term only %8.2f  G = 1: %8.2f  [2 f1/ln10 = %.3f]" % (
        k, float(gk), float(x), Dp, float(D), float(D - Dp), float(Dg), float(D0), float(2 * f1(x) / mp.log(10))))
print("span of the ACL values: %.2f digits" % (acl[1] - acl[1700]))

print("\n== (b) lambda^2 = 256, eps = 6.142e-1195 (ACL, N = 1500): simplest form, K = 0.345, no f1")
acl256 = {1: 1190.12, 2: 1186.54, 10: 1168.90, 50: 1108.98, 100: 1047.95, 150: 994.49, 200: 944.15}
note = {1: 1190.12, 2: 1186.52, 10: 1168.92, 50: 1109.37, 100: 1049.08, 150: 996.59, 200: 947.45}
c = 256
le = mp.log10(mp.mpf("6.142e-1195"))
for k, Dp in acl256.items():
    gk = zeros.get(k) or mp.im(mp.zetazero(k))
    x = gk / (4 * pi * c)
    D = -le - mp.log10(mp.mpf("0.345")) + mp.log10(gk) + 2 * c * g(x) / mp.log(10) + 2 * mp.log10(abs(dXi(gk)))
    Dfull = -le - mp.log10(K16 * (1 + T2 / gk ** 2)) + mp.log10(gk) + 2 * (c * g(x) + f1(x)) / mp.log(10) + 2 * mp.log10(abs(dXi(gk)))
    print("k = %3d x = %.4f  ACL %8.2f  simplest form %8.2f (FINDINGS F24.5: %8.2f)  excess over ACL %+.2f   full law (7): %8.2f (%+.2f)" % (
        k, float(x), Dp, float(D), note[k], float(D - Dp), float(Dfull), float(Dfull - Dp)))
print("2 c ln c = %.1f ; 2 pi N / L at N = 1500: %.1f ; N/N* = %.3f" % (2 * 256 * math.log(256), 2 * math.pi * 1500 / math.log(256), 1500 / (2 * 256 * math.log(256))))

print("\n== (c) limit of J_1 for c -> infinity (F -> Xi/(4 sqrt K_2)):  J_1 = int Xi^2 g1^2/(g1^2 - t^2) dt / int Xi^2")
mp.mp.dps = 25
g1 = mp.im(mp.zetazero(1))
pts = [0, 5, 10, g1, 18, 25, 40, 80, 130]
num = mp.quad(lambda t: Xi(t) ** 2 * g1 ** 2 / (g1 ** 2 - t ** 2) if abs(t - g1) > mp.mpf(10) ** -12 else 0, pts)
den = mp.quad(lambda t: Xi(t) ** 2, pts)
J1 = num / den
d1 = dXi(g1)
print("J_1(limit) = %s ; two-term series 1 + <t^2>/g1^2 = %s" % (mp.nstr(J1, 8), mp.nstr(1 + T2 / g1 ** 2, 8)))
print("limit of (z_1 - gamma_1)/eps: with J_1(limit): %s ; with the two-term series (note: 1.24e4): %s" % (
    mp.nstr(K16 * J1 / (g1 * d1 ** 2), 7), mp.nstr(K16 * (1 + T2 / g1 ** 2) / (g1 * d1 ** 2), 7)))

print("\n== (d) first-zero ratio of the stored runs against the law")
runs = [(5, "results/exp24/runs/c5_N240.json", 1.10702), (8, "results/exp24/runs/c8_N240.json", 1.08185),
        (13, "results/exp24/runs/c13_N240.json", 1.06984), (20, "results/exp24/runs/c20_N240.json", 1.06603),
        (30, "results/exp24/runs/c30_N280.json", 1.06398), (40, "results/exp24/runs/c40_N400.json", 1.06318),
        (50, "results/exp24/runs/c50_N520.json", 1.06272)]
for c, path, C1 in runs:
    d = json.load(open(path))
    eps = mp.mpf(d["smallest_eigenvalue"])
    e1 = abs(mp.mpf(d["signed_errors"][0]))
    x = g1 / (4 * pi * c)
    base = K16 / (g1 * d1 ** 2 * mp.exp(2 * c * g(x) + 2 * f1(x)))
    a = base * (1 + T2 / g1 ** 2)
    b = base * C1 * (1 + T2 / (8 * pi * c))
    print("c = %2d N = %3d: measured %s ; law as in the note (C = 1 + <t^2>/g1^2): %s (%.3f) ; with measured C_1 and norm factor: %s (%.4f)" % (
        c, d["N"], mp.nstr(e1 / eps, 7), mp.nstr(a, 6), float(a / (e1 / eps)), mp.nstr(b, 6), float(b / (e1 / eps))))
c = 67
x = g1 / (4 * pi * c)
base = K16 / (g1 * d1 ** 2 * mp.exp(2 * c * g(x) + 2 * f1(x)))
print("c = 67: law as in the note: %s ; with C_1 = 1.0627 (value at c = 50) and norm factor: %s ; with J_1(limit) and norm factor: %s ; stored run N = 560: 11226.0 ; N = 100: 18469.9 ; Groskin (N = 100): 18489" % (
    mp.nstr(base * (1 + T2 / g1 ** 2), 6), mp.nstr(base * mp.mpf("1.0627") * (1 + T2 / (8 * pi * c)), 6), mp.nstr(base * J1 * (1 + T2 / (8 * pi * c)), 6)))

print("\n== (e) c = 50 (N = 520): measured error against the full law (7) with the measured C_k (file t4_zero_law_d.txt)")
d = json.load(open("results/exp24/runs/c50_N520.json"))
eps = mp.mpf(d["smallest_eigenvalue"])
tz = [mp.mpf(v) for v in d["true_zeros"]]
er = [abs(mp.mpf(v)) for v in d["signed_errors"]]
c = 50
for k, Ck in ((1, 1.06272), (100, 1.08105), (200, 1.29585), (250, 1.52590), (271, 1.68486), (300, 2.02440)):
    gk = tz[k - 1]
    x = gk / (4 * pi * c)
    law = K16 * eps * Ck / (gk * dXi(gk) ** 2 * mp.exp(2 * c * g(x) + 2 * f1(x)))
    simple = mp.mpf("0.342") * eps / (gk * dXi(gk) ** 2 * mp.exp(2 * c * g(x)))
    print("k = %3d x = %.3f log10 error = %8.2f  measured/law(7 with C_k) = %.3f  (ln = %+.4f)   measured/simplest form (K = 0.342, no f1) = %.3f" % (
        k, float(x), float(mp.log10(er[k - 1])), float(er[k - 1] / law), float(mp.log(er[k - 1] / law)), float(er[k - 1] / simple)))
