"""T7: sharper prediction of the last correctly reproduced zero (error below 1% of the mean gap).
Three predictors, none uses the eigenvector (inputs: c and eps):
 (P0) phase 2 (t4_predict.py): err = 16 K2 eps C / (g G^2 Xi'^2), G = exp(c g + f1), C = 1 + 10.2/g^2 + s^2/(256 - s^2)  (S = 16 fitted)
 (P1) this report, no fitted number: C = 1/cos p + 10.2/g^2 (closed form of the tail part), so that
          err = 16 K2 eps cos^9(p/2) exp(-2 c g(x)) (1 + 10.2 cos p / g^2) / (g Xi'(g)^2),   sin p = x = g/(4 pi c)
 (P2) closed form:  t_last = t_tp - Zs * 2^(2/3) (2 pi c)^(1/3),  t_tp = 2 pi c (1 + sqrt(1 - kappa_4/(2 pi c))) ~ 4 pi c - 9/2,  Zs = 1.5
Observed values: phase-2 report, table in T4 (i).   Output: t7_lastzero.txt
"""
import json, math, sys
import mpmath as mp
sys.path.insert(0, "results/exp25_theory")
from common import Xi
mp.mp.dps = 50
ROOT = ""
zeros = [mp.mpf(line.split()[1]) for line in open(ROOT + "data/zeros_3000.txt") if line.strip() and not line.startswith("#")]
K2 = 0.01998448825
out = open(ROOT + "results/exp25_theory/t7_lastzero.txt", "w")
def pr(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); out.write(s + "\n")
def g_(x):
    p = math.asin(x); return 2 * math.pi * (x * p + math.cos(p) - 1)
def dXi(g):
    h = mp.mpf(10) ** -20
    return (Xi(g + h, 60) - Xi(g - h, 60)) / (2 * h)
_cache = {}
def log10dXi2(k):
    if k not in _cache:
        _cache[k] = 2 * float(mp.log10(abs(dXi(zeros[k]))))
    return _cache[k]
def predict(c, log10eps, mode, tol=0.01):
    last = None
    for k, g in enumerate(zeros):
        gf = float(g); x = gf / (4 * math.pi * c)
        if x >= 1:
            break
        if x < 0.6:
            last = (k + 1, gf); continue
        p = math.asin(x); s = gf / c
        if mode == 0:
            C = 1 + 10.2 / gf ** 2 + s * s / (256 - s * s)
            lg = math.log10(C) - 2 * (c * g_(x) - 4.5 * math.log(math.cos(p / 2)) - 0.5 * math.log(math.cos(p))) / math.log(10)
        else:
            lg = 9 * math.log10(math.cos(p / 2)) - 2 * c * g_(x) / math.log(10) + math.log10(1 + 10.2 * math.cos(p) / gf ** 2)
        log10err = log10eps + math.log10(16 * K2 / gf) + lg - log10dXi2(k)
        gap = 2 * math.pi / math.log(gf / (2 * math.pi))
        if log10err > math.log10(tol * gap):
            return last
        last = (k + 1, gf)
    return last
obs = {5: (9, 48.0), 8: (23, 84.7), 13: (52, 147.4), 20: (96, 229.3), 30: (173, 356.0), 40: (257, 481.8), 50: (347, 608.4)}
src = {5: 240, 8: 240, 13: 240, 20: 240, 30: 280, 40: 400, 50: 520}
pr("Last zero with error below 1% of the mean gap: number and height")
pr("   c    log10 eps   observed          (P0) phase 2, S fitted    (P1) no fitted number     (P2) closed form, Zs = 1.5: height (zero below it)")
def p2(c, Zs=1.5):
    gam = 2 * math.pi * c
    kap = 9 - 21.5 / (2 * gam)                      # kappa_4 = chi_4/gamma, DLMF 30.9.1
    ttp = gam * (1 + math.sqrt(1 - kap / gam))
    t = ttp - Zs * 2 ** (2 / 3) * gam ** (1 / 3)
    k = max(i for i, z in enumerate(zeros) if float(z) < t) + 1 if t < float(zeros[-1]) else None
    return t, k, ttp
for c in sorted(obs):
    d = json.load(open(ROOT + "results/exp24/theory_helper/extraN_c%d_N%d.json" % (c, src[c])))
    le = float(mp.log10(mp.mpf(d["smallest_eigenvalue"])))
    a = predict(c, le, 0); b = predict(c, le, 1); t, k, ttp = p2(c)
    pr(" %3d   %9.2f   %4d  %7.1f      %4d  %7.1f             %4d  %7.1f             %7.1f  (%d, %.1f)" % (
        c, le, obs[c][0], obs[c][1], a[0], a[1], b[0], b[1], t, k, float(zeros[k - 1])))
T = json.load(open(ROOT + "results/exp24/theory_helper/t3_c100.json"))
l100 = float(mp.log10(12.3 * mp.mpf(T["delta4"])))
for c, le, note in ((100, l100, "eps = 12.3 delta_4 assumed"), (250, -1345.94, "eps from ACL (N = 4000); ACL: agreement 'disappears near t = 3110'")):
    a = predict(c, le, 0); b = predict(c, le, 1); t, k, ttp = p2(c)
    pr(" %3d   %9.2f      -        -      %4d  %7.1f             %4d  %7.1f             %7.1f  (%s)     %s" % (
        c, le, a[0], a[1], b[0], b[1], t, ("%d, %.1f" % (k, float(zeros[k - 1]))) if k else "above our list", note))
    for tol, name in ((1e-6, "6 digits"), (1e-12, "12 digits")):
        a = predict(c, le, 0, tol); b = predict(c, le, 1, tol)
        pr("          error below 10^-%s of a gap up to height: (P0) %.1f   (P1) %.1f" % (name.split()[0], a[1], b[1]))
pr("")
pr("Sensitivity of (P1) to eps (the eigenvalue at N = infinity is lower than the stored one): heights for eps, eps/1.2, eps/1.5")
for c in sorted(obs):
    d = json.load(open(ROOT + "results/exp24/theory_helper/extraN_c%d_N%d.json" % (c, src[c])))
    le = float(mp.log10(mp.mpf(d["smallest_eigenvalue"])))
    pr(" %3d   " % c + "   ".join("%4d %7.1f" % predict(c, le - math.log10(f), 1) for f in (1.0, 1.2, 1.5)))
