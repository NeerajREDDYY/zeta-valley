"""Compare the table C = |error of gamma_1| / lambda_min of M. Osman (GitHub, 14 Aug 2026; values as quoted in
writeup/lit_update_dec24.md, section 3.3) with (a) our stored run at c = 13 and (b) the law (7) of noteD.
Reads stored files only; small."""
import json, math, sys
import mpmath as mp
sys.path.insert(0, "results/exp24/theory_helper")
from common import Xi
mp.mp.dps = 50
g1 = [mp.mpf(l.split()[1]) for l in open("data/zeros_3000.txt") if l.strip() and not l.startswith("#")][0]
h = mp.mpf(10) ** -20
dXi = (Xi(g1 + h, 60) - Xi(g1 - h, 60)) / (2 * h)
K16, T2 = 0.31975181, 10.207565          # results/exp24/theory_helper/t4_acl_check.txt
def g(x): return 2 * math.pi * (x * math.asin(x) + math.sqrt(1 - x * x) - 1)
def f1(x):
    p = math.asin(x); return -4.5 * math.log(math.cos(p / 2)) - 0.5 * math.log(math.cos(p))
def law(c, C):
    x = float(g1) / (4 * math.pi * c)
    return K16 * C / (float(g1) * float(dXi) ** 2 * math.exp(2 * c * g(x) + 2 * f1(x)))
osman = {13: 7005.193, 17: 8052.033, 19: 8441.326, 23: 9097.646}
C0 = 1 + T2 / float(g1) ** 2
print("gamma_1 = %.6f  Xi'(gamma_1) = %s  1 + <t^2>/gamma_1^2 = %.5f" % (float(g1), mp.nstr(dXi, 8), C0))
for c, v in osman.items():
    l = law(c, C0)
    print("c = %2d  Osman C_even = %9.3f   law with C = 1 + <t^2>/g^2: %7.0f  (law/Osman = %.3f)" % (c, v, l, l / v))
print("c = 13  law with the measured C_1 = 1.06984: %.0f" % law(13, 1.06984))
print("c = 250 law (check against 1.205e4): %.4g" % law(250, C0))
for N in (240,):
    d = json.load(open("results/exp24/runs/c13_N%d.json" % N))
    eps = mp.mpf(d["smallest_eigenvalue"]); e1 = abs(mp.mpf(d["signed_errors"][0]))
    print("our run c = 13, N = %d: error of the first zero / eps = %s" % (N, mp.nstr(e1 / eps, 7)))
for c, N in ((20, 240), (30, 280), (50, 520)):
    d = json.load(open("results/exp24/runs/c%d_N%d.json" % (c, N)))
    eps = mp.mpf(d["smallest_eigenvalue"]); e1 = abs(mp.mpf(d["signed_errors"][0]))
    print("our run c = %d, N = %d: ratio = %s ; law with C0: %.0f" % (c, N, mp.nstr(e1 / eps, 7), law(c, C0)))
