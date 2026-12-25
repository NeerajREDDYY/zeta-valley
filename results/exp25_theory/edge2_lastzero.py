"""Edge task 2, part C: the last correctly reproduced zero at c = 100, done again AFTER the run (a post-diction).

The registered prediction of phase 3 (T7.5) was: zero number 840 at height 1231.7 (closed form with Z = 1.5, no eps).
The run c = 100, N = 924 (results/exp31/runs/zeros_c100_N924.json) found: zero 835 at 1225.9.
Two points of the second referee: (1) Phi_A(Z)/pi = 0.01 is at Z = 1.58, not 1.5 (the script used Zs = 1.5);
(2) with the eigenvalue of the run itself the zero-by-zero law gives 829.

This script computes, for c = 100:
  (a) the Airy number: the Z where arctan(Ai(Z)/Bi(Z))/pi = 0.01;
  (b) the closed form with that Z (no eps);
  (c) the zero-by-zero law (P1 of t7_lastzero.py, no fitted number) with the eigenvalue of the run;
  (d) a closed form that knows the eigenvalue of the run.  The error of a zero is proportional to eps (identity A5), and the
      closed form of T7.5 is for the eigenvalue of the window itself (N = infinity).  A run with a small matrix has a
      larger eigenvalue, eps_run = q eps_inf, so its errors are q times larger and the 1% point is where
      arctan(Ai(Z)/Bi(Z))/pi = 0.01/q.   q = rho_run / rho_inf;  rho_inf is not known at c = 100, a range is shown.
Nothing here is a prediction: the answer was known when this was written.
Output: edge2_lastzero.txt.   Run: PYTHONPATH=src ./.venv/bin/python results/exp25_theory/edge2_lastzero.py   (a few seconds)
(A longer version with the runs c = 64, 80, 90 is edge2_lastzero_runs.py.)
"""
import json, math, sys
import mpmath as mp
from scipy.special import airy
from scipy.optimize import brentq
sys.path.insert(0, "results/exp25_theory")
from common import Xi
mp.mp.dps = 50
D = "results/exp25_theory/"
out = open(D + "edge2_lastzero.txt", "w")
def pr(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); out.write(s + "\n")
zeros = [mp.mpf(line.split()[1]) for line in open("data/zeros_3000.txt") if line.strip() and not line.startswith("#")]
zf = [float(z) for z in zeros]
K2 = 0.01998448825
c = 100; LOG10EPS_RUN = -528.8443
def PhiA(Z):
    ai, _, bi, _ = airy(Z)
    return math.atan2(ai, bi)
def Zof(level):
    return brentq(lambda Z: PhiA(Z) / math.pi - level, 0.0, 6.0)
def closed(Zs):
    gam = 2 * math.pi * c
    kap = 9 - 21.5 / (2 * gam)
    ttp = gam * (1 + math.sqrt(1 - kap / gam))
    t = ttp - Zs * 2 ** (2 / 3) * gam ** (1 / 3)
    k = max(i for i, z in enumerate(zf) if z < t) + 1
    return t, k, zf[k - 1], ttp
def g_(x):
    p = math.asin(x); return 2 * math.pi * (x * p + math.cos(p) - 1)
def dXi(g):
    h = mp.mpf(10) ** -20
    return (Xi(g + h, 60) - Xi(g - h, 60)) / (2 * h)
def predict(log10eps, tol=0.01):
    """zero-by-zero law P1 of t7_lastzero.py (no fitted number): the last zero with predicted error below tol of the mean gap"""
    last = None
    for k, g in enumerate(zeros):
        gf = float(g); x = gf / (4 * math.pi * c)
        if x >= 1:
            break
        if x < 0.9:
            last = (k + 1, gf); continue
        p = math.asin(x)
        lg = 9 * math.log10(math.cos(p / 2)) - 2 * c * g_(x) / math.log(10) + math.log10(1 + 10.2 * math.cos(p) / gf ** 2)
        log10err = log10eps + math.log10(16 * K2 / gf) + lg - 2 * float(mp.log10(abs(dXi(g))))
        gap = 2 * math.pi / math.log(gf / (2 * math.pi))
        if log10err > math.log10(tol * gap):
            return last
        last = (k + 1, gf)
    return last
T = json.load(open("results/exp24/theory_helper/t3_c100.json"))
log10d4 = float(mp.log10(mp.mpf(T["delta4"])))
rho_run = 10 ** (LOG10EPS_RUN - log10d4)
pr("THE LAST CORRECT ZERO AT c = 100, done again after the run (POST-DICTION, not a prediction)")
pr("found by the run (N = 924, ring top at 1.003 of the edge): zero 835 at height 1225.9;  registered before the run: zero 840 at 1231.7")
pr("zeros near the place: " + ", ".join("%d: %.1f" % (k, zf[k - 1]) for k in range(826, 842)))
pr("")
Z1 = Zof(0.01)
pr("(a) arctan(Ai(Z)/Bi(Z))/pi = 0.01 at Z = %.3f   (the script of phase 3 used 1.5; coefficient %.2f in place of 2.4)" % (Z1, Z1 * 2 ** (2 / 3)))
for Zs, lab in ((1.5, "as registered"), (Z1, "with the right Airy number")):
    t, k, zk, ttp = closed(Zs)
    pr("(b) closed form, Z = %.3f (%s): height %.1f, the zero below it is number %d (%.1f)      [turning point %.1f]" % (Zs, lab, t, k, zk, ttp))
pr("")
pr("eigenvalue of the run: log10 eps = %.4f;  log10 delta_4 = %.4f;  so rho of the run = eps/delta_4 = %.2f" % (LOG10EPS_RUN, log10d4, rho_run))
a = predict(LOG10EPS_RUN)
pr("(c) zero-by-zero law with the eigenvalue of the run: zero %d (%.1f)" % a)
for rho_inf in (12.3, 11.0, 10.0, 9.0):
    b = predict(log10d4 + math.log10(rho_inf))
    pr("    the same law with rho = %.1f (eigenvalue of the window, assumed): zero %d (%.1f)" % (rho_inf, b[0], b[1]))
pr("")
pr("(d) closed form that knows the eigenvalue of the run: 1%% point where arctan(Ai/Bi)/pi = 0.01/q, q = rho_run/rho_inf")
for rho_inf in (12.3, 11.0, 10.0, 9.0):
    q = rho_run / rho_inf
    Zq = Zof(0.01 / q)
    t, k, zk, ttp = closed(Zq)
    pr("    rho_inf = %4.1f:  q = %.2f,  Z = %.3f,  height %.1f,  zero %d (%.1f)" % (rho_inf, q, Zq, t, k, zk))
out.close()
