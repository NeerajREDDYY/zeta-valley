"""Edge task 2, part C: the last correctly reproduced zero, done again AFTER the run c = 100 (a post-diction).

The registered prediction of phase 3 (T7.5) for c = 100 was: zero number 840 at height 1231.7 (closed form, Z = 1.5).
The run c = 100, N = 924 (results/exp31/runs/zeros_c100_N924.json) found: zero 835 at 1225.9.
Two points of the second referee: (1) Phi_A(Z)/pi = 0.01 is at Z = 1.58, not 1.5 (the script used Zs = 1.5);
(2) with the eigenvalue of the run itself the zero-by-zero law gives 829.

"Good" here: the zero of F lies within 1% of the mean gap, 2 pi / ln(gamma/2 pi), of the zeta zero, and so do all zeros below.

Laws compared (none has a fitted number):
  A   closed form of T7.5 with Z = 1.5 (as registered):  t = t_tp - Z 2^(2/3) gamma_c^(1/3)
  B   the same with the right Airy number, Z where arctan(Ai(Z)/Bi(Z))/pi = 0.01
  C   zero-by-zero law (P1 of t7_lastzero.py) with the eigenvalue of the RUN (its eps)
  D   zero-by-zero law with the eigenvalue of the WINDOW (rho = eps/delta_4 between 9 and 12.3)
  E   closed form B where the error is taken q times larger, q = rho of the run / 10
Runs used (stored results only, nothing is computed again): c = 64 (N = 544), c = 80 (N = 704), c = 100 (N = 924),
and c = 90 (N = 810) if its file of zeros is there.
delta_4 at c = 64, 80, 90 is interpolated from the stored values at c = 30, 40, 50, 100, 200 (checked by leaving one out).
Everything here is a POST-DICTION (the runs were finished when this was written; the file of c = 90 appeared on
25 December 2026 at 05:13, before this script was first run).
Output: edge2_lastzero_runs.txt.   Run: PYTHONPATH=src ./.venv/bin/python results/exp25_theory/edge2_lastzero_runs.py   (under a minute)
"""
import json, math, os, sys
import numpy as np
import mpmath as mp
from scipy.special import airy
from scipy.optimize import brentq
sys.path.insert(0, "results/exp25_theory")
from common import Xi
mp.mp.dps = 50
D = "results/exp25_theory/"
out = open(D + "edge2_lastzero_runs.txt", "w")
def pr(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); out.write(s + "\n")
zeros = [mp.mpf(line.split()[1]) for line in open("data/zeros_3000.txt") if line.strip() and not line.startswith("#")]
zf = [float(z) for z in zeros]
K2 = 0.01998448825
def gap(t):
    return 2 * math.pi / math.log(t / (2 * math.pi))
def PhiA(Z):
    ai, _, bi, _ = airy(Z)
    return math.atan2(ai, bi)
def Zof(level):
    return brentq(lambda Z: PhiA(Z) / math.pi - level, 0.0, 8.0)
def turning(c):
    gam = 2 * math.pi * c
    kap = 9 - 21.5 / (2 * gam)
    return gam * (1 + math.sqrt(1 - kap / gam))
def closed(c, Zs):
    gam = 2 * math.pi * c
    t = turning(c) - Zs * 2 ** (2 / 3) * gam ** (1 / 3)
    k = max(i for i, z in enumerate(zf) if z < t) + 1
    return t, k
def g_(x):
    p = math.asin(x); return 2 * math.pi * (x * p + math.cos(p) - 1)
_dxi = {}
def log10dXi2(k):
    if k not in _dxi:
        g = zeros[k]; h = mp.mpf(10) ** -20
        _dxi[k] = 2 * float(mp.log10(abs((Xi(g + h, 60) - Xi(g - h, 60)) / (2 * h))))
    return _dxi[k]
def p1_err(c, k, log10eps):
    """zero-by-zero law P1 of t7_lastzero.py: log10 of (predicted error of zero number k+1 / mean gap); None above 0.999 of the edge"""
    gf = zf[k]; x = gf / (4 * math.pi * c)
    if x >= 0.999:
        return None
    p = math.asin(x)
    lg = 9 * math.log10(math.cos(p / 2)) - 2 * c * g_(x) / math.log(10) + math.log10(1 + 10.2 * math.cos(p) / gf ** 2)
    return log10eps + math.log10(16 * K2 / gf) + lg - log10dXi2(k) - math.log10(gap(gf))
def p1_last(c, log10eps, tol=0.01):
    last = 0
    for k in range(len(zf)):
        x = zf[k] / (4 * math.pi * c)
        if x >= 1:
            break
        if x >= 0.9:
            e = p1_err(c, k, log10eps)
            if e is None or e > math.log10(tol):
                return last
        last = k + 1
    return last
# delta_4: stored values, and an interpolation for the cut-offs without a stored value
CS = [30, 40, 50, 100, 200]
LD = {c: float(mp.log10(mp.mpf(json.load(open("results/exp24/theory_helper/t3_c%d.json" % c))["delta4"]))) for c in CS}
def fit_ld(cs):
    A = np.array([[c, math.log(c), 1.0, 1.0 / c] for c in cs]); y = np.array([LD[c] for c in cs])
    cf = np.linalg.lstsq(A, y, rcond=None)[0]
    return lambda c: float(np.array([c, math.log(c), 1.0, 1.0 / c]) @ cf)
ld_fit = fit_ld(CS)
def log10d4(c):
    return LD[c] if c in LD else ld_fit(c)
pr("THE LAST CORRECT ZERO, done again after the runs  (POST-DICTION for every run in the table; nothing here was registered before the runs)")
pr("")
Z1 = Zof(0.01)
pr("Airy number: arctan(Ai(Z)/Bi(Z))/pi = 0.01 at Z = %.3f; the script of phase 3 used 1.5.  Coefficient Z 2^(2/3) = %.2f in place of 2.38 (the text said 2.4)." % (Z1, Z1 * 2 ** (2 / 3)))
loo = []
for c0 in (40, 50, 100):
    f_ = fit_ld([c for c in CS if c != c0]); loo.append("c = %d: %.4f" % (c0, f_(c0) - LD[c0]))
pr("log10 delta_4 interpolated in c (form a c + b ln c + d + e/c through c = 30, 40, 50, 100, 200); error when one point is left out: " + "; ".join(loo))
pr("")
RUNS = [r_ for r_ in [(64, 544), (80, 704), (90, 810), (100, 924)] if os.path.exists("results/exp31/runs/zeros_c%d_N%d.json" % r_)]
table = []
for c, N in RUNS:
    path = "results/exp31/runs/zeros_c%d_N%d.json" % (c, N)
    d = json.load(open(path))
    l10eps = float(mp.log10(mp.mpf(d["eps"])))
    rows = sorted((int(r["k"]), float(r["gamma"][:30]), abs(float(mp.mpf(r["delta"])))) for r in d["rows"])
    found = 0
    for i, (k, gm, dl) in enumerate(rows):
        if k != i + 1 or dl / gap(gm) >= 0.01:
            break
        found = k
    R = 4 * math.pi * c; L = math.log(c)
    rho_run = 10 ** (l10eps - log10d4(c))
    A = closed(c, 1.5); B = closed(c, Z1)
    C = p1_last(c, l10eps)
    Dl = sorted(set(p1_last(c, log10d4(c) + math.log10(r_)) for r_ in (9.0, 10.0, 11.0, 12.3)))
    q = rho_run / 10.0
    E = closed(c, Zof(0.01 / q))
    table.append((c, N, found, A[1], B[1], C, Dl, E[1], rho_run))
    pr("c = %d, N = %d: edge at %.1f, ring top at %.4f of the edge, log10 eps of the run = %.4f, log10 delta_4 = %.4f%s, rho of the run = %.1f" % (
        c, N, R, 2 * math.pi * N / L / R, l10eps, log10d4(c), "" if c in LD else " (interpolated)", rho_run))
    pr("   found: last good zero number %d at %.1f (mean gap there %.2f)" % (found, zf[found - 1], gap(zf[found - 1])))
    pr("   A closed form, Z = 1.5:              height %.1f, zero %d      (difference from found: %+d)" % (A[0], A[1], A[1] - found))
    pr("   B closed form, Z = %.3f:            height %.1f, zero %d      (%+d)" % (Z1, B[0], B[1], B[1] - found))
    pr("   C zero-by-zero, eps of the run:      zero %d (%.1f)             (%+d)" % (C, zf[C - 1], C - found))
    pr("   D zero-by-zero, rho = 9 to 12.3:     zero %s                    (%s)" % (" to ".join(str(v) for v in Dl), " to ".join("%+d" % (v - found) for v in Dl)))
    pr("   E closed form B with q = rho_run/10 = %.2f: height %.1f, zero %d   (%+d)" % (q, E[0], E[1], E[1] - found))
    if c == 100:
        pr("   zero by zero near the end (error / mean gap):  measured;  law C (eps of the run);  law D (rho = 10);  Airy form of B, arctan(Ai/Bi)/pi")
        ttp = turning(c); gam_c = 2 * math.pi * c
        for k, gm, dl in rows:
            if (818 <= k <= 838 and k % 2 == 0) or k in (835, 837):
                eC = p1_err(c, k - 1, l10eps); eD = p1_err(c, k - 1, log10d4(c) + 1.0)
                Zk = (ttp - gm) / (2 ** (2 / 3) * gam_c ** (1 / 3))
                pr("      %4d  %8.1f    %.5f     %s     %s     %.5f" % (k, gm, dl / gap(gm), "%.5f" % 10 ** eC if eC is not None else "   -   ",
                                                                       "%.5f" % 10 ** eD if eD is not None else "   -   ", PhiA(Zk) / math.pi if Zk > 0 else float("nan")))
    pr("")
pr("SUMMARY (difference from the found zero number):")
pr("     c      N    found     A (Z = 1.5)   B (Z = %.2f)   C (eps of run)   D (rho 9-12.3)   E (B, q = rho_run/10)    rho of the run" % Z1)
for c, N, found, a, b, cc, dl, e, rr in table:
    pr("   %4d   %4d    %4d       %+3d           %+3d            %+3d            %-9s        %+3d                   %.1f" % (
        c, N, found, a - found, b - found, cc - found, "/".join("%+d" % (v - found) for v in dl), e - found, rr))
pr("")
out.close()
