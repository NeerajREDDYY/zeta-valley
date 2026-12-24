"""T9: the ring coefficients above the edge.  If F(t)^2 = A(t)^2 sin^2(Psi(t)) with A^2 = 4 eps R / (t^2 sqrt(1-(R/t)^2) ln(t/2pi))
(the amplitude that the arcsine law needs when the zeta zeros sample F at random phases), then at the ring points t_j
      y_j := xi_j^2 L t_j^2 sqrt(1-(R/t_j)^2) ln(t_j/2pi) / (4 eps R)  =  sin^2(Psi(t_j))   should lie between 0 and 1, mean 1/2 when the phase turns.
Prints the mean of y_j over bands of X = t_j/R, and the truncation estimate
      eps_N/eps_inf - 1  ~  (4/pi) * (mean of y above the ring top) / (N/N*)       (see report, T9).
Output: t9_ringtail.txt
"""
import json, math, sys
import numpy as np
from flint import arb, ctx
ROOT = "results/"
out = open(ROOT + "exp25_theory/t9_ringtail.txt", "w")
def pr(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); out.write(s + "\n")
for c, path in ((5, "exp24/theory_helper/extraN_c5_N1920.json"), (8, "exp24/theory_helper/extraN_c8_N1920.json"),
                (13, "exp24/theory_helper/extraN_c13_N1920.json"), (20, "exp25/runs/c20_N1920.json"), (30, "exp25/runs/c30_N1440.json")):
    d = json.load(open(ROOT + path))
    ctx.prec = 3000
    xi = [arb(x) for x in d["xi"]]; N = len(xi) - 1
    eps = arb(d["smallest_eigenvalue"]); L = math.log(c); R = 4 * math.pi * c
    ssq = xi[0] ** 2 + 2 * sum(x * x for x in xi[1:])
    y = []; X = []
    for j in range(1, N + 1):
        t = 2 * math.pi * j / L
        if t <= 1.02 * R:
            continue
        v = float((xi[j] ** 2 / ssq / eps).mid()) * L * t * t * math.sqrt(1 - (R / t) ** 2) * math.log(t / (2 * math.pi)) / (4 * R)
        y.append(v); X.append(t / R)
    y = np.array(y); X = np.array(X)
    pr("c = %d, N = %d (ring top at X = %.1f), file %s" % (c, N, X[-1], path))
    pr("   band of X = t_j/R     ring points   mean of y    largest y    share of the squared norm above the band start (units of eps): 2 sum xi_j^2 / eps")
    edges = [1.02, 1.5, 2, 3, 4, 6, 8, 12, 16, 24, 32, 48, 64, 96, 128]
    xi2 = np.array([float((x * x / ssq / eps).mid()) for x in xi])
    tj = 2 * math.pi * np.arange(N + 1) / L
    for a, b in zip(edges[:-1], edges[1:]):
        m = (X >= a) & (X < b)
        if m.sum() == 0:
            break
        pr("   %6.2f - %6.2f        %5d        %.4f       %.4f       %.5f" % (a, b, int(m.sum()), float(y[m].mean()), float(y[m].max()), 2 * xi2[tj >= a * R].sum()))
    pr("")
