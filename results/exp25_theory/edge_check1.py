"""Edge task, check 1 (phase 3 theory helper, 25 December 2026).
(a) The Mellin transforms of two prolate functions, each divided by its value at the window edge, differ by a power of
    one variable:      [m_8(1/2+it)/psi_8(1)] / [m_4(1/2+it)/psi_4(1)]  ->  v(t)        (and v^2 for n = 12, ...)
    v = -tan^2(p/2), sin p = x = t/(4 pi c), below the edge;   v = exp(-4 i arctan(e^(-q))), cosh q = x, above the edge.
(b) Size of the partial sum H_c(rho) = sum_{n<c} n^(-rho) at the zeta zeros (how strong are the side waves at the zeros).
Output: edge_check1.txt.   Usage: edge_check1.py
"""
import math, sys, time
import numpy as np
sys.path.insert(0, "results/exp25_theory")
from flint import acb, arb
import pm
out = open("results/exp25_theory/edge_check1.txt", "w")
def pr(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); out.write(s + "\n")
def cplx(z):
    return complex(float(z.real.mid()), float(z.imag.mid()))
def vof(x):
    if x < 1:
        p = math.asin(x); return complex(-math.tan(p / 2) ** 2, 0.0)
    q = math.acosh(x); return complex(math.cos(4 * math.atan(math.exp(-q))), -math.sin(4 * math.atan(math.exp(-q))))
pr("(a) ratio of edge-normalised Mellin transforms against v(t), v(t)^2, v(t)^3")
for c in (13, 50):
    t0 = time.time()
    S = pm.setup(c, ns=(4, 8, 12, 16), verbose=False)
    pr("c = %d (set-up %.1f s)   kappa_n = chi_n/gamma: " % (c, time.time() - t0) + ", ".join("%.4f" % float((S[n]["chi"] / S["gamma"]).mid()) for n in (4, 8, 12, 16)))
    pr("     x      v(t)                 m8/m4                  |ratio/v - 1|   m12/m4 / v^2 - 1     m16/m4 / v^3 - 1")
    for x in (0.1, 0.3, 0.5, 0.7, 0.9, 0.98, 1.02, 1.1, 1.3, 2.0, 4.0, 10.0):
        t = 4 * math.pi * c * x
        w = acb(arb(0.5), arb(t))
        m4 = pm.m_over_psi1(S, 4, w)
        r = [cplx(pm.m_over_psi1(S, n, w) / m4) for n in (8, 12, 16)]
        v = vof(x)
        pr("  %6.2f  %+.5f%+.5fi   %+.5f%+.5fi    %.4f          %.4f              %.4f" % (
            x, v.real, v.imag, r[0].real, r[0].imag, abs(r[0] / v - 1), abs(r[1] / v ** 2 - 1), abs(r[2] / v ** 3 - 1)))
pr("")
pr("(b) |H_c(rho)|^2 at the zeta zeros, H_c(w) = sum_{n<c} n^(-w): mean in bands of x = gamma/(4 pi c); 100000 zeros (float)")
zf = np.load("data/zeros_float_100000.npy")
pr("    zeros: %d, last height %.1f" % (len(zf), zf[-1]))
for c in (5, 8, 13, 20, 30, 50):
    n = np.arange(1, c)            # n < c
    ln = np.log(n)
    R = 4 * math.pi * c
    bands = [(0.3, 0.6), (0.6, 0.9), (0.9, 1.0), (1.0, 1.1), (1.1, 1.3), (1.3, 1.6), (1.6, 2.0), (2.0, 3.0), (3.0, 5.0), (5.0, 8.0), (8.0, 15.0), (15.0, 30.0), (30.0, 60.0), (60.0, 120.0)]
    row = []
    for (a, b) in bands:
        g = zf[(zf > a * R) & (zf < b * R)]
        if len(g) < 3:
            row.append("   -  "); continue
        H = (np.exp(-1j * np.outer(g, ln)) / np.sqrt(n)).sum(axis=1)
        row.append("%6.3f" % np.mean(np.abs(H) ** 2))
    pr("  c = %2d  sum_{n<c} 1/n = %.3f :  " % (c, (1.0 / n).sum()) + " ".join(row))
pr("  bands of x: " + " ".join("%g-%g" % b for b in bands))
