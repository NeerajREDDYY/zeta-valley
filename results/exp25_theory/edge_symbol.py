"""Edge task: the simplest closed model for the weight of psi_8 in the true lowest state (phase 3 theory helper, 25 Dec 2026).

Above the edge R = 4 pi c the wave of psi_4j, measured in units of its value at the window edge, is the same for every j
up to a phase factor v^(j-1), v = exp(4 i arctan(e^(-q))), cosh q = x = t/R  (checked in edge_check1.txt).
If the zeros sample the waves at random phase, the energy matrix of the family psi_4, psi_8, ... is
        K_jk = sum over zeros above the edge of  w(gamma) cos((j-k) theta(gamma)),      theta = 4 arctan(e^(-q)),
with a weight w(gamma) per zero.  Three choices of w are compared:
   model 0: w = 1/(gamma^2 sqrt(1 - 1/x^2))                    (main wave only; in the continuum this is the symbol
                                                                 'density of zeros on the arcsec circle', K_12/K_11 = 1/(2 ln 4c))
   model 1: w = |H_c(rho)|^2 /(gamma^2 sqrt(1 - 1/x^2))        (main wave and side waves, H_c = sum_{n<c} n^(-rho))
The best weight of psi_8 in a two-member family is a_8 = -K_12/K_22, and the extra factor below the edge is
cos(p/2)^(-delta) with delta about 2 |a_8| (plus corrections of order 1/c).
Compared with the exact energy matrix of edge_family.py (files edge_family_c*.json) where available.
Output: edge_symbol.txt
"""
import json, math, os
import numpy as np
ROOT = ""
zf = np.load(ROOT + "data/zeros_float_100000.npy")
out = open(ROOT + "results/exp25_theory/edge_symbol.txt", "w")
def pr(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); out.write(s + "\n")
pr("    c   | model 0: K12/K11   continuum 1/(2 ln 4c) | model 1: K12/K11  K13/K11  K22/K11   2 K12/K22 | exact (edge_family): K12/K11  K13/K11  K22/K11   2 K12/K22")
for c in list(range(5, 31)) + [35, 40, 45, 50, 64, 80, 100]:
    R = 4 * math.pi * c
    g = zf[zf > 1.0001 * R]
    x = g / R
    th = 4 * np.arctan(np.exp(-np.arccosh(x)))
    n = np.arange(1, c); ln = np.log(n)
    H2 = np.zeros(len(g))
    for i0 in range(0, len(g), 4000):
        gg = g[i0:i0 + 4000]
        H2[i0:i0 + 4000] = np.abs((np.exp(-1j * np.outer(gg, ln)) / np.sqrt(n)).sum(axis=1)) ** 2
    w0 = 1 / (g ** 2 * np.sqrt(1 - 1 / x ** 2))
    w1 = H2 * w0
    # tail beyond the last zero: v -> 1, weight ~ <H2> ln(t/2pi)/(2 pi t^2)
    T = zf[-1]; tl = (math.log(T / (2 * math.pi)) + 1) / (2 * math.pi * T)
    def K(w, m, hl=1.0):
        return float(np.sum(w * np.cos(m * th)) + hl * tl)
    hl = float(np.mean(H2[-3000:]))
    ex = ""
    f = ROOT + "results/exp25_theory/edge_family_c%d.json" % c
    if os.path.exists(f):
        d = json.load(open(f)); KA = d.get("K_A_normalised")
        if KA:
            ex = "%.4f   %.4f   %.4f    %.4f" % (KA[0][1], KA[0][2], KA[1][1], 2 * KA[0][1] / KA[1][1])
    pr("  %4d  |   %.4f            %.4f           |   %.4f     %.4f   %.4f    %.4f     | %s" % (
        c, K(w0, 1) / K(w0, 0), 0.5 / math.log(4 * c), K(w1, 1, hl) / K(w1, 0, hl), K(w1, 2, hl) / K(w1, 0, hl), 1.0, 2 * K(w1, 1, hl) / K(w1, 0, hl), ex))
