"""Check of the PHASE of the prolate Mellin transform through the turning point (this fixes the constant r0 of F29.7).

Claim (formal; uniform Airy form with the exact characteristic angle, as (UA') in T7):
    arg m_n(1/2 + i t) = theta_RS(t) - (t/2) ln c + n pi/4 - Phi(Z_n(t)) + O(1/gamma)        (mod 2 pi)
theta_RS = Riemann-Siegel theta,  Phi(Z) = continuous phase arctan(Ai(Z)/Bi(Z))  (0 far below the turning point,
pi/6 at it, (2/3)|Z|^(3/2) + pi/4 far above),  Z_n from cos th = (tau + kappa_n/(gamma tau))/2, kappa_n = chi_n/gamma.
Far above the turning point the exact transform tends to psi(1)/w, so arg m -> -pi/2: the formula must reproduce that.
Output: t10_phase.txt.   Run: PYTHONPATH=src ./.venv/bin/python results/exp25_theory/t10_phase.py
"""
import math, sys
import numpy as np
import mpmath as mp
from scipy.special import airy
from scipy.integrate import quad
sys.path.insert(0, "results/exp25_theory")
from flint import acb, arb
import pm
mp.mp.dps = 30
out = open("results/exp25_theory/t10_phase.txt", "w")
def pr(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); out.write(s + "\n")

def Phi(tau, g, kappa):
    U = lambda u: (u + kappa / (g * u)) / 2
    ttp = 1 + math.sqrt(1 - kappa / g)
    if tau >= ttp:
        zeta = (g / 2) * quad(lambda u: math.acosh(max(U(u), 1.0)), ttp, tau, limit=200)[0]
        Z = -(1.5 * zeta) ** (2 / 3)
        ai, _, bi, _ = airy(Z)
        ph = math.atan2(ai, bi)
        if Z < -2:
            ph += math.pi * round((zeta + math.pi / 4 - ph) / math.pi)
        return ph, Z
    zeta = (g / 2) * quad(lambda u: math.acos(min(U(u), 1.0)), tau, ttp, limit=200)[0]
    Z = (1.5 * zeta) ** (2 / 3)
    ai, _, bi, _ = airy(min(Z, 60.0))
    return math.atan2(ai, bi), Z

taus = (0.3, 0.6, 1.0, 1.4, 1.7, 1.9, 1.97, 2.0, 2.03, 2.1, 2.3, 2.6, 3.0, 4.0, 6.0, 10.0)
for c in (13, 50):
    S = pm.setup(c, ns=(0, 1, 2, 4, 5), verbose=False)
    g = float(S["gamma"])
    pr("c = %d (gamma = %.2f).  Columns: (arg m_n exact - formula)/pi reduced to (-1, 1];  last block: the same with the first-order WKB phase" % (c, g))
    pr("  tau      Z(n=4)     n=0        n=1        n=2        n=4        n=5     |  arg m_4/pi exact   (-1/2 expected far above)")
    worst = {n: 0.0 for n in (0, 1, 2, 4, 5)}
    for tau in taus:
        t = tau * g
        th = float(mp.siegeltheta(t))
        row = []
        for n in (0, 1, 2, 4, 5):
            kap = float(S[n]["chi"]) / g
            w = acb(arb(0.5), arb(t))
            m = pm.m_over_psi1(S, n, w)
            a = math.atan2(float(m.imag), float(m.real))
            ph, Z = Phi(tau, g, kap)
            pred = th - t / 2 * math.log(c) + n * math.pi / 4 - ph
            d = (a - pred) / math.pi
            d = d - 2 * round(d / 2)
            row.append(d)
            if tau >= 0.6: worst[n] = max(worst[n], abs(d))
            if n == 4: Z4, a4 = Z, a
        pr("  %5.2f  %8.3f  %+9.5f  %+9.5f  %+9.5f  %+9.5f  %+9.5f  |  %+9.5f" % (tau, Z4, row[0], row[1], row[2], row[3], row[4], a4 / math.pi))
    pr("  largest |difference|/pi for tau >= 0.6:  " + "  ".join("n=%d: %.5f (x gamma = %.2f)" % (n, worst[n], worst[n] * g) for n in worst))
    pr("")
