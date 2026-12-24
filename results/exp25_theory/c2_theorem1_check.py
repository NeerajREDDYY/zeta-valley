"""Numerical check of Theorem 1 (the proved asymptotic formula for m_n(w)/psi_n(1)).

  m_n(gamma W)/psi_n(1) = exp( gamma*[sinh z * ln(1 - e^(-2z)) + e^(-z)] - ln gamma - (5/4) ln 2 + z/4
                               - (3/4) ln sinh z - (1/2) ln cosh z + (kappa/4) ln tanh(z/2) + theta ),
  W = w/gamma = 2 sinh z,  kappa = chi_n/gamma,  |theta| <= C ln(gamma)/gamma.

Prints gamma*theta (real and imaginary part) for w = 1/2 + i gamma tau, and the sum over k of |ln r_k - ln c_k| times gamma
(the quantity bounded in the proof).  Output: c2_theorem1_check.txt
"""
import sys
sys.path.insert(0, "results/exp25_theory")
import mpmath as mp
from flint import acb, arb, ctx
import pm

mp.mp.dps = 40
out = open("results/exp25_theory/c2_theorem1_check.txt", "w")
def pr(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); out.write(s + "\n")

def formula(W, gam, kap):
    z = mp.asinh(W / 2)
    return (gam * (mp.sinh(z) * mp.log(1 - mp.exp(-2 * z)) + mp.exp(-z)) - mp.log(gam) - mp.mpf(5) / 4 * mp.log(2) + z / 4
            - mp.mpf(3) / 4 * mp.log(mp.sinh(z)) - mp.log(mp.cosh(z)) / 2 + kap / 4 * mp.log(mp.tanh(z / 2)))

def mu(W):
    return 2 * W / (W + mp.sqrt(W * W + 4))
def R1(W, kap):
    S = mp.sqrt(W * W + 4); m = 2 * W / (W + S); mprime = (4 / (S + W)) ** 2 / (2 * S)
    return (-3 * W + 2 * mprime * (m + W * W) + m * (W + kap)) / (2 * m + W * W)

def tomp(z):
    return mp.mpc(mp.mpf(z.real.str(45, radius=False)), mp.mpf(z.imag.str(45, radius=False)))

cs = [float(x) for x in sys.argv[1:]] or [5, 13, 30, 50, 100]
for c in cs:
    S = pm.setup(c, ns=(0, 1, 2, 4), verbose=False)
    g = S["gamma"]; gam = mp.mpf(g.str(45, radius=False))
    pr("c = %g  gamma = %.4f" % (c, float(g)))
    for n in (0, 1, 2, 4):
        kap = mp.mpf(S[n]["chi"].str(45, radius=False)) / gam
        row = []
        for tau in (0.2, 0.6, 1.0, 1.4, 1.8, 1.95):
            w = acb(arb(0.5), g * arb(tau))
            ex = tomp(pm.m_over_psi1(S, n, w))
            W = mp.mpc(0.5 / gam, tau)
            th = mp.log(ex) - formula(W, gam, kap)
            th = mp.mpc(th.real, th.imag - 2 * mp.pi * mp.nint(th.imag / (2 * mp.pi)))
            row.append("%+.3f%+.3fi" % (float(th.real * gam), float(th.imag * gam)))
        pr("  n=%d kappa=%.5f  gamma*theta at tau = 0.2,0.6,1.0,1.4,1.8,1.95: %s" % (n, float(kap), "  ".join(row)))
    # the sum bounded in the proof, n = 0 and 4, tau = 1.0 and 1.8
    for n in (0, 4):
        kap = mp.mpf(S[n]["chi"].str(45, radius=False)) / gam
        for tau in (1.0, 1.8):
            kmax = int(6 * float(g))
            prev = pm.m_over_psi1(S, n, acb(arb(0.5), g * arb(tau)))
            tot = mp.mpf(0); worst = mp.mpf(0)
            for k in range(kmax):
                cur = pm.m_over_psi1(S, n, acb(arb(0.5) + 2 * (k + 1), g * arb(tau)))
                r = tomp(cur / prev)
                Wk = mp.mpc((0.5 + 2 * k) / gam, tau)
                ck = mu(Wk) + R1(Wk, kap) / gam
                d = abs(mp.log(r / ck))
                tot += d; worst = max(worst, abs(r - ck))
                prev = cur
            pr("  n=%d tau=%.1f: sum_k |ln r_k - ln c_k| * gamma = %.4f ;  max_k |r_k - c_k| * gamma^2 = %.3f  (k < %d)" % (n, tau, float(tot * gam), float(worst * gam * gam), kmax))
