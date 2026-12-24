"""Checks of prolate.py (cut-off 5 and 13)."""
import math
import sys

import mpmath as mp
from flint import acb, arb, ctx

sys.path.insert(0, "results/exp24/theory_helper")
import prolate as P


def tomp(x):
    return mp.mpf(x.str(60, radius=False))


for c in (5, 13):
    S = P.setup(c)
    g = float(S["gamma"])
    lam = math.sqrt(c)
    for n in ("0", "4"):
        E = S[n]
        nn = int(n)
        print("  chi - [(2n+1) gamma - ((2n+1)^2+5)/8] = %.5f  (should be O(1/gamma) = %.3f)" % (
            float(E["chi"]) - ((2 * nn + 1) * g - ((2 * nn + 1) ** 2 + 5) / 8), 1 / g))
        for z in ("0.3", "0.9", "1"):
            a = P.eval_legendre(E["d"], arb(z))
            b = P.eval_series(E["p"], arb(z))
            print("   y(%s): Legendre %s   series/Legendre - 1 = %.2e" % (z, a.str(20, radius=False), float(b / a - 1)))
        # eigenvalue of the finite Fourier transform: chi_FT = lambda sqrt(2) d_0 / y(0)
        y0 = E["p"][0]
        chiFT = arb(c).sqrt() * arb(2).sqrt() * E["d"][0] / y0
        delta = 1 - chiFT
        lead = 2 * math.sqrt(math.pi) * 8.0 ** nn * g ** (nn + 0.5) * math.exp(-2 * g) / math.factorial(nn)
        print("   finite-Fourier eigenvalue chi_%s = 1 - %s ;  delta / Fuchs leading term = %.4f" % (
            n, delta.str(12, radius=False), float(delta) / lead))
        # same eigenvalue from a second point: int_{-1}^{1} y(s) cos(gamma z s) ds / y(z) at z = 0.5 (c = 5 only)
        if c == 5:
            mp.mp.dps = 50
            d = [tomp(x) for x in E["d"]]
            pm = [tomp(x) for x in E["p"]]
            f = lambda s: mp.polyval(pm[::-1], s * s)
            gam = tomp(S["gamma"])
            val = 2 * mp.quad(lambda s: f(s) * mp.cos(gam * mp.mpf("0.5") * s), mp.linspace(0, 1, 9))
            print("   same from z = 0.5 by quadrature: 1 - lam*int/y = %s" % mp.nstr(1 - mp.sqrt(c) * val / f(mp.mpf("0.5")), 12))
            for t in (3, 20, 45):
                w = mp.mpc(0.5, t)
                q = mp.quad(lambda s: f(s) * s ** (w - 1), mp.linspace(0, 1, 41))
                m1 = P.mellin_legendre(E["dn"], acb(0.5, t))
                m2 = sum(pm[m] / (2 * m + w) for m in range(len(pm)))
                m1 = mp.mpc(m1.real.str(40, radius=False), m1.imag.str(40, radius=False))
                print("   Mellin t=%d: Legendre %s | quad/Leg - 1 = %.1e | series/Leg - 1 = %.1e" % (
                    t, mp.nstr(m1, 12), abs(q / m1 - 1), abs(m2 / m1 - 1)))
