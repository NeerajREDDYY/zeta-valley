"""T2 check: the exact three-term recurrence for the Mellin transform m(w) = int_0^1 psi(z) z^(w-1) dz
of a prolate function:   -(w-1)(w-2) m(w-2) + w(w-1) m(w) + gamma^2 m(w+2) = chi m(w),
and the characteristic roots rho = m(w+2)/m(w) against rho^2 - tau^2 rho + tau^2 = 0 (w = i gamma tau)."""
import cmath
import math
import sys

sys.path.insert(0, "results/exp24/theory_helper")
from flint import acb, arb, ctx

import prolate as P

for c in (5, 20):
    S = P.setup(c, verbose=False)
    g = S["gamma"]
    for n in ("0", "4"):
        E = S[n]
        for w in (acb(3.3, 7.0), acb(2.5, 60.0), acb(0.5, 0.9 * float(g) * 2)):
            m0 = P.mellin_legendre(E["dn"], w - 2) if float(w.real) > 2 else None
            m1 = P.mellin_legendre(E["dn"], w)
            m2 = P.mellin_legendre(E["dn"], w + 2)
            if m0 is not None:
                lhs = -(w - 1) * (w - 2) * m0 + w * (w - 1) * m1 + g * g * m2 - E["chi"] * m1
                print("c=%d n=%s w=%s: residual / |chi m(w)| = %.2e" % (c, n, complex(w), abs(complex(lhs / (E["chi"] * m1)))))
            tau = float(w.imag) / float(g)
            rho = complex(m2 / m1)
            disc = cmath.sqrt(tau ** 4 - 4 * tau ** 2 + 0j)
            roots = [(tau ** 2 + disc) / 2, (tau ** 2 - disc) / 2]
            print("        tau = %.3f: m(w+2)/m(w) = %.5f%+.5fi ; roots of rho^2 - tau^2 rho + tau^2: %s" % (
                tau, rho.real, rho.imag, ", ".join("%.5f%+.5fi" % (r.real, r.imag) for r in roots)))
