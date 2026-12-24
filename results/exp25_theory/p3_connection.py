"""Check the connection constants needed to normalise G at t = 0:
   R_n := psi_n(1)/psi_n(0) against the prediction from Theorem 1 + Hermite region, and
   H_n := m_n(1/2) / (psi_n(0) * mH_n(1/2)), mH_0(w) = (1/2)(2/g)^(w/2) Gamma(w/2)."""
import sys
sys.path.insert(0, "results/exp25_theory")
from flint import acb, arb
import mpmath as mp
import prolate as P
for c in [int(x) for x in sys.argv[1:]]:
    S = P.setup(c, verbose=False); g = S["gamma"]
    E = S["0"]
    psi1 = P.eval_series(E["p"], arb(1)); psi0 = E["p"][0]
    m = P.mellin_legendre(E["dn"], acb(arb(0.5), 0))
    mH = arb(0.5) * ((2 / g).log() / 4).exp() * arb(0.25).gamma()
    R = psi1 / psi0
    print("c=%d: ln(psi0(1)/psi0(0)) + gamma - 0.5 ln(4 pi gamma) = %.6f ;  ... -0.5 ln(8 pi gamma) = %.6f ; ln H_0 = %.6f" % (
        c, float(R.log() + g - (4 * arb.pi() * g).log() / 2), float(R.log() + g - (8 * arb.pi() * g).log() / 2),
        float((m.real / (psi0 * mH)).log())))
