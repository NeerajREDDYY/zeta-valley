"""Checks of the exact statements of part A (numerical, many digits):
 (1) v-series Mellin transform against the Legendre route;
 (2) the three-term recurrence in w (statement A1), n = 0..5;
 (3) the Bessel-function expansion  m(w)/psi(1) = (1/2) Gamma(s) (2/gamma)^s sum_j beta_j I_{s+j}(gamma) (statement A6, even n),
     beta recurrence 2(j+1) gamma beta_{j+1} + (chi - 2j(2j+1)) beta_j - (2j-1) gamma beta_{j-1} = 0.
"""
import sys
sys.path.insert(0, "results/exp25_theory")
from flint import acb, arb, ctx
import pm

out = open("results/exp25_theory/c1_exact_checks.txt", "w")
def pr(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); out.write(s + "\n")

for c in (2, 5, 13):
    S = pm.setup(c, ns=(0, 1, 2, 3, 4, 5), verbose=False)
    g = S["gamma"]
    pr("c = %d, gamma = %.6f, precision %d bits" % (c, float(g), ctx.prec))
    for n in (0, 1, 2, 3, 4, 5):
        E = S[n]
        chi = E["chi"]
        worst1 = worst2 = 0.0
        for w in (acb(0.5, 3), acb(0.5, float(g) * 0.7), acb(0.5, float(g) * 1.6), acb(0.5, float(g) * 2.5), acb(3.25, 1.0), acb(7, 0)):
            mv = pm.m_over_psi1(S, n, w) * E["psi1"]
            ml = pm.mellin_legendre(E["d"], E["e"], w)
            worst1 = max(worst1, float(abs(mv - ml) / abs(ml)))
            m = lambda x: pm.m_over_psi1(S, n, x)
            lhs = -(w - 1) * (w - 2) * m(w - 2) + (w * (w - 1) - chi) * m(w) + g * g * m(w + 2)
            size = abs((w * (w - 1)) * m(w)) + abs(g * g * m(w + 2))
            if float(w.real) > 2:
                worst2 = max(worst2, float(abs(lhs) / size))
        # recurrence also at w = 1/2 + 2 + i t  (first place where it is allowed for even n)
        for t in (0.3, 11.0, float(g) * 1.3):
            w = acb(2.5, t)
            m = lambda x: pm.m_over_psi1(S, n, x)
            lhs = -(w - 1) * (w - 2) * m(w - 2) + (w * (w - 1) - chi) * m(w) + g * g * m(w + 2)
            size = abs((w * (w - 1)) * m(w)) + abs(g * g * m(w + 2))
            worst2 = max(worst2, float(abs(lhs) / size))
        pr("  n=%d chi/gamma=%.6f  v-series vs Legendre: rel diff <= %.1e ;  recurrence residual / size <= %.1e" % (n, float(chi / g), worst1, worst2))
    # Bessel expansion, even n
    for n in (0, 2, 4):
        E = S[n]; chi = E["chi"]
        Jmax = int(3.0 * float(g)) + 150
        beta = [arb(1)]
        prev = arb(0)
        for j in range(Jmax):
            nxt = (-(chi - 2 * j * (2 * j + 1)) * beta[j] + (2 * j - 1) * g * prev) / (2 * (j + 1) * g)
            prev = beta[j]
            beta.append(nxt.mid())
        worst = 0.0
        for w in (acb(0.5, 3), acb(0.5, float(g) * 0.7), acb(0.5, float(g) * 1.6), acb(0.5, float(g) * 2.0), acb(0.5, float(g) * 2.5), acb(4, 0)):
            s = w / 2
            tot = acb(0)
            for j in range(Jmax):
                tot += beta[j] * acb(g).bessel_i(s + j)
            val = s.gamma() * ((2 / g).log() * s).exp() * tot / 2
            ex = pm.m_over_psi1(S, n, w)
            worst = max(worst, float(abs(val - ex) / abs(ex)))
        pr("  n=%d Bessel expansion vs exact: rel diff <= %.1e ; beta_1..4 = %s ; |beta_j| at j = [gamma/2], [gamma], [2 gamma], last: %.3e %.3e %.3e %.3e"
           % (n, worst, " ".join("%.5f" % float(b) for b in beta[1:5]), abs(float(beta[int(float(g) / 2)])), abs(float(beta[int(float(g))])), abs(float(beta[int(2 * float(g))])), abs(float(beta[-1]))))
