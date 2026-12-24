"""Check of statement A3 for odd n:  m_n(w)/psi_n(1) = (1/2) Gamma(s) (2/gamma)^s sum_j beta_j I_{s+j}(gamma),  s = (w+e)/2, e = n mod 2,
   2(j+1) gamma beta_{j+1} + (chi - e(e+1) - 2j(2j+1+2e)) beta_j - (2j-1+2e) gamma beta_{j-1} = 0,  beta_0 = 1.
Also checks psi_n(0)/psi_n(1) = sum_j beta_j I_j(gamma) (even n)."""
import sys
sys.path.insert(0, "results/exp25_theory")
from flint import acb, arb, ctx
import pm
out = open("results/exp25_theory/c1b_bessel_odd.txt", "w")
def pr(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); out.write(s + "\n")
for c in (2, 5, 13):
    S = pm.setup(c, ns=(0, 1, 2, 3, 4, 5), verbose=False)
    g = S["gamma"]
    for n in (0, 1, 2, 3, 4, 5):
        E = S[n]; chi = E["chi"]; e = E["e"]
        Jmax = int(3.0 * float(g)) + 150
        beta = [arb(1)]; prev = arb(0)
        for j in range(Jmax):
            nxt = (-(chi - e * (e + 1) - 2 * j * (2 * j + 1 + 2 * e)) * beta[j] + (2 * j - 1 + 2 * e) * g * prev) / (2 * (j + 1) * g)
            prev = beta[j]; beta.append(nxt.mid())
        worst = 0.0
        for w in (acb(0.5, 3), acb(0.5, float(g) * 0.7), acb(0.5, float(g) * 2.0), acb(0.5, float(g) * 2.5), acb(4, 0)):
            s = (w + e) / 2
            tot = acb(0)
            for j in range(Jmax):
                tot += beta[j] * acb(g).bessel_i(s + j)
            val = s.gamma() * ((2 / g).log() * s).exp() * tot / 2
            ex = pm.m_over_psi1(S, n, w)
            worst = max(worst, float(abs(val - ex) / abs(ex)))
        extra = ""
        if e == 0:
            tot = arb(0)
            for j in range(Jmax):
                tot += beta[j] * arb(g).bessel_i(arb(j))
            extra = " ; psi(0)/psi(1) - sum beta_j I_j(gamma): rel %.1e" % float(abs(tot - pm.phi_at(E["a"], arb(1))) / abs(tot))
        pr("c=%d n=%d: Bessel expansion vs exact, rel diff <= %.1e%s" % (c, n, worst, extra))
