"""T8 at larger cut-offs: measured ground state against the exact prolate guess (model A), without stored model rows.
   G_meas(t_j) = (-1)^j xi_j / xi_0 / (Xi(t_j)/Xi(0)),   G_A(t) = |mcomb(1/2+it)/Mh(1/2+it)| / |mcomb(1/2)/Mh(1/2)|,
   mcomb(w) = mu_4(1) mu_0(w) - mu_0(1) mu_4(w)  (zero-integral combination),  Mh(w) = (w(w-1)/2) pi^(-w/2) Gamma(w/2).
Prints, at ring points near s = t/c = 1, 2, ..., 11:
   ln G_meas - c g - f1_4      (test of g and f1 on the measured state),
   ln G_A   - c g - f1_4       (the same for the exact guess; this is f2(x)/c),
   D = ln G_meas - ln G_A      and delta = D / (-ln cos(p/2)).
Usage: t8_largec.py c path.json [c path.json ...]     Output: t8_largec.txt (appended)
"""
import json, math, sys
import mpmath as mp
sys.path.insert(0, "results/exp25_theory")
from flint import acb, arb, ctx
import pm
from common import Xi
mp.mp.dps = 60
out = open("results/exp25_theory/t8_largec.txt", "a")
def pr(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); out.write(s + "\n")
def lnabs(z):
    return float(mp.log(abs(mp.mpc(mp.mpf(z.real.str(40, radius=False)), mp.mpf(z.imag.str(40, radius=False))))))
args = sys.argv[1:]
Xi0 = Xi(0)
for c_s, path in zip(args[0::2], args[1::2]):
    c = int(c_s)
    d = json.load(open(path)); xs = d.get("xi", d.get("xi_unit")); N = len(xs) - 1
    S = pm.setup(c, ns=(0, 4), verbose=False)
    one = acb(1)
    m0_1, m4_1 = pm.m_over_psi1(S, 0, one), pm.m_over_psi1(S, 4, one)
    mcomb = lambda w: m4_1 * pm.m_over_psi1(S, 0, w) - m0_1 * pm.m_over_psi1(S, 4, w)
    Mh = lambda w: w * (w - 1) / 2 * (-(w / 2) * arb.pi().log()).exp() * (w / 2).gamma()
    half = acb(arb(1) / 2)
    ref = lnabs(mcomb(half) / Mh(half))
    L = math.log(c); Nstar = 2 * c * L
    pr("c = %d, N = %d (N/N* = %.2f), file %s" % (c, N, N / Nstar, path))
    pr("      s       x      ln G_meas    ln G_meas - c g - f1    ln G_A - c g - f1    D = ln G_meas - ln G_A    delta = D/(-ln cos(p/2))")
    for Sv in (1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11):
        j = int(round(Sv * c * L / (2 * math.pi)))
        if j >= N:
            break
        t = 2 * mp.pi * j / mp.log(c)
        X = Xi(t) / Xi0
        gm = (-1) ** j * mp.mpf(xs[j]) / mp.mpf(xs[0]) / X
        if gm <= 0:
            pr("   %6.3f   (sign of the measured coefficient is not that of Xi: skipped)" % (float(t) / c)); continue
        lgm = float(mp.log(gm))
        w = acb(arb(1) / 2, arb(mp.nstr(t, 50)))
        lgA = lnabs(mcomb(w) / Mh(w)) - ref
        x = float(t) / (4 * math.pi * c); p = math.asin(x)
        two = c * 2 * math.pi * (x * p + math.cos(p) - 1) - 4.5 * math.log(math.cos(p / 2)) - 0.5 * math.log(math.cos(p))
        D = lgm - lgA
        pr("   %6.3f  %6.4f   %10.4f      %+9.5f              %+9.5f            %+9.5f                %7.4f" % (
            float(t) / c, x, lgm, lgm - two, lgA - two, D, D / (-math.log(math.cos(p / 2)))))
    pr("")
