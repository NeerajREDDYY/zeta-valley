"""T9 / coordinator's F29.9: size of the wave above the edge in the exact prolate model, against the closed form
      B^2 = 2^14 pi^4 c^(7/2) e^(-4 pi c) F(0)^2/Xi(0)^2        (wave: F = B (sinh 2w)^(-1/2) cos(phase), x = cosh w).
My derivation (phase3_proofs.md, T9.5): main wave = 2 K |mcomb(1/2+it)|, K = F(0) Mh(1/2)/(Xi(0) mcomb(1/2)),
mcomb = zero-integral combination of psi_0 and psi_4, Mh(w) = (w(w-1)/2) pi^(-w/2) Gamma(w/2).  So, exactly in the model,
      (wave size)^2 x sinh 2w / (F(0)^2/Xi(0)^2)  =  4 |Mh(1/2)|^2 |mcomb(1/2+it)|^2 sinh 2w / |mcomb(1/2)|^2 .
The script prints this number divided by 2^14 pi^4 c^(7/2) e^(-4 pi c).  It must tend to 1 for large c.
Also printed: the two-wave form, in which psi_0 is kept:  |1 - r e^(-2 i arcsin(1/x))|^2 with r = m4(1)/m0(1) (normalised functions).
Output: t9_wave_const.txt
"""
import math, sys
import mpmath as mp
sys.path.insert(0, "results/exp25_theory")
from flint import acb, arb
import pm
mp.mp.dps = 40
out = open("results/exp25_theory/t9_wave_const.txt", "w")
def pr(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); out.write(s + "\n")
def tomp(z):
    return mp.mpc(mp.mpf(z.real.str(40, radius=False)), mp.mpf(z.imag.str(40, radius=False)))
pr("exact prolate model: (wave size)^2 sinh(2w) Xi(0)^2/F(0)^2 divided by 2^14 pi^4 c^(7/2) e^(-4 pi c)")
pr("   c      x = 1.2     1.5       2         3         5         8        12     |  3/(64 gamma^2)   m4(1)/m0(1) exact")
for c in (5, 8, 13, 20, 30, 50, 100):
    S = pm.setup(c, ns=(0, 4), verbose=False)
    one = acb(1)
    m0_1, m4_1 = pm.m_over_psi1(S, 0, one), pm.m_over_psi1(S, 4, one)
    mcomb = lambda w: m4_1 * pm.m_over_psi1(S, 0, w) - m0_1 * pm.m_over_psi1(S, 4, w)
    half = acb(arb(1) / 2)
    Mh_half = mp.mpf(1) / 8 * mp.pi ** (-mp.mpf(1) / 4) * mp.gamma(mp.mpf(1) / 4)
    ref = abs(tomp(mcomb(half)))
    B2 = 2 ** 14 * mp.pi ** 4 * mp.mpf(c) ** 3.5 * mp.exp(-4 * mp.pi * c)
    row = []
    for x in (1.2, 1.5, 2, 3, 5, 8, 12):
        t = 4 * mp.pi * c * x
        w = mp.acosh(x)
        val = 4 * Mh_half ** 2 * abs(tomp(mcomb(acb(arb(0.5), arb(mp.nstr(t, 30)))))) ** 2 * mp.sinh(2 * w) / ref ** 2
        row.append(float(val / B2))
    g = 2 * math.pi * c
    r = float(tomp(m4_1).real / tomp(m0_1).real)
    pr("  %3d   " % c + "  ".join("%8.4f" % v for v in row) + "   |   %.3e       %.3e" % (3 / (64 * g * g), r))
