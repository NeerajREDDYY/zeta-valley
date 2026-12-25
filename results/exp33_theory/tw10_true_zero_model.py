"""What the zero model (F33.4) gives with the TRUE zeta zeros, wave by wave, at small and at large cut-offs.

P(c) = sum over zeros above the end of w_k (1 - cos 2 pi d_k)  (tw_core.model_sum; r0 as in exp33c).
Two kinds of weights:  'cell' (exp33c: arcsec measure of the cell half-way to the two neighbouring TRUE zeros)
                       'own'  (arcsec measure of a cell of the SMOOTH width 1/(dNbar/dx) around the zero: depends on the zero's own place only).
For each wave (whole numbers n, ratios A/B) the fitted coefficient = amplitude / amp_sp(x*, c) (the law's size with weight 1), sign from the phase.
Candidates:  first order of F33.19:  a_q (prime powers), -a_q1 a_q2 (pairs);
             'resummed' (explicit formula + Ramanujan expansion of Lambda, DERIVED in writeup/phase3_waves.md, own weights):
                         mu(B)/phi(B) / sqrt(A/B) / ln(2 c x*)       (whole numbers: B = 1).
Nothing is fitted.  Output: results/exp33_theory/tw10_true_zero_model.txt
"""
import math
from pathlib import Path
import numpy as np
import tw_core as tw
from zv.zeros import load_zeros_float

OUT = Path(__file__).resolve().parent
out = []
def pr(s=""):
    print(s, flush=True); out.append(s)
G = load_zeros_float(100000)

def P_of(c, kind, xmax):
    x, dk, w, val = tw.model_sum(G, c, xmax=xmax, weights="cell", parts=True)
    if kind == "own":
        g = x * 4 * math.pi * c
        dx = 1 / (2 * c * np.log(g / tw.TWO_PI))
        w = tw.W_arc(x + dx / 2) - tw.W_arc(np.maximum(x - dx / 2, 1.0))
        val = w * (1 - np.cos(tw.TWO_PI * dk))
    return float(val.sum())

A_Q = {2: 1 / math.sqrt(2), 3: 1 / math.sqrt(3), 4: 0.25, 5: 1 / math.sqrt(5), 7: 1 / math.sqrt(7), 6: 0.0}
MU = {1: 1, 2: -1, 3: -1, 4: 0, 5: -1, 6: 1}
PHI = {1: 1, 2: 1, 3: 2, 4: 2, 5: 4, 6: 2}
WAVES = [(2, 1), (3, 1), (4, 1), (5, 1), (6, 1), (3, 2), (5, 2), (5, 3), (4, 3), (7, 5), (7, 2)]
for (c1, c2, xmax) in ((4.0, 12.0, 40.0), (40.0, 60.0, 40.0), (200.0, 220.0, 25.0)):
    cs = np.arange(c1, c2 + 1e-9, 1 / 32)
    cm = 0.5 * (c1 + c2)
    fr = [a / b - b / a for a, b in WAVES]
    pr("")
    pr("zeta, true zeros, c = %g .. %g (step 1/32, %d cut-offs); joint fit of %d waves, cubic trend, amplitudes ~ 1/sqrt(c)" % (c1, c2, len(cs), len(fr)))
    pr("   wave   rhythm |  first order (F33.19)  resummed |  cell weights: coeff  phase off |  own weights: coeff  phase off")
    fits = {}
    for kind in ("cell", "own"):
        P = np.array([P_of(c, kind, xmax) for c in cs])
        fits[kind] = tw.fit_waves(cs, P, fr, order=3)[0]
    for (a, b), f_ in zip(WAVES, fr):
        r = a / b
        xs = (r + 1 / r) / 2
        first = A_Q.get(a, 0.0) if b == 1 else -A_Q.get(a, 0.0) * A_Q.get(b, 0.0)
        res = MU[b] / PHI[b] / math.sqrt(r) / math.log(2 * cm * xs)
        line = "   %d/%d    %.3f  |      %+.3f            %+.3f   |" % (a, b, f_, first, res)
        for kind in ("cell", "own"):
            amp, ph = fits[kind][f_]
            coef = amp / tw.amp_sp(xs, 1.0)
            dph = tw.cyc(ph - tw.phase_const(xs, cm) % 1.0)          # relative to a wave with POSITIVE coefficient
            sgn = 1.0
            if abs(dph) > 0.25:
                sgn = -1.0
                dph = tw.cyc(dph - 0.5)
            line += "       %+.3f     %+.3f     |" % (sgn * coef, dph)
        pr(line)
(OUT / "tw10_true_zero_model.txt").write_text("\n".join(out) + "\n")
