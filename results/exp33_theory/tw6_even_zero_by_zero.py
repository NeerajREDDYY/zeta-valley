"""Zero by zero again, now with the EVEN (symmetrised) trial vector.

The true lowest state is even under u -> 1/u.  For k_s = (k + k o inv)/2 the transform at a zeta zero is the REAL PART of the
tail transform:  F_s(gamma) = -Re[ e^{i gamma L/2} R(gamma) ],  and in WKB (writeup/phase3_waves.md, section 4)
    F_s(gamma_k)^2 = |G|^2 ( Re[ e^{-i (pi S_k + Phi/2)} ( e^{i Phi} + D_N(gamma_k) ) ] )^2 ,
    S_k = k - 1/2 - Nbar(gamma_k),  D_N = sum_{n <= N} n^(-1/2 - i gamma),  N = floor(sqrt(1 + e^{2w})).
Predictors compared on the stored exact weights W_k (results/exp33/zero_weights.json, c = 4 .. 7.5, zeros with 1 <= x < 3):
   Z  = 1 - cos(2 pi d_k)                         zero model (F33.4)
   A  = |e^{i Phi} + D_N|^2 / 2                   alias picture, trial vector as published (not even)
   E  = (Re[e^{-i(pi S + Phi/2)}(e^{i Phi} + D_N)])^2      even trial vector
   E1 = the same with D_N = 1 (alias 1 only):  4 cos^2(Phi/2) cos^2(pi S)
Output: results/exp33_theory/tw6_even_zero_by_zero.txt
"""
import json, math
from pathlib import Path
import numpy as np
import tw_core as tw
from tw3_zero_by_zero import D_alias, G

ROOT = Path(__file__).resolve().parents[2]
OUT = Path(__file__).resolve().parent
out = []
def pr(s=""):
    print(s, flush=True); out.append(s)

data = json.load(open(ROOT / "results" / "exp33" / "zero_weights.json"))["rows"]
rows = {True: [], False: []}
for r in data:
    c = r["c"]; k0 = r["k0"]
    x = np.array(r["x"]); W = np.array(r["W"]); wm = np.array(r["w_model"])
    n = min(len(x), len(wm)); x, W, wm = x[:n], W[:n], wm[:n]
    gam = G[k0:k0 + n]
    k = np.arange(k0 + 1, k0 + n + 1)
    Sk = k - 0.5 - tw.nbar(gam)
    D = D_alias(gam, x)
    dens = np.log(gam / tw.TWO_PI) / math.log(4 * c)
    for r0flag in (True, False):
        Phi = tw.TWO_PI * (2 * c * tw.g_of(x) - 7 / 8 + (9 / 8) * (2 / math.pi) * np.arcsin(1 / x) - (tw.r0_of(gam) if r0flag else 0.0))
        Z = 0.5 * np.abs(np.exp(1j * tw.TWO_PI * Sk) + np.exp(1j * Phi)) ** 2
        A = 0.5 * np.abs(D + np.exp(1j * Phi)) ** 2
        E = (np.exp(-1j * (math.pi * Sk + Phi / 2)) * (np.exp(1j * Phi) + D)).real ** 2
        E1 = (np.exp(-1j * (math.pi * Sk + Phi / 2)) * (np.exp(1j * Phi) + 1)).real ** 2
        # the "other" real part (odd combination), as a control
        O = (np.exp(-1j * (math.pi * Sk + Phi / 2)) * (np.exp(1j * Phi) + D)).imag ** 2
        for i in range(n):
            rows[r0flag].append((c, x[i], W[i] / wm[i], Z[i], A[i], E[i], E1[i], O[i], dens[i]))
pr("Zero by zero on the stored true states (c = 4 .. 7.5, 57 cut-offs).  Y = W_k / (arcsec weight of the cell).")
pr("Correlation of Y with:  Z zero model;  A alias (not even);  E even trial vector;  E1 even, alias 1 only;  O = odd part (control);  'd' = times ln(gamma/2pi)/ln(4c)")
for r0flag in (True, False):
    rec = np.array(rows[r0flag])
    pr("")
    pr("--- Phi with r0 %s ---" % ("as in exp33c" if r0flag else "= 0 (the trial vector's own phase)"))
    pr("   window of x        zeros    Z       A       E       E d     E1      O     |  line Y = a + b E d")
    for a, b in ((1.0, 1.1), (1.1, 1.25), (1.25, 1.6), (1.6, 2.0), (2.0, 3.0), (1.0, 3.0)):
        m = (rec[:, 1] >= a) & (rec[:, 1] < b)
        Y = rec[m, 2]
        cc = [np.corrcoef(Y, rec[m, j])[0, 1] for j in (3, 4, 5)] + [np.corrcoef(Y, rec[m, 5] * rec[m, 8])[0, 1]] + [np.corrcoef(Y, rec[m, j])[0, 1] for j in (6, 7)]
        ln = np.polyfit(rec[m, 5] * rec[m, 8], Y, 1)
        pr("   %.2f <= x < %.2f  %5d   %+.3f  %+.3f  %+.3f  %+.3f  %+.3f  %+.3f  |  %.3f + %.3f E" % ((a, b, int(m.sum())) + tuple(cc) + (ln[1], ln[0])))
(OUT / "tw6_even_zero_by_zero.txt").write_text("\n".join(out) + "\n")
