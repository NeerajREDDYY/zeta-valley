"""Zero by zero: which picture describes the TRUE lowest state above the end?

Input: results/exp33/zero_weights.json (written by experiments/exp33e_zero_weights.py): for 57 cut-offs c = 4 .. 7.5 the exact
weight W_k = 2 F(gamma_k)^2 / eps of every zeta zero with 1 <= x < 3, from the stored states.  Nothing is recomputed.

Two predictions for W_k / (envelope):
  (Z) zero model F33.4:   |e^{2 pi i S_k} + e^{i Phi}|^2 / 2 = 1 - cos(2 pi d_k)      (S_k = k - 1/2 - Nbar(gamma_k))
  (A) alias picture (Connes-Kastoris trial vector, tail = sum of aliases; see writeup/phase3_waves.md, section 3):
        |D_N(gamma_k) + e^{i Phi}|^2 / 2,    D_N(g) = sum_{n <= N} n^(-1/2 - i g),   N = floor(x_plus),  x_plus = sqrt(1 + e^{2w}),
      Phi = 2 pi [2 c g(x) - C + (C + 1/4)(2/pi) arcsin(1/x)]   (the phase of F33.19 with r0 = 0; r0 kept as an option).
Envelope: arcsec weight of the cell (as in exp33e) for (Z); for (A) the same cell weight times ln(gamma/2 pi) / ln(4c)
(the trial vector's |G|^2 does not carry the 1/(zero density) that the arcsec law has).
Reported: correlation of W_k with each prediction, zero by zero, in windows of x; and the straight line through the points.
Output: results/exp33_theory/tw3_zero_by_zero.txt
"""
import json
import math
from pathlib import Path

import numpy as np

import tw_core as tw
from zv.zeros import load_zeros_float

ROOT = Path(__file__).resolve().parents[2]
OUT = Path(__file__).resolve().parent
out = []


def pr(s=""):
    print(s, flush=True)
    out.append(s)


G = load_zeros_float(4000)


def D_alias(gam, x, mode="sharp", c=None):
    """D_N(gamma) with N = floor(sqrt(1 + e^{2w})) ('sharp'), or all n with a Fresnel-type smooth step ('smooth')."""
    w = np.arccosh(x)
    xp = np.sqrt(1 + np.exp(2 * w))
    D = np.ones(len(gam), dtype=complex)
    nmax = int(xp.max()) + 2
    for n in range(2, nmax + 1):
        if mode == "sharp":
            on = (xp >= n).astype(float)
        else:
            # distance of the stationary point x_plus from the alias edge x = n, in units of the stationary-phase width
            gp = 2 * math.pi * c
            width = 1 / np.sqrt(gp * np.maximum(xp * xp - 2, 1e-9) / (xp * xp - 1) ** 1.5)
            on = 0.5 * (1 + np.tanh((xp - n) / width))
        D += on * n ** -0.5 * np.exp(-1j * gam * math.log(n))
    return D


if __name__ == "__main__":
    data = json.load(open(ROOT / "results" / "exp33" / "zero_weights.json"))["rows"]
    rec = []
    for r in data:
        c = r["c"]
        k0 = r["k0"]
        x = np.array(r["x"])
        W = np.array(r["W"])
        wm = np.array(r["w_model"])
        n = min(len(x), len(wm))
        x, W, wm = x[:n], W[:n], wm[:n]
        gam = G[k0:k0 + n]
        assert np.allclose(gam / (4 * math.pi * c), x, rtol=1e-9), "zero list mismatch"
        k = np.arange(k0 + 1, k0 + n + 1)
        Sk = k - 0.5 - tw.nbar(gam)
        for r0flag in (True, False):
            Phi = tw.TWO_PI * (2 * c * tw.g_of(x) - 7 / 8 + (9 / 8) * (2 / math.pi) * np.arcsin(1 / x) - (tw.r0_of(gam) if r0flag else 0.0))
            Zp = 0.5 * np.abs(np.exp(1j * tw.TWO_PI * Sk) + np.exp(1j * Phi)) ** 2
            Ap = 0.5 * np.abs(D_alias(gam, x) + np.exp(1j * Phi)) ** 2
            As = 0.5 * np.abs(D_alias(gam, x, "smooth", c) + np.exp(1j * Phi)) ** 2
            dens = np.log(gam / tw.TWO_PI) / math.log(4 * c)
            for i in range(n):
                rec.append((c, x[i], W[i], wm[i], Zp[i], Ap[i], As[i], dens[i], r0flag))
    rec = np.array(rec, dtype=float)
    pr("Zero by zero on the stored true states, c = 4 .. 7.5 (57 cut-offs), zeros with 1 <= x < 3.")
    pr("Y = measured weight W_k / (arcsec weight of the cell).   Predictors: Z = 1 - cos(2 pi d_k) (zero model);")
    pr("A = |D_N + e^{i Phi}|^2 / 2 (alias picture, sharp entry of the aliases); As = the same with a smooth entry; 'xdens' = times ln(gamma/2pi)/ln(4c).")
    for r0flag in (1.0, 0.0):
        m0 = rec[:, 8] == r0flag
        pr("")
        pr("--- Phi with r0 %s ---" % ("as in exp33c" if r0flag else "= 0"))
        pr("   window of x        zeros   corr(Y,Z)  corr(Y,A)  corr(Y,A xdens)  corr(Y,As xdens) |  line Y = a + b Z      |  line Y = a + b (A xdens)")
        for a, b in ((1.0, 1.1), (1.1, 1.25), (1.25, 1.6), (1.6, 2.0), (2.0, 3.0), (1.0, 3.0), (1.1, 3.0)):
            m = m0 & (rec[:, 1] >= a) & (rec[:, 1] < b)
            Y = rec[m, 2] / rec[m, 3]
            Z = rec[m, 4]
            A = rec[m, 5]
            Ad = rec[m, 5] * rec[m, 7]
            Asd = rec[m, 6] * rec[m, 7]
            lz = np.polyfit(Z, Y, 1)
            la = np.polyfit(Ad, Y, 1)
            pr("   %.2f <= x < %.2f  %5d    %+.3f     %+.3f      %+.3f           %+.3f        |  %.3f + %.3f Z      |  %.3f + %.3f A"
               % (a, b, int(m.sum()), np.corrcoef(Y, Z)[0, 1], np.corrcoef(Y, A)[0, 1], np.corrcoef(Y, Ad)[0, 1], np.corrcoef(Y, Asd)[0, 1],
                  lz[1], lz[0], la[1], la[0]))
    # which of the two explains the cut-off dependence of the shares?  sum over zeros per cut-off
    pr("")
    pr("Per cut-off: sum over the zeros with 1 <= x < 3 of the measured weights, against the two model sums (r0 as in exp33c).")
    m0 = rec[:, 8] == 1.0
    cs = np.unique(rec[m0, 0])
    sW, sZ, sA = [], [], []
    for c in cs:
        m = m0 & (rec[:, 0] == c)
        sW.append(rec[m, 2].sum())
        sZ.append((rec[m, 3] * rec[m, 4]).sum())
        sA.append((rec[m, 3] * rec[m, 5] * rec[m, 7]).sum())
    sW, sZ, sA = map(np.array, (sW, sZ, sA))

    def detr(v):
        return v - np.polyval(np.polyfit(cs, v, 2), cs)
    pr("   measured share of the zeros 1 <= x < 3: mean %.3f, rms of its wave %.4f" % (sW.mean(), detr(sW).std()))
    pr("   zero model sum: mean %.3f, rms of wave %.4f, correlation with the measured share %+.3f" % (sZ.mean(), detr(sZ).std(), np.corrcoef(detr(sW), detr(sZ))[0, 1]))
    pr("   alias sum:      mean %.3f, rms of wave %.4f, correlation with the measured share %+.3f" % (sA.mean(), detr(sA).std(), np.corrcoef(detr(sW), detr(sA))[0, 1]))
    (OUT / "tw3_zero_by_zero.txt").write_text("\n".join(out) + "\n")
