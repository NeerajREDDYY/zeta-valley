"""One relation between the two pictures (zero model and alias picture), checked zero by zero.

Alias picture: at a zero the upper branch carries  D_N(gamma) = sum_{n <= N} n^(-1/2 - i gamma),  N = floor(x_plus),  x_plus = sqrt(1 + e^{2w}).
Zero model:    the same place carries  e^{2 pi i S_k},  S_k = k - 1/2 - Nbar(gamma_k)   (PROVED identity: e^{2 pi i S_k} = -e^{-2 pi i Nbar(gamma_k)}).
Claim (approximate functional equation of zeta at a zero, lengths N and gamma/(2 pi N) = c sqrt(1 + e^{-2w})):
        D_N(gamma_k)  ~  e^{2 pi i S_k} * conj( D_M(gamma_k) ),      M = c sqrt(1 + e^{-2w})   (between c and 1.41 c),
so the zero model is the alias picture with the short sum  conj(D_M) = 1 + sum_{2 <= n <= M} n^(-1/2 + i gamma)  replaced by 1.
Test: all zeros with 1.02 <= x < 25 for a few cut-offs.  Smooth ends of the two sums (weight erfc-like in ln n) are used as a second variant,
because the functional equation with sharp ends has an error of the size of the last term.
Output: results/exp33_theory/tw11_duality.txt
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

def dsum(gam, length, sign, smooth):
    """sum_{n} wt(n) n^(-1/2 + sign i gamma); sharp: n <= length; smooth: wt = 0.5 erfc(ln(n/length) sqrt(gamma/2)) (the standard smooth cut)."""
    nmax = int(length.max() * (1.6 if smooth else 1.0)) + 2
    D = np.zeros(len(gam), dtype=complex)
    from scipy.special import erfc
    for n in range(1, nmax + 1):
        if smooth:
            wt = 0.5 * erfc(np.log(n / length) * np.sqrt(gam / 2))
        else:
            wt = (n <= length).astype(float)
        D += wt * n ** -0.5 * np.exp(sign * 1j * gam * math.log(n))
    return D

pr("   c      zeros   | sharp ends: corr(D_N, e^{2 pi i S} conj D_M)   rms |difference|   rms |D_N|  | smooth ends: corr   rms |difference|  |  with conj D_M replaced by 1 (zero model): corr   rms |difference|")
for c in (5.0, 7.0, 10.0, 20.0, 50.0):
    T = 4 * math.pi * c
    k0 = int(np.searchsorted(G, 1.02 * T)); k1 = int(np.searchsorted(G, 25 * T))
    g = G[k0:k1]; x = g / T; w = np.arccosh(x)
    k = np.arange(k0 + 1, k1 + 1)
    e2S = np.exp(2j * math.pi * (k - 0.5 - tw.nbar(g)))
    xp = np.sqrt(1 + np.exp(2 * w)); M = c * np.sqrt(1 + np.exp(-2 * w))
    res = []
    for smooth in (False, True):
        DN = dsum(g, xp if not smooth else g / (2 * math.pi * M), -1, smooth)     # smooth variant: lengths with N M = gamma / 2 pi exactly
        DM = dsum(g, M, +1, smooth)
        rhs = e2S * DM
        corr = abs(np.vdot(rhs, DN)) / math.sqrt(np.vdot(DN, DN).real * np.vdot(rhs, rhs).real)
        res.append((corr, math.sqrt(np.mean(np.abs(DN - rhs) ** 2)), math.sqrt(np.mean(np.abs(DN) ** 2))))
        if not smooth:
            DN0 = DN
    c1 = abs(np.vdot(e2S, DN0)) / math.sqrt(np.vdot(DN0, DN0).real * len(g))
    d1 = math.sqrt(np.mean(np.abs(DN0 - e2S) ** 2))
    pr("  %5.1f  %6d   |        %.3f                                   %.3f           %.3f     |      %.3f      %.3f           |          %.3f                                %.3f"
       % (c, len(g), res[0][0], res[0][1], res[0][2], res[1][0], res[1][1], c1, d1))
(OUT / "tw11_duality.txt").write_text("\n".join(out) + "\n")
