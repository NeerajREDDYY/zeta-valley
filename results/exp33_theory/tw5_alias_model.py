"""The alias picture as a NUMERICAL model: Weil form of the Connes-Kastoris trial vector = sum over the zeta zeros of
|Mellin transform of the tail|^2, with the tail built from the integer aliases of the prolate function in WKB form.

    k = E(f) on the window,   Q(k) = sum over zeros |r^(gamma)|^2,   r = E(f) below the window = sum_{n>=1} T_n,
    T_n(u) = u^(-1/2) fhat(n/u)  (u < 1/lambda);  in s = ln(1/(lambda u)) >= 0:   r(s) = e^{s/2} sum_n chi(n) P(n e^s),
    P(x) = (2/sqrt(pi)) cos(gp sqrt(x^2-1) - (np + 1/2) arccos(1/x) - pi/4) / (x^(1/2) (x^2-1)^(1/4)),  x > 1,
    gp = 2 pi d  (d = cut-off / conductor),  np = prolate index = 4C + 1/2  (4 zeta, 1 odd, 0 even character).
    R(t) = integral_0^inf r(s) e^{i t s} ds   (FFT),   A(d) = 2 sum_{gamma > end} |R(gamma)|^2  (in units of b^2 delta_np).
WKB form: Connes-Kastoris, arXiv:2612.11934, Remark 10.2 (quoted formula) with the index term as in F29.7.  Everything else
(the sum over the zeros instead of the L2 norm, the FFT, the comparison) is this helper's.  Nothing is fitted.
Options:  r0 = 1: the lower branch of T_1 (1 < x < sqrt 2) gets the extra phase 2 pi r0 of F29.7 (a property of the true
state that the trial vector does not have; put in by hand, to see what it does to the phases).

    PYTHONPATH=src:experiments:results/exp33_theory ./.venv/bin/python results/exp33_theory/tw5_alias_model.py
Output: results/exp33_theory/tw5_alias_model.txt, .json
"""
import json
import math
import sys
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


G = load_zeros_float(100000)
DS = 1.0e-4
NFFT = 1 << 20


def tail_profile(d, n_p, chi=None, xcut=70.0, r0=0, cfull=None, only=None):
    """r(s) on the midpoint grid.  only = set of aliases to keep (None = all)."""
    gp = 2 * math.pi * d
    smax = math.log(xcut)
    s = (np.arange(int(smax / DS)) + 0.5) * DS
    es = np.exp(s)
    r = np.zeros(len(s))
    nmax = int(xcut)
    for n in range(1, nmax + 1):
        ch = 1 if chi is None else chi(n)
        if ch == 0 or (only is not None and n not in only):
            continue
        x = n * es
        m = x < xcut
        if not m.any():
            break
        xm = x[m]
        ph = gp * np.sqrt(xm * xm - 1) - (n_p + 0.5) * np.arccos(1 / xm) - math.pi / 4
        if r0 and n == 1:
            cf = cfull if cfull else d
            low = xm < math.sqrt(2.0)
            hgt = cf * xm * xm / np.sqrt(xm * xm - 1)                 # gamma f / 2 pi on the lower branch
            r0v = np.arctan(math.pi / (2 * np.log(np.maximum(hgt, 1.5)))) / tw.TWO_PI
            blend = np.clip((math.sqrt(2.0) - xm) / 0.08, 0.0, 1.0)
            ph = ph + r0 * tw.TWO_PI * r0v * low * blend
        taper = np.where(xm < 0.8 * xcut, 1.0, 0.5 * (1 + np.cos(math.pi * (xm - 0.8 * xcut) / (0.2 * xcut))))
        r[m] += ch * (2 / math.sqrt(math.pi)) * np.cos(ph) / (np.sqrt(xm) * (xm * xm - 1) ** 0.25) * taper
    return s, np.sqrt(es) * r


def alias_sum(d, n_p=4, C=7 / 8, chi=None, f=1.0, zeros=None, xmax=25.0, r0=0, only=None, parts=False):
    Z = G if zeros is None else zeros
    s, r = tail_profile(d, n_p, chi, xcut=2.6 * xmax, r0=r0, cfull=f * d, only=only)
    # R(t) = sum r(s_j) e^{i t s_j} DS ; FFT gives t_m = 2 pi m / (NFFT DS)
    buf = np.zeros(NFFT)
    buf[:len(r)] = r
    Rf = np.conj(np.fft.rfft(buf)) * DS                      # sum r e^{+i t s_j'} with s_j' = j DS
    dt = tw.TWO_PI / (NFFT * DS)
    T = 4 * math.pi * d
    k0 = int(np.searchsorted(Z, T))
    k1 = int(np.searchsorted(Z, xmax * T))
    g = Z[k0:k1]
    # the midpoint shift e^{i t DS/2} does not change |R|; interpolate linearly on the fine grid
    idx = g / dt
    i0 = np.floor(idx).astype(int)
    w1 = idx - i0
    Rg = Rf[i0] * (1 - w1) + Rf[i0 + 1] * w1
    val = 2 * np.abs(Rg) ** 2
    if parts:
        return g / T, val
    return float(val.sum())


def detr(c, v, order=3):
    u = (c - c.mean()) / (c.max() - c.min())
    return v - np.polyval(np.polyfit(u, v, order), u)


def joint(c, y, fr):
    cols = [np.ones(len(c))]
    for f_ in fr:
        cols += [np.cos(tw.TWO_PI * f_ * c), np.sin(tw.TWO_PI * f_ * c)]
    A = np.vstack(cols).T
    co = np.linalg.lstsq(A, y, rcond=None)[0]
    res = {}
    for i, f_ in enumerate(fr):
        a, b = co[1 + 2 * i], co[2 + 2 * i]
        res[f_] = (math.hypot(a, b), (math.atan2(-b, a) / tw.TWO_PI) % 1.0)
    return res, float(1 - np.var(y - A @ co) / np.var(y))


if __name__ == "__main__":
    lim = json.load(open(ROOT / "results" / "exp33" / "limits.json"))
    cs = np.array(sorted(float(k) for k in lim if 4 - 1e-9 <= float(k) <= 12 + 1e-9 and abs(float(k) * 16 - round(float(k) * 16)) < 1e-9))
    rho = np.array([lim["%g" % v]["rho_inf"] for v in cs])
    y = detr(cs, np.log(rho))
    NK = 0.219247                                             # ||k||^2 in the limit (tw4_norm_k.py)
    res = {"c": cs.tolist(), "ln_rho_wave": y.tolist()}
    pr("zeta, c = %g .. %g (%d cut-offs of limits.json).  Alias model A(c) = 2 sum over zeros above the end (x < 25) of |R(gamma)|^2." % (cs[0], cs[-1], len(cs)))
    variants = [("trial vector (all aliases)", dict()),
                ("trial vector + r0 in the lower branch", dict(r0=1)),
                ("trial vector - r0 in the lower branch", dict(r0=-1)),
                ("alias 1 only (no arithmetic)", dict(only={1})),
                ("aliases 1, 2 only", dict(only={1, 2})),
                ("aliases 1, 2, 3 only", dict(only={1, 2, 3}))]
    fr_named = [("2", 1.5), ("3", 8 / 3), ("4", 3.75), ("5", 4.8), ("6", 35 / 6), ("3/2", 5 / 6), ("5/3", 16 / 15), ("5/2", 2.1), ("7/5", 24 / 35)]
    fr = [f_ for _, f_ in fr_named]
    fit_meas, share_meas = joint(cs, y, fr)
    pr("measured ln rho (cubic trend removed): rms %.4f; joint fit of %d fixed frequencies explains %.1f%%" % (y.std(), len(fr), 100 * share_meas))
    for name, kw in variants:
        A = np.array([alias_sum(c, **kw) for c in cs])
        res[name] = A.tolist()
        ya = detr(cs, np.log(A))
        cc = float(np.corrcoef(ya, y)[0, 1])
        slope = float(np.dot(ya, y) / np.dot(ya, ya))
        pr("")
        pr("%s:  mean A = %.3f (c = 4: %.3f, c = 12: %.3f);  rho_trial = (8/11) A / ||k||^2 = %.2f .. %.2f"
           % (name, A.mean(), A[0], A[-1], (8 / 11) * A[0] / NK, (8 / 11) * A[-1] / NK))
        pr("    wave of ln A: rms %.4f (measured %.4f);  correlation with the measured wave %+.3f;  best factor measured/model %.3f" % (ya.std(), y.std(), cc, slope))
        fit_mod, share_mod = joint(cs, ya, fr)
        pr("    wave      measured amp  phase |  model amp  phase | amp ratio meas/model   phase diff (cycles)")
        for (nm, f_) in fr_named:
            am, pm = fit_meas[f_]
            aa, pa = fit_mod[f_]
            pr("    %-5s (%.3f)  %.4f    %.3f |  %.4f    %.3f |      %.2f               %+.3f" % (nm, f_, am, pm, aa, pa, am / aa if aa > 0 else float("nan"), tw.cyc(pm - pa)))
    (OUT / "tw5_alias_model.json").write_text(json.dumps(res))
    (OUT / "tw5_alias_model.txt").write_text("\n".join(out) + "\n")
