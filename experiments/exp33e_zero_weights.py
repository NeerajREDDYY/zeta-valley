"""Experiment 33, part 7: where does the wave of rho(c) come from, zero by zero?  A direct look at the stored states.

    PYTHONPATH=src:experiments ./.venv/bin/python experiments/exp33e_zero_weights.py [cmin cmax [tag]]

For every cut-off of the fine scan (largest stored size) the weight of every zeta zero in the sum rule,
    W_k = 2 F(gamma_k)^2 / eps        (sum over all zeros = 1; experiment 28),
is computed exactly from the stored state: F(t) = 2 L^(-1/2) sin(t L/2) S(t), S(t) = sum_j xi_j / (t - t_j), xi scaled to length 1.
Zeros up to 3 times the end (x = gamma/(4 pi c) < 3), heights known to 1e-30.  Then rho_N = eps_N/delta_4 is split:
    rho_N = sum of rho_N W_k over groups of zeros:  below the end;  1 <= x < 1.25;  1.25 <= x < 1.6;  1.6 <= x < 2;  2 <= x < 3;  rest.
Questions: which group carries the wave?  Does each W_k follow sin^2(pi d_k) (d_k: distance of the zeta zero from the
lattice of zeros of F given by the level formula F29.7), as the zero model of F33.4 assumes?
Output: results/exp33/zero_weights<tag>.txt, .json
"""
import glob
import json
import math
import sys
from fractions import Fraction
from pathlib import Path

import numpy as np
from flint import arb, ctx

import exp33c_zero_model as zm
from zv import ccm

ROOT = Path(__file__).resolve().parents[1]
RES = ROOT / "results"
out = []


def pr(s=""):
    print(s, flush=True)
    out.append(s)


ZSTR = [ln.split()[1] for ln in open(ROOT / "data" / "zeros_3000.txt") if not ln.startswith("#")]
ZF = np.array([float(z) for z in ZSTR])
GROUPS = [(0.0, 1.0), (1.0, 1.25), (1.25, 1.6), (1.6, 2.0), (2.0, 3.0)]


def weights(path):
    d = json.load(open(path))
    ctx.prec = 1024
    cq = Fraction(d["cutoff"])
    c = float(cq)
    L = arb(d["L"])
    xi = [arb(x) for x in d["xi"]]
    eps = arb(d["smallest_eigenvalue"])
    eps = eps * (xi[0] ** 2 + 2 * sum((x * x for x in xi[1:]), arb(0)))      # the stored vector is not of length 1
    T = 4 * math.pi * c
    n = int(np.searchsorted(ZF, 3.0 * T))
    W = []
    for k in range(n):
        g = arb(ZSTR[k])
        S = ccm.xihat_factor(xi, L, g).real
        F2 = 4 / L * (g * L / 2).sin() ** 2 * S * S
        W.append(float((2 * F2 / eps).mid()))
    return c, int(d["N"]), float(arb(d["smallest_eigenvalue"]).log().mid()), np.array(W)


if __name__ == "__main__":
    cmin = float(sys.argv[1]) if len(sys.argv) > 1 else 4.0
    cmax = float(sys.argv[2]) if len(sys.argv) > 2 else 7.5
    tag = sys.argv[3] if len(sys.argv) > 3 else ""
    best = {}
    for f in glob.glob(str(RES / "exp33" / "runs" / "c*_N*.json")):
        lab, N = Path(f).stem[1:].split("_N")
        c = float(lab.replace("p", "."))
        if cmin - 1e-9 <= c <= cmax + 1e-9 and abs(c * 16 - round(c * 16)) < 1e-9:
            best.setdefault(c, []).append((int(N), f))
    lim = json.load(open(RES / "exp33" / "limits.json"))
    rows = []
    pr("Shares of the eigenvalue by groups of zeta zeros (x = height / end of the method), from the stored states.")
    pr("")
    pr("     c     N   rho_N |  below    1-1.25  1.25-1.6  1.6-2    2-3     rest | first zero above the end: x, weight, sin^2(pi d)")
    for c in sorted(best):
        # the size nearest z = 4.7 if stored, else the largest (so that all cut-offs are compared at the same z)
        N1 = lim["%g" % c]["N1"] if "%g" % c in lim else None
        cand = sorted(best[c])
        N, f = min(cand, key=lambda t: abs(t[0] / N1 - 4.7)) if N1 else cand[-1]
        c_, N, le, W = weights(f)
        g = RES / "exp33" / "guess" / ("c%s.json" % Path(f).stem[1:].split("_N")[0])
        ld4 = json.load(open(g))["ln_delta4"]
        rho = math.exp(le - ld4)
        T = 4 * math.pi * c
        x = ZF[:len(W)] / T
        sh = [float(W[(x >= a) & (x < b)].sum()) for a, b in GROUPS]
        rest = 1.0 - sum(sh)
        k0 = int(np.searchsorted(ZF, T))
        tot, parts = zm.P(c, 3.0)
        d = [p[1] for p in parts]
        rows.append({"c": c, "N": N, "rho_N": rho, "shares": sh, "rest": rest, "k0": k0,
                     "x": x[k0:].tolist(), "W": W[k0:].tolist(), "d": d[:len(W) - k0], "w_model": [p[2] for p in parts][:len(W) - k0]})
        pr("  %7.4f %4d  %6.3f | %6.3f   %6.3f   %6.3f   %6.3f  %6.3f  %6.3f | %.3f  %.4f  %.3f"
           % (c, N, rho, sh[0], sh[1], sh[2], sh[3], sh[4], rest, x[k0], W[k0], math.sin(math.pi * d[0]) ** 2))
    cs = np.array([r["c"] for r in rows])
    rho = np.array([r["rho_N"] for r in rows])
    trend = np.polyval(np.polyfit(cs, rho, 2), cs)
    wave = rho - trend
    pr("")
    pr("rho_N minus its slow trend: rms %.3f.  Part of this wave carried by each group (covariance of the group's piece of rho with the wave, divided by the variance of the wave; the parts add up to 1):" % wave.std())
    names = ["below the end", "1 <= x < 1.25", "1.25 <= x < 1.6", "1.6 <= x < 2", "2 <= x < 3", "rest (x >= 3)"]
    parts_ = []
    for i, nm in enumerate(names):
        piece = rho * np.array([(r["shares"][i] if i < 5 else r["rest"]) for r in rows])
        part = float(np.cov(piece, wave)[0, 1] / np.var(wave, ddof=1))
        parts_.append(part)
        pr("    %-16s mean share %.3f   part of the wave %+.3f" % (nm, float(np.mean(piece / rho)), part))
    # zero by zero: weight against sin^2(pi d)
    X, Y, M = [], [], []
    for r in rows:
        for xk, wk, dk, wm in zip(r["x"], r["W"], r["d"], r["w_model"]):
            if xk < 2.0:
                X.append(math.sin(math.pi * dk) ** 2)
                Y.append(wk / wm if wm > 0 else float("nan"))
                M.append(xk)
    X, Y, M = np.array(X), np.array(Y), np.array(M)
    pr("")
    pr("Zero by zero (all zeros with 1 <= x < 2, %d of them): measured weight / (arcsec weight of its cell) against 2 sin^2(pi d):" % len(X))
    for a, b in ((1.0, 1.1), (1.1, 1.25), (1.25, 1.6), (1.6, 2.0)):
        m = (M >= a) & (M < b)
        if m.sum() > 5:
            sl = np.polyfit(2 * X[m], Y[m], 1)
            pr("    %.2f <= x < %.2f: %4d zeros; correlation %+.3f; straight line: weight ratio = %.3f + %.3f x 2 sin^2(pi d)   (the model says 0 + 1)"
               % (a, b, int(m.sum()), float(np.corrcoef(X[m], Y[m])[0, 1]), sl[1], sl[0]))
    (RES / "exp33" / ("zero_weights%s.json" % tag)).write_text(json.dumps({"rows": rows, "wave_parts": dict(zip(names, parts_))}))
    (RES / "exp33" / ("zero_weights%s.txt" % tag)).write_text("\n".join(out) + "\n")
