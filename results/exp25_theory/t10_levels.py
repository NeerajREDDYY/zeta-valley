"""Check of the coordinator's formula F29.7 for the zeros of F above 4 pi c, and a uniform (Airy) version of it.

Zero number k of F (k = 1, 2, ...; positive zeros) sits at ring position k + m_k,  m_k = t_k L/(2 pi) - k.

(W) WKB formula of F29.7 for x = t/(4 pi c) = cosh w > 1:
        m = 2c [e^-w - cosh w ln(1 + e^-2w)] - (kappa/(4 pi)) arcsin(1/x) + r0,      kappa = 2n+1 = 9.
    My bookkeeping of the constants (see phase3_proofs.md, part T10) gives r0 = (kappa - 9)/8, so r0 = 0 for kappa = 9.
(U) uniform formula through the turning point, no fitted number:
        m(t) = t L/(2 pi) - theta_RS(t)/pi - 3/2 + Phi(Z(t))/pi,
    Phi(Z) = the continuous phase arctan(Ai(Z)/Bi(Z)) (0 far below, pi/6 at Z = 0, (2/3)|Z|^(3/2) + pi/4 far above),
    Z from the exact characteristic angle: cos th = (tau + kappa/(gamma tau))/2, tau = t/gamma, gamma = 2 pi c,
    (2/3) Z^(3/2) = (gamma/2) * integral of th between tau and the turning point tau_tp = 1 + sqrt(1 - kappa/gamma).
Both are tested with kappa = 9 (the prolate index 4) and with kappa = 9 + 2 delta (delta fitted: the "index excess").

Input (read only): results/exp29/levels_N480.json (c = 5, 8, 13, 20), results/exp24/runs/c{30,40,50}_N*.json.
Output: t10_levels.txt
"""
import json, math, sys
from pathlib import Path
import numpy as np
from scipy.special import airy
from scipy.integrate import cumulative_trapezoid

ROOT = Path(".")
out = open(ROOT / "results/exp25_theory/t10_levels.txt", "w")
def pr(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); out.write(s + "\n")

def theta_rs(t):
    return t / 2 * np.log(t / (2 * math.pi * math.e)) - math.pi / 8 + 1 / (48 * t) + 7 / (5760 * t ** 3)

def lead(x):
    w = np.arccosh(x)
    return np.exp(-w) - np.cosh(w) * np.log1p(np.exp(-2 * w))

def phase_fun(c, kappa, tmax):
    """returns a function t -> Phi(Z(t)) (continuous Airy phase) for cut-off c and the given kappa"""
    g = 2 * math.pi * c
    ttp = 1 + math.sqrt(1 - kappa / g)
    # above the turning point: zeta(tau) = (g/2) int_ttp^tau arccosh(u) dtau
    # substitution near the turning point is not needed for a fine grid: integrand ~ sqrt(tau - ttp)
    def U(tau): return (tau + kappa / (g * tau)) / 2
    ta = ttp + (np.linspace(0, 1, 200001) ** 2) * (tmax / g - ttp + 1e-9)
    qa = np.arccosh(np.maximum(U(ta), 1.0))
    za = (g / 2) * cumulative_trapezoid(qa, ta, initial=0.0)
    lo = max(0.02, 2 * kappa / g) if kappa / g < 0.4 else 0.6
    tb = ttp - (np.linspace(0, 1, 200001) ** 2) * (ttp - lo)
    thb = np.arccos(np.minimum(U(tb), 1.0))
    zb = (g / 2) * cumulative_trapezoid(thb, -tb, initial=0.0)      # positive, grows going down
    def Phi(t):
        tau = np.asarray(t) / g
        res = np.zeros_like(tau)
        up = tau >= ttp
        zeta = np.interp(tau[up], ta, za)
        Z = -(1.5 * zeta) ** (2 / 3)
        ai, _, bi, _ = airy(Z)
        ph = np.arctan2(ai, bi)                      # in (-pi, pi]
        asym = zeta + math.pi / 4
        k = np.where(Z < -2.0, np.round((asym - ph) / math.pi), 0.0)
        res[up] = ph + math.pi * k
        dn = ~up
        zeta = np.interp(-tau[dn], -tb, zb)
        Z = (1.5 * zeta) ** (2 / 3)
        ai, _, bi, _ = airy(np.minimum(Z, 60.0))
        res[dn] = np.arctan2(ai, bi)
        return res
    return Phi

def load():
    runs = {}
    big = json.loads((ROOT / "results/exp29/levels_N480.json").read_text())["levels"]
    for c in (5, 8, 13, 20):
        runs[c] = (480, np.sort(np.array([float(v) for v in big[str(c)]])))
    for c in (30, 40, 50):
        path = next((ROOT / "results/exp24/runs").glob("c%d_N*.json" % c))
        d = json.loads(path.read_text())
        z = np.sort(np.array([float(s) for s in d["all_zeros_of_transform"]]))
        runs[c] = (int(d["N"]), z[z > 0])
    return runs

runs = load()
grid = (0.6, 0.8, 0.9, 0.95, 1.0, 1.05, 1.1, 1.2, 1.3, 1.5, 2.0, 3.0, 4.0, 6.0)
pr("Residual  m_k - formula, mean in a window around x (window half-width 0.04 x + 0.01), in ring spacings.")
pr("(U9)  = uniform formula, kappa = 9, nothing fitted.   (W9) = WKB formula of F29.7 with kappa = 9 and r0 = 0 (only x > 1).")
pr("(Ud)  = uniform formula with kappa = 9 + 2 delta, delta fitted on 1.03 < x < 0.9 x (ring top).")
res = {}
for c, (N, z) in runs.items():
    L = math.log(c); R = 4 * math.pi * c; top = 2 * math.pi * N / L
    k = np.arange(1, len(z) + 1)
    m = z * L / (2 * math.pi) - k
    x = z / R
    ok = z < 0.9 * top
    base = z * L / (2 * math.pi) - theta_rs(z) / math.pi - 1.5
    def model(kappa):
        return base + phase_fun(c, kappa, z.max() * 1.001)(z) / math.pi
    mU9 = model(9.0)
    # fit delta: scan
    sel = ok & (x > 1.03)
    best = None
    if sel.sum() >= 8:
        ds = np.linspace(-1.0, 2.5, 141)
        sq = [np.mean((m[sel] - model(9.0 + 2 * dl)[sel]) ** 2) for dl in ds]
        i = int(np.argmin(sq)); best = (ds[i], math.sqrt(sq[i]))
        # error bar: curvature of the parabola and effective number of independent points = n/3
        if 0 < i < len(ds) - 1:
            h = ds[1] - ds[0]; curv = (sq[i + 1] - 2 * sq[i] + sq[i - 1]) / h ** 2
            err = math.sqrt(2 * sq[i] / (curv * max(sel.sum() / 3.0, 1.0))) if curv > 0 else float("nan")
        else:
            err = float("nan")
        mUd = model(9.0 + 2 * best[0])
    # one-parameter WKB fit:  rem = -(9/4pi) asin(1/x) + (delta/2pi)(pi/2 - asin(1/x))
    selw = ok & (x > 1.15)
    wk = None
    if selw.sum() >= 8:
        rem = m[selw] - 2 * c * lead(x[selw]) + 9 / (4 * math.pi) * np.arcsin(1 / x[selw])
        bas = (math.pi / 2 - np.arcsin(1 / x[selw])) / (2 * math.pi)
        dW = float(np.sum(rem * bas) / np.sum(bas * bas))
        rW = float(np.sqrt(np.mean((rem - dW * bas) ** 2)))
        r0W = float(np.sqrt(np.mean(rem ** 2)))
        wk = (dW, rW, r0W)
    pr("")
    pr("c = %d, N = %d, ring top at x = %.2f, %d zeros, %d of them with 1.03 < x < 0.9 top" % (c, N, top / R, len(z), sel.sum()))
    pr("      x      n    U9       W9       Ud")
    for x0 in grid:
        s = ok & (np.abs(x - x0) < 0.04 * x0 + 0.01)
        if s.sum() < 3: continue
        w9 = ""
        if x0 > 1.0:
            sw = s & (x > 1.0)
            w9 = "%+7.3f" % np.mean(m[sw] - 2 * c * lead(x[sw]) + 9 / (4 * math.pi) * np.arcsin(1 / x[sw]))
        pr("   %5.2f  %4d  %+7.3f  %8s  %s" % (x0, s.sum(), np.mean(m[s] - mU9[s]), w9, ("%+7.3f" % np.mean(m[s] - mUd[s])) if best else ""))
    below = ok & (x > 0.3) & (x < 0.9)
    pr("   root mean square of m - U9: below the edge (0.3 < x < 0.9) %.3f; 0.9 < x < 1.03: %.3f; above (x > 1.03) %.3f"
       % (np.sqrt(np.mean((m - mU9)[below] ** 2)), np.sqrt(np.mean((m - mU9)[ok & (x >= 0.9) & (x <= 1.03)] ** 2)) if (ok & (x >= 0.9) & (x <= 1.03)).sum() else float("nan"),
          np.sqrt(np.mean((m - mU9)[sel] ** 2)) if sel.sum() else float("nan")))
    if best:
        pr("   fitted delta (uniform formula, x > 1.03): %.3f +- %.3f, rms left %.3f   (rms with delta = 0: %.3f)" % (best[0], err, best[1], np.sqrt(np.mean((m - mU9)[sel] ** 2))))
    if wk:
        pr("   fitted delta (WKB formula, x > 1.15, r0 = delta/4): %.3f, rms left %.3f   (rms with delta = 0: %.3f)" % wk)
    res[c] = (best, wk)
pr("")
pr("Summary: delta from the levels above the edge (uniform fit / WKB fit)")
for c, (b, w) in res.items():
    pr("  c = %2d:  %s   %s" % (c, "%.3f" % b[0] if b else "  -  ", "%.3f" % w[0] if w else "  -  "))
