"""T10.7: the level formula above the edge for real Dirichlet characters (stored runs of experiment 26, read only).

Zero number k (k = 1, 2, ...) of the transform F of the ground state sits at ring position k + m_k, m_k = z_k L/(2 pi) - k,
L = ln c.  Uniform formula with no fitted number (phase3_proofs.md, T10.7):
      m(t) = t L/(2 pi) - theta_chi(t)/pi - 1/2 + Phi(Z(t))/pi,
theta_chi(t) = Im lnGamma((1/2 + a + i t)/2) + (t/2) ln(q/pi)   (a = 0 even character, 1 odd),
Phi(Z) = continuous arctan(Ai(Z)/Bi(Z)),  Z from gamma = 2 pi d (d = c/q) and kappa = 2n+1, n = a.
Zeros of F: the stored list below 1.15 x 4 pi d; above it they are found here from the stored vector
(F(z) = 2 sin(z L/2) [xi_0/z + sum_j xi_j 2z/(z^2 - t_j^2)] up to a constant), 150 digits.
Usage: t10_chars.py file.json [file.json ...]      Output appended to t10_chars.txt
"""
import json, math, sys
import mpmath as mp
import numpy as np
from scipy.special import airy
from scipy.integrate import cumulative_trapezoid
mp.mp.dps = 150
out = open("results/exp25_theory/t10_chars.txt", "a")
def pr(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); out.write(s + "\n")

def phase_fun(g, kappa, taumax):
    ttp = 1 + math.sqrt(1 - kappa / g)
    U = lambda tau: (tau + kappa / (g * tau)) / 2
    ta = ttp + (np.linspace(0, 1, 200001) ** 2) * (taumax - ttp + 1e-9)
    za = (g / 2) * cumulative_trapezoid(np.arccosh(np.maximum(U(ta), 1.0)), ta, initial=0.0)
    lo = max(0.02, 2 * kappa / g)
    tb = ttp - (np.linspace(0, 1, 200001) ** 2) * (ttp - lo)
    zb = (g / 2) * cumulative_trapezoid(np.arccos(np.minimum(U(tb), 1.0)), -tb, initial=0.0)
    def Phi(t):
        tau = np.asarray(t) / g
        res = np.zeros_like(tau)
        up = tau >= ttp
        zeta = np.interp(tau[up], ta, za); Z = -(1.5 * zeta) ** (2 / 3)
        ai, _, bi, _ = airy(Z); ph = np.arctan2(ai, bi)
        res[up] = ph + math.pi * np.where(Z < -2.0, np.round((zeta + math.pi / 4 - ph) / math.pi), 0.0)
        dn = ~up
        zeta = np.interp(-tau[dn], -tb, zb); Z = (1.5 * zeta) ** (2 / 3)
        ai, _, bi, _ = airy(np.minimum(Z, 60.0)); res[dn] = np.arctan2(ai, bi)
        return res
    return Phi

for path in sys.argv[1:]:
    D = json.load(open(path))
    q, a, d, c, N = D["conductor"], D["parity"], D["d"], D["cutoff"], D["N"]
    if a not in (0, 1): a = 0 if a > 0 else 1
    L = mp.mpf(D["L"]); Lf = float(L)
    xi = [mp.mpf(s) for s in D["xi"]]
    tj = [2 * mp.pi * j / L for j in range(N + 1)]
    R = 4 * math.pi * d; top = 2 * math.pi * N / Lf
    def gfun(z):
        z2 = z * z
        return xi[0] / z + 2 * z * mp.fsum(xi[j] / (z2 - tj[j] ** 2) for j in range(1, N + 1))
    stored = sorted(float(s) for s in D["zeros_of_S_below_1.2x4pid"])
    zs = [z for z in stored if z < 1.15 * R]
    found = []
    j0 = int(1.15 * R * Lf / (2 * math.pi))
    for j in range(j0, int(0.9 * N)):
        aa, bb = tj[j], tj[j + 1]
        pts = [aa + (bb - aa) * (i + 0.5) / 8 for i in range(8)]
        vals = [gfun(p) for p in pts]
        # the ends are poles of g: just right of t_j the sign is that of xi_j, just left of t_(j+1) it is minus that of xi_(j+1)
        pts = [aa] + pts + [bb]
        vals = [mp.sign(xi[j])] + vals + [-mp.sign(xi[j + 1])]
        for i in range(9):
            if vals[i] * vals[i + 1] < 0:
                lo, hi, flo = pts[i], pts[i + 1], vals[i]
                for _ in range(46):
                    mid = (lo + hi) / 2; fm = gfun(mid)
                    if fm * flo > 0: lo, flo = mid, fm
                    else: hi = mid
                found.append(float((lo + hi) / 2))
    new = [z for z in found if z >= 1.15 * R]
    # consistency in the overlap 1.15 R .. 1.2 R
    ov_s = [z for z in stored if 1.15 * R <= z < 1.195 * R]; ov_n = [z for z in new if z < 1.195 * R]
    ok_overlap = (len(ov_s) == len(ov_n)) and all(abs(x - y) < 1e-6 for x, y in zip(ov_s, ov_n))
    z = np.array(zs + new)
    k = np.arange(1, len(z) + 1)
    m = z * Lf / (2 * math.pi) - k
    x = z / R
    th = np.array([float(mp.im(mp.loggamma(mp.mpc(0.5 + a, t) / 2)) + t / 2 * mp.log(q / mp.pi)) for t in z])
    n = a; g = 2 * math.pi * d
    base = z * Lf / (2 * math.pi) - th / math.pi - 0.5
    def model(kappa): return base + phase_fun(g, kappa, z.max() / g * 1.001)(z) / math.pi
    m0 = model(2 * n + 1.0)
    sel = (x > 1.03) & (z < 0.9 * top)
    ds = np.linspace(-1.0, 2.5, 141)
    sq = [np.mean((m[sel] - model(2 * n + 1.0 + 2 * dl)[sel]) ** 2) for dl in ds]
    i = int(np.argmin(sq))
    pr("%s: q = %d, %s (n = %d), d = %d, c = %d, N = %d, ring top at x = %.2f; %d zeros (%d found here), overlap with the stored list %s"
       % (D["spec"], q, "odd" if a else "even", n, d, c, N, top / R, len(z), len(new), "agrees" if ok_overlap else "DIFFERS (%d against %d)" % (len(ov_s), len(ov_n))))
    row = []
    for x0 in (0.6, 0.8, 0.9, 1.0, 1.1, 1.2, 1.4, 1.6):
        s = np.abs(x - x0) < 0.05 * x0 + 0.01
        row.append("x=%.1f: %+.3f (%d)" % (x0, np.mean(m[s] - m0[s]), s.sum()) if s.sum() >= 3 else "x=%.1f: -" % x0)
    pr("   mean of m - formula (kappa = %d, nothing fitted):  " % (2 * n + 1) + "   ".join(row))
    pr("   rms of m - formula: below the edge (0.3 < x < 0.9) %.3f, above (x > 1.03) %.3f;  fitted index excess delta = %.2f (rms left %.3f); main term at the edge 2d(1 - ln 2) = %.1f"
       % (np.sqrt(np.mean((m - m0)[(x > 0.3) & (x < 0.9)] ** 2)), np.sqrt(np.mean((m - m0)[sel] ** 2)), ds[i], math.sqrt(sq[i]), 2 * d * (1 - math.log(2))))
    pr("")
