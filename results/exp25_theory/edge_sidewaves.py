"""Side waves far above the edge: true state against the even CCM guess (and the best state of the family).

Every window function is E(f)(u) = u^(1/2) sum_n f(n u / lambda) for some f. If f is smooth inside (0, 1) and has a jump
at 1 (as the prolate guess and every member of the family of edge_family.py), then E(f) has a jump at EVERY point
u = lambda/n, n = 1 ... c-1, of relative size n^(-1/2). In the transform these are the "side waves"
       F(t) t  ~  Re sum_n  A_n  n^(-1/2)  exp( i (phi_0(t) - t ln n) ),       phi_0(t) = theta_RS(t) - Phi(Z(t)) (main wave),
with the SAME amplitude A_n = A for all n (the common factor H_c(w) = sum_{n<c} n^-w).
Botha's theorem says something different for a true eigenfunction: kinks only at lambda/n for prime powers n, and weaker
than the edge by one power of the logarithm.

This script measures the A_n: least squares fit of F(t) t (1 - 1/x^2)^(1/4) on the fine grid of edge_levels_c{c}.npz
by cos and sin of (phi_0(t) - t ln n), n = 1 ... c-1, in bands of x. Two values n, n' with n n' = c have the same
frequency and are fitted together (shown under the smaller one).
Printed: amplitude of class n divided by the amplitude of class 1, for the even guess, the family and the true state,
and the ratio true/guess of these numbers.

Input (read only): edge_levels_c{c}.npz, edge_family_c{c}.json.     Output: edge_sidewaves.txt, edge_sidewaves.json
Run:  PYTHONPATH=src ./.venv/bin/python results/exp25_theory/edge_sidewaves.py
"""
import json, math, os
import numpy as np
from scipy.special import airy
from scipy.integrate import cumulative_trapezoid

D = "results/exp25_theory/"
out = open(D + "edge_sidewaves.txt", "w")
def pr(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); out.write(s + "\n")

def theta_rs(t):
    return t / 2 * np.log(t / (2 * math.pi * math.e)) - math.pi / 8 + 1 / (48 * t) + 7 / (5760 * t ** 3)

def phase_fun(gf, kappa, tmax):
    ttp = 1 + math.sqrt(1 - kappa / gf)
    def U(tau): return (tau + kappa / (gf * tau)) / 2
    ta = ttp + (np.linspace(0, 1, 400001) ** 2) * (tmax / gf - ttp + 1e-9)
    qa = np.arccosh(np.maximum(U(ta), 1.0))
    za = (gf / 2) * cumulative_trapezoid(qa, ta, initial=0.0)
    def Phi(t):                                   # far above the turning point the Airy phase is zeta + pi/4
        return np.interp(np.asarray(t) / gf, ta, za) + math.pi / 4
    return Phi

def mangoldt(n):
    for p in range(2, n + 1):
        if n % p == 0:
            m = n
            while m % p == 0:
                m //= p
            return math.log(p) if m == 1 else 0.0
    return 0.0

res = {}
pr("SIDE WAVES far above the edge: amplitude of the wave with phase (main phase - t ln n), relative to the main wave (n = 1)")
pr("")
band_sets = {5: [(4, 10), (10, 25), (25, 60)], 8: [(4, 10), (10, 20), (20, 40)], 13: [(3, 6), (6, 12), (12, 20)], 20: [(3, 5), (5, 8), (8, 12)], 30: [(2.5, 4), (4, 6.3)]}
for c in (5, 8, 13, 20, 30):
    f = D + "edge_levels_c%d.npz" % c
    if not os.path.exists(f):
        continue
    z = np.load(f); t = z["t"]; Ft = z["Ftrue"]; Gm = z["members"]; bb = z["bb"]; mem = list(z["mem"])
    fam = json.load(open(D + "edge_family_c%d.json" % c))
    last = fam["families"][-1]
    idx = [mem.index(n) for n in last["members"]]; a = np.array(last["weights"])
    Fg = Gm[:, 0] / bb[0]
    Ff = (Gm[:, idx] @ a) / np.sum(a * bb[idx])
    R = 4 * math.pi * c; L = math.log(c); gf = 2 * math.pi * c
    Phi = phase_fun(gf, 9.0, t[-1] * 1.01)
    phi0 = theta_rs(t) - Phi(t)
    x = t / R
    classes = [n for n in range(1, c) if not (c % n == 0 and n * n > c)]          # drop n' = c/n > sqrt(c)
    pr("---- c = %d (true state N = %d; family %s).  Classes n (a star marks a prime power; 'n&m' = two values with the same frequency)" % (c, fam["N"], last["name"]))
    res[c] = {}
    for (lo, hi) in band_sets[c]:
        m = (x >= lo) & (x < hi)
        if m.sum() < 200:
            continue
        tt = t[m]; env = tt * (1 - 1 / x[m] ** 2) ** 0.25
        cols = []
        for n in classes:
            ps = phi0[m] - tt * math.log(n)
            cols.append(np.cos(ps)); cols.append(np.sin(ps))
        A = np.array(cols).T
        amps = {}
        for nme, F in (("guess", Fg), ("family", Ff), ("true", Ft)):
            y = F[m] * env
            coef, *_ = np.linalg.lstsq(A, y, rcond=None)
            fit = A @ coef
            amp = np.sqrt(coef[0::2] ** 2 + coef[1::2] ** 2)
            amps[nme] = (amp, 1 - np.sum((y - fit) ** 2) / np.sum(y ** 2))
        om = math.log(math.sqrt(lo * hi) * R / (2 * math.pi))
        pr("  band x = %g to %g (%d grid points, ln(t/2 pi) = %.2f); share of the signal explained by the fit: guess %.3f, family %.3f, true %.3f" % (
            lo, hi, m.sum(), om, amps["guess"][1], amps["family"][1], amps["true"][1]))
        pr("     n        n^-1/2    guess     family    true      true/guess    Lambda(n)/(sqrt(n) ln(t/2pi))")
        rows = []
        for k, n in enumerate(classes):
            if n == 1:
                continue
            pair = (c % n == 0 and n * n < c)
            lab = ("%d&%d" % (n, c // n)) if pair else "%d" % n
            star = "*" if mangoldt(n) > 0 else " "
            g_ = amps["guess"][0][k] / amps["guess"][0][0]; f_ = amps["family"][0][k] / amps["family"][0][0]; t_ = amps["true"][0][k] / amps["true"][0][0]
            pr("   %6s%s    %.3f     %.3f     %.3f     %.3f     %.3f         %.3f" % (lab, star, n ** -0.5, g_, f_, t_, t_ / g_, mangoldt(n) / (math.sqrt(n) * om)))
            rows.append([n, bool(mangoldt(n) > 0), float(g_), float(f_), float(t_)])
        pp = [r for r in rows if r[1]]; cp = [r for r in rows if not r[1]]
        s_g = math.sqrt(sum(r[2] ** 2 for r in rows)); s_t = math.sqrt(sum(r[4] ** 2 for r in rows)); s_f = math.sqrt(sum(r[3] ** 2 for r in rows))
        pr("     all side waves together (root of the sum of squares, relative to the main wave): guess %.3f, family %.3f, true %.3f" % (s_g, s_f, s_t))
        if cp:
            pr("     mean of true/guess: prime powers %.3f, other n %.3f" % (np.mean([r[4] / r[2] for r in pp]), np.mean([r[4] / r[2] for r in cp])))
        else:
            pr("     mean of true/guess: prime powers %.3f" % np.mean([r[4] / r[2] for r in pp]))
        pr("     main wave: amplitude true/guess = %.3f, family/guess = %.3f   (squared: %.3f, %.3f)" % (
            amps["true"][0][0] / amps["guess"][0][0], amps["family"][0][0] / amps["guess"][0][0],
            (amps["true"][0][0] / amps["guess"][0][0]) ** 2, (amps["family"][0][0] / amps["guess"][0][0]) ** 2))
        res[c]["%g-%g" % (lo, hi)] = {"rows": rows, "main_true_over_guess": float(amps["true"][0][0] / amps["guess"][0][0]),
                                      "main_family_over_guess": float(amps["family"][0][0] / amps["guess"][0][0]),
                                      "side_total": [s_g, s_f, s_t], "explained": [float(amps[k_][1]) for k_ in ("guess", "family", "true")]}
    pr("")
json.dump(res, open(D + "edge_sidewaves.json", "w"), indent=1)
out.close()
