"""Task 2, check B: the model sum with SYNTHETIC zeros that carry the wobble of one prime, against the theory.

Zeros: Nbar(g) + eta * S_p(g) = k - 1/2 solved exactly (Newton), S_p with M harmonics.
Model sum P(c) with (i) the cell weights of exp33c, (ii) 'lin' weights rho_w(x_k) / (dNbar/dx).
Theory (Poisson summation in k, term j = 0; see writeup/phase3_waves.md, section 2):
    P - P_smooth  =  sum_j e_j * K^{var}_{p^j}(c)   (+ end effects and aliases),
    e_j = j-th harmonic of exp(-2 pi i eta S_p):   M = 1: J_j(2 eta z);   M = inf, eta = 1: z^j (1 - z^2);  z = 1/sqrt(p),
    K^{var}_q(c) = integral rho_w(x) Jac(x) cos(Phi + gamma ln q) dx,
        Jac = 1                               ('ideal': weights = dx/dk of the actual zeros),
        Jac = 1 - nu                          ('lin'),          nu = ln q / ln(2 c x),
        Jac = 1 - nu + sin(2 pi nu)/(2 pi)    ('cell', first order only).
The wave at q - 1/q is fitted on a long fine scan of c (so that it separates from the end wave at 2 ln q).
Output: results/exp33_theory/tw2_synthetic.txt, .json
"""
import json
import math
import sys
from pathlib import Path

import numpy as np
from scipy.special import jv

import tw_core as tw
from tw1_integral_check import theta

OUT = Path(__file__).resolve().parent
out = []


def pr(s=""):
    print(s, flush=True)
    out.append(s)


def K_var(c, q, var, C=7 / 8, wmax=6.0, n=100001):
    w = np.linspace(0.0, wmax, n)
    x = np.cosh(w)
    lnq = math.log(q)
    th = theta(w, c, lnq, C)
    taper = np.where(w < wmax - 1, 1.0, 0.5 * (1 + np.cos(math.pi * (w - (wmax - 1)))))
    nu = lnq / np.log(2 * c * x)
    if var == "ideal":
        jac = 1.0
    elif var == "lin":
        jac = 1 - nu
    else:
        jac = 1 - nu + np.sin(tw.TWO_PI * nu) / tw.TWO_PI
    f = (2 / math.pi) * np.cos(th) / np.cosh(w) * taper * jac
    h = w[1] - w[0]
    return float(h * (f.sum() - 0.5 * (f[0] + f[-1])))


def scan(G, cs, weights):
    return np.array([tw.model_sum(G, c, weights=weights)[0] for c in cs])


if __name__ == "__main__":
    res = {}
    for (c1, c2, step) in ((20.0, 60.0, 1 / 32), (4.0, 12.0, 1 / 64)):
        cs = np.arange(c1, c2 + 1e-9, step)
        K = int(tw.nbar(41 * 4 * math.pi * c2)) + 50
        G0 = tw.smooth_zeros(K)
        pr("=== scan c = %g .. %g, step %g (%d cut-offs); %d smooth zeros ===" % (c1, c2, step, len(cs), K))
        base = {wt: scan(G0, cs, wt) for wt in ("cell", "lin")}
        Kc = {}
        for q in (2, 4, 8, 3, 9):
            for var in ("ideal", "lin", "cell"):
                Kc[(q, var)] = np.array([K_var(c, q, var) for c in cs])
        cases = [("p=2, M=1, eta=0.1 (linear response)", 2, 1, 0.1),
                 ("p=2, M=1, eta=1", 2, 1, 1.0),
                 ("p=2, M=40, eta=1 (all powers)", 2, 40, 1.0),
                 ("p=3, M=1, eta=0.1 (linear response)", 3, 1, 0.1),
                 ("p=3, M=40, eta=1 (all powers)", 3, 40, 1.0)]
        for name, p, M, eta in cases:
            z = 1 / math.sqrt(p)
            # synthetic zeros with wobble eta * S_p
            g0 = tw.smooth_zeros(K)
            k = np.arange(1, K + 1, dtype=float)
            g = g0 - eta * tw.S_wobble(g0, [p], M) / tw.nbar_prime(g0)
            ok = True
            for _ in range(80):
                F = tw.nbar(g) + eta * tw.S_wobble(g, [p], M) - (k - 0.5)
                Fp = tw.nbar_prime(g) + eta * tw.S_wobble_prime(g, [p], M)
                if np.any(Fp <= 0.01):
                    ok = False
                    Fp = np.maximum(Fp, 0.01)
                st = np.clip(F / Fp, -0.5, 0.5)
                g = g - st
                if np.max(np.abs(st)) < 1e-13:
                    break
            mono = bool(np.all(np.diff(g) > 0))
            kfirst = int(np.searchsorted(g, 4 * math.pi * c1))
            ok_range = bool(np.all((tw.nbar_prime(g[kfirst:]) + eta * tw.S_wobble_prime(g[kfirst:], [p], M)) > 0))
            pr("%s:  zeros monotone: %s;  Nbar' + S' > 0 above the lowest end: %s" % (name, mono, ok_range))
            if M == 1:
                e = {j: float(jv(j, 2 * eta * z)) for j in (1, 2, 3)}
            else:
                e = {j: z ** j * (1 - z * z) for j in (1, 2, 3)}
            first = {j: (eta * z if j == 1 else 0.0) for j in (1, 2, 3)}          # first order in the wobble of harmonic 1
            f33 = {j: 1 / (j * p ** (j / 2.0)) for j in (1, 2, 3)}                 # a_q of F33.19 (meaningful for M large, eta = 1)
            for wt in ("lin", "cell"):
                y = scan(g, cs, wt) - base[wt]
                for j in (1, 2, 3):
                    q = p ** j
                    if (q, "ideal") not in Kc:
                        continue
                    fr = [q - 1 / q, 2 * math.log(q)]
                    fit_y, _ = tw.fit_waves(cs, y, fr, order=1)
                    line = "    weights %-4s  q = %d (f = %.3f): amp x sqrt(c) = %.5f, phase %.4f;" % (wt, q, fr[0], fit_y[fr[0]][0], fit_y[fr[0]][1])
                    for var in ("ideal", "lin", "cell"):
                        fit_k, _ = tw.fit_waves(cs, Kc[(q, var)], fr, order=1)
                        coef = fit_y[fr[0]][0] / fit_k[fr[0]][0]
                        dph = tw.cyc(fit_y[fr[0]][1] - fit_k[fr[0]][1])
                        line += "  /K_%s = %.4f (dphase %+.4f)" % (var, coef, dph)
                        res["%s|%g-%g|%s|q%d|%s" % (name, c1, c2, wt, q, var)] = {"coef": coef, "dphase": dph, "e_j": e[j]}
                    line += "   theory e_j = %.4f  [first order: %.4f; a_q of F33.19: %.4f]" % (e[j], first[j], f33[j])
                    pr(line)
        pr("")
    (OUT / "tw2_synthetic.json").write_text(json.dumps(res, indent=1))
    (OUT / "tw2_synthetic.txt").write_text("\n".join(out) + "\n")
