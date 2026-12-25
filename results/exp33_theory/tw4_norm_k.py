"""The norm of the Connes-Kastoris trial vector in the large-cut-off limit, and the mean level M(c) of the alias sum.

f = b (h_4 - (h_4(0)/h_0(0)) h_0),  h_n = Hermite functions (eigenfunctions of the Fourier transform e^{-2 pi i x y}),
||f||_{L2(R)} = 1  =>  b^2 = 8/11 (checked here).   k(u) = u^(1/2) sum_{n>=1} f(n u),   ||k||^2 = int_0^inf |sum_n f(n u)|^2 du.
M(c) = int rho_w(X) { ln(2cX) + (1/2) sum_{n>=2, chi(n)!=0} (1/n) [X >= X_n] ln(2cX/n^2) } dX,   X_n = n^2/(2 sqrt(n^2-1)),
(the mean of sum over zeros of |tail transform|^2 in units of b^2 delta_4; derivation in writeup/phase3_waves.md).
Prediction (DERIVED, heuristic):  rho = eps/delta_4 ~ b^2 M(c) / ||k||^2.
Output: results/exp33_theory/tw4_norm_k.txt
"""
import json, math, sys
from pathlib import Path
import numpy as np
from scipy import integrate

OUT = Path(__file__).resolve().parent
out = []
def pr(s=""):
    print(s, flush=True); out.append(s)

def h0(x): return 2 ** 0.25 * np.exp(-math.pi * x * x)
def h4(x):
    y = math.sqrt(2 * math.pi) * x
    return 2 ** 0.25 / math.sqrt(24 * 16) * (16 * y ** 4 - 48 * y ** 2 + 12) * np.exp(-math.pi * x * x)

r = h4(0.0) / h0(0.0)
b2 = 1 / (1 + r * r)
def f(x): return math.sqrt(b2) * (h4(x) - r * h0(x))
x = np.linspace(-8, 8, 400001)
pr("h_4(0)/h_0(0) = %.6f;  b^2 = %.6f (8/11 = %.6f);  norm of f on R: %.8f;  f(0) = %.2e;  integral of f: %.2e"
   % (r, b2, 8 / 11, np.trapezoid(f(x) ** 2, x), f(0.0), np.trapezoid(f(x), x)))

def Ef(u, nmax=4000):
    n = np.arange(1, nmax + 1)[:, None]
    return f(n * u[None, :]).sum(axis=0)

# ||k||^2 = int_0^inf |sum f(nu)|^2 du ; for small u use Poisson: sum_{n>=1} f(nu) = (1/u) sum_{m>=1} fhat(m/u) (f(0)=fhat(0)=0), fhat = f
u1 = np.linspace(0.02, 6.0, 60001)
E1 = Ef(u1, nmax=int(8 / 0.02) + 5)
I1 = np.trapezoid(E1 ** 2, u1)
u0 = np.linspace(1e-4, 0.02, 4001)
E0 = np.array([sum(f(np.array([m / uu])) [0] for m in range(1, 3)) / uu for uu in u0])
I0 = np.trapezoid(E0 ** 2, u0)
nk = I0 + I1
pr("||k||^2 (limit of large cut-off) = int_0^inf |sum_n f(nu)|^2 du = %.6f   (part below u = 0.02: %.2e)" % (nk, I0))
pr("   for comparison: int_0^inf f^2 = %.4f (the n = 1 term alone)" % (np.trapezoid(f(x[x >= 0]) ** 2, x[x >= 0])))

def rho_w(X): return (2 / math.pi) / (X * np.sqrt(X * X - 1))

def M_of(c, chi=None, nmax=400):
    # int_1^inf rho_w ln(2cX) dX = ln(4c)  (exact);  alias terms by quadrature in w (X = cosh w)
    tot = math.log(4 * c)
    for n in range(2, nmax + 1):
        if chi is not None and chi(n) == 0:
            continue
        Xn = n * n / (2 * math.sqrt(n * n - 1))
        wn = math.acosh(Xn)
        val, _ = integrate.quad(lambda w: (2 / math.pi) / math.cosh(w) * math.log(2 * c * math.cosh(w) / n ** 2), wn, 60, limit=200)
        tot += 0.5 * val / n
    return tot

CH = {"zeta": (1, None), "chi3": (3, lambda n: [0, 1, -1][n % 3]), "chi4": (4, lambda n: [0, 1, 0, -1][n % 4]),
      "chi7": (7, lambda n: [0, 1, 1, -1, 1, -1, -1][n % 7]), "chi12": (12, lambda n: {1: 1, 5: -1, 7: -1, 11: 1}.get(n % 12, 0)),
      "chi5": (5, lambda n: [0, 1, -1, -1, 1][n % 5]), "chi8m": (8, lambda n: {1: 1, 3: 1, 5: -1, 7: -1}.get(n % 8, 0)),
      "chi8p": (8, lambda n: {1: 1, 3: -1, 5: -1, 7: 1}.get(n % 8, 0))}

if __name__ == "__main__":
    lim = json.load(open(OUT.parents[0] / "exp33" / "limits.json"))
    pr("")
    pr("zeta: mean level M(c), predicted rho = (8/11) M(c) / ||k||^2, against the measured rho for an infinite matrix (limits.json)")
    pr("      c     M(c)   ln(4c)   predicted rho   measured rho   measured/predicted")
    res = {}
    for key in ("4", "5", "6", "7", "8", "9", "10", "11", "12", "13", "20"):
        c = float(key)
        M = M_of(c)
        pred = (8 / 11) * M / nk
        meas = lim[key]["rho_inf"]
        res[key] = (M, pred, meas)
        pr("   %5.1f   %.4f  %.4f     %.3f          %.3f          %.3f" % (c, M, math.log(4 * c), pred, meas, meas / pred))
    cs = np.array(sorted(float(k) for k in lim if 4 <= float(k) <= 12))
    rho = np.array([lim["%g" % v]["rho_inf"] for v in cs])
    pred = np.array([(8 / 11) * M_of(v) / nk for v in cs])
    pr("   all %d cut-offs from 4 to 12: mean of measured/predicted = %.4f, rms scatter %.4f (the waves), slope of the ratio in ln c: %+.4f"
       % (len(cs), (rho / pred).mean(), (rho / pred).std(), np.polyfit(np.log(cs), rho / pred, 1)[0]))
    pr("")
    pr("Size factor kappa_q = ln(c (1 + q^-2)) / M(c) of the wave of the whole number q (weight chi(q)/sqrt(q)); c = conductor x d at mid-scan")
    for fam, dmid, qs in (("zeta", 7.0, (2, 3, 4, 5, 6, 7)), ("zeta", 8.0, (2, 3, 4, 5, 6, 7)), ("chi3", 6.5, (2, 4, 5, 7)), ("chi4", 6.5, (3, 5, 7, 9)),
                          ("chi7", 6.5, (2, 3, 4, 5, 6)), ("chi12", 6.5, (5, 7, 11)), ("chi5", 6.5, (2, 3, 4, 6, 7)), ("chi8m", 6.5, (3, 5, 7, 9)), ("chi8p", 6.5, (3, 5, 7, 9))):
        cond, chi = CH[fam]
        c = cond * dmid
        M = M_of(c, chi)
        flat = 1 + sum((2 / (math.pi * n)) * math.asin(1 / n) for n in range(2, 200000) if (chi is None or chi(n) != 0))
        pr("   %-6s d = %.1f (c = %.1f): M = %.4f; flat-measure factor 1/sum_n (2/(pi n)) arcsin(1/n) = %.4f;  kappa_q: %s"
           % (fam, dmid, c, M, 1 / flat, ",  ".join("q=%d: %.3f" % (q, math.log(c * (1 + q ** -2.0)) / M) for q in qs)))
    (OUT / "tw4_norm_k.txt").write_text("\n".join(out) + "\n")
