"""Prolate functions psi_n (any n >= 0, order 0) and their Mellin transforms, high precision.

Written by the phase-3 theory helper (24 December 2026).  Arithmetic: python-flint arb numbers used as
plain high-precision floats (midpoints), exactly as in prolate.py.  Nothing here is certified; the
certified computations are in a2_certify.py.

Notation (as in writeup/phase3_proofs.md):
  gamma = 2 pi c,  psi_n solves  ((1-z^2) psi')' + (chi_n - gamma^2 z^2) psi = 0 on [-1, 1],
  e = n mod 2,  psi_n(z) = z^e Phi(v),  v = 1 - z^2,  Phi(v) = sum_k a_k v^k,  a_0 = 1  (so psi_n(1) = 1),
      4 (k+1)^2 a_{k+1} = (4 k^2 + (2 + 4 e) k + e(e+1) - chi + gamma^2) a_k - gamma^2 a_{k-1},
  m_n(w) = int_0^1 psi_n(z) z^(w-1) dz = (1/2) sum_k a_k B(k+1, s),   s = (w + e)/2.
"""
import numpy as np
from flint import acb, arb, ctx
from scipy.linalg import eigh_tridiagonal


def mid(x):
    return x.mid()


def cmid(z):
    return acb(z.real.mid(), z.imag.mid())


def legendre_matrix(gamma, K, e):
    g2 = gamma * gamma
    a, b = [], []
    for i in range(K):
        k = 2 * i + e
        a.append(mid(arb(k * (k + 1)) + g2 * arb(2 * k * (k + 1) - 1) / arb((2 * k + 3) * (2 * k - 1))))
        b.append(mid(g2 * arb((k + 1) * (k + 2)) / (arb(2 * k + 3) * (arb((2 * k + 1) * (2 * k + 5))).sqrt())))
    return a, b[:-1]


def _solve(a, b, mu, rhs):
    n = len(a)
    cp = [None] * n
    dp = [None] * n
    piv = a[0] - mu
    cp[0] = mid(b[0] / piv)
    dp[0] = mid(rhs[0] / piv)
    for i in range(1, n):
        piv = mid(a[i] - mu - b[i - 1] * cp[i - 1])
        if i < n - 1:
            cp[i] = mid(b[i] / piv)
        dp[i] = mid((rhs[i] - b[i - 1] * dp[i - 1]) / piv)
    x = [None] * n
    x[-1] = dp[-1]
    for i in range(n - 2, -1, -1):
        x[i] = mid(dp[i] - cp[i] * x[i + 1])
    return x


def _apply(a, b, v):
    n = len(a)
    out = []
    for i in range(n):
        s = a[i] * v[i]
        if i > 0:
            s += b[i - 1] * v[i - 1]
        if i < n - 1:
            s += b[i] * v[i + 1]
        out.append(mid(s))
    return out


def _dot(u, v):
    s = arb(0)
    for x, y in zip(u, v):
        s += x * y
    return mid(s)


def eigenpair(gamma, n, K, iters=9):
    """chi_n and the Legendre coefficients d_i (basis Pbar_{2i+e}), unit norm on [-1,1]. Returns chi, d, residual."""
    e = n % 2
    idx = n // 2
    a, b = legendre_matrix(gamma, K, e)
    af = np.array([float(x) for x in a])
    bf = np.array([float(x) for x in b])
    w, V = eigh_tridiagonal(af, bf, select="i", select_range=(idx, idx))
    mu = arb(float(w[0]))
    v = [arb(float(x)) for x in V[:, 0]]
    for _ in range(iters):
        x = _solve(a, b, mu, v)
        nrm = _dot(x, x).sqrt()
        v = [mid(t / nrm) for t in x]
        mu = _dot(v, _apply(a, b, v))
    Tv = _apply(a, b, v)
    res = max(abs(float((t - mu * s))) for t, s in zip(Tv, v))
    # sign: psi_n(1) > 0
    p1 = arb(0)
    for i, x in enumerate(v):
        p1 += x * arb(2 * i + e + 0.5).sqrt()
    if float(p1) < 0:
        v = [-t for t in v]
        p1 = -p1
    return mu, v, res, mid(p1)


def vseries(gamma, chi, e, J):
    """a_k, k < J, of Phi(v) = sum a_k v^k (a_0 = 1)."""
    g2 = gamma * gamma
    a = [arb(1)]
    prev = arb(0)
    for k in range(J - 1):
        nxt = mid(((arb(4 * k * k + (2 + 4 * e) * k + e * (e + 1)) - chi + g2) * a[k] - g2 * prev) / arb(4 * (k + 1) ** 2))
        prev = a[k]
        a.append(nxt)
    return a


def mellin_v(a, s):
    """m(w)/psi(1) = (1/2) sum_k a_k B(k+1, s),  s = (w+e)/2 (acb)."""
    T = 1 / s
    tot = a[0] * T
    for k in range(1, len(a)):
        T = cmid(T * k / (s + k))
        tot += a[k] * T
    return cmid(tot / 2)


def mellin_legendre(d, e, w):
    """m(w) (unit-norm psi) from the Legendre coefficients; independent route for cross-checks."""
    I = 1 / (w + e)
    tot = d[0] * arb(e + 0.5).sqrt() * I
    for i in range(1, len(d)):
        k = 2 * i - 2 + e
        I = cmid(I * (w - (k + 1)) / (w + (k + 2)))
        tot += d[i] * arb(2 * i + e + 0.5).sqrt() * I
    return cmid(tot)


def phi_at(a, v):
    tot = arb(0) if isinstance(v, arb) else acb(0)
    for c in reversed(a):
        tot = tot * v + c
    return tot


def setup(c, ns=(0, 4), extra=120, verbose=False, gamma=None):
    """Eigenpairs and v-series for the listed n at cut-off c (gamma = 2 pi c unless given)."""
    gf = float(2 * np.pi * c) if gamma is None else float(gamma)
    dps = int(0.9 * gf + extra)
    ctx.prec = int(3.33 * dps) + 64
    g = mid(2 * arb.pi() * c) if gamma is None else arb(gamma)
    K = int(1.6 * gf + 1.3 * dps) + 40
    J = int(1.6 * gf + 1.0 * dps) + 60
    out = {"c": c, "gamma": g, "dps": dps, "K": K, "J": J}
    for n in ns:
        chi, d, res, p1 = eigenpair(g, n, K)
        a = vseries(g, chi, n % 2, J)
        out[n] = {"chi": chi, "d": d, "a": a, "res": res, "psi1": p1, "e": n % 2}
        if verbose:
            print("  c=%s n=%d chi=%s res=%.1e psi(1)=%s |d_last|=%.1e |a_last|=%.1e" % (
                c, n, chi.str(25, radius=False), res, p1.str(12, radius=False), abs(float(d[-1])), abs(float(a[-1]))), flush=True)
    return out


def m_over_psi1(S, n, w):
    E = S[n]
    return mellin_v(E["a"], (w + E["e"]) / 2)
