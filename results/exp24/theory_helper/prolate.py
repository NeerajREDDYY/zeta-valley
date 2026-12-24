"""Prolate spheroidal functions ps_n(z; gamma) of order 0 to high precision, and their Mellin transforms.

Method (all steps are checked in t3_checks.py):
  * Legendre expansion y(z) = sum_i d_i Pbar_{2i}(z), Pbar_k = sqrt(k + 1/2) P_k, for the operator
        T y = -d/dz((1 - z^2) dy/dz) + gamma^2 z^2 y = chi y        on [-1, 1].
    In the basis Pbar_k the operator is a symmetric tridiagonal matrix. Eigenpair by Rayleigh-quotient
    iteration started from a double-precision eigenvector.
  * Mellin transform on [0, 1]:  m(w) = int_0^1 y(z) z^(w-1) dz = sum_i d_i sqrt(2i + 1/2) I_{2i}(w),
        I_0 = 1/w,  I_{k+2} = I_k (w - k - 1)/(w + k + 2)     (classical integral of z^(w-1) P_k).
  * Power series y(z) = sum_m p_m z^(2m) from the differential equation (needed for incomplete integrals).
Arithmetic: python-flint arb numbers used as plain high-precision floats (midpoints only).
"""
import math

import numpy as np
from flint import acb, arb, ctx
from scipy.linalg import eigh_tridiagonal


def mid(x):
    return x.mid()


def cmid(z):
    return acb(z.real.mid(), z.imag.mid())


def legendre_matrix(gamma, K):
    """Diagonal a_i and off-diagonal b_i (i -> k = 2i) of T in the normalised even Legendre basis."""
    g2 = gamma * gamma
    a, b = [], []
    for i in range(K):
        k = 2 * i
        a.append(mid(arb(k * (k + 1)) + g2 * arb(2 * k * (k + 1) - 1) / arb((2 * k + 3) * (2 * k - 1))))
        b.append(mid(g2 * arb((k + 1) * (k + 2)) / (arb(2 * k + 3) * (arb((2 * k + 1) * (2 * k + 5))).sqrt())))
    return a, b[:-1]


def solve_tridiag(a, b, mu, rhs):
    """Solve (T - mu) x = rhs, T symmetric tridiagonal (Thomas algorithm, midpoint arithmetic)."""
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


def apply_T(a, b, v):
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


def dot(u, v):
    s = arb(0)
    for x, y in zip(u, v):
        s += x * y
    return mid(s)


def eigenpair(gamma, K, index, iters=9):
    """Even prolate eigenpair number `index` (0 -> n = 0, 1 -> n = 2, 2 -> n = 4). Returns chi, d, residual."""
    a, b = legendre_matrix(gamma, K)
    af = np.array([float(x) for x in a])
    bf = np.array([float(x) for x in b])
    w, V = eigh_tridiagonal(af, bf, select="i", select_range=(index, index))
    mu = arb(float(w[0]))
    v = [arb(float(x)) for x in V[:, 0]]
    for _ in range(iters):
        x = solve_tridiag(a, b, mu, v)
        nrm = dot(x, x).sqrt()
        v = [mid(t / nrm) for t in x]
        mu = dot(v, apply_T(a, b, v))
    Tv = apply_T(a, b, v)
    res = max(abs(float((t - mu * s))) for t, s in zip(Tv, v))
    if float(v[0]) < 0:
        v = [-t for t in v]
    return mu, v, res


def legendre_at_zero(K):
    """Pbar_{2i}(0) for i < K."""
    out = []
    p = arb(1)
    for i in range(K):
        out.append(mid(p * arb(2 * i + 0.5).sqrt()))
        p = mid(-p * arb(2 * i + 1) / arb(2 * i + 2))
    return out


def power_series(gamma, chi, d, J):
    """Coefficients p_m of y(z) = sum_m p_m z^(2m), m < J, from the differential equation."""
    K = len(d)
    y0 = dot(d, legendre_at_zero(K))
    g2 = gamma * gamma
    p = [y0]
    prev = arb(0)
    for m in range(J - 1):
        j = 2 * m
        nxt = mid(((arb(j * (j + 1)) - chi) * p[m] + g2 * prev) / arb((j + 2) * (j + 1)))
        prev = p[m]
        p.append(nxt)
    return p


def eval_legendre(d, z):
    """y(z) from the Legendre coefficients (z an arb in [-1, 1] or beyond)."""
    K = len(d)
    # P_k by the three-term recurrence
    pkm1, pk = arb(1), z
    tot = d[0] * arb(0.5).sqrt()
    for k in range(1, 2 * K - 1):
        if k % 2 == 0:
            tot += d[k // 2] * arb(k + 0.5).sqrt() * pk
        pkm1, pk = pk, mid((arb(2 * k + 1) * z * pk - arb(k) * pkm1) / arb(k + 1))
    return mid(tot)


def eval_series(p, z):
    z2 = z * z
    tot = arb(0)
    for c in reversed(p):
        tot = mid(tot * z2 + c)
    return tot


def mellin_legendre(dn, w):
    """m(w) = int_0^1 y(z) z^(w-1) dz, dn[i] = d_i sqrt(2i + 1/2). w an acb."""
    I = 1 / w
    tot = dn[0] * I
    for i in range(1, len(dn)):
        k = 2 * i - 2
        I = cmid(I * (w - (k + 1)) / (w + (k + 2)))
        tot += dn[i] * I
    return cmid(tot)


def digits_needed(c, extra=120):
    return int(5.6 * c + extra)


def setup(c, extra=120, verbose=True):
    """Everything needed for cut-off c: gamma = 2 pi c; eigenpairs n = 0 and n = 4; power series."""
    dps = digits_needed(c, extra)
    ctx.prec = int(3.33 * dps) + 64
    gamma = mid(2 * arb.pi() * c)
    gf = float(gamma)
    K = int(1.6 * gf + 1.3 * dps) + 40
    J = int(3.2 * gf + 1.6 * dps) + 60
    out = {"c": c, "gamma": gamma, "dps": dps, "K": K, "J": J}
    for name, idx in (("0", 0), ("4", 2)):
        chi, d, res = eigenpair(gamma, K, idx)
        dn = [mid(x * arb(2 * i + 0.5).sqrt()) for i, x in enumerate(d)]
        p = power_series(gamma, chi, d, J)
        out[name] = {"chi": chi, "d": d, "dn": dn, "p": p, "res": res}
        if verbose:
            print("  c=%d n=%s chi=%s residual=%.1e |d_last|=%.1e |p_last|=%.1e" % (
                c, name, chi.str(25, radius=False), res, abs(float(d[-1])), abs(float(p[-1]))), flush=True)
    return out
