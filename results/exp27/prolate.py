"""Prolate functions of every index n (even and odd) and their "deficits" delta_n, to high precision.

Adapted copy of results/exp24/theory_helper/prolate.py (that file handles only n = 0 and 4 and points at
an old scratch folder). Used by experiments/exp27_analysis.py. Nothing here touches the Weil matrix.

Definitions (Andrews, Connes, La Gatta, arXiv:2611.13129, section 2.3, called ACL in the project):
  gamma = 2 pi c.  psi_n = n-th eigenfunction of the prolate operator on [-1, 1],
        -d/dz((1 - z^2) dpsi/dz) + gamma^2 z^2 psi = mu_n psi,        mu_0 < mu_1 < mu_2 < ...
  It is also an eigenfunction of the finite Fourier transform: the function h_n(x) = psi_n(x / sqrt(c)) on
  [-sqrt(c), sqrt(c)] has  hhat_n = chi_n h_n  on the same interval, and
        delta_n = 1 - |chi_n|                   ("deficit" or "leakage" of the prolate function of index n).
  chi_n^2 is the n-th eigenvalue of the sinc kernel (Slepian). For fixed n and large c (Fuchs):
        delta_n  ~  2 sqrt(pi) 8^n (2 pi c)^(n + 1/2) exp(-4 pi c) / n!        ("leading term").

Method: Legendre expansion psi(z) = sum_k d_k Pbar_k(z), Pbar_k = sqrt(k + 1/2) P_k, k of the parity of n.
The operator is then a symmetric tridiagonal matrix (ACL appendix A, formula (tridiag)). Eigenpairs by
Rayleigh-quotient iteration at high precision, started from a double-precision eigenvector.
  even n:  |chi_n| = sqrt(c) * sqrt(2) |d_0| / |psi(0)|                 (integral of psi over [-1, 1])
  odd n:   |chi_n| = sqrt(c) * gamma * sqrt(2/3) |d_1| / |psi'(0)|      (derivative of the same identity at 0)
Arithmetic: python-flint arb numbers used as plain high-precision floats (midpoints only): the values are
numerical, not certified. Checks are in exp27_analysis.py (stage "deltas"): residuals, and the published
values of ACL.
"""
import math

import numpy as np
from flint import arb, ctx
from scipy.linalg import eigh_tridiagonal


def mid(x):
    return x.mid()


def legendre_matrix(gamma, K, parity):
    """Diagonal a_i and off-diagonal b_i of the operator in the basis Pbar_k, k = parity + 2 i, i < K."""
    g2 = gamma * gamma
    a, b = [], []
    for i in range(K):
        k = 2 * i + parity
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


def legendre_at_zero(K):
    """Pbar_{2i}(0), i < K."""
    out = []
    p = arb(1)
    for i in range(K):
        out.append(mid(p * arb(2 * i + 0.5).sqrt()))
        p = mid(-p * arb(2 * i + 1) / arb(2 * i + 2))
    return out


def legendre_derivative_at_zero(K):
    """Pbar_{2i+1}'(0), i < K.  P_k'(0) = k P_{k-1}(0) for odd k."""
    out = []
    p = arb(1)                       # P_{2i}(0)
    for i in range(K):
        k = 2 * i + 1
        out.append(mid(arb(k) * p * arb(k + 0.5).sqrt()))
        p = mid(-p * arb(2 * i + 1) / arb(2 * i + 2))
    return out


def deficits(c, n_max, extra_digits=120, iters=8):
    """delta_n for n = 0 .. n_max at cut-off c. Returns a list of dicts (n, mu, delta as arb, residual)."""
    dps = int(5.6 * c + extra_digits)
    old = ctx.prec
    ctx.prec = int(3.33 * dps) + 64
    try:
        gamma = mid(2 * arb.pi() * c)
        gf = float(gamma)
        lam = arb(c).sqrt()
        K = int(1.6 * gf + 1.3 * dps) + 40 + n_max
        out = {}
        for parity in (0, 1):
            a, b = legendre_matrix(gamma, K, parity)
            af = np.array([float(x) for x in a])
            bf = np.array([float(x) for x in b])
            count = (n_max - parity) // 2 + 1
            w, V = eigh_tridiagonal(af, bf, select="i", select_range=(0, count - 1))
            at0 = legendre_at_zero(K) if parity == 0 else legendre_derivative_at_zero(K)
            for idx in range(count):
                n = 2 * idx + parity
                mu = arb(float(w[idx]))
                v = [arb(float(x)) for x in V[:, idx]]
                for _ in range(iters):
                    x = solve_tridiag(a, b, mu, v)
                    nrm = dot(x, x).sqrt()
                    v = [mid(t / nrm) for t in x]
                    mu = dot(v, apply_T(a, b, v))
                Tv = apply_T(a, b, v)
                res = max(abs(float(t - mu * s)) for t, s in zip(Tv, v))
                val0 = dot(v, at0)                        # psi(0) (even n) or psi'(0) (odd n)
                if parity == 0:
                    chi = lam * arb(2).sqrt() * v[0] / val0
                else:
                    chi = lam * gamma * (arb(2) / 3).sqrt() * v[0] / val0
                delta = mid(1 - abs(chi))
                out[n] = {"n": n, "mu": mu, "delta": delta, "residual": res, "last_coefficient": abs(float(v[-1]))}
        return [out[n] for n in range(n_max + 1)], {"digits": dps, "K": K}
    finally:
        ctx.prec = old


def fuchs_leading(c, n):
    """ln of the leading term 2 sqrt(pi) 8^n (2 pi c)^(n+1/2) exp(-4 pi c) / n!."""
    return (math.log(2 * math.sqrt(math.pi)) + n * math.log(8.0) + (n + 0.5) * math.log(2 * math.pi * c)
            - 4 * math.pi * c - math.lgamma(n + 1))
