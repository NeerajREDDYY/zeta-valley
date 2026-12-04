"""Experiment 13: the random-matrix error curve of "zeros from primes", as a formula.

Setting (experiment 6c). Unfolded levels x_j (mean gap 1). A cut of the prime sum is a weight
w(f), 0 <= f, on the wave of frequency f (cycles per mean gap); the sharp cut is w = 1 for f < u.
The model count is the staircase with every unit step replaced by the smoothed step

    s_w(d) = 1/2 + int_0^inf w(f) sin(2 pi f d) / (pi f) df          (sharp: 1/2 + Si(2 pi u d)/pi)

and the estimate of level n is where the smoothed staircase crosses n - 1/2.

Linear response.  With  h_w(d) = sgn(d)/2 - int_0^inf w(f) sin(2 pi f d)/(pi f) df  (the tail of
the smoothed step),

    R_n = sum_{j != n} h_w(x_n - x_j)      (count deficit of the smoothed staircase at x_n)
    T_n = slope of the smoothed staircase at x_n = 2 int w  +  sum_{j != n} s_w'(x_n - x_j)
    error of level n  ~  R_n / T_n  ~  R_n / m_w ,   m_w = E[T_n].

For the sine-kernel process seen from one of its points (Palm measure; the other points are again
determinantal, with kernel K0(x,y) = S(x-y) - S(x)S(y), S = sin(pi x)/(pi x)) one finds, with
hhat(f) = (1 - w(|f|)) / (2 pi i f) and J(x) = int_0^x (1 - w(f))/f df:

    Var R = (1/(2 pi^2)) [ int_0^inf min(f,1) (1-w(f))^2 / f^2 df
                           + int_0^(1/2) DJ(k)^2 dk  -  int_(1/2)^inf DJ(k)^2 dk ],
    DJ(k) = J(k + 1/2) - J(|k - 1/2|),
    m_w   = 1 + 2 int_0^inf min(f,1) w(f) df.

For the sharp cut all three pieces are elementary (functions var_R_sharp, mean_slope_sharp).
The derivation is written out in results/exp13/NOTES.md.

Contents
    closed form, sharp cut          Q_sharp, var_R_sharp, mean_slope_sharp, E_lin_sharp
    any weight (piecewise linear)   PLWeight, QuadForm (Var R as a quadratic form in the knot values)
    finite-N circular ensemble      var_R_cue_fourier, var_R_cue_realspace  (independent checks)
    close-pair correction           pair_root, pair_integral
    Monte Carlo                     cue_unfolded, analyse_sample
"""

from __future__ import annotations

import numpy as np
from numba import njit
from scipy.special import sici, spence

TWO_PI2 = 2 * np.pi**2


def li2(x):
    """Dilogarithm Li2(x) for real x <= 1."""
    return spence(1.0 - np.asarray(x, dtype=float))


# ------------------------------------------------------------------------------------ sharp cut


def Q_sharp(u):
    """2 pi^2 Var(R) for the sharp cut at u (closed form, three ranges)."""
    u = np.atleast_1d(np.asarray(u, dtype=float))
    out = np.empty_like(u)
    a = u <= 0.5
    b = (u > 0.5) & (u <= 1.0)
    c = u > 1.0
    ua = u[a]
    out[a] = (-np.log(ua) + 1 - np.pi**2 / 6 + 2 * (1 - ua) * np.log1p(-ua) + 2 * (1 + ua) * np.log1p(ua) - li2(ua**2))
    ub = u[b]
    out[b] = (3 - np.pi**2 / 3 + np.log(ub) - 4 * ub - 2 * ub * np.log(ub) + np.log(ub) ** 2
              + 2 * (1 + ub) * np.log1p(ub) - 2 * li2(-ub))
    uc = u[c]
    L = np.log1p(1 / uc)
    out[c] = 1 / uc - 2 + 2 * (1 + uc) * L - L**2 - 2 * li2(1 / (1 + uc))
    return out


def var_R_sharp(u):
    return Q_sharp(u) / TWO_PI2


def mean_slope_sharp(u):
    u = np.atleast_1d(np.asarray(u, dtype=float))
    return np.where(u <= 1, 1 + u**2, 2 * u)


def var_slope_sharp(u):
    """Var(T_n) for the sharp cut (Palm measure); 1/3 for u >= 1. See NOTES.md."""
    u = np.atleast_1d(np.asarray(u, dtype=float))
    out = np.full_like(u, 1.0 / 3.0)
    for i, v in enumerate(u):
        if v < 1:
            out[i] = _var_even_box(v)
    return out


def _var_even_box(u, n=4000):
    """Var of sum_j phi(x_j), phihat = indicator(|f| < u), Palm measure, by quadrature (u < 1)."""
    # stationary part: int min(|f|,1) |phihat|^2 = u^2 ; G(k) = length of [k-1/2,k+1/2] in (-u,u)
    k = (np.arange(n) + 0.5) / n * (u + 0.5)
    dk = (u + 0.5) / n
    G = np.clip(np.minimum(k + 0.5, u) - np.maximum(k - 0.5, -u), 0, None)
    inner = 2 * np.sum(G[k < 0.5] ** 2) * dk
    outer = 2 * np.sum(G[k >= 0.5] ** 2) * dk
    lam = 2 * u - u**2  # int Lambda(f) phihat(f) df
    return u**2 - outer + inner - lam**2


def E_lin_sharp(u):
    """Leading-order (linear response, mean slope) rms error of the sharp cut, in mean gaps."""
    return np.sqrt(var_R_sharp(u)) / mean_slope_sharp(u)


def E_asymptotic_large_u(u, order=2):
    """Large-u expansion of E_lin_sharp: (1/(4 sqrt3 pi u^2)) (1 - 1/(6u) + ...)."""
    u = np.asarray(u, dtype=float)
    lead = 1.0 / (4 * np.sqrt(3) * np.pi * u**2)
    return lead if order == 1 else lead * (1 - 1 / (6 * u))


def E_asymptotic_small_u(u):
    """Small-u law of E_lin_sharp: sqrt((ln(1/u) + 1 - pi^2/6 + u^2) / (2 pi^2)) / (1 + u^2)."""
    u = np.asarray(u, dtype=float)
    return np.sqrt((-np.log(u) + 1 - np.pi**2 / 6 + u**2) / TWO_PI2) / (1 + u**2)


# ------------------------------------------------------------------------- piecewise-linear weights


def _gl(a, b, n=32):
    x, w = np.polynomial.legendre.leggauss(n)
    return 0.5 * (b - a) * x + 0.5 * (a + b), 0.5 * (b - a) * w


def _hat(f, fl, fc, fr):
    """Hat function: 0 at fl, 1 at fc, 0 at fr (fr=None: half hat, zero beyond fc)."""
    f = np.asarray(f, dtype=float)
    up = np.where((f > fl) & (f <= fc), (f - fl) / (fc - fl), 0.0)
    if fr is None:
        return up
    return up + np.where((f > fc) & (f < fr), (fr - f) / (fr - fc), 0.0)


def _hat_J(x, fl, fc, fr):
    """int_0^x hat(f)/f df, x >= 0."""
    x = np.asarray(x, dtype=float)
    xa = np.clip(x, fl, fc)
    if fl == 0.0:
        out = xa / fc
    else:
        out = ((xa - fl) - fl * np.log(xa / fl)) / (fc - fl)
    if fr is not None:
        xb = np.clip(x, fc, fr)
        out = out + (fr * np.log(xb / fc) - (xb - fc)) / (fr - fc)
    return out


class QuadForm:
    """Var R and mean slope for all weights that are piecewise linear on fixed knots.

    knots: 0 = f_0 < f_1 < ... < f_K = u_max.  A weight is given by its values w_1..w_K at the
    knots f_1..f_K (w_0 = 1 is forced: otherwise Var R is infinite); it is 0 beyond f_K, so
    w_K > 0 means a jump at u_max (w_K = 1 with K = 1 is the sharp cut).
        1 - w(f) = sum_i c_i hat_i(f) + [f > f_K],   c_i = 1 - w_i.
    Then  2 pi^2 Var R = (c,1)^T M (c,1)  and  m = m0 - mvec . c .
    """

    def __init__(self, knots, n_gl=32):
        f = np.asarray(knots, dtype=float)
        assert f[0] == 0.0 and np.all(np.diff(f) > 0)
        self.f = f
        K = len(f) - 1
        self.K = K
        fK = f[-1]
        hats = [(f[i - 1], f[i], f[i + 1] if i < K else None) for i in range(1, K + 1)]
        self.hats = hats

        # ---- first integral: int_0^fK min(f,1) (1-w)^2 / f^2 df  +  int_fK^inf min(f,1)/f^2 df
        M = np.zeros((K + 1, K + 1))
        pts = sorted(set(list(f) + ([1.0] if 0 < 1.0 < fK else [])))
        mvec = np.zeros(K)
        m0 = 1.0
        for a, b in zip(pts[:-1], pts[1:]):
            x, wq = _gl(a, b, n_gl)
            B = np.array([_hat(x, *h) for h in hats])  # (K, nq)
            g = np.minimum(x, 1.0) / x**2
            M[:K, :K] += (B * (g * wq)) @ B.T
            mvec += 2 * B @ (np.minimum(x, 1.0) * wq)
            m0 += 2 * np.sum(np.minimum(x, 1.0) * wq)
        M[K, K] += (1.0 / fK) if fK >= 1 else (1.0 - np.log(fK))
        self.m0, self.mvec = m0, mvec

        # ---- second and third integrals: -/+ int DJ(k)^2 dk, DJ = J(k+1/2) - J(|k-1/2|)
        kmax = fK + 0.5
        bp = {0.0, 0.5, kmax}
        for fi in f:
            for v in (fi - 0.5, fi + 0.5, 0.5 - fi):
                if 0.0 < v < kmax:
                    bp.add(float(v))
        bp = sorted(bp)
        for a, b in zip(bp[:-1], bp[1:]):
            if b - a < 1e-14:
                continue
            k, wq = _gl(a, b, n_gl)
            xp, xm = k + 0.5, np.abs(k - 0.5)
            D = np.array([_hat_J(xp, *h) - _hat_J(xm, *h) for h in hats]
                         + [np.log(np.maximum(xp, fK) / fK) - np.log(np.maximum(xm, fK) / fK)])
            sign = 1.0 if b <= 0.5 else -1.0
            M += sign * (D * wq) @ D.T
        # tail k > fK + 1/2: DJ = ln((k+1/2)/(k-1/2)); int = -m ln^2(1+1/m) + 2 Li2(1/(m+1)), m = fK
        M[K, K] -= -fK * np.log1p(1 / fK) ** 2 + 2 * float(li2(1 / (fK + 1)))
        self.M = M

    def Q(self, w):
        """2 pi^2 Var R for knot values w = (w_1..w_K)."""
        c = np.append(1.0 - np.asarray(w, dtype=float), 1.0)
        return float(c @ self.M @ c)

    def var_R(self, w):
        return self.Q(w) / TWO_PI2

    def slope(self, w):
        return float(self.m0 - self.mvec @ (1.0 - np.asarray(w, dtype=float)))

    def E(self, w):
        return float(np.sqrt(max(self.Q(w), 0.0) / TWO_PI2) / self.slope(w))

    def grad_logE(self, w):
        c = np.append(1.0 - np.asarray(w, dtype=float), 1.0)
        dQ = -2 * (self.M @ c)[: self.K]
        return 0.5 * dQ / self.Q(w) - self.mvec / self.slope(w)


_QF_CACHE = {}


def quad_form(knots) -> QuadForm:
    """QuadForm for these knots (cached)."""
    key = tuple(np.round(np.asarray(knots, dtype=float), 12))
    if key not in _QF_CACHE:
        if len(_QF_CACHE) > 64:
            _QF_CACHE.clear()
        _QF_CACHE[key] = QuadForm(knots)
    return _QF_CACHE[key]


class PLWeight:
    """Piecewise-linear weight: values `w` at `knots` (knots[0] = 0, w[0] = 1), zero beyond the last knot."""

    def __init__(self, knots, w):
        self.knots = np.asarray(knots, dtype=float)
        self.w = np.asarray(w, dtype=float)
        assert self.knots[0] == 0 and abs(self.w[0] - 1) < 1e-12 and len(self.knots) == len(self.w)

    @property
    def u_max(self):
        return float(self.knots[-1])

    def __call__(self, f):
        f = np.asarray(f, dtype=float)
        return np.where(f <= self.knots[-1], np.interp(f, self.knots, self.w), 0.0)

    def E_lin(self):
        return quad_form(self.knots).E(self.w[1:])

    def var_R(self):
        return quad_form(self.knots).var_R(self.w[1:])

    def slope(self):
        return quad_form(self.knots).slope(self.w[1:])

    def scaled(self, u_max):
        """Same shape on [0, u_max]."""
        return PLWeight(self.knots * (u_max / self.knots[-1]), self.w)


def linear_family(a, u_max):
    """Experiment 6d family: 1 up to a*u_max, then straight down to 0 at u_max (a = 1: sharp)."""
    if a >= 1:
        return PLWeight([0, u_max], [1, 1])
    if a <= 0:
        return PLWeight([0, u_max], [1, 0])
    return PLWeight([0, a * u_max, u_max], [1, 1, 0])


def from_callable(fun, u_max, n=400):
    """Piecewise-linear approximation (n pieces) of a smooth weight fun(f) on [0, u_max]."""
    k = np.linspace(0, u_max, n + 1)
    w = np.array([float(fun(v)) for v in k])
    w[0] = 1.0
    return PLWeight(k, w)


# ------------------------------------------------------------- finite-N circular ensemble (checks)


def var_R_cue_fourier(N, M, weights=None):
    """Exact Var R for the CUE of N points on a circle of length N, sharp cut keeping modes m <= M
    (or mode weights `weights[m-1]`, m = 1..len(weights)); discrete form of the Fourier formula.

    hhat_m = (1 - w_m) N / (2 pi i m).  Kernel S_N(x) = (1/N) sum_p e^{2 pi i p x / N}, p in P =
    {-(N-1)/2, ..., (N-1)/2}.  Var = tr(h^2 K0) - tr(h K0 h K0), K0 = S_N(x-y) - S_N(x) S_N(y).
    """
    mm = np.arange(1, 40 * N + 1)
    cw = np.ones(len(mm))
    if weights is None:
        cw[:M] = 0.0
    else:
        cw[: len(weights)] = 1.0 - np.asarray(weights, dtype=float)
    a2 = (cw / (2 * np.pi * mm)) ** 2  # |hhat_m|^2 / N^2
    tail = 1.0 / (4 * np.pi**2) * (1.0 / (mm[-1] + 0.5))  # sum_{m > mm[-1]} 1/(4 pi^2 m^2)
    # tr(h^2 K) - tr(h K h K) = sum_m min(|m|, N)/N * |hhat_m|^2 / N  (two signs of m)
    stat = 2 * N * (np.sum(np.minimum(mm, N) / N * a2) + tail)
    # G(k) = (1/N) sum_{p in P} hhat_{k-p}; k runs over the same lattice as P (integers or half-integers)
    full = np.zeros(2 * len(mm) + 1)  # hhat_m / (N i) for m = -len..len  (real, odd)
    full[len(mm) + 1:] = -cw / (2 * np.pi * mm)
    full[: len(mm)] = (cw / (2 * np.pi * mm))[::-1]
    csum = np.concatenate([[0.0], np.cumsum(full)])
    # G(k) for the lattice point k: sum over m = k - p, p in P -> m from k-(N-1)/2 to k+(N-1)/2
    half = (N - 1) / 2.0
    ks = np.arange(-(len(mm) - N), len(mm) - N + 1) + (0.5 if N % 2 == 0 else 0.0)
    lo = np.round(ks - half).astype(int) + len(mm)
    hi = np.round(ks + half).astype(int) + len(mm)
    G = csum[hi + 1] - csum[lo]  # = G(k) * N / (N i) ... real numbers; |G_k|^2 = G^2
    inside = np.abs(ks) <= half + 1e-9
    # C = sum_k |ghat_k|^2 / N with ghat_k = G; D = (1/N) sum_{k in P} |ghat_k|^2
    C_out = np.sum(G[~inside] ** 2) / N
    D_in = np.sum(G[inside] ** 2) / N
    # remaining tail of C beyond the lattice range: G ~ ln((k+N/2)/(k-N/2))/(2 pi) (small), add integral
    kk = (len(mm) - N + 0.5) / N
    C_out += 2 * (1 / (4 * np.pi**2)) * (-(kk - 0.5) * np.log1p(1 / (kk - 0.5)) ** 2 + 2 * float(li2(1 / (kk + 0.5))))
    return stat - C_out + D_in


def var_R_cue_realspace(N, M, per_gap=40):
    """Same quantity by brute-force quadrature in real space (midpoint rule on the circle).

    Var = int h^2 (1 - S_N^2) dx - int int h(x) h(y) (S_N(x-y) - S_N(x) S_N(y))^2 dx dy.
    Independent of all Fourier manipulations; accuracy limited by the grid (jump of h at 0)."""
    n = N * per_gap
    x = (np.arange(n) + 0.5) / per_gap  # in (0, N)
    h = 0.5 - x / N
    for m in range(1, M + 1):
        h -= np.sin(2 * np.pi * m * x / N) / (np.pi * m)

    def SN(d):
        d = np.asarray(d, dtype=float)
        den = N * np.sin(np.pi * d / N)
        small = np.abs(den) < 1e-12
        return np.where(small, 1.0, np.sin(np.pi * d) / np.where(small, 1.0, den))

    s = SN(x)
    K0 = SN(x[:, None] - x[None, :]) - np.outer(s, s)
    dx = 1.0 / per_gap
    return float(np.sum(h**2 * (1 - s**2)) * dx - (h @ (K0**2) @ h) * dx * dx)


# ------------------------------------------------------------------- close-pair (two-level) problem


def _Si(z):
    return sici(z)[0]


def H_tail(z):
    """h_u in the scaled variable z = 2 pi u d (z > 0): 1/2 - Si(z)/pi."""
    return 0.5 - _Si(z) / np.pi


def pair_root(z):
    """Two levels alone at 0 and at distance z/(2 pi u) > 0: scaled error zeta = 2 pi u * error of the
    level at 0, the root of Si(zeta) + Si(zeta - z) = -pi/2 on the main rise."""
    from scipy.optimize import brentq

    f = lambda t: _Si(t) + _Si(t - z) + np.pi / 2
    return brentq(f, -np.pi, np.pi, xtol=1e-14, rtol=1e-14)


def pair_integral(Z=400.0, per_unit=200):
    """I = int_0^inf z^2 [zeta_pair(z)^2 - pi^2 H(z)^2] dz  (conditionally convergent).

    Integrated numerically to Z (Simpson), the tail from the leading asymptotic form
    -(sin z + sin 3z)/(2z) added in closed form. Returns (I, numerical part, tail)."""
    n = int(Z * per_unit)
    n += n % 2
    z = np.linspace(0.0, Z, n + 1)
    val = np.zeros(n + 1)
    for i in range(1, n + 1):
        zeta = pair_root(z[i])
        val[i] = z[i] ** 2 * (zeta**2 - (np.pi * H_tail(z[i])) ** 2)
    hstep = Z / n
    num = hstep / 3 * (val[0] + val[-1] + 4 * val[1:-1:2].sum() + 2 * val[2:-1:2].sum())
    tail = -0.5 * ((np.pi / 2 - _Si(Z)) + (np.pi / 2 - _Si(3 * Z)))
    return num + tail, num, tail


# ------------------------------------------------------------------------------- Monte Carlo


def cue_unfolded(N, rng):
    """Eigenangles of a Haar-random N x N unitary matrix, unfolded to a circle of length N."""
    from scipy.linalg import eigvals, qr

    z = (rng.normal(size=(N, N)) + 1j * rng.normal(size=(N, N))) / np.sqrt(2)
    q, r = qr(z)
    d = np.diagonal(r)
    q = q * (d / np.abs(d))  # Mezzadri's phase fix: q is Haar distributed
    ang = np.angle(eigvals(q))
    return np.sort(np.mod(ang, 2 * np.pi)) * (N / (2 * np.pi))


@njit(cache=True)
def _coeffs(x, L, M):
    """c_m = sum_j exp(-2 pi i m x_j / L), m = 1..M (rotation recurrence, restarted every 512 modes)."""
    cr = np.zeros(M)
    ci = np.zeros(M)
    for j in range(x.shape[0]):
        th = 2 * np.pi * x[j] / L
        cs, sn = np.cos(th), np.sin(th)
        a, b = 1.0, 0.0
        for m in range(1, M + 1):
            if m % 512 == 0:
                a, b = np.cos(m * th), np.sin(m * th)
            else:
                a, b = a * cs - b * sn, a * sn + b * cs
            cr[m - 1] += a
            ci[m - 1] -= b
    return cr, ci


@njit(cache=True)
def _at_points(x, L, cr, ci, W):
    """For every point x_n and every row of mode weights W[s, m-1]: the wave part of the smoothed
    count and its first two derivatives,
        S0 = sum_m W Im[c_m e^{i m th}] / (pi m),  S1 = dS0/dy,  S2 = d^2 S0/dy^2,  th = 2 pi x_n / L."""
    N, S, M = x.shape[0], W.shape[0], W.shape[1]
    S0 = np.zeros((S, N))
    S1 = np.zeros((S, N))
    S2 = np.zeros((S, N))
    last = np.zeros(S, dtype=np.int64)
    for s in range(S):
        for m in range(M):
            if W[s, m] != 0.0:
                last[s] = m + 1
    top = last.max()
    k1 = 2.0 / L
    k2 = 4.0 * np.pi / (L * L)
    for n in range(N):
        th = 2 * np.pi * x[n] / L
        cs, sn = np.cos(th), np.sin(th)
        a, b = 1.0, 0.0
        for m in range(1, top + 1):
            if m % 512 == 0:
                a, b = np.cos(m * th), np.sin(m * th)
            else:
                a, b = a * cs - b * sn, a * sn + b * cs
            im = cr[m - 1] * b + ci[m - 1] * a
            re = cr[m - 1] * a - ci[m - 1] * b
            for s in range(S):
                wv = W[s, m - 1]
                if wv != 0.0:
                    S0[s, n] += wv * im / (np.pi * m)
                    S1[s, n] += wv * re * k1
                    S2[s, n] -= wv * im * k2 * m
    return S0, S1, S2


@njit(cache=True)
def _crossings(count, deriv, x, idx, L, half_window):
    """Where `count` (values on a uniform periodic grid of the circle of length L, with derivative
    `deriv`) passes n + 1/2 near x[n], for n in idx. Among the upward crossings within
    +-half_window the middle one is taken (rule of experiment 6c).
    Returns (position by linear interpolation - x[n], position by cubic Hermite - x[n], number of crossings)."""
    G = count.shape[0]
    dy = L / G
    e_lin = np.full(idx.shape[0], np.nan)
    e_her = np.full(idx.shape[0], np.nan)
    ncross = np.zeros(idx.shape[0], dtype=np.int64)
    Ntot = x.shape[0]
    for q in range(idx.shape[0]):
        n = idx[q]
        target = n + 0.5
        a = int(np.floor((x[n] - half_window) / dy))
        b = int(np.floor((x[n] + half_window) / dy))
        cnt = 0
        for i in range(a, b - 1):
            # value at grid index i (possibly outside [0, G)): periodic wave + linear part
            w0 = i // G
            w1 = (i + 1) // G
            f0 = count[i - w0 * G] + w0 * Ntot - target
            f1 = count[i + 1 - w1 * G] + w1 * Ntot - target
            if f0 < 0.0 and f1 >= 0.0:
                cnt += 1
        ncross[q] = cnt
        if cnt == 0:
            continue
        want = cnt // 2
        seen = 0
        for i in range(a, b - 1):
            w0 = i // G
            w1 = (i + 1) // G
            f0 = count[i - w0 * G] + w0 * Ntot - target
            f1 = count[i + 1 - w1 * G] + w1 * Ntot - target
            if f0 < 0.0 and f1 >= 0.0:
                if seen == want:
                    t = -f0 / (f1 - f0)
                    e_lin[q] = (i + t) * dy - x[n]
                    d0 = deriv[i - w0 * G] * dy
                    d1 = deriv[i + 1 - w1 * G] * dy
                    lo, hi = 0.0, 1.0
                    for _ in range(60):
                        t2, t3 = t * t, t * t * t
                        p = (2 * t3 - 3 * t2 + 1) * f0 + (t3 - 2 * t2 + t) * d0 + (-2 * t3 + 3 * t2) * f1 + (t3 - t2) * d1
                        dp = (6 * t2 - 6 * t) * f0 + (3 * t2 - 4 * t + 1) * d0 + (-6 * t2 + 6 * t) * f1 + (3 * t2 - 2 * t) * d1
                        if p < 0:
                            lo = t
                        else:
                            hi = t
                        if abs(p) < 1e-15:
                            break
                        tn = t - p / dp if dp != 0.0 else 0.5 * (lo + hi)
                        if tn <= lo or tn >= hi:
                            tn = 0.5 * (lo + hi)
                        if abs(tn - t) < 1e-15:
                            t = tn
                            break
                        t = tn
                    e_her[q] = (i + t) * dy - x[n]
                    break
                seen += 1
    return e_lin, e_her, ncross


def mode_weights_sharp(u_values, L, M, rule="band"):
    """Mode weights (len(u), M) for sharp cuts. rule 'band': mode m stands for the band
    [(m-1/2)/L, (m+1/2)/L] and gets the share of it below u (unbiased cut at u);
    rule 'floor': modes m <= floor(u L) (experiment 6c)."""
    m = np.arange(1, M + 1)
    W = np.zeros((len(u_values), M))
    for i, u in enumerate(u_values):
        if rule == "floor":
            W[i] = (m <= np.floor(u * L)).astype(float)
        else:
            W[i] = np.clip(u * L - m + 0.5, 0.0, 1.0)
    return W


def mode_weights(weight_fun, L, M):
    """Mode weights for a general weight function w(f): the value at the mode frequency m/L."""
    return np.asarray(weight_fun(np.arange(1, M + 1) / L), dtype=float)[None, :]


def analyse_sample(x, L, W, periodic, edge=0.15, fine=64, half_window=1.5, want_points=True, idx=None):
    """All statistics of one sample of sorted points x in [0, L) for the mode weights W (S, M).

    Returns a dict of arrays (S, n_used):
        err      error of the crossing (cubic Hermite refinement of the grid crossing)
        err_lin  the same with linear interpolation between grid points (recipe of experiment 6c)
        R, T, Q  count deficit, slope and curvature of the smoothed staircase at the true point
        ncross   number of upward crossings in the search window
    periodic=True: x is a full circle (CUE), all points used; otherwise the points nearer than
    `edge` (share) to an end are dropped. idx: explicit list of the points to use."""
    x = np.ascontiguousarray(x, dtype=float)
    N = len(x)
    S, M = W.shape
    cr, ci = _coeffs(x, L, M)
    if idx is None:
        idx = np.arange(N) if periodic else np.arange(int(edge * N), int((1 - edge) * N))
    G = int(2 ** np.ceil(np.log2(fine * L)))
    y = np.arange(G) * (L / G)
    base = N * y / L - x.sum() / L + N / 2
    m = np.arange(1, M + 1)
    c = (cr + 1j * ci) / (np.pi * m)
    out = {k: np.zeros((S, len(idx))) for k in ("err", "err_lin")}
    out["ncross"] = np.zeros((S, len(idx)), dtype=np.int64)
    for s in range(S):
        spec = np.zeros(G, dtype=complex)
        spec[1 : M + 1] = c * W[s]
        wave = np.imag(np.fft.ifft(spec) * G)
        spec[1 : M + 1] *= 2j * np.pi * m / L
        dwave = np.imag(np.fft.ifft(spec) * G)
        e_lin, e_her, nc = _crossings(base + wave, N / L + dwave, x, idx, L, half_window)
        out["err"][s], out["err_lin"][s], out["ncross"][s] = e_her, e_lin, nc
    if want_points:
        S0, S1, S2 = _at_points(x[idx], L, cr, ci, W)
        base_pts = N * x[idx] / L - x.sum() / L + N / 2
        out["R"] = (idx + 0.5)[None, :] - (base_pts[None, :] + S0)
        out["T"] = N / L + S1
        out["Q"] = S2
    return out


# ------------------------------------------------------------- cluster (single-neighbour) correction


class StepFunctions:
    """Real-space functions of a piecewise-linear weight (closed forms, vectorised).

    g(d)   = s_w(d) - 1/2 = int_0^inf w(f) sin(2 pi f d)/(pi f) df     (odd; the centred smoothed step)
    phi(d) = s_w'(d)      = 2 int_0^inf w(f) cos(2 pi f d) df
    h(d)   = sgn(d)/2 - g(d)                                           (tail of the smoothed step)
    mu(d)  = mean slope contributed by all other levels, given levels at 0 and at d
           = 1 - [lam0 + lam(d) - 2 S(d) nu(d)] / (1 - S(d)^2)
    """

    def __init__(self, weight: PLWeight):
        self.wt = weight
        k, w = weight.knots, weight.w
        self.f1, self.f2 = k[:-1], k[1:]
        self.beta = np.diff(w) / np.diff(k)
        self.alpha = w[:-1] - self.beta * k[:-1]
        self.wK, self.U = w[-1], k[-1]
        self.own = 2 * np.sum(self.alpha * (self.f2 - self.f1) + 0.5 * self.beta * (self.f2**2 - self.f1**2))  # 2 int w
        # nodes on [0, 1] for lam, nu (Gauss-Legendre on the pieces of w inside [0, 1])
        pts = sorted(set([0.0, 1.0] + [float(v) for v in k if 0 < v < 1]))
        xs, ws = [], []
        for a, b in zip(pts[:-1], pts[1:]):
            n_sub = max(1, int(np.ceil((b - a) / 0.1)))
            ed = np.linspace(a, b, n_sub + 1)
            for a2, b2 in zip(ed[:-1], ed[1:]):
                x, wq = _gl(a2, b2, 48)
                xs.append(x)
                ws.append(wq)
        self.fq = np.concatenate(xs)
        self.wq = np.concatenate(ws) * weight(self.fq)
        self.lam0 = 2 * np.sum(self.wq * (1 - self.fq))
        self.m = 1 + self.own - self.lam0  # mean slope 1 + 2 int min(f,1) w

    def g(self, d):
        d = np.asarray(d, dtype=float)
        out = np.zeros_like(d)
        for a, b, f1, f2 in zip(self.alpha, self.beta, self.f1, self.f2):
            if a != 0.0:
                out += a * (sici(2 * np.pi * f2 * d)[0] - (sici(2 * np.pi * f1 * d)[0] if f1 > 0 else 0.0)) / np.pi
            if b != 0.0:
                out += b * (f2 - f1) * np.sin(np.pi * (f1 + f2) * d) * np.sinc((f2 - f1) * d) / np.pi
        return out

    def phi(self, d):
        d = np.asarray(d, dtype=float)
        out = 2 * self.U * self.wK * np.sinc(2 * self.U * d)
        for b, f1, f2 in zip(self.beta, self.f1, self.f2):
            if b != 0.0:
                out = out - b * (f2**2 - f1**2) * np.sinc((f1 + f2) * d) * np.sinc((f2 - f1) * d)
        return out

    def h(self, d):
        d = np.asarray(d, dtype=float)
        return 0.5 * np.sign(d) - self.g(d)

    def mu(self, d):
        d = np.maximum(np.abs(np.asarray(d, dtype=float)), 1e-3)
        S = np.sinc(d)
        fq, wq = self.fq[None, :], self.wq[None, :]
        dd = d[:, None]
        lam = 2 * np.sum(wq * (1 - fq) * np.cos(2 * np.pi * fq * dd), axis=1)
        nu = 2 * np.sum(wq * np.cos(np.pi * fq * dd) * (1 - fq) * np.sinc((1 - fq) * dd), axis=1)
        return 1 - (self.lam0 + lam - 2 * S * nu) / (1 - S**2)


def single_neighbour_response(sf: StepFunctions, d, mean_field=True):
    """Error of the level at 0 caused by one neighbour at distance d > 0 (array), all other levels
    replaced by their mean slope mu(d): root of  g(x) + mu x + 1/2 + g(x - d) = 0  (upward crossing).
    Newton from the linear-response value; a scan (rule of experiment 6c: middle upward crossing
    within +-1.5) where Newton fails."""
    from scipy.optimize import brentq

    d = np.asarray(d, dtype=float)
    mu = sf.mu(d) if mean_field else np.full_like(d, sf.m - sf.own)
    F = lambda x: sf.g(x) + mu * x + 0.5 + sf.g(x - d)
    dF = lambda x: sf.phi(x) + mu + sf.phi(x - d)
    Tbar = sf.own + sf.phi(d) + mu
    x = -(0.5 - sf.g(d)) / np.where(Tbar > 0.2, Tbar, 0.2)
    for _ in range(40):
        fx, dfx = F(x), dF(x)
        step = np.where(dfx > 1e-3, fx / np.where(dfx > 1e-3, dfx, 1.0), 0.0)
        step = np.clip(step, -0.2, 0.2)
        x = x - step
        if np.max(np.abs(step)) < 1e-13:
            break
    bad = (np.abs(F(x)) > 1e-10) | (dF(x) <= 0) | (np.abs(x) > 1.5)
    if bad.any():
        grid = np.linspace(-1.5, 1.5, 1201)
        for i in np.nonzero(bad)[0]:
            fi = lambda t, i=i: float(sf.g(np.array([t]))[0] + mu[i] * t + 0.5 + sf.g(np.array([t - d[i]]))[0])
            vals = sf.g(grid) + mu[i] * grid + 0.5 + sf.g(grid - d[i])
            cr = np.nonzero((vals[:-1] < 0) & (vals[1:] >= 0))[0]
            if len(cr) == 0:
                x[i] = np.nan
                continue
            j = cr[len(cr) // 2]
            x[i] = brentq(fi, grid[j], grid[j + 1], xtol=1e-14)
    return x, mu, int(bad.sum())


_KD_CACHE = {}


def _pair_kernel(n, step):
    """(K0(x,y)^2 - K0(x,-y)^2) on the midpoint grid x_i = (i + 1/2) step, i < n; K0 = S(x-y) - S(x)S(y)."""
    key = (n, round(step, 12))
    if key not in _KD_CACHE:
        _KD_CACHE.clear()
        x = (np.arange(n) + 0.5) * step
        s = np.sinc(x)
        ss = np.outer(s, s)
        _KD_CACHE[key] = (np.sinc(x[:, None] - x[None, :]) - ss) ** 2 - (np.sinc(x[:, None] + x[None, :]) - ss) ** 2
    return _KD_CACHE[key]


def cluster_E(weight: PLWeight, X=30.0, step=None, mean_field=True, detail=False):
    """Linear-response error and its single-neighbour (cluster) correction for a weight.

    E_lin^2     = Var R / m^2                                           (exact Var R, Fourier formula)
    E_pair^2    = E_lin^2 + int rho1(d) [x1(d)^2 - eta(d)^2] dd          rho1 = 1 - S^2, eta = h(-d)/m
    E_cluster^2 = E_pair^2 - int int K0(x,y)^2 [x1(x) x1(y) - eta(x) eta(y)] dx dy
    with x1(d) = single_neighbour_response. The integrals are done on a midpoint grid of the given
    step up to distance X (the integrands decay like 1/d^3 or faster)."""
    sf = StepFunctions(weight)
    if step is None:
        step = min(0.01, 1.0 / (40.0 * weight.u_max))
    n = int(round(X / step))
    d = (np.arange(n) + 0.5) * step
    x1, mu, n_bad = single_neighbour_response(sf, d, mean_field)
    eta = -sf.h(d) / sf.m  # h(-d)/m for d > 0
    rho1 = 1 - np.sinc(d) ** 2
    qf = quad_form(weight.knots)
    V, m = qf.var_R(weight.w[1:]), qf.slope(weight.w[1:])
    ok = np.isfinite(x1)
    x1 = np.where(ok, x1, eta)
    t1 = 2 * np.sum(rho1 * (x1**2 - eta**2)) * step
    Kd = _pair_kernel(n, step)
    t2 = -2 * (x1 @ Kd @ x1 - eta @ Kd @ eta) * step * step
    E_lin2 = V / m**2
    res = {"E_lin": float(np.sqrt(E_lin2)), "E_pair": float(np.sqrt(max(E_lin2 + t1, 0.0))),
           "E_cluster": float(np.sqrt(max(E_lin2 + t1 + t2, 0.0))), "term_pair": float(t1), "term_offdiag": float(t2),
           "newton_failures": n_bad, "no_root": int((~ok).sum())}
    if detail:
        # grid versus exact value of the linear pieces (quadrature check)
        V_grid = (2 * np.sum(rho1 * eta**2) * step - 2 * (eta @ Kd @ eta) * step * step) * m**2
        res.update(var_R_exact=float(V), var_R_on_grid=float(V_grid), mean_slope=float(m), d=d, x1=x1, eta=eta, mu=mu)
    return res


# ------------------------------------------------------ pieces of Var R; finite-height pair statistics


def pieces_sharp(u):
    """Sharp cut: the pieces of 2 pi^2 Var R = A - B - C_out + D_in (by Gauss-Legendre quadrature).
    A = int h^2 (Poisson), B = two-point part (form factor), C_out, D_in = Palm parts.
    In real space:  diagonal part  int (1 - S^2) h^2        = (A - C_out - D_in) / (2 pi^2)
                    off-diagonal   int int rho3(0,x,y) h h  = (2 D_in - B) / (2 pi^2)."""
    A = 1.0 / u
    B = 0.0 if u >= 1 else (1.0 / u - (1.0 - np.log(u)))
    J = lambda x: np.log(np.maximum(x, u) / u)
    bp = sorted({0.0, 0.5, u + 0.5} | {v for v in (u - 0.5, 0.5 - u) if 0 < v < u + 0.5})
    C_out = D_in = 0.0
    for a, b in zip(bp[:-1], bp[1:]):
        k, w = _gl(a, b, 64)
        val = np.sum(w * (J(k + 0.5) - J(np.abs(k - 0.5))) ** 2)
        if b <= 0.5:
            D_in += val
        else:
            C_out += val
    C_out += -u * np.log1p(1 / u) ** 2 + 2 * float(li2(1 / (u + 1)))
    return A, B, C_out, D_in


def bk_pair_correlation(x, rho, p_max=10**6, dps=25):
    """Two-point correlation function of the zeta zeros at finite height (Bogomolny & Keating 1996),
    unfolded: R2(x) for separations x in mean gaps, at mean density rho = ln(T/2pi)/(2pi).

        R2(x) = 1 + [Rd(e) + Ro(e)] / rho^2,   e = x / rho,   s = 1 + i e,
        Rd(e) = (1/(2 pi^2)) Re[(zeta'/zeta)'(s)] - (1/(2 pi^2)) Re sum_p ln^2 p / (p^s - 1)^2
        Ro(e) = (1/(2 pi^2)) |zeta(s)|^2 Re[ e^(2 pi i rho e) prod_p (1 - (p^(i e) - 1)^2 / (p - 1)^2) ]

    For rho -> infinity at fixed x this tends to 1 - (sin(pi x)/(pi x))^2. Prime sums and products
    are cut at p_max (tails below 2e-5)."""
    import mpmath as mp

    from .primesum import primes_up_to

    x = np.asarray(x, dtype=float)
    eps = x / rho
    old = mp.mp.dps
    mp.mp.dps = dps
    zz = np.zeros(len(eps), dtype=complex)
    dl = np.zeros(len(eps), dtype=complex)
    for i, e in enumerate(eps):
        sv = mp.mpc(1, e)
        z0, z1, z2 = mp.zeta(sv), mp.zeta(sv, 1, 1), mp.zeta(sv, 1, 2)
        zz[i] = complex(z0)
        dl[i] = complex(z2 / z0 - (z1 / z0) ** 2)
    mp.mp.dps = old
    primes = primes_up_to(p_max).astype(float)
    lp = np.log(primes)
    sum_p = np.zeros(len(eps), dtype=complex)
    log_prod = np.zeros(len(eps), dtype=complex)
    for a in range(0, len(primes), 20000):
        pp, ll = primes[a : a + 20000], lp[a : a + 20000]
        pie = np.exp(1j * np.outer(eps, ll))  # p^(i e)
        sum_p += (ll[None, :] ** 2 / (pp[None, :] * pie - 1) ** 2).sum(axis=1)
        log_prod += np.log(1 - (pie - 1) ** 2 / (pp[None, :] - 1) ** 2).sum(axis=1)
    Rd = (dl.real - sum_p.real) / (2 * np.pi**2)
    Ro = np.abs(zz) ** 2 * (np.exp(2j * np.pi * rho * eps) * np.exp(log_prod)).real / (2 * np.pi**2)
    return 1 + (Rd + Ro) / rho**2
