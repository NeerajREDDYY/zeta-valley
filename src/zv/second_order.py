"""Tools for Experiment 12: the second-order part of the valley.

Notation (same as Experiments 5 and 10)
    E_n      smooth level n: smooth_count(E_n) = n - 1/2
    delta_n  shift of the true level from the smooth one
    k_n(x)   sqrt(E_n - V_smooth(x))
    Phi_n(x) integral of k_n from 0 to x
    theta_n  pi * smooth_count(E_n) - 2 Phi_n(x)      (phase from x to the turning point and back)

First-order law:   W1(x) = sum_n 2 delta_n sin(theta_n(x))        (levels with E_n > V_smooth(x))

Everything here is new code; nothing in the older modules is changed.
"""

from __future__ import annotations

import numpy as np
from numba import njit, prange

from . import smooth
from .dress_ode import _dress_parallel

ERROR_CONSTANT = 0.0115  # from exp7_build: level error ~ constant * N^2 * (h * k_max)^4
TARGET_ERROR = 1e-3


def smooth_levels(n_levels: int) -> np.ndarray:
    """Levels of the smooth valley in the WKB approximation: smooth_count(E_n) = n - 1/2."""
    n = np.arange(1, n_levels + 1, dtype=float)
    E = 2 * np.pi * np.maximum(n, 2.0) / np.log(np.maximum(n, 3.0)) + 10.0
    for _ in range(80):
        f = smooth.smooth_count(E) - (n - 0.5)
        E = E - f / (np.log(E / (2 * np.pi)) / (2 * np.pi))
    return E


def count_offset_reference(levels):
    """Reference for a level list whose level count is offset by a constant c (the transplant: c = +0.15).

    c = mean of smooth_count(level_n) - (n - 1/2). A constant offset of the count is not a constant
    shift in energy (it is c / density). Its classical valley is known in closed form: the Wu-Sprung
    valley with the bottom moved to V0c, smooth_count(V0c) = c + smooth_count(V0).
    Returns (c, E_ref, V0c): reference levels with smooth_count(E_ref_n) = n - 1/2 + c, and the new bottom.
    V_ref(x) = smooth.V_of_x_fast(x, V0=V0c).
    """
    from scipy.optimize import brentq

    levels = np.asarray(levels, dtype=float)
    N = len(levels)
    n = np.arange(1, N + 1, dtype=float)
    c = float(np.mean(smooth.smooth_count(levels) - (n - 0.5)))
    E = smooth_levels(N)
    E = np.maximum(E + c / level_density(E), 2 * np.pi * 1.2)
    for _ in range(80):
        f = smooth.smooth_count(E) - (n - 0.5 + c)
        E = np.maximum(E - f / level_density(E), 2 * np.pi * 1.2)
    target = c + float(smooth.smooth_count(smooth.V0_LITERATURE))
    V0c = brentq(lambda e: float(smooth.smooth_count(e)) - target, 2 * np.pi + 1e-6, 60.0, xtol=1e-14)
    return c, E, float(V0c)


def level_density(E):
    """d smooth_count / dE."""
    return np.log(np.asarray(E, dtype=float) / (2 * np.pi)) / (2 * np.pi)


# ----------------------------------------------------------------------------------------------
# sums of waves
# ----------------------------------------------------------------------------------------------
@njit(cache=True, parallel=True)
def _wave_sums(E, count, A, Vs, dx, n_chunks):
    """out[m, i] = sum_n 2 A[m, n] sin(theta_n(x_i)) over levels with E_n > Vs[i]; x_i = i * dx."""
    M, N = A.shape
    nx = Vs.shape[0]
    buf = np.zeros((n_chunks, M, nx))
    for c in prange(n_chunks):
        for n in range(c, N, n_chunks):
            e = E[n]
            if e <= Vs[0]:
                continue
            base = np.pi * count[n]
            k_prev = np.sqrt(e - Vs[0])
            phi = 0.0
            s = np.sin(base)
            for m in range(M):
                buf[c, m, 0] += 2.0 * A[m, n] * s
            for i in range(1, nx):
                d = e - Vs[i]
                if d <= 0.0:
                    break
                k = np.sqrt(d)
                phi += 0.5 * (k + k_prev) * dx
                k_prev = k
                s = np.sin(base - 2.0 * phi)
                for m in range(M):
                    buf[c, m, i] += 2.0 * A[m, n] * s
    out = np.zeros((M, nx))
    for c in range(n_chunks):
        out += buf[c]
    return out


def wave_sums(E, amplitudes, Vs, dx, count=None, n_chunks: int = 4):
    """Sum of waves 2 a_n sin(theta_n(x)) on the uniform grid x_i = i dx (i = 0 .. len(Vs)-1).

    amplitudes: array (M, N) or (N,). Returns (M, nx) or (nx,).
    count: the phase of wave n at x = 0 is pi * count[n]; default smooth_count(E) (= n - 1/2 for smooth levels).
    """
    A = np.atleast_2d(np.asarray(amplitudes, dtype=np.float64))
    E = np.asarray(E, dtype=np.float64)
    cnt = smooth.smooth_count(E) if count is None else np.asarray(count, dtype=np.float64)
    out = _wave_sums(E, cnt, np.ascontiguousarray(A), np.ascontiguousarray(Vs, dtype=np.float64), float(dx), n_chunks)
    return out if np.ndim(amplitudes) == 2 else out[0]


# ----------------------------------------------------------------------------------------------
# second-order level shifts
# ----------------------------------------------------------------------------------------------
_GL_U, _GL_W = np.polynomial.legendre.leggauss(8)
_GL_U = 0.5 * (_GL_U + 1.0)
_GL_W = 0.5 * _GL_W
_V0 = smooth.V0_LITERATURE


@njit(cache=True)
def _dxdV(V):
    """Derivative of the half-width x(V) of the smooth valley (closed form)."""
    a = np.sqrt(V - _V0)
    s = np.sqrt(V)
    return (np.log(_V0 / (2 * np.pi)) / a + np.log((s + a) / (s - a)) / s) / (2 * np.pi)


@njit(cache=True)
def _outside_fraction(En, El, gu, gw):
    """Share of its period that level En spends outside the turning point of the lower level El."""
    dE = En - El
    acc = 0.0
    for j in range(gu.shape[0]):
        acc += gw[j] * _dxdV(En - dE * gu[j] * gu[j])
    tau = 0.5 * np.log(En / (2 * np.pi))  # pi * level density
    return 2.0 * np.sqrt(dE) * acc / tau


@njit(cache=True, parallel=True)
def _repulsion(E, w, use_fraction, gu, gw):
    N = E.shape[0]
    out = np.zeros(N)
    for n in prange(N):
        s = 0.0
        for l in range(N):
            if l == n:
                continue
            if E[l] > E[n] or not use_fraction:
                s += w[l] / (E[l] - E[n])
            else:
                s += w[l] / (E[l] - E[n]) * (1.0 - _outside_fraction(E[n], E[l], gu, gw))
        out[n] = s
    return out


def repulsion_shift(delta, E, orbit_fraction: bool = False, weights=None):
    """Second-order amplitude d_n (the valley needs the extra wave amplitudes d_n at order delta^2).

    orbit_fraction=False ("Hilbert form"):
        d_n = sum_{l != n} delta_l^2 / (2 (E_l - E_n))
    orbit_fraction=True:
        the terms with l < n are multiplied by F(n, l), the share of its period that level n
        spends inside the turning point of level l (the ripple of level l only exists there).

    Derivation in results/exp12/NOTES.md. `weights` replaces delta^2 if given.
    """
    w = 0.5 * np.asarray(delta, dtype=np.float64) ** 2 if weights is None else 0.5 * np.asarray(weights, dtype=np.float64)
    return _repulsion(np.asarray(E, dtype=np.float64), w, bool(orbit_fraction), _GL_U, _GL_W)


def inside_fraction(En, El):
    """F(n, l) for scalars (El < En): share of the period of level En spent inside the turning point of El."""
    return 1.0 - _outside_fraction(float(En), float(El), _GL_U, _GL_W)


# ----------------------------------------------------------------------------------------------
# valley building on a prescribed grid (so that valleys can be subtracted point by point)
# ----------------------------------------------------------------------------------------------
def grid_for(levels_top: float, n_levels: int, gap: float = 0.05):
    """Step h, length L and thinning step as chosen in exp7_build for this size."""
    k_max = np.sqrt(levels_top)
    lam_min = np.pi / k_max
    h_model = (TARGET_ERROR / (ERROR_CONSTANT * n_levels**2)) ** 0.25 / k_max
    h = min(h_model, lam_min / 100)
    x_turn = float(smooth.x_of_V(levels_top))
    L = x_turn + 14.0 / np.sqrt(max(gap, 0.05)) + 5.0
    step = max(1, int((lam_min / 60) / h))
    return h, L, step, x_turn


def build_on_grid(levels, h: float, L: float, step: int = 1, x_keep: float | None = None, groups: int = 16, tile: int = 8192):
    """Dressing valley for the given levels on the grid 0, h, 2h, .. L, returned thinned by `step`."""
    E = np.asarray(levels, dtype=np.float64)
    eps = (E[:-1] - E[-1])[::-1].copy()
    npts = int(round(L / h)) + 1
    groups = max(1, min(groups, len(eps) // 4))
    V = np.zeros(npts)
    _dress_parallel(eps, V, h, tile, groups)
    V = V[::step] + E[-1]
    x = np.arange(npts)[::step] * h
    if x_keep is not None:
        keep = x <= x_keep
        x, V = x[keep], V[keep]
    return x, V


# ----------------------------------------------------------------------------------------------
# uniform (turning-point safe) first-order kernel
#
#   g_n(x) = cos(theta_n) / k_n                    well inside the turning point
#          = 1 / kappa_n                           well outside (kappa = sqrt(V - E_n))
#          = 2 pi sqrt(zeta) Ai(-zeta) Bi(-zeta) / k_n   in general (Langer form),
#            (2/3) zeta^(3/2) = integral of k from x to the turning point  (= theta_n / 2)
#
#   G(x) = sum_n a_n g_n(x),   kernel of the first-order law: K_n = d g_n / dx.
#   Inside, d g_n/dx = 2 sin(theta_n) + cos(theta_n) V'/(2 k^3): the plain wave law plus a
#   turning-point term. Outside, the sum of 1/kappa_n is the classical Abel transform.
# ----------------------------------------------------------------------------------------------
_ZETA_MAX = 14.0
_ZETA_STEP = 5e-4
_TABLES = None


def _airy_tables():
    global _TABLES
    if _TABLES is None:
        from scipy.special import airy

        z = np.arange(0.0, _ZETA_MAX + 2 * _ZETA_STEP, _ZETA_STEP)
        ai, _, bi, _ = airy(-z)
        inside = 2 * np.pi * ai * bi
        ai, _, bi, _ = airy(z)
        outside = 2 * np.pi * ai * bi
        _TABLES = (inside, outside)
    return _TABLES


@njit(cache=True, parallel=True)
def _uniform_G(E, count, A, Vs, dx, n_chunks, tab_in, tab_out, zstep, zmax, i_lo, i_hi, square):
    """out[m, i - i_lo] = sum_n A[m, n] g_n(x_i) for i_lo <= i < i_hi."""
    M, N = A.shape
    nx = Vs.shape[0]
    nout = i_hi - i_lo
    buf = np.zeros((n_chunks, M, nout))
    for c in prange(n_chunks):
        for n in range(c, N, n_chunks):
            e = E[n]
            if e <= Vs[0]:
                continue
            # last grid point inside the turning point (Vs increases with x)
            lo, hi = 0, nx - 1
            if Vs[hi] < e:
                it = hi
            else:
                while hi - lo > 1:
                    mid = (lo + hi) // 2
                    if Vs[mid] < e:
                        lo = mid
                    else:
                        hi = mid
                it = lo
            if it + 1 < nx:
                slope = (Vs[it + 1] - Vs[it]) / dx
            else:
                slope = (Vs[it] - Vs[it - 1]) / dx
            # ---- inside: integrate theta = 2 int_x^{x_t} k from the turning point inward
            d = e - Vs[it]
            k_prev = np.sqrt(d)
            theta0 = (4.0 / 3.0) * d * k_prev / slope
            theta = theta0
            for i in range(it - 1, -1, -1):
                k = np.sqrt(e - Vs[i])
                theta += (k + k_prev) * dx
                k_prev = k
            # the phase at the centre must be pi * count (levels are even or odd): tiny rescaling
            scale = np.pi * count[n] / theta if theta > 1.0 else 1.0
            if Vs[nx - 1] < e:
                # turning point beyond the end of the grid: count the phase from the centre instead,
                # theta(x) = pi * count - 2 int_0^x k
                theta0 = np.pi * count[n] - (theta - theta0)
                if theta0 < 1e-6:
                    theta0 = 1e-6
                scale = 1.0
            d = e - Vs[it]
            k_prev = np.sqrt(d)
            theta_raw = theta0
            for i in range(it, -1, -1):
                d = e - Vs[i]
                k = np.sqrt(d)
                if i < it:
                    theta_raw += (k + k_prev) * dx
                k_prev = k
                if i >= i_hi:
                    continue
                if i < i_lo:
                    break
                theta = theta_raw * scale
                zeta = (0.75 * theta) ** (2.0 / 3.0)
                if zeta < zmax:
                    u = zeta / zstep
                    j = int(u)
                    f = u - j
                    H = tab_in[j] * (1.0 - f) + tab_in[j + 1] * f
                    if d > 1e-12:
                        g = H * np.sqrt(zeta) / k
                    else:
                        g = H / slope ** (1.0 / 3.0)
                else:
                    g = (np.cos(theta) + 5.0 / (18.0 * theta) * np.sin(theta)) / k
                if square:
                    g = g * g
                for m in range(M):
                    buf[c, m, i - i_lo] += A[m, n] * g
            # ---- outside: Theta = 2 int_{x_t}^x kappa
            if it + 1 < nx:
                d = Vs[it + 1] - e
                k_prev = np.sqrt(d)
                theta = (4.0 / 3.0) * d * k_prev / slope
                for i in range(it + 1, min(nx, i_hi)):
                    d = Vs[i] - e
                    k = np.sqrt(d)
                    if i > it + 1:
                        theta += (k + k_prev) * dx
                    k_prev = k
                    if i < i_lo:
                        continue
                    zeta = (0.75 * theta) ** (2.0 / 3.0)
                    if zeta < zmax:
                        u = zeta / zstep
                        j = int(u)
                        f = u - j
                        H = tab_out[j] * (1.0 - f) + tab_out[j + 1] * f
                        if d > 1e-12:
                            g = H * np.sqrt(zeta) / k
                        else:
                            g = H / slope ** (1.0 / 3.0)
                    else:
                        g = (1.0 + 5.0 / (18.0 * theta * theta)) / k
                    if square:
                        g = g * g
                    for m in range(M):
                        buf[c, m, i - i_lo] += A[m, n] * g
    out = np.zeros((M, nout))
    for c in range(n_chunks):
        out += buf[c]
    return out


def uniform_G(E, amplitudes, Vs, dx, i_lo: int = 0, i_hi: int | None = None, count=None, n_chunks: int = 4, square: bool = False):
    """G(x_i) = sum_n a_n g_n(x_i) on grid points i_lo <= i < i_hi (grid x_i = i dx, Vs given from i = 0).

    square=True returns sum_n a_n g_n(x_i)^2 instead.
    """
    A = np.atleast_2d(np.asarray(amplitudes, dtype=np.float64))
    tab_in, tab_out = _airy_tables()
    if i_hi is None:
        i_hi = len(Vs)
    E = np.asarray(E, dtype=np.float64)
    cnt = smooth.smooth_count(E) if count is None else np.asarray(count, dtype=np.float64)
    out = _uniform_G(E, cnt, np.ascontiguousarray(A), np.ascontiguousarray(Vs, dtype=np.float64), float(dx), n_chunks, tab_in, tab_out, _ZETA_STEP, _ZETA_MAX, int(i_lo), int(i_hi), bool(square))
    return out if np.ndim(amplitudes) == 2 else out[0]


def uniform_law(E, amplitudes, Vs, dx, i_lo: int = 0, i_hi: int | None = None, count=None):
    """Uniform first-order law: d/dx of uniform_G. Same shape conventions as uniform_G."""
    G = uniform_G(E, amplitudes, Vs, dx, i_lo, i_hi, count)
    return np.gradient(G, dx, axis=-1)


# ----------------------------------------------------------------------------------------------
# level lists, and the split of the level shifts into a slow and a fast part
# ----------------------------------------------------------------------------------------------
def levels_for(kind: str, N: int, seed: int = 0) -> np.ndarray:
    """Same level lists as experiments/exp7_build.py (zeros, transplant, gue, picket)."""
    from . import surrogate
    from .primesum import smooth_count as theta_count
    from .zeros import load_zeros_float

    if kind == "zeros":
        return load_zeros_float(100000)[:N]
    if kind == "transplant":
        z = load_zeros_float(100000)[50000 : 50000 + N]
        xi = theta_count(z)
        return surrogate.heights_from_unfolded(xi - xi[0] + 0.5)
    return surrogate.surrogate_levels(kind, N, seed)


@njit(cache=True)
def _lowpass(E, y, sigma_E):
    N = E.shape[0]
    out = np.zeros(N)
    for n in range(N):
        acc = 0.0
        wsum = 0.0
        m = n
        while m >= 0 and E[n] - E[m] < 6.0 * sigma_E:
            w = np.exp(-0.5 * ((E[n] - E[m]) / sigma_E) ** 2)
            acc += w * y[m]
            wsum += w
            m -= 1
        m = n + 1
        while m < N and E[m] - E[n] < 6.0 * sigma_E:
            w = np.exp(-0.5 * ((E[n] - E[m]) / sigma_E) ** 2)
            acc += w * y[m]
            wsum += w
            m += 1
        out[n] = acc / wsum
    return out


def split_slow_fast(delta, E, omega_c: float):
    """Slow part of the level shifts: Gaussian low-pass in energy, response exp(-(omega/omega_c)^2 / 2).

    omega is the frequency in energy (the "travel time"; a prime p sits at omega = ln p).
    Returns (slow, fast).
    """
    slow = _lowpass(np.asarray(E, dtype=np.float64), np.asarray(delta, dtype=np.float64), 1.0 / omega_c)
    return slow, np.asarray(delta) - slow


# ----------------------------------------------------------------------------------------------
# level moments: m_n = integral of W(x) psi_n(x)^2 dx with the uniform (Langer) form of psi_n^2
#
#   psi_n^2 ~ sqrt(zeta) Ai(-zeta)^2 / k        (inside; outside the same with Ai(+zeta)^2 and kappa)
#
# To first order in W the level n moves by m_n. For the true wiggle W of a valley whose levels are
# E_n + delta_n one has  m_n = delta_n + d_n + (third order): the second-order amplitudes can be
# read directly from a stored valley.
# ----------------------------------------------------------------------------------------------
_AI2_TABLES = None


def _ai2_tables():
    global _AI2_TABLES
    if _AI2_TABLES is None:
        from scipy.special import airy

        z = np.arange(0.0, _ZETA_MAX + 2 * _ZETA_STEP, _ZETA_STEP)
        _AI2_TABLES = (np.pi * airy(-z)[0] ** 2, np.pi * airy(z)[0] ** 2)
    return _AI2_TABLES


@njit(cache=True, parallel=True)
def _level_moments(E, count, Vs, dx, fields, tab_in, tab_out, zstep, zmax):
    N = E.shape[0]
    M, nx = fields.shape
    out = np.zeros((M, N))
    for n in prange(N):
        e = E[n]
        if e <= Vs[0] or Vs[nx - 1] <= e:
            for m in range(M):
                out[m, n] = np.nan
            continue
        lo, hi = 0, nx - 1
        while hi - lo > 1:
            mid = (lo + hi) // 2
            if Vs[mid] < e:
                lo = mid
            else:
                hi = mid
        it = lo
        slope = (Vs[it + 1] - Vs[it]) / dx
        d = e - Vs[it]
        k_prev = np.sqrt(d)
        theta0 = (4.0 / 3.0) * d * k_prev / slope
        theta = theta0
        for i in range(it - 1, -1, -1):
            k = np.sqrt(e - Vs[i])
            theta += (k + k_prev) * dx
            k_prev = k
        scale = np.pi * count[n] / theta if theta > 1.0 else 1.0
        norm = 0.0
        acc = np.zeros(M)
        k_prev = np.sqrt(e - Vs[it])
        theta_raw = theta0
        for i in range(it, -1, -1):
            d = e - Vs[i]
            k = np.sqrt(d)
            if i < it:
                theta_raw += (k + k_prev) * dx
            k_prev = k
            theta = theta_raw * scale
            zeta = (0.75 * theta) ** (2.0 / 3.0)
            if zeta < zmax:
                u = zeta / zstep
                j = int(u)
                f = u - j
                H = tab_in[j] * (1.0 - f) + tab_in[j + 1] * f
                p = H * np.sqrt(zeta) / k if d > 1e-12 else H / slope ** (1.0 / 3.0)
            else:
                # pi Ai(-zeta)^2 sqrt(zeta) -> cos^2(theta/2 - pi/4) with the first correction
                p = (0.5 * (1.0 + np.sin(theta)) - 5.0 / (36.0 * theta) * np.cos(theta)) / k
            wgt = 0.5 if i == 0 else 1.0
            norm += wgt * p
            for m in range(M):
                acc[m] += wgt * p * fields[m, i]
        d = Vs[it + 1] - e
        k_prev = np.sqrt(d)
        theta = (4.0 / 3.0) * d * k_prev / slope
        for i in range(it + 1, nx):
            d = Vs[i] - e
            k = np.sqrt(d)
            if i > it + 1:
                theta += (k + k_prev) * dx
            k_prev = k
            zeta = (0.75 * theta) ** (2.0 / 3.0)
            if zeta >= zmax:
                break
            u = zeta / zstep
            j = int(u)
            f = u - j
            H = tab_out[j] * (1.0 - f) + tab_out[j + 1] * f
            p = H * np.sqrt(zeta) / k if d > 1e-12 else H / slope ** (1.0 / 3.0)
            norm += p
            for m in range(M):
                acc[m] += p * fields[m, i]
        for m in range(M):
            out[m, n] = acc[m] / norm
    return out


def level_moments(E, Vs, dx, fields, count=None):
    """m[m, n] = integral of fields[m](x) psi_n(x)^2 dx (psi_n normalised numerically; grid x_i = i dx from 0).

    Levels whose turning point is outside the grid give nan.
    """
    F = np.atleast_2d(np.asarray(fields, dtype=np.float64))
    E = np.asarray(E, dtype=np.float64)
    cnt = smooth.smooth_count(E) if count is None else np.asarray(count, dtype=np.float64)
    tab_in, tab_out = _ai2_tables()
    out = _level_moments(E, cnt, np.ascontiguousarray(Vs, dtype=np.float64), float(dx), np.ascontiguousarray(F), tab_in, tab_out, _ZETA_STEP, _ZETA_MAX)
    return out if np.ndim(fields) == 2 else out[0]
