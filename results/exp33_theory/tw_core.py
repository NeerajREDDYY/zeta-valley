"""Theory helper, exp33_theory: common tools for the wave checks (model of F33.4 / F33.19).

Nothing here touches experiments/ or src/.  Run scripts as
    cd /Users/saras/zeta-valley && PYTHONPATH=src:experiments:results/exp33_theory ./.venv/bin/python results/exp33_theory/<script>

Notation: cut-off c, end T = 4 pi c, x = gamma / T = cosh w.  Family constant C (7/8 zeta, +1/8 odd, -1/8 even),
conductor f (c = f d).  Smooth count Nbar(gamma) = (gamma/2pi) ln(f gamma / (2 pi e)) + C.
Level formula F29.7:  m(x) = 2 d I(x) - (C + 1/4)(2/pi) arcsin(1/x) + r0,  I = e^-w - cosh w ln(1 + e^-2w),
r0 = atan(pi / (2 ln(f gamma / 2 pi))) / (2 pi)   (the form used in exp33c).
"""
import math

import numpy as np
from scipy.special import lambertw

TWO_PI = 2 * math.pi


def lead(x):
    w = np.arccosh(x)
    return np.exp(-w) - np.cosh(w) * np.log1p(np.exp(-2.0 * w))


def g_of(x):
    return np.sqrt(x * x - 1) - x * np.arccosh(x)


def r0_of(gam, f=1.0):
    return np.arctan(math.pi / (2 * np.log(f * gam / TWO_PI))) / TWO_PI


def m_level(d, x, gam, C=7 / 8, f=1.0, r0=True):
    return 2 * d * lead(x) - (C + 0.25) * (2 / math.pi) * np.arcsin(1 / x) + (r0_of(gam, f) if r0 else 0.0)


def nbar(gam, C=7 / 8, f=1.0):
    return gam / TWO_PI * (np.log(f * gam / TWO_PI) - 1) + C


def nbar_prime(gam, f=1.0):
    return np.log(f * gam / TWO_PI) / TWO_PI


def smooth_zeros(K, C=7 / 8, f=1.0):
    """gamma with Nbar(gamma) = k - 1/2, k = 1..K (Lambert W)."""
    k = np.arange(1, K + 1, dtype=float)
    y = (k - 0.5 - C) * f / math.e          # (f g/2pi e) ln(f g/2pi e) = y
    v = y / lambertw(y).real
    return TWO_PI * math.e * v / f


def S_wobble(gam, primes, M=1, chi=None):
    """S_P(gamma) = -(1/pi) sum_p sum_{m<=M} chi(p)^m sin(m gamma ln p) / (m p^(m/2))."""
    S = np.zeros_like(gam)
    for p in primes:
        z = (1.0 if chi is None else chi(p)) / math.sqrt(p)
        lp = math.log(p)
        for m in range(1, M + 1):
            S -= z ** m * np.sin(m * gam * lp) / m / math.pi
    return S


def S_wobble_prime(gam, primes, M=1, chi=None):
    Sp = np.zeros_like(gam)
    for p in primes:
        z = (1.0 if chi is None else chi(p)) / math.sqrt(p)
        lp = math.log(p)
        for m in range(1, M + 1):
            Sp -= z ** m * lp * np.cos(m * gam * lp) / math.pi
    return Sp


def synthetic_zeros(K, primes, M=1, C=7 / 8, f=1.0, chi=None, exact=True, iters=60):
    """Zeros of Nbar(g) + S_P(g) = k - 1/2.  exact=False: the first-order rule of exp33f.
    exact=True: Newton from the first-order guess (needs Nbar' + S_P' > 0; a flag is returned)."""
    g0 = smooth_zeros(K, C, f)
    g = g0 - S_wobble(g0, primes, M, chi) / nbar_prime(g0, f)
    if not exact:
        return g, True
    k = np.arange(1, K + 1, dtype=float)
    ok = True
    for _ in range(iters):
        F = nbar(g, C, f) + S_wobble(g, primes, M, chi) - (k - 0.5)
        Fp = nbar_prime(g, f) + S_wobble_prime(g, primes, M, chi)
        if np.any(Fp <= 0.02):
            ok = False
            Fp = np.maximum(Fp, 0.02)
        step = F / Fp
        step = np.clip(step, -0.5, 0.5)
        g = g - step
        if np.max(np.abs(step)) < 1e-13:
            break
    if np.any(np.diff(g) <= 0):
        ok = False
    return g, ok


def rho_w(x):
    return (2 / math.pi) / (x * np.sqrt(x * x - 1))


def W_arc(x):
    return (2 / math.pi) * np.arccos(1 / np.maximum(x, 1.0))


def model_sum(G, d, C=7 / 8, f=1.0, xmax=40.0, weights="cell", r0=True, parts=False):
    """P = sum over zeros above the end of w_k (1 - cos 2 pi d_k).
    weights: 'cell' (exp33c: arcsec measure of the cell half-way to the neighbours),
             'lin'  (rho_w(x_k) / (dNbar/dx): depends on the zero's own place only).
    Returns P and the sum of the weights."""
    T = 4 * math.pi * d
    L = math.log(d * f)
    k0 = int(np.searchsorted(G, T))
    k1 = int(np.searchsorted(G, xmax * T))
    k1 = min(k1, len(G) - 1)
    if k1 <= k0:
        return float("nan"), float("nan")
    g = G[k0:k1]
    x = g / T
    idx = np.arange(k0 + 1, k1 + 1, dtype=float)            # zero numbers (1-based)
    dk = g * L / TWO_PI - idx - m_level(d, x, g, C, f, r0)
    if weights == "cell":
        lo = np.empty_like(x)
        lo[0] = 1.0
        lo[1:] = 0.5 * (G[k0:k1 - 1] + G[k0 + 1:k1]) / T
        hi = 0.5 * (G[k0:k1] + G[k0 + 1:k1 + 1]) / T
        w = W_arc(hi) - W_arc(lo)
    elif weights == "lin":
        w = rho_w(x) / (2 * d * np.log(f * g / TWO_PI))
    else:
        raise ValueError(weights)
    val = w * (1 - np.cos(TWO_PI * dk))
    if parts:
        return x, dk, w, val
    return float(val.sum()), float(w.sum())


# ---------- the formula of F33.19 and its pieces ----------

def phase_const(xs, c, C=7 / 8):
    """phi of F33.19 at the height xs for the true cut-off c (r0 with f gamma / 2 pi = 2 c xs)."""
    r0 = np.arctan(math.pi / (2 * np.log(2 * c * xs))) / TWO_PI
    return -C + (C + 0.25) * (2 / math.pi) * math.asin(1 / xs) - r0 - 0.125


def amp_sp(xs, d):
    """Stationary-phase size  (sqrt2/pi) / (sqrt(d) xs (xs^2-1)^(1/4))."""
    return (math.sqrt(2) / math.pi) / (np.sqrt(d) * xs * (xs * xs - 1) ** 0.25)


# ---------- wave fitting ----------

def fit_waves(c, y, freqs, order=3, scale=True):
    """Least squares:  y = polynomial(order) + sum_f [A_f cos(2 pi f c) + B_f sin(2 pi f c)] / sqrt(c).
    Returns dict f -> (amp at sqrt(c)=1, phase in cycles with the convention R cos(2 pi (f c + phase))), residual rms."""
    c = np.asarray(c, float)
    y = np.asarray(y, float)
    u = (c - c.mean()) / (c.max() - c.min())
    cols = [u ** k for k in range(order + 1)]
    s = 1 / np.sqrt(c) if scale else np.ones_like(c)
    for fq in freqs:
        cols += [s * np.cos(TWO_PI * fq * c), s * np.sin(TWO_PI * fq * c)]
    A = np.vstack(cols).T
    co = np.linalg.lstsq(A, y, rcond=None)[0]
    res = y - A @ co
    out = {}
    for i, fq in enumerate(freqs):
        a, b = co[order + 1 + 2 * i], co[order + 2 + 2 * i]
        out[fq] = (float(math.hypot(a, b)), float((math.atan2(-b, a) / TWO_PI) % 1.0))
    return out, float(res.std())


def cyc(a):
    return (a + 0.5) % 1.0 - 0.5
