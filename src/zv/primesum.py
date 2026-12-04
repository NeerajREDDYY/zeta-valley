"""Zeros of zeta estimated from prime numbers only.

The number of zeros with height below t is

    N(t) = theta(t)/pi + 1 + S(t),

where theta is the Riemann-Siegel theta function (smooth, no primes) and S(t)
is the fluctuating part. Formally

    S(t) = -(1/pi) * sum over prime powers n = p^m of
                     Lambda(n) sin(t ln n) / (sqrt(n) ln n),

with Lambda(p^m) = ln p. The sum does not converge; it has to be cut off.
The n-th zero is then estimated as the solution t of

    theta(t)/pi + 1 + S_X(t) = n - 1/2 ,

which uses no values of zeta. Three cut-offs from the literature:

  "sharp"  prime powers n <= X                       (Berry-Keating style)
  "euler"  all powers of every prime p <= X          (Franca-LeClair, LeClair 2016)
  "gonek"  weights Lambda_X(n): full for n <= X, tapering linearly in ln n
           to zero at n = X^2                         (Gonek 2007)

Gonek's model function zeta_X(s) = P_X(s) + chi(s) P_X(conj s) vanishes on the
critical line exactly where theta(t) + arg P_X(1/2 + it) = (k + 1/2) pi, which
is the same equation with the tapered weights.
"""

from __future__ import annotations

import numpy as np


def primes_up_to(limit: int) -> np.ndarray:
    """All primes <= limit (simple sieve)."""
    limit = int(limit)
    if limit < 2:
        return np.array([], dtype=np.int64)
    sieve = np.ones(limit // 2 + 1, dtype=bool)  # index i stands for the odd number 2i+1
    sieve[0] = False
    for i in range(1, int(limit**0.5) // 2 + 1):
        if sieve[i]:
            sieve[2 * i * (i + 1) :: 2 * i + 1] = False
    odd = 2 * np.nonzero(sieve)[0] + 1
    odd = odd[odd <= limit]
    return np.concatenate([[2], odd]).astype(np.int64)


def theta(t):
    """Riemann-Siegel theta function (asymptotic series; error below 1e-9 for t >= 14)."""
    t = np.asarray(t, dtype=float)
    return (
        t / 2 * np.log(t / (2 * np.pi))
        - t / 2
        - np.pi / 8
        + 1 / (48 * t)
        + 7 / (5760 * t**3)
        + 31 / (80640 * t**5)
    )


def smooth_count(t):
    """Smooth part of the zero count, theta(t)/pi + 1."""
    return theta(t) / np.pi + 1.0


def mean_spacing(t):
    """Average distance between neighbouring zeros near height t."""
    return 2 * np.pi / np.log(np.asarray(t, dtype=float) / (2 * np.pi))


def prime_power_terms(limit: int):
    """All prime powers n = p^m <= limit, sorted. Returns (n, p, m)."""
    primes = primes_up_to(limit)
    ns, ps, ms = [primes], [primes], [np.ones(len(primes), dtype=np.int64)]
    m = 2
    while 2**m <= limit:
        base = primes[primes <= limit ** (1.0 / m) + 1e-9]
        pw = base**m
        keep = pw <= limit
        ns.append(pw[keep])
        ps.append(base[keep])
        ms.append(np.full(int(keep.sum()), m, dtype=np.int64))
        m += 1
    n = np.concatenate(ns)
    order = np.argsort(n, kind="stable")
    return n[order], np.concatenate(ps)[order], np.concatenate(ms)[order]


def _partial_sums(t, log_n, coef, cut_index, chunk_cells=3_000_000):
    """Cumulative sums of coef_j * sin(t * log_n_j), reported at the term counts in cut_index."""
    t = np.asarray(t, dtype=float)
    out = np.zeros((len(cut_index), len(t)))
    acc = np.zeros(len(t))
    step = max(1, chunk_cells // len(t))
    done = 0
    for row, stop in enumerate(cut_index):
        while done < stop:
            hi = min(stop, done + step)
            acc += np.sin(np.outer(log_n[done:hi], t)).T @ coef[done:hi]
            done = hi
        out[row] = acc
    return out


def fluctuation_sharp(t, cutoffs):
    """S_X(t) with prime powers n <= X, for every X in cutoffs (ascending). Shape (len(cutoffs), len(t))."""
    n, p, m = prime_power_terms(int(max(cutoffs)))
    coef = 1.0 / (m * np.sqrt(n.astype(float)))  # Lambda(n)/(sqrt(n) ln n) = 1/(m sqrt(n))
    cut_index = np.searchsorted(n, np.asarray(cutoffs), side="right")
    return -_partial_sums(t, np.log(n.astype(float)), coef, cut_index) / np.pi


def fluctuation_euler(t, cutoffs):
    """S_X(t) from the full Euler factors of primes p <= X: (1/pi) Im sum_p -ln(1 - p^(-1/2 - it))."""
    t = np.asarray(t, dtype=float)
    primes = primes_up_to(int(max(cutoffs))).astype(float)
    cut_index = np.searchsorted(primes, np.asarray(cutoffs), side="right")
    out = np.zeros((len(cutoffs), len(t)))
    acc = np.zeros(len(t))
    step = max(1, 1_500_000 // len(t))
    done = 0
    logp = np.log(primes)
    amp = primes**-0.5
    for row, stop in enumerate(cut_index):
        while done < stop:
            hi = min(stop, done + step)
            ph = np.outer(logp[done:hi], t)
            a = amp[done:hi, None]
            # arg of 1/(1 - a e^{-i ph}) = -atan2(a sin ph, 1 - a cos ph)
            acc += -np.arctan2(a * np.sin(ph), 1.0 - a * np.cos(ph)).sum(axis=0)
            done = hi
        out[row] = acc
    return out / np.pi


def fluctuation_gonek(t, cutoffs):
    """S_X(t) with Gonek's tapered weights (terms up to X^2), for every X in cutoffs."""
    t = np.asarray(t, dtype=float)
    out = np.zeros((len(cutoffs), len(t)))
    for row, X in enumerate(cutoffs):
        n, p, m = prime_power_terms(int(X) ** 2)
        ln_n = np.log(n.astype(float))
        weight = np.where(n <= X, 1.0, 2.0 - ln_n / np.log(X))
        coef = weight / (m * np.sqrt(n.astype(float)))
        out[row] = -_partial_sums(t, ln_n, coef, [len(n)])[0] / np.pi
    return out


def predict_zeros(t_grid, count_grid, indices, guesses, half_window):
    """Solve count(t) = n - 1/2 for each n in indices, on a tabulated count function.

    count_grid holds theta/pi + 1 + S_X on the uniform grid t_grid. The solution
    nearest the middle is taken when there are several (the model count need not
    be monotone). Returns (t_pred, n_solutions); t_pred is nan if there is none.
    """
    from scipy.interpolate import CubicSpline
    from scipy.optimize import brentq

    spline = CubicSpline(t_grid, count_grid)
    h = t_grid[1] - t_grid[0]
    t_pred = np.full(len(indices), np.nan)
    n_sol = np.zeros(len(indices), dtype=int)
    for i, (n, g, w) in enumerate(zip(indices, guesses, half_window)):
        lo, hi = max(t_grid[0], g - w), min(t_grid[-1], g + w)
        fine = np.linspace(lo, hi, max(8, int(np.ceil((hi - lo) / (h / 4)))))
        vals = spline(fine) - (n - 0.5)
        sign_change = np.nonzero(np.sign(vals[:-1]) * np.sign(vals[1:]) < 0)[0]
        roots = [brentq(lambda u: float(spline(u)) - (n - 0.5), fine[j], fine[j + 1], xtol=1e-12) for j in sign_change]
        n_sol[i] = len(roots)
        if roots:
            t_pred[i] = roots[len(roots) // 2]
    return t_pred, n_sol
