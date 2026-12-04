"""Energy levels of a symmetric valley given on a fine grid, by shooting.

Used for valleys too large for the matrix solver in zv.solver. For a trial
energy E the Numerov rule advances the even (or odd) solution outward from
x = 0 and counts its sign changes. The count is the number of levels of that
parity below E (with the wall u(L) = 0), so each level is found by bisection.
Cost: one pass over the grid per trial energy.
"""

from __future__ import annotations

import numpy as np
from numba import njit, prange


@njit(cache=True)
def _nodes(V, h, E, odd):
    """Number of sign changes of the parity solution on (0, L]."""
    c = h * h / 12.0
    npts = V.shape[0]
    f0 = V[0] - E
    f1 = V[1] - E
    count = 0
    if odd:
        # u_0 = 0, u_1 = 1: start from the ratio u_2/u_1
        f2 = V[2] - E
        R = 2.0 * (1.0 + 5.0 * c * f1) / (1.0 - c * f2)
        start = 2
        f_prev, f_cur = f1, f2
    else:
        R = (1.0 + 5.0 * c * f0) / (1.0 - c * f1)  # u_1/u_0 with u_{-1} = u_1
        start = 1
        f_prev, f_cur = f0, f1
    if R < 0.0:
        count += 1
    for i in range(start, npts - 1):
        f_next = V[i + 1] - E
        if R == 0.0:
            R = 1e-300
        R = (2.0 * (1.0 + 5.0 * c * f_cur) - (1.0 - c * f_prev) / R) / (1.0 - c * f_next)
        if R < 0.0:
            count += 1
        f_prev = f_cur
        f_cur = f_next
    return count


@njit(cache=True, parallel=True)
def _find(V, h, numbers, lo0, hi0, tol):
    out = np.empty(numbers.shape[0])
    for j in prange(numbers.shape[0]):
        n = numbers[j]  # level number, 1-based
        odd = n % 2 == 0
        k = (n - 1) // 2  # index within its parity, 0-based
        lo, hi = lo0[j], hi0[j]
        while hi - lo > tol:
            mid = 0.5 * (lo + hi)
            if _nodes(V, h, mid, odd) > k:
                hi = mid
            else:
                lo = mid
        out[j] = 0.5 * (lo + hi)
    return out


def levels_by_shooting(V, h, numbers, guesses, half_width=3.0, tol=1e-10):
    """Levels with the given 1-based numbers. guesses bracket each level within half_width."""
    numbers = np.asarray(numbers, dtype=np.int64)
    guesses = np.asarray(guesses, dtype=np.float64)
    return _find(np.ascontiguousarray(V), float(h), numbers, guesses - half_width, guesses + half_width, tol)
