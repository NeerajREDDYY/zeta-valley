"""Method B in differential-equation form (fast, ordinary 16-digit arithmetic).

Same dressing transformation as zv.dressing, done the way the papers do it:
for each new level eps (top down), find the even, node-free solution u of

    u'' = (V - eps) u ,   u(0) = 1, u'(0) = 0,

and replace V by V - 2 (ln u)'' = -V + 2 eps + 2 (u'/u)^2.

The solution u is advanced with the Numerov rule (fourth order, needs V only
on the grid), written for the ratio R_i = u_{i+1}/u_i so that nothing
overflows. u grows away from the centre, which makes the outward integration
stable. The slope u'/u at a grid point is recovered to fourth order from the
two neighbouring ratios.

Unlike zv.dressing this is not certified: its accuracy depends on the step h
and must be checked (against zv.dressing for small N, and by computing the
levels of the finished valley).
"""

from __future__ import annotations

import numpy as np
from numba import njit


@njit(cache=True)
def _dress(eps, V, h):
    npts = V.shape[0]
    c = h * h / 12.0
    for m in range(eps.shape[0]):
        e = eps[m]
        f_prev = V[0] - e
        f_cur = V[1] - e
        # point 0: even solution, slope zero
        R_prev = (1.0 + 5.0 * c * f_prev) / (1.0 - c * f_cur)  # u_1 / u_0
        V[0] = -V[0] + 2.0 * e
        for i in range(1, npts - 1):
            f_next = V[i + 1] - e
            R = (2.0 * (1.0 + 5.0 * c * f_cur) - (1.0 - c * f_prev) / R_prev) / (1.0 - c * f_next)
            sigma = (R - 1.0 / R_prev) / (2.0 * h) - (h / 12.0) * (f_next * R - f_prev / R_prev)
            V[i] = -(f_cur + e) + 2.0 * e + 2.0 * sigma * sigma
            f_prev = f_cur
            f_cur = f_next
            R_prev = R
        # last point: slope has reached its limit sqrt(V - eps) = sqrt(-eps) of the flat region
        V[npts - 1] = -(f_cur + e) + 2.0 * e + 2.0 * (f_cur)
    return V


def dressing_valley_ode(levels, L: float, h: float):
    """Valley on the grid x = 0, h, 2h, ..., L built from the given levels.

    Returns (x, V). The valley tends to levels[-1] far out and has
    len(levels) - 1 bound states below it.
    """
    E = np.asarray(levels, dtype=np.float64)
    eps = (E[:-1] - E[-1])[::-1].copy()  # nearest the top first
    npts = int(round(L / h)) + 1
    V = np.zeros(npts)
    _dress(eps, V, h)
    return np.arange(npts) * h, V + E[-1]


# ----------------------------------------------------------------------------
# Multi-core version.
#
# Level m at grid point i needs the valley left by level m-1 at point i+1, so
# level m can follow two points behind level m-1. The grid is cut into tiles
# of B points and the levels into G groups. In each round, group g works on
# tile (round - g): every group is one tile behind the previous one, the
# groups touch disjoint parts of the grid, and they can run at the same time.
# Within a group each level is shifted two points left of the one before.
# ----------------------------------------------------------------------------
from numba import prange  # noqa: E402


@njit(cache=True, parallel=True)
def _dress_parallel(eps, V, h, B, G):
    M = eps.shape[0]
    npts = V.shape[0]
    c = h * h / 12.0
    R_state = np.zeros(M)
    fp_state = np.zeros(M)
    fc_state = np.zeros(M)
    pos = np.zeros(M, dtype=np.int64)  # next grid point of each level; npts when finished
    n_tiles = (npts + 2 * M) // B + 2
    for r in range(n_tiles + G):
        for g in prange(G):
            T = r - g
            if T < 0 or T >= n_tiles:
                continue
            m_lo = (g * M) // G
            m_hi = ((g + 1) * M) // G
            for m in range(m_lo, m_hi):
                if pos[m] >= npts:
                    continue
                end = (T + 1) * B - 2 * m
                if end < 1:
                    break
                last_tile = end >= npts - 1
                if last_tile:
                    end = npts - 1
                e = eps[m]
                i0 = pos[m]
                if i0 == 0:
                    f_prev = V[0] - e
                    f_cur = V[1] - e
                    R_prev = (1.0 + 5.0 * c * f_prev) / (1.0 - c * f_cur)
                    V[0] = -V[0] + 2.0 * e
                    i0 = 1
                else:
                    f_prev = fp_state[m]
                    f_cur = fc_state[m]
                    R_prev = R_state[m]
                for i in range(i0, end):
                    f_next = V[i + 1] - e
                    R = (2.0 * (1.0 + 5.0 * c * f_cur) - (1.0 - c * f_prev) / R_prev) / (1.0 - c * f_next)
                    sigma = (R - 1.0 / R_prev) / (2.0 * h) - (h / 12.0) * (f_next * R - f_prev / R_prev)
                    V[i] = -(f_cur + e) + 2.0 * e + 2.0 * sigma * sigma
                    f_prev = f_cur
                    f_cur = f_next
                    R_prev = R
                if last_tile:
                    V[npts - 1] = -(f_cur + e) + 2.0 * e + 2.0 * f_cur
                    pos[m] = npts
                else:
                    fp_state[m] = f_prev
                    fc_state[m] = f_cur
                    R_state[m] = R_prev
                    pos[m] = max(i0, end)
    return V


def dressing_valley_parallel(levels, L: float, h: float, tile: int = 8192, groups: int = 16):
    """Same result as dressing_valley_ode, using several cores."""
    E = np.asarray(levels, dtype=np.float64)
    eps = (E[:-1] - E[-1])[::-1].copy()
    npts = int(round(L / h)) + 1
    groups = max(1, min(groups, len(eps) // 4))
    V = np.zeros(npts)
    _dress_parallel(eps, V, h, tile, groups)
    return np.arange(npts) * h, V + E[-1]
