"""Method B: the dressing (Darboux) transformation.

Idea (Ramani, Grammaticos & Caurier 1995; van Zyl & Hutchinson 2003): shift
the levels so that the top one is at zero, start from the flat valley V = 0,
and insert the remaining levels one at a time from the top down. Each step
uses the even, node-free solution u of the current valley at the new level
eps and replaces V by  V - 2 (ln u)''.

In the papers each step integrates a differential equation for f = -u'/u.
Here the same recursion is done with algebra only. For the flat valley the
solutions are cosh(k x) and sinh(k x) with k = sqrt(-eps), so their
logarithmic derivatives sigma = u'/u are known in closed form. A dressing step
with level m maps the logarithmic derivative of every other solution j to

    sigma_j  ->  -sigma_m + (eps_m - eps_j) / (sigma_j - sigma_m),

and the valley to

    V  ->  -V + 2 eps_m + 2 sigma_m^2 .

Both follow from the Riccati equation sigma' = V - eps - sigma^2. Each step
flips the parity of the remaining solutions, so the starting solutions
alternate cosh, sinh, cosh, ... from the top level down.

Precision: the recursion is exact but numerically violent. In ordinary
16-digit arithmetic it is already wrong for a few dozen levels (measured: an
error of 5e-8 at 10 levels and of thousands at 60 levels). It is therefore
run in ball arithmetic (python-flint / Arb), where every number carries a
proven error bound. The working precision is doubled until the bound on V is
below the requested tolerance, so the returned values are certified.

The finished valley tends to the top level E_N far from the centre and holds
exactly N - 1 bound states below it (the top level sits at the threshold).
"""

from __future__ import annotations

import os
from concurrent.futures import ProcessPoolExecutor

import numpy as np

START_PREC_BITS = 4096
MAX_PREC_BITS = 1 << 20


def _dress_point(level_strings: list[str], x_string: str, prec: int):
    import flint

    flint.ctx.prec = prec
    E = [flint.arb(s) for s in level_strings]
    top = E[-1]
    eps = [E[j] - top for j in range(len(E) - 2, -1, -1)]  # nearest the top first
    x = flint.arb(x_string)
    sigma = []
    for j, e in enumerate(eps):
        k = (-e).sqrt()
        t = (k * x).tanh()
        sigma.append(k * t if j % 2 == 0 else k / t)
    V = flint.arb(0)
    M = len(eps)
    for m in range(M):
        s = sigma[m]
        em = eps[m]
        V = -V + 2 * em + 2 * s * s
        for j in range(m + 1, M):
            sigma[j] = -s + (em - eps[j]) / (sigma[j] - s)
    return V + top


def _dress_chunk(args):
    level_strings, x_strings, tol, start_prec = args
    values, radii, precs = [], [], []
    prec = start_prec
    for xs in x_strings:
        while True:
            v = _dress_point(level_strings, xs, prec)
            rad = float(v.rad())
            if rad < tol:
                break
            if prec >= MAX_PREC_BITS:
                raise RuntimeError(f"dressing did not reach tolerance at x = {xs}")
            prec *= 2
        values.append(float(v.mid()))
        radii.append(rad)
        precs.append(prec)
    return values, radii, precs


def dressing_valley(
    levels,
    x,
    tol: float = 1e-13,
    workers: int | None = None,
    start_prec: int = START_PREC_BITS,
):
    """Valley at the points x > 0 whose bound states are levels[:-1].

    Returns (V, max_radius, max_precision_bits). V is float64; each value is
    the midpoint of a ball whose proven radius is below tol.
    """
    x = np.asarray(x, dtype=float)
    if np.any(x <= 0):
        raise ValueError("use points with x > 0; the valley is even in x")
    level_strings = [repr(float(e)) for e in levels]
    x_strings = [repr(float(v)) for v in x]
    workers = workers or max(1, (os.cpu_count() or 4) - 4)
    # Interleave the points so every worker gets a similar mix of easy and hard x.
    chunks = [x_strings[i::workers] for i in range(workers)]
    jobs = [(level_strings, c, tol, start_prec) for c in chunks if c]
    V = np.empty(len(x))
    max_rad, max_prec = 0.0, 0
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for i, (vals, rads, precs) in enumerate(pool.map(_dress_chunk, jobs)):
            V[i::workers] = vals
            max_rad = max(max_rad, max(rads))
            max_prec = max(max_prec, max(precs))
    return V, max_rad, max_prec
