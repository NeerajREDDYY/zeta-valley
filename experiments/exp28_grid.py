"""Experiment 28, step 4: F(t)^2 on a fine grid of real heights t (used for part D, self-correction).

    PYTHONPATH=src:experiments ./.venv/bin/python experiments/exp28_grid.py 13:240 30:280

Part D needs integrals of F(t)^2 times the smooth density of the zeta zeros, from a height H up
to infinity. This uses only the ground state (not the true zeros). The script stores

    ln( F(t)^2 / eps )         on a uniform grid from 0.4 * 4 pi c to T2 = max(3 t_N, 10 * 4 pi c),
                               48 points per period 2 pi / L of the factor sin(tL/2)^2;
    ln( [t S(t)]^2 / eps )     on a logarithmic grid from T2 to 10^7 (there t S(t) is smooth and
                               F^2 = (4/L) sin^2(tL/2) [t S(t)]^2 / t^2).

Output: results/exp28/runs/grid_c<c>_N<N>.npz (plain double arrays).
"""
from __future__ import annotations

import math
import sys
import time

import numpy as np
from flint import arb, ctx

import exp28_common as cm


def run(c: int, N: int):
    path = cm.RUNS / ("grid_c%d_N%d.npz" % (c, N))
    if path.exists():
        print("c=%d N=%d: kept" % (c, N), flush=True)
        return
    t0 = time.time()
    G0 = cm.Ground(c, N)
    prec = int(G0.eps_log2) + 200
    G = cm.Ground(c, N, prec=prec)
    edge = 4 * math.pi * c
    L = math.log(c)
    h = (2 * math.pi / L) / 48
    lo = 0.4 * edge
    T2 = max(3 * float(G.t[N]), 10 * edge)
    n = int((T2 - lo) / h)
    n += n % 2                       # even number of steps (Simpson)
    lneps = float(G.eps.log().mid())
    ln_f2 = np.empty(n + 1)
    worst = 0.0
    for i in range(n + 1):
        v = G.F(arb(lo + i * h))
        if i % 200 == 0:
            worst = max(worst, cm.rel_radius(v))
        ln_f2[i] = 2 * float(abs(v).log().mid()) - lneps
    far_t = np.exp(np.linspace(math.log(lo + n * h), math.log(1e7), 600))
    far_lnq = np.array([2 * float(abs(G.zS(arb(float(t)))).log().mid()) - lneps for t in far_t])
    np.savez(path, t0=lo, h=h, ln_f2=ln_f2, far_t=far_t, far_lnq=far_lnq, prec=prec, worst_rel_radius=worst)
    print("c=%d N=%d: %d grid points from %.1f to %.1f, step %.4f, precision %d bits, worst radius %.1e, %.0f s" % (
        c, N, n + 1, lo, lo + n * h, h, prec, worst, time.time() - t0), flush=True)


def main():
    for a in sys.argv[1:]:
        v = a.split(":")
        run(int(v[0]), int(v[1]))


if __name__ == "__main__":
    main()
