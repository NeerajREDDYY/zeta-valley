"""Experiment 16, step 1: prime-sum estimates of a window of zeta zeros, all cut shapes in one pass.

    PYTHONPATH=src NUMBA_NUM_THREADS=5 .venv/bin/python experiments/exp16_window.py <first> <count> <tag> <X1,X2,...> [points per gap]

For every X in the list the script uses the cut-offs X^(k/8), k = 1..8, and computes for each zero
    sharp cut at every one of these cut-offs,
    the flat-then-linear family: weight 1 for ln n <= a ln X, linear in ln n to 0 at X,
        a = 1, 7/8, ..., 1/8, 0  (a = 1/2 is Gonek's taper with parameter sqrt(X)).
Zero number k is estimated as the upward crossing of k - 1/2 by theta(t)/pi + 1 + S_w(t), tabulated on
a uniform grid and interpolated with a cubic; of the crossings within 1.5 mean gaps of the true
zero the middle one is taken (as in experiments 6c to 6e).

Output: results/exp16/window_<tag>.npz  (errors in units of the local mean gap; nan = no crossing)
"""

from __future__ import annotations

import sys
import time

import numpy as np

from zv import RESULTS
from zv import primesum as ps

import exp16_common as c
import exp16_zeros as z

OUT = RESULTS / "exp16"


def main():
    first, count, tag = int(float(sys.argv[1])), int(sys.argv[2]), sys.argv[3]
    Xs = [float(v) for v in sys.argv[4].split(",")]
    ppg = int(sys.argv[5]) if len(sys.argv) > 5 else 32
    zero = z.load(first, count)
    index = first + np.arange(count)
    gap = ps.mean_spacing(zero)
    dt = float(gap.min()) / ppg
    t0 = float(zero[0] - 4 * gap[0])
    npts = int(np.ceil((zero[-1] + 4 * gap[-1] - t0) / dt)) + 1
    breaks = sorted({round(X ** (k / 8), 9) for X in Xs for k in range(1, 9)})
    t_start = time.time()
    S = c.PrimeSums(t0, dt, npts, breaks)
    print(f"{tag}: {count} zeros from number {first}, {npts} grid points, {S.terms} prime powers, "
          f"{len(breaks)} groups, sums took {time.time() - t_start:.0f} s", flush=True)
    smooth = ps.smooth_count(S.t)
    out = {"zero": zero, "index": index, "points_per_gap": ppg, "X": np.array(Xs)}
    n_all = ps.prime_power_terms(int(max(Xs)))[0]
    for X in Xs:
        for k in range(1, 9):
            b = round(X ** (k / 8), 9)
            largest = float(n_all[n_all <= b + 1e-9].max())
            e, num = c.zero_errors(S.t, smooth + S.sharp(b), zero, index)
            out[f"sharp_{X:g}_{k}"] = e
            out[f"sharpnum_{X:g}_{k}"] = num
            out[f"largest_{X:g}_{k}"] = largest
        for a in c.A_GRID:
            if a >= 1:
                continue
            e, num = c.zero_errors(S.t, smooth + S.linear_family(a, round(X, 9)), zero, index)
            out[f"fam_{X:g}_{a:g}"] = e
            out[f"famnum_{X:g}_{a:g}"] = num
        e = out[f"sharp_{X:g}_8"]
        print(f"  X = {X:g}: sharp rms {c.rms(e):.5f}, Gonek-type a=0.5 rms {c.rms(out[f'fam_{X:g}_0.5']):.5f}, "
              f"no crossing {int(np.isnan(e).sum())}", flush=True)
    np.savez(OUT / f"window_{tag}.npz", **out)
    print(f"saved, {time.time() - t_start:.0f} s", flush=True)


if __name__ == "__main__":
    main()
