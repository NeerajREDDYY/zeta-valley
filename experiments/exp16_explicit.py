"""Experiment 16, step 3: the explicit formula with true zeros, zero by zero (windows up to zero 11000).

    PYTHONPATH=src:experiments NUMBA_NUM_THREADS=4 .venv/bin/python experiments/exp16_explicit.py

For a sharp cut at X (L = ln X, X not a prime power) the truncated prime sum obeys the identity

    theta(t)/pi + 1 + S_X(t) =  (1/pi) sum over zeros 0 < gamma [ Si((t - gamma) L) + Si((t + gamma) L) ]
                                - (1/pi) Im E1((-1/2 + i t) L)                     (pole of zeta at s = 1)
                                + (1/pi) sum_{k >= 1} Im E1((1/2 + 2k + i t) L)    (trivial zeros; tiny)

(zeros written 1/2 + i gamma; the zeros below the real axis are the terms with t + gamma). The first
line is the staircase of the true zeros with all waves faster than L removed: the "recipe on true
zeros" in the variable t, with no periodic window and no unfolding. Here it is evaluated with the
first 100000 zeros (heights up to 74920) and compared, zero by zero, with the stored prime-sum
estimates of experiment 6. X is replaced by (largest prime power <= X) + 1/2 so that the prime sum
does not sit on a jump.

Output: results/exp16/explicit_<window>.npz with, for every cut-off X and every zero, the error (in
local mean gaps) of
    recipe_X    crossing of k - 1/2 by the first line (zeros only)
    formula_X   crossing by all three lines (should reproduce the prime-sum estimate sharp_X)
"""

from __future__ import annotations

import sys
import time

import numpy as np
from numba import njit, prange
from scipy.special import exp1, sici

from zv import DATA
from zv import primesum as ps

import exp16_common as c

XT = 40.0          # below this |x| the sine integral is read from a table
H = 1.0 / 256
TABLE = sici(np.arange(0, XT + 8 * H, H))[0]


@njit(parallel=True, cache=True)
def zero_sum(t, gamma, L, table, h, xt):
    """(1/pi) sum_j [Si((t - gamma_j) L) + Si((t + gamma_j) L)] for every t."""
    out = np.empty(t.shape[0])
    cg = np.cos(gamma * L)
    sg = np.sin(gamma * L)
    half_pi = np.pi / 2
    for i in prange(t.shape[0]):
        ti = t[i]
        ct = np.cos(ti * L)
        st = np.sin(ti * L)
        acc = 0.0
        for j in range(gamma.shape[0]):
            pair = 0.0
            for sign in (-1.0, 1.0):
                x = (ti + sign * gamma[j]) * L
                ax = abs(x)
                if ax < xt:
                    q = ax / h
                    k = int(q)
                    f = q - k
                    if k == 0:
                        k = 1
                        f = f - 1.0
                    f0, f1, f2, f3 = table[k - 1], table[k], table[k + 1], table[k + 2]
                    c1 = (-2 * f0 - 3 * f1 + 6 * f2 - f3) / 6.0
                    c2 = (f0 - 2 * f1 + f2) / 2.0
                    c3 = (-f0 + 3 * f1 - 3 * f2 + f3) / 6.0
                    v = ((c3 * f + c2) * f + c1) * f + f1
                else:
                    # cos and sin of |x| from the addition theorem
                    co = ct * cg[j] - sign * st * sg[j]
                    si = st * cg[j] + sign * ct * sg[j]
                    if x < 0:
                        si = -si
                    r2 = 1.0 / (ax * ax)
                    fa = (1 - r2 * (2 - r2 * (24 - 720 * r2))) / ax
                    ga = (1 - r2 * (6 - r2 * (120 - 5040 * r2))) * r2
                    v = half_pi - fa * co - ga * si
                if x < 0:
                    v = -v
                pair += v
            acc += pair
        out[i] = acc / np.pi
    return out


def pole_term(t, L):
    return np.imag(exp1((-0.5 + 1j * t) * L)) / np.pi


def trivial_term(t, L):
    return sum(np.imag(exp1((0.5 + 2 * k + 1j * t) * L)) for k in range(1, 8)) / np.pi


def main():
    gamma = np.load(DATA / "zeros_float_100000.npy")
    labels = sys.argv[1:] or ["1-100", "101-1000", "1001-2000", "1e4"]
    for label in labels:
        t0 = time.time()
        s = c.stored(label)
        zero, gap, index = s["zero"], s["gap"], s["index"]
        dt = gap.min() / 24
        lo = max(9.0, zero[0] - 2.5 * gap[0])  # experiment 6 also started its grid at t = 9
        npts = int(np.ceil((zero[-1] + 2.5 * gap[-1] - lo) / dt)) + 1
        t = lo + dt * np.arange(npts)
        out = {"zero": zero, "index": index}
        print(f"window {label}: {npts} grid points", flush=True)
        for X in c.CUTS:
            n_last = c.largest_prime_power(X)
            L = float(np.log(n_last + 0.5))
            F = zero_sum(t, gamma, L, TABLE, H, XT) + trivial_term(t, L)
            rec, num_r = c.zero_errors(t, F, zero, index)
            full, num_f = c.zero_errors(t, F - pole_term(t, L), zero, index)
            out[f"recipe_{X}"] = rec
            out[f"formula_{X}"] = full
            out[f"recipenum_{X}"] = num_r
            d = full - s[f"sharp_{X}"]
            print(f"  X = {X:>8}: prime sum {c.rms(s[f'sharp_{X}']):.5f}  formula {c.rms(full):.5f}  zeros only {c.rms(rec):.5f}  "
                  f"rms(formula - prime sum) {c.rms(d):.2e}  max {np.nanmax(np.abs(d)):.2e}  none {int(np.isnan(full).sum())}/{int(np.isnan(rec).sum())}",
                  flush=True)
        np.savez(c.OUT / f"explicit_{label}.npz", **out)
        print(f"  saved, {time.time() - t0:.0f} s", flush=True)


if __name__ == "__main__":
    main()
