"""Experiment 6: like-for-like benchmark of "zeros from primes only" methods.

For several windows of zeros (from the first zeros up to zero number 10^10)
and many prime cut-offs X, estimate each zero from primes only with three
published cut-off rules and compare with the true zero and with the smooth
baseline (no primes at all).

    PYTHONPATH=src .venv/bin/python experiments/exp6_primes_benchmark.py

Outputs go to results/exp6/.
"""

from __future__ import annotations

import json
import os
import time
from concurrent.futures import ProcessPoolExecutor

import numpy as np

from zv import RESULTS
from zv import primesum as ps

OUT = RESULTS / "exp6"
H = 0.025  # grid step in t for tabulating the count function
WINDOWS = [  # (label, first zero index, how many zeros)
    ("1-100", 1, 100),
    ("101-1000", 101, 900),
    ("1001-2000", 1001, 1000),
    ("1e4", 10**4, 1000),
    ("1e5", 10**5, 1000),
    ("1e6", 10**6, 1000),
    ("1e8", 10**8, 1000),
    ("1e10", 10**10, 500),
]
CUTS = [2, 3, 5, 7, 11, 13, 20, 30, 50, 100, 200, 500, 1000, 2000, 5000, 10**4, 3 * 10**4, 10**5, 3 * 10**5, 10**6, 3 * 10**6, 10**7]
CUTS_GONEK = [2, 3, 5, 7, 11, 13, 20, 30, 50, 100, 200, 500, 1000, 3162]


def true_zeros(first: int, count: int) -> np.ndarray:
    import flint

    flint.ctx.prec = 96
    return np.array([float(z.imag.mid()) for z in flint.acb.zeta_zeros(first, count)])


def smooth_guess(n: np.ndarray) -> np.ndarray:
    """Solve theta(g)/pi + 1 = n - 1/2 (the estimate with no primes)."""
    g = 2 * np.pi * np.maximum(n, 2.0) / np.log(np.maximum(n, 3.0))
    for _ in range(60):
        f = ps.smooth_count(g) - (n - 0.5)
        g = g - f / (np.log(g / (2 * np.pi)) / (2 * np.pi))
    return g


def run_window(args):
    label, first, count = args
    t0 = time.time()
    gamma = true_zeros(first, count)
    n = np.arange(first, first + count, dtype=float)
    guess = smooth_guess(n)
    spacing = ps.mean_spacing(np.maximum(gamma, 10.0))
    lo = max(9.0, min(gamma[0], guess[0]) - 4 * spacing[0])
    hi = max(gamma[-1], guess[-1]) + 4 * spacing[-1]
    t = np.arange(lo, hi + H, H)
    base = ps.smooth_count(t)
    half = 2.5 * spacing

    rows = []
    pred = {"n": n, "zero": gamma, "smooth": guess}

    def score(method, X, n_terms, t_pred, n_sol):
        ok = np.isfinite(t_pred)
        err = (t_pred[ok] - gamma[ok]) / spacing[ok]
        rows.append(
            {
                "window": label,
                "first_zero": first,
                "zeros": count,
                "mean_height": float(gamma.mean()),
                "method": method,
                "X": X,
                "terms": int(n_terms),
                "rms_error_in_spacings": float(np.sqrt(np.mean(err**2))) if ok.any() else None,
                "median_abs_error_in_spacings": float(np.median(np.abs(err))) if ok.any() else None,
                "fraction_no_solution": float(np.mean(n_sol == 0)),
                "fraction_several_solutions": float(np.mean(n_sol > 1)),
            }
        )

    score("smooth", 1, 0, guess, np.ones(count, dtype=int))
    n_pp, _, _ = ps.prime_power_terms(max(CUTS))
    primes = ps.primes_up_to(max(CUTS))
    for method, func, cuts in (("sharp", ps.fluctuation_sharp, CUTS), ("euler", ps.fluctuation_euler, CUTS), ("gonek", ps.fluctuation_gonek, CUTS_GONEK)):
        S = func(t, cuts)
        for row, X in enumerate(cuts):
            t_pred, n_sol = ps.predict_zeros(t, base + S[row], n, guess, half)
            if method == "sharp":
                terms = np.searchsorted(n_pp, X, side="right")
            elif method == "euler":
                terms = np.searchsorted(primes, X, side="right")
            else:
                terms = np.searchsorted(n_pp, X * X, side="right")
            score(method, X, terms, t_pred, n_sol)
            pred[f"{method}_{X}"] = t_pred
    np.savez_compressed(OUT / f"predictions_{label}.npz", **pred)
    print(f"window {label}: {len(t)} grid points, {time.time() - t0:.0f} s", flush=True)
    return rows


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    for var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
        os.environ[var] = "1"
    rows = []
    with ProcessPoolExecutor(max_workers=8) as pool:
        for r in pool.map(run_window, WINDOWS):
            rows.extend(r)
    (OUT / "benchmark.json").write_text(json.dumps(rows, indent=1))
    cols = list(rows[0].keys())
    with open(OUT / "benchmark.csv", "w") as f:
        f.write(",".join(cols) + "\n")
        for r in rows:
            f.write(",".join("" if r[c] is None else str(r[c]) for c in cols) + "\n")
    print("done")


if __name__ == "__main__":
    main()
