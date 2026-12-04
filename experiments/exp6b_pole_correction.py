"""Experiment 6b: does the pole of zeta explain why large prime cut-offs fail for low zeros?

Experiment 6 found that the prime sum gets worse once the cut-off X passes
about (height)^2. The cut-off sum misses the tail of the series. The smooth
part of that tail comes from the pole of zeta at s = 1 and has a closed form:

    tail(s, X) = E1((s - 1) ln X),   s = 1/2 + i t,

of size sqrt(X) / (t ln X). Here we add (1/pi) Im tail to the sharp sum and
test again on the low windows.

    PYTHONPATH=src .venv/bin/python experiments/exp6b_pole_correction.py
"""

from __future__ import annotations

import json
import os
import time
from concurrent.futures import ProcessPoolExecutor

import numpy as np
from scipy.special import exp1

from zv import RESULTS
from zv import primesum as ps

from exp6_primes_benchmark import CUTS, H, smooth_guess, true_zeros

OUT = RESULTS / "exp6"
WINDOWS = [("1-100", 1, 100), ("101-1000", 101, 900), ("1001-2000", 1001, 1000), ("1e4", 10**4, 1000)]


def pole_tail(t, X):
    w = (-0.5 + 1j * t) * np.log(X)
    return np.imag(exp1(w)) / np.pi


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
    S = ps.fluctuation_sharp(t, CUTS)
    rows, pred = [], {"n": n, "zero": gamma}
    for row, X in enumerate(CUTS):
        for method, extra in (("sharp", 0.0), ("sharp_pole", pole_tail(t, X))):
            t_pred, n_sol = ps.predict_zeros(t, base + S[row] + extra, n, guess, half)
            ok = np.isfinite(t_pred)
            err = (t_pred[ok] - gamma[ok]) / spacing[ok]
            rows.append(
                {
                    "window": label,
                    "mean_height": float(gamma.mean()),
                    "method": method,
                    "X": X,
                    "rms_error_in_spacings": float(np.sqrt(np.mean(err**2))),
                    "max_abs_error_in_spacings": float(np.max(np.abs(err))),
                    "fraction_no_solution": float(np.mean(n_sol == 0)),
                    "fraction_several_solutions": float(np.mean(n_sol > 1)),
                }
            )
            pred[f"{method}_{X}"] = t_pred
    np.savez_compressed(OUT / f"predictions_pole_{label}.npz", **pred)
    print(f"window {label}: {time.time() - t0:.0f} s", flush=True)
    return rows


def main():
    for var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
        os.environ[var] = "1"
    rows = []
    with ProcessPoolExecutor(max_workers=4) as pool:
        for r in pool.map(run_window, WINDOWS):
            rows.extend(r)
    (OUT / "pole_correction.json").write_text(json.dumps(rows, indent=1))
    for w in [x[0] for x in WINDOWS]:
        print(w)
        for X in CUTS:
            a = next(r for r in rows if r["window"] == w and r["X"] == X and r["method"] == "sharp")
            b = next(r for r in rows if r["window"] == w and r["X"] == X and r["method"] == "sharp_pole")
            print(f"  X={X:<9} sharp {a['rms_error_in_spacings']:.5f}  with pole term {b['rms_error_in_spacings']:.5f}  several: {a['fraction_several_solutions']:.2f} -> {b['fraction_several_solutions']:.2f}")
    print("done")


if __name__ == "__main__":
    main()
