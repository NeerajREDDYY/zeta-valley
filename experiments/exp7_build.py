"""Experiment 7, part 1: build large valleys with the fast dressing method and check their levels.

    PYTHONPATH=src NUMBA_NUM_THREADS=12 .venv/bin/python experiments/exp7_build.py [kind N seed] ...

Without arguments the whole queue is run. Finished valleys are skipped.
Each valley is saved (thinned to what its finest structure needs) in results/exp7/.
"""

from __future__ import annotations

import json
import sys
import time

import numpy as np

from zv import RESULTS, smooth, surrogate
from zv.dress_ode import dressing_valley_parallel
from zv.primesum import smooth_count
from zv.shoot import levels_by_shooting
from zv.zeros import load_zeros_float

OUT = RESULTS / "exp7"
TARGET_ERROR = 1e-3  # wanted accuracy of the levels of the finished valley
ERROR_CONSTANT = 0.0115  # measured: level error ~ constant * N^2 * (h * k_max)^4

QUEUE = (
    [("zeros", n, 0) for n in (500, 1000, 2000, 5000, 10000, 20000, 50000)]
    + [("gue", n, 1) for n in (500, 1000, 2000, 5000, 10000, 20000, 50000)]
    + [("gue", n, 2) for n in (500, 2000, 10000)]
    + [("transplant", n, 0) for n in (500, 2000, 10000, 50000)]
    + [("picket", n, 0) for n in (500, 2000, 10000)]
    + [("zeros", 100000, 0), ("gue", 100000, 1)]
)


def levels_for(kind: str, N: int, seed: int) -> np.ndarray:
    if kind == "zeros":
        return load_zeros_float(100000)[:N]
    if kind == "transplant":
        # real zeros from higher up (numbers 50,001 onward), moved down to the density of the first N zeros
        z = load_zeros_float(100000)[50000 : 50000 + N]
        xi = smooth_count(z)
        return surrogate.heights_from_unfolded(xi - xi[0] + 0.5)
    return surrogate.surrogate_levels(kind, N, seed)


def build(kind: str, N: int, seed: int):
    path = OUT / f"valley_{kind}_{N}_{seed}.npz"
    if path.exists():
        return
    t0 = time.time()
    E = levels_for(kind, N, seed)
    k_max = np.sqrt(E[-1])
    lam_min = np.pi / k_max  # finest wavelength of structure in the valley
    h_model = (TARGET_ERROR / (ERROR_CONSTANT * N**2)) ** 0.25 / k_max
    h = min(h_model, lam_min / 100)
    x_turn = float(smooth.x_of_V(E[-1]))
    gap = max(E[-1] - E[-2], 0.05)
    L = x_turn + 14.0 / np.sqrt(gap) + 5.0
    x, V = dressing_valley_parallel(E, L, h)
    t_build = time.time() - t0

    # check a sample of levels by an independent method
    t1 = time.time()
    numbers = np.unique(np.concatenate([np.arange(1, 21), np.linspace(21, N - 21, 160).astype(int), np.arange(N - 20, N)]))
    half = 0.45 * np.minimum(np.diff(E)[np.clip(numbers - 1, 0, N - 2)], np.diff(E)[np.clip(numbers - 2, 0, N - 2)])
    found = levels_by_shooting(V, h, numbers, E[numbers - 1], half_width=half, tol=1e-9)  # all levels in parallel
    err = found - E[numbers - 1]
    t_check = time.time() - t1

    step = max(1, int((lam_min / 60) / h))
    x_s, V_s = x[::step].copy(), V[::step].copy()
    keep = x_s <= x_turn + 3.0
    x_s, V_s = x_s[keep], V_s[keep]
    meta = {
        "kind": kind,
        "N": N,
        "seed": seed,
        "h": h,
        "L": L,
        "grid_points": int(len(x)),
        "x_turn": x_turn,
        "top_level": float(E[-1]),
        "saved_step": float(x_s[1] - x_s[0]),
        "build_seconds": t_build,
        "check_seconds": t_check,
        "levels_checked": int(len(numbers)),
        "max_abs_level_error": float(np.max(np.abs(err))),
        "max_abs_level_error_excluding_top_20": float(np.max(np.abs(err[:-20]))),
        "rms_level_error": float(np.sqrt(np.mean(err**2))),
    }
    np.savez_compressed(
        path,
        x=x_s,
        V=V_s,
        V_smooth=smooth.V_of_x_fast(np.maximum(x_s, 1e-12)),
        levels=E,
        checked_numbers=numbers,
        checked_errors=err,
        meta=json.dumps(meta),
    )
    print(
        f"{kind:10s} N={N:6d} seed={seed}: h={h:.2e} points={len(x):.2e} build {t_build:6.0f}s check {t_check:5.0f}s "
        f"max level error {meta['max_abs_level_error']:.2e} (without top 20: {meta['max_abs_level_error_excluding_top_20']:.2e})",
        flush=True,
    )


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    args = sys.argv[1:]
    queue = [(args[i], int(args[i + 1]), int(args[i + 2])) for i in range(0, len(args), 3)] if args else QUEUE
    for kind, N, seed in queue:
        build(kind, N, seed)


if __name__ == "__main__":
    main()
