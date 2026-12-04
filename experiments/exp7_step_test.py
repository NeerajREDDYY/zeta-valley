"""Experiment 7, accuracy test: is the small leftover difference between blurred valleys of
different sizes (about 0.02 to 0.04, finding F7.4) a numerical error of the builder?

The same valley (zeta zeros, N levels) is built with the step used in exp7_build.py and with half
that step. Both are compared between x = 2 and x = 10, raw and blurred.

    PYTHONPATH=src .venv/bin/python experiments/exp7_step_test.py [N ...]
"""

from __future__ import annotations

import json
import sys

import numpy as np
from scipy.ndimage import gaussian_filter1d

from zv import RESULTS, smooth
from zv.dress_ode import dressing_valley_parallel
from zv.zeros import load_zeros_float

OUT = RESULTS / "exp7"
TARGET_ERROR, ERROR_CONSTANT = 1e-3, 0.0115


def build(E, factor):
    N = len(E)
    k_max = np.sqrt(E[-1])
    h = min((TARGET_ERROR / (ERROR_CONSTANT * N**2)) ** 0.25 / k_max, np.pi / k_max / 100) * factor
    x_turn = float(smooth.x_of_V(E[-1]))
    L = x_turn + 14.0 / np.sqrt(max(E[-1] - E[-2], 0.05)) + 5.0
    x, V = dressing_valley_parallel(E, L, h)
    return x, V, h


def main():
    sizes = [int(a) for a in sys.argv[1:]] or [2000, 5000]
    grid = np.arange(1.0, 11.0, 2e-4)  # common grid, wide enough for the blur
    inside = (grid >= 2) & (grid <= 10)
    out = {}
    for N in sizes:
        E = load_zeros_float(100000)[:N]
        curves = {}
        for factor in (1.0, 0.5):
            x, V, h = build(E, factor)
            curves[factor] = np.interp(grid, x, V)
            print(f"N={N} step factor {factor}: h={h:.3e}", flush=True)
        rows = []
        for width in (0.0, 0.05, 0.2, 0.5):
            a, b = (gaussian_filter1d(c, width / 2e-4, mode="nearest") if width else c for c in (curves[1.0], curves[0.5]))
            d = (a - b)[inside]
            rows.append({"blur": width, "rms_difference": float(np.sqrt(np.mean(d**2))), "mean_difference": float(d.mean()), "max_abs_difference": float(np.abs(d).max())})
            print(f"   blur {width}: rms diff {rows[-1]['rms_difference']:.2e}  mean {rows[-1]['mean_difference']:+.2e}  max {rows[-1]['max_abs_difference']:.2e}", flush=True)
        out[str(N)] = rows
    (OUT / "step_test.json").write_text(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
