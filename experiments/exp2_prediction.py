"""Experiment 2: can a valley built from the first N zeros predict the next ones?

For each N: fit a valley to zeros 1..N, read off its levels N+1..N+K, and
compare them with the true zeros and with the smooth valley (the baseline).
Two different fitted valleys are used (smallest change, smoothest change).

    PYTHONPATH=src .venv/bin/python experiments/exp2_prediction.py

Outputs go to results/exp2/.
"""

from __future__ import annotations

import json
import sys
import time

import numpy as np

from zv import RESULTS, smooth
from zv.fit import fit_valley
from zv.solver import Solver
from zv.zeros import load_zeros

K = 50  # how many levels beyond N are examined
N_LIST = list(range(100, 1001, 50)) + [1250, 1500, 2000]
RESOLUTION = 4.5  # grid resolves pi/dx = RESOLUTION * (largest wavenumber)
SMOOTH_LENGTH = 1.0
OUT = RESULTS / "exp2"


def make_solver(e_top: float):
    k_max = np.sqrt(e_top - smooth.V0_LITERATURE)
    dx = np.pi / (RESOLUTION * k_max)
    L = float(smooth.x_of_V(e_top)) + 5.0
    return Solver(int(np.ceil(L / dx)), dx)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    n_list = [int(a) for a in sys.argv[1:]] or N_LIST
    zeros = load_zeros(3000)
    (OUT / "parts").mkdir(exist_ok=True)
    for N in n_list:
        part = OUT / "parts" / f"N{N}.npz"
        if part.exists():
            continue
        rows = []
        per_N = {}
        t0 = time.time()
        solver = make_solver(zeros[N + K + 10])
        x = solver.x
        V_smooth = smooth.V_of_x(x)
        E_smooth = solver.levels(V_smooth, N + K)
        truth = zeros[: N + K]
        V_a, hist_a = fit_valley(solver, V_smooth, zeros[:N], tol=1e-9, verbose=False)
        E_a = solver.levels(V_a, N + K)
        V_b, hist_b = fit_valley(solver, V_smooth, zeros[:N], tol=1e-9, smooth_length=SMOOTH_LENGTH, verbose=False)
        E_b = solver.levels(V_b, N + K)

        nxt = slice(N, N + K)
        e_s = E_smooth[nxt] - truth[nxt]
        e_a = E_a[nxt] - truth[nxt]
        e_b = E_b[nxt] - truth[nxt]
        rms = lambda v: float(np.sqrt(np.mean(v**2)))
        per_N[N] = {
            "grid_points": solver.n,
            "dx": solver.dx,
            "fit_error_smallest": float(np.max(np.abs(E_a[:N] - zeros[:N]))),
            "fit_error_smoothest": float(np.max(np.abs(E_b[:N] - zeros[:N]))),
            "iterations_smallest": len(hist_a),
            "iterations_smoothest": len(hist_b),
            "rms_next_smooth": rms(e_s),
            "rms_next_fit_smallest": rms(e_a),
            "rms_next_fit_smoothest": rms(e_b),
            "rms_shift_smallest": rms(E_a[nxt] - E_smooth[nxt]),
            "rms_shift_smoothest": rms(E_b[nxt] - E_smooth[nxt]),
            "seconds": time.time() - t0,
        }
        for k in range(K):
            rows.append([N, k + 1, truth[N + k], E_smooth[N + k], E_a[N + k], E_b[N + k]])
        np.savez_compressed(
            part, x=x, smooth=V_smooth, smallest=V_a, smoothest=V_b, rows=np.array(rows), info=json.dumps(per_N[N])
        )
        p = per_N[N]
        print(
            f"N={N:5d} n={solver.n:5d} fit err {p['fit_error_smallest']:.1e}/{p['fit_error_smoothest']:.1e} "
            f"| next-{K} rms: smooth {p['rms_next_smooth']:.4f}  smallest {p['rms_next_fit_smallest']:.4f}  "
            f"smoothest {p['rms_next_fit_smoothest']:.4f} | {p['seconds']:.0f}s",
            flush=True,
        )

    # Collect all finished sizes into one table.
    all_rows, info = [], {}
    for part in sorted((OUT / "parts").glob("N*.npz"), key=lambda q: int(q.stem[1:])):
        d = np.load(part)
        all_rows.append(d["rows"])
        info[int(part.stem[1:])] = json.loads(str(d["info"]))
    np.savetxt(
        OUT / "per_level.csv",
        np.vstack(all_rows),
        delimiter=",",
        header="N,k,zero,level_smooth,level_fit_smallest,level_fit_smoothest",
        comments="",
        fmt=["%d", "%d", "%.10f", "%.10f", "%.10f", "%.10f"],
    )
    (OUT / "per_N.json").write_text(json.dumps({"K": K, "per_N": info}, indent=2))


if __name__ == "__main__":
    main()
