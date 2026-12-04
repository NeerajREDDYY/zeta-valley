"""Experiment 7b, part 5: numbers of the methods section that had no stored source.

  A. Algebraic dressing recursion in ordinary double precision against certified ball arithmetic,
     for the first n zeros (n = 10 to 60): largest error of the potential on 0.5 <= x <= 10.
  B. Differential-equation form of the dressing step (double precision, Numerov) against the
     certified potential of experiment 1 (N = 500), for three steps; the difference is given
     separately inside the turning point, for x < 10 and on the whole stored grid (x < 70).
  C. Calibration of the level error of the finished potential,  error ~ C * N^2 * (h k_max)^4:
     N = 500, 1000, 2000, several steps, about 60 levels each, by shooting on the same grid.
  D. An independent check of C: for N = 500, 1000, 2000 the levels of the potential built with the
     production step are recomputed with the sinc-DVR matrix solver (spectral accuracy, its own
     grid, no Numerov rule) and compared with the shooting result on the same potential.

    PYTHONPATH=src:experiments .venv/bin/python experiments/exp7b_numbers.py

Output: results/exp7b/numbers.json
"""

from __future__ import annotations

import os
import time

import numpy as np

import exp7b_common as C
from zv import RESULTS, smooth
from zv.dress_ode import dressing_valley_parallel
from zv.dressing import _dress_point
from zv.shoot import levels_by_shooting
from zv.solver import Solver
from zv.zeros import load_zeros, load_zeros_float

TARGET_ERROR, ERROR_CONSTANT = 1e-3, 0.0115  # the values used in exp7_build.py


def dress_point_double(levels, x):
    """The algebraic recursion of zv.dressing in float64 (same operations, no error control)."""
    E = np.asarray(levels, dtype=np.float64)
    top = E[-1]
    eps = (E[:-1] - top)[::-1]
    k = np.sqrt(-eps)
    t = np.tanh(k * x)
    sigma = np.where(np.arange(len(eps)) % 2 == 0, k * t, k / t)
    V = 0.0
    for m in range(len(eps)):
        s, em = sigma[m], eps[m]
        V = -V + 2 * em + 2 * s * s
        sigma[m + 1 :] = -s + (em - eps[m + 1 :]) / (sigma[m + 1 :] - s)
    return V + top


def part_a(zeros):
    rows = []
    xs = np.linspace(0.5, 10.0, 20)
    for n in (5, 10, 15, 20, 30, 40, 50, 60):
        lev = zeros[:n]
        strings = [repr(float(e)) for e in lev]
        worst = 0.0
        with np.errstate(all="ignore"):
            for x in xs:
                exact = _dress_point(strings, repr(float(x)), 4096)
                assert float(exact.rad()) < 1e-20
                worst = max(worst, abs(dress_point_double(lev, x) - float(exact.mid())))
        rows.append({"levels": n, "max_abs_error_of_V_double_precision": float(worst)})
        print(f"A  {n:3d} levels: double-precision algebraic recursion wrong by {worst:.2e}", flush=True)
    return rows


def part_b(zeros):
    d = np.load(RESULTS / "exp1" / "valleys.npz")
    x_c, V_c = d["x_dress"], d["V_dress"]  # certified, x = (i - 1/2) * 0.02, up to 70
    E = zeros[:500]
    xt = float(smooth.x_of_V(E[-1]))
    rows = []
    for h in (2e-4, 1e-4, 5e-5):
        x, V = dressing_valley_parallel(E, 70.0, h)
        idx = np.round(x_c / h).astype(int)
        assert np.max(np.abs(x[idx] - x_c)) < 1e-9
        diff = np.abs(V[idx] - V_c)
        rows.append({"step": h, "max_abs_difference_x_below_10": float(diff[x_c < 10].max()), "max_abs_difference_inside_turning_point": float(diff[x_c < xt].max()), "max_abs_difference_whole_grid_x_below_70": float(diff.max()), "x_turn": xt})
        print(f"B  step {h:.0e}: |V_ode - V_certified| max = {rows[-1]['max_abs_difference_x_below_10']:.2e} (x<10), {rows[-1]['max_abs_difference_inside_turning_point']:.2e} (x<x_turn={xt:.1f}), {rows[-1]['max_abs_difference_whole_grid_x_below_70']:.2e} (x<70)", flush=True)
    return rows


def sample_numbers(N, count=60):
    return np.unique(np.concatenate([np.arange(1, 11), np.linspace(11, N - 21, count - 20).astype(int), np.arange(N - 10, N)]))


def shoot_errors(V, h, E, numbers):
    N = len(E)
    gaps = np.diff(E)
    half = 0.45 * np.minimum(gaps[np.clip(numbers - 1, 0, N - 2)], gaps[np.clip(numbers - 2, 0, N - 2)])
    found = levels_by_shooting(V, h, numbers, E[numbers - 1], half_width=half, tol=1e-10)
    return found - E[numbers - 1]


def production_step(E):
    N, k_max = len(E), np.sqrt(E[-1])
    return min((TARGET_ERROR / (ERROR_CONSTANT * N**2)) ** 0.25 / k_max, np.pi / k_max / 100)


def box(E):
    return float(smooth.x_of_V(E[-1])) + 14.0 / np.sqrt(max(E[-1] - E[-2], 0.05)) + 5.0


def part_c(zeros):
    rows = []
    for N in (500, 1000, 2000):
        E = zeros[:N]
        k_max = np.sqrt(E[-1])
        numbers = sample_numbers(N)
        for factor in (0.7, 1.0, 1.5, 2.0, 3.0):
            h = production_step(E) * factor
            x, V = dressing_valley_parallel(E, box(E), h)
            err = shoot_errors(V, h, E, numbers)
            worst = float(np.max(np.abs(err)))
            worst_inner = float(np.max(np.abs(err[:-10])))
            rows.append({"N": N, "step": h, "step_factor": factor, "h_k_max": h * k_max, "max_abs_level_error": worst, "max_abs_level_error_without_top_10": worst_inner, "constant": worst / (N**2 * (h * k_max) ** 4), "constant_without_top_10": worst_inner / (N**2 * (h * k_max) ** 4)})
            print(f"C  N={N:5d} step {h:.3e} (x{factor}): max level error {worst:.2e} (without top 10: {worst_inner:.2e})  C = {rows[-1]['constant']:.4f} ({rows[-1]['constant_without_top_10']:.4f})", flush=True)
    return rows


def part_d(zeros):
    rows = []
    for N in (500, 1000, 2000):
        t0 = time.time()
        E = zeros[:N]
        k_max = np.sqrt(E[-1])
        dx_target = np.pi / (4.5 * k_max)
        h0 = production_step(E)
        m = max(1, int(round(dx_target / (2 * h0))))
        dx = 2 * m * h0  # DVR points x_i = (i - 1/2) dx = (2 i - 1) m h0 lie on the fine grid
        L = float(smooth.x_of_V(E[-1])) + 30.0
        x, V = dressing_valley_parallel(E, L + 1.0, h0)
        n = int(L / dx)
        idx = (2 * np.arange(1, n + 1) - 1) * m
        solver = Solver(n, dx)
        assert np.max(np.abs(x[idx] - solver.x)) < 1e-9
        keep = N - 20  # the top levels of the dressing potential are weakly bound and feel the box
        E_dvr = solver.levels(V[idx], keep)
        err_dvr = E_dvr - E[:keep]
        numbers = sample_numbers(N)
        numbers = numbers[numbers <= keep]
        err_shoot = shoot_errors(V, h0, E, numbers)
        rows.append(
            {
                "N": N,
                "step": h0,
                "dvr_grid_step": dx,
                "dvr_points": n,
                "levels_compared": keep,
                "max_abs_level_error_dvr_all_levels": float(np.max(np.abs(err_dvr))),
                "rms_level_error_dvr": C.rms(err_dvr),
                "max_abs_level_error_dvr_sampled_levels": float(np.max(np.abs(err_dvr[numbers - 1]))),
                "max_abs_level_error_shooting_sampled_levels": float(np.max(np.abs(err_shoot))),
                "max_abs_difference_dvr_minus_shooting": float(np.max(np.abs(err_dvr[numbers - 1] - err_shoot))),
                "seconds": time.time() - t0,
            }
        )
        r = rows[-1]
        print(f"D  N={N:5d} step {h0:.3e}: level error by DVR max {r['max_abs_level_error_dvr_all_levels']:.2e} (rms {r['rms_level_error_dvr']:.2e}); on the sampled levels DVR {r['max_abs_level_error_dvr_sampled_levels']:.2e}, shooting {r['max_abs_level_error_shooting_sampled_levels']:.2e}, largest difference between the two {r['max_abs_difference_dvr_minus_shooting']:.2e}  ({r['seconds']:.0f} s)", flush=True)
    return rows


def main():
    os.environ.setdefault("OMP_NUM_THREADS", "4")
    zeros30 = load_zeros(2000)
    zeros = load_zeros_float(100000)
    out = {"A_double_precision_algebraic_recursion": part_a(zeros30)}
    out["B_ode_form_against_certified_N500"] = part_b(zeros30)
    C.dump(C.OUT7B / "numbers.json", out)
    out["C_level_error_calibration"] = part_c(zeros)
    cs = np.array([r["constant"] for r in out["C_level_error_calibration"]])
    out["C_summary"] = {"geometric_mean_constant": float(np.exp(np.mean(np.log(cs)))), "min": float(cs.min()), "max": float(cs.max()), "value_used_in_exp7": ERROR_CONSTANT}
    print("C  constant:", out["C_summary"], flush=True)
    C.dump(C.OUT7B / "numbers.json", out)
    out["D_independent_level_check_by_matrix_solver"] = part_d(zeros)
    C.dump(C.OUT7B / "numbers.json", out)


if __name__ == "__main__":
    main()
