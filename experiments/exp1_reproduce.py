"""Experiment 1: rebuild the 500-zero valley by two independent methods.

Run from the project folder:

    PYTHONPATH=src .venv/bin/python experiments/exp1_reproduce.py

Outputs go to results/exp1/.
"""

from __future__ import annotations

import json
import time

import numpy as np

from zv import RESULTS, smooth
from zv.dressing import dressing_valley
from zv.fit import fit_valley
from zv.solver import Solver, grid
from zv.zeros import load_zeros

N = 500  # number of zeros
DX = 0.02  # grid spacing
L_FIT = 44.0  # half-width of the box for the smooth and fitted valleys
L_DRESS = 70.0  # the dressing valley has weakly bound top states, so it needs a wider box
DX_CHECK = 0.03  # second grid, used to check that the dressing levels do not depend on the grid
OUT = RESULTS / "exp1"


def sinc_refine(x_coarse, values, dx, x_fine):
    """Band-limited interpolation of an even function that is zero beyond the grid."""
    out = np.zeros_like(x_fine)
    for xi, vi in zip(x_coarse, values):
        out += vi * (np.sinc((x_fine - xi) / dx) + np.sinc((x_fine + xi) / dx))
    return out


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    zeros = load_zeros(2000)[:N]
    n_idx = np.arange(1, N + 1)
    summary = {"N": N, "dx": DX, "L_fit": L_FIT, "L_dress": L_DRESS}

    # ---------------------------------------------------------------- smooth valley
    print("1. Smooth valley", flush=True)
    solver = Solver(int(round(L_FIT / DX)), DX)
    x = solver.x
    V_smooth = smooth.V_of_x(x)
    E_smooth = solver.levels(V_smooth, N)
    err_smooth = E_smooth - zeros
    wkb = smooth.smooth_count(E_smooth) - (n_idx - 0.5)
    summary["smooth"] = {
        "V0": smooth.V0_LITERATURE,
        "V0_exact_root": smooth.v0_exact_root(),
        "smooth_count_at_V0": float(smooth.smooth_count(smooth.V0_LITERATURE)),
        "rms_error_first_300": float(np.sqrt(np.mean(err_smooth[:300] ** 2))),
        "rms_error_all": float(np.sqrt(np.mean(err_smooth**2))),
        "max_abs_error": float(np.max(np.abs(err_smooth))),
        "level_300": float(E_smooth[299]),
        "zero_300": float(zeros[299]),
        "max_abs_wkb_mismatch": float(np.max(np.abs(wkb))),
        "turning_point_of_level_N": float(smooth.x_of_V(zeros[-1])),
    }
    print(f"   rms error of smooth levels: {summary['smooth']['rms_error_all']:.4f}", flush=True)

    # ---------------------------------------------------------------- method A
    print("2. Method A: least-squares fit", flush=True)
    t = time.time()
    V_fit, history = fit_valley(solver, V_smooth, zeros, tol=1e-10)
    t_fit = time.time() - t
    E_fit = solver.levels(V_fit, N + 20)
    # Grid check: put the fitted correction on a grid twice as fine and solve again.
    fine = Solver(int(round(L_FIT / (DX / 2))), DX / 2)
    V_fit_fine = smooth.V_of_x(fine.x) + sinc_refine(x, V_fit - V_smooth, DX, fine.x)
    E_fit_fine = fine.levels(V_fit_fine, N)
    fluct = V_fit - V_smooth
    summary["fit"] = {
        "iterations": len(history),
        "history_max_error": history,
        "seconds": t_fit,
        "max_abs_level_error": float(np.max(np.abs(E_fit[:N] - zeros))),
        "max_abs_level_error_on_finer_grid": float(np.max(np.abs(E_fit_fine - zeros))),
        "fluctuation_min": float(fluct.min()),
        "fluctuation_max": float(fluct.max()),
        "fluctuation_rms_inside_turning_point": float(
            np.sqrt(np.mean(fluct[x < summary["smooth"]["turning_point_of_level_N"]] ** 2))
        ),
    }
    print(f"   max level error: {summary['fit']['max_abs_level_error']:.2e}", flush=True)
    print(f"   same valley on a finer grid: {summary['fit']['max_abs_level_error_on_finer_grid']:.2e}", flush=True)

    # ---------------------------------------------------------------- method B
    print("3. Method B: dressing transformation (certified arithmetic)", flush=True)
    t = time.time()
    solver_d = Solver(int(round(L_DRESS / DX)), DX)
    V_dress, rad, prec = dressing_valley(zeros, solver_d.x, tol=1e-13, start_prec=8192)
    t_dress = time.time() - t
    E_dress = solver_d.levels(V_dress, N - 1)
    print(f"   {len(solver_d.x)} points in {t_dress:.0f} s, precision {prec} bits", flush=True)
    solver_c = Solver(int(round(L_DRESS / DX_CHECK)), DX_CHECK)
    V_dress_c, rad_c, prec_c = dressing_valley(zeros, solver_c.x, tol=1e-13, start_prec=8192)
    E_dress_c = solver_c.levels(V_dress_c, N - 1)
    err_dress = E_dress - zeros[: N - 1]
    summary["dressing"] = {
        "seconds": t_dress,
        "precision_bits": int(max(prec, prec_c)),
        "max_certified_radius_of_V": float(max(rad, rad_c)),
        "bound_states_compared": N - 1,
        "max_abs_level_error": float(np.max(np.abs(err_dress))),
        "max_abs_level_error_odd_n": float(np.max(np.abs(err_dress[0::2]))),
        "max_abs_level_error_even_n": float(np.max(np.abs(err_dress[1::2]))),
        "max_abs_level_error_second_grid": float(np.max(np.abs(E_dress_c - zeros[: N - 1]))),
        "first_three_levels": [float(v) for v in E_dress[:3]],
        "threshold": float(zeros[-1]),
    }
    print(f"   max level error: {summary['dressing']['max_abs_level_error']:.2e}", flush=True)

    # ---------------------------------------------------------------- comparison
    print("4. Comparing the two valleys", flush=True)
    m = len(x)
    diff = V_fit - V_dress[:m]
    x_turn = summary["smooth"]["turning_point_of_level_N"]
    comparison = {}
    for label, lo, hi in (("x<10", 0, 10), ("10<x<20", 10, 20), ("20<x<30", 20, 30), ("30<x<35", 30, 35), ("35<x<x_turn", 35, x_turn)):
        sel = (x >= lo) & (x < hi)
        comparison[label] = {
            "rms_difference": float(np.sqrt(np.mean(diff[sel] ** 2))),
            "max_abs_difference": float(np.max(np.abs(diff[sel]))),
            "rms_fluctuation_fit": float(np.sqrt(np.mean(fluct[sel] ** 2))),
        }
    summary["comparison_fit_minus_dressing"] = comparison

    # ---------------------------------------------------------------- beyond the last fitted level
    E_smooth_next = solver.levels(V_smooth, N + 20)[N:]
    summary["levels_above_N_preview"] = {
        "note": "Method A only. The dressing valley has no levels above N.",
        "true_zeros": [float(v) for v in load_zeros(2000)[N : N + 5]],
        "fitted_valley": [float(v) for v in E_fit[N : N + 5]],
        "smooth_valley": [float(v) for v in E_smooth_next[:5]],
    }

    # ---------------------------------------------------------------- save
    np.savez_compressed(
        OUT / "valleys.npz",
        x=x,
        V_smooth=V_smooth,
        V_fit=V_fit,
        x_dress=solver_d.x,
        V_dress=V_dress,
        zeros=zeros,
    )
    table = np.column_stack([n_idx, zeros, E_smooth, E_fit[:N], np.append(E_dress, np.nan)])
    np.savetxt(
        OUT / "levels.csv",
        table,
        delimiter=",",
        header="n,zero,level_smooth_valley,level_fitted_valley,level_dressing_valley",
        comments="",
        fmt=["%d", "%.12f", "%.12f", "%.12f", "%.12f"],
    )
    summary["total_seconds"] = time.time() - t0
    (OUT / "summary.json").write_text(json.dumps(summary, indent=2))
    print(json.dumps({k: v for k, v in summary.items() if k != "fit"}, indent=2))
    print("fit:", {k: v for k, v in summary["fit"].items() if k != "history_max_error"})


if __name__ == "__main__":
    main()
