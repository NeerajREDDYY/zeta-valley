"""Experiment 5, parts A and B: how much of the valley's wiggle do the primes explain?

Part A. Build a valley whose levels are NOT the zeros but the primes-only
estimates of the zeros (from experiment 6) for a prime cut-off X, and compare
its wiggle with the wiggle of the valley built from the true zeros.

Part B. Test the "one wave per zero" law (Jaksch 2025): is the wiggle the sum
over zeros of  2 (-1)^(n+1) (zero_n - smooth level_n) cos(2 Phi_n(x)),
with Phi_n the WKB phase of level n? This is first-order perturbation theory.
Also test its exact first-order version (one Gauss-Newton step).

    PYTHONPATH=src .venv/bin/python experiments/exp5_valley_vs_primes.py

Needs results/exp6/predictions_*.npz. Outputs go to results/exp5/.
"""

from __future__ import annotations

import json
import time

import numpy as np

from zv import RESULTS, smooth
from zv.fit import fit_valley
from zv.solver import Solver
from zv.zeros import load_zeros

OUT = RESULTS / "exp5"
N = 500
CUTS = {
    "gonek": [2, 3, 5, 7, 11, 13, 20, 30, 50, 100, 200, 500, 1000, 3162],
    "sharp": [2, 5, 13, 30, 100, 1000, 10**4, 10**5, 10**6, 10**7],
}


def rms(v):
    return float(np.sqrt(np.mean(np.asarray(v) ** 2)))


def explained(a, b):
    """Share of the variance of b explained by a: 1 - |a - b|^2 / |b|^2."""
    return float(1.0 - np.sum((a - b) ** 2) / np.sum(b**2))


def primes_only_levels(method: str, X: int, n: int) -> np.ndarray:
    parts = [np.load(RESULTS / "exp6" / f"predictions_{w}.npz") for w in ("1-100", "101-1000")]
    return np.concatenate([p[f"{method}_{X}"] for p in parts])[:n]


def part_a(solver, V_smooth, E_smooth, zeros, wiggle_true, inside):
    rows = []
    need = zeros - E_smooth[:N]
    for method, cuts in CUTS.items():
        for X in cuts:
            t0 = time.time()
            lev = primes_only_levels(method, X, N)
            row = {"method": method, "X": X}
            if not np.all(np.isfinite(lev)) or np.any(np.diff(lev) <= 0.02):
                row["status"] = "levels missing or out of order; no valley built"
                row["levels_missing"] = int(np.sum(~np.isfinite(lev)))
                rows.append(row)
                print(row, flush=True)
                continue
            V, hist = fit_valley(solver, V_smooth, lev, tol=1e-8, verbose=False)
            wig = (V - V_smooth)[inside]
            row.update(
                {
                    "status": "ok",
                    "rms_level_error": rms(lev - zeros),
                    "share_of_level_shifts_explained": explained(lev - E_smooth[:N], need),
                    "share_of_wiggle_explained": explained(wig, wiggle_true),
                    "correlation_of_wiggles": float(np.corrcoef(wig, wiggle_true)[0, 1]),
                    "rms_wiggle": rms(wig),
                    "seconds": time.time() - t0,
                }
            )
            rows.append(row)
            print(row, flush=True)
    return rows


def part_b(zeros_all):
    rows = []
    for n_lev in (250, 500, 1000):
        t0 = time.time()
        zeros = zeros_all[:n_lev]
        k_max = np.sqrt(zeros[-1])
        dx = np.pi / (5.0 * k_max)
        L = float(smooth.x_of_V(zeros[-1])) + 5.0
        solver = Solver(int(np.ceil(L / dx)), dx)
        x = solver.x
        V_s = smooth.V_of_x(x)
        E_s, D = solver.levels(V_s, n_lev, vectors=True)
        need = zeros - E_s
        V_fit, _ = fit_valley(solver, V_s, zeros, tol=1e-9, verbose=False)
        inside = x < float(smooth.x_of_V(zeros[-1]))
        final = (V_fit - V_s)[inside]

        # exact first-order answer: one Gauss-Newton step from the smooth valley
        first = D.T @ np.linalg.solve(D @ D.T, need)
        E_first = solver.levels(V_s + first, n_lev)

        # closed form: one cosine per zero, with the WKB phase of that level
        law = np.zeros_like(x)
        for j in range(n_lev):
            k2 = E_s[j] - V_s
            allowed = k2 > 0
            phase = np.cumsum(np.sqrt(np.where(allowed, k2, 0.0))) * solver.dx  # x_i = (i - 1/2) dx
            phase -= 0.5 * np.sqrt(np.maximum(k2, 0.0)) * solver.dx
            sign = 1.0 if j % 2 == 0 else -1.0  # level number n = j + 1
            law += np.where(allowed, 2.0 * sign * need[j] * np.cos(2.0 * phase), 0.0)
        E_law = solver.levels(V_s + law, n_lev)

        rows.append(
            {
                "N": n_lev,
                "rms_level_error_smooth_valley": rms(need),
                "first_order_exact": {
                    "share_of_wiggle_explained": explained(first[inside], final),
                    "correlation": float(np.corrcoef(first[inside], final)[0, 1]),
                    "rms_level_error": rms(E_first - zeros),
                },
                "one_wave_per_zero_law": {
                    "share_of_wiggle_explained": explained(law[inside], final),
                    "correlation": float(np.corrcoef(law[inside], final)[0, 1]),
                    "rms_level_error": rms(E_law - zeros),
                },
                "rms_wiggle_final": rms(final),
                "seconds": time.time() - t0,
            }
        )
        print(rows[-1], flush=True)
        if n_lev == N:
            np.savez_compressed(OUT / "wiggles_N500.npz", x=x, final=V_fit - V_s, first=first, law=law)
    return rows


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    zeros_all = load_zeros(3000)
    zeros = zeros_all[:N]
    k_max = np.sqrt(zeros[-1])
    dx = np.pi / (5.0 * k_max)
    L = float(smooth.x_of_V(zeros[-1])) + 5.0
    solver = Solver(int(np.ceil(L / dx)), dx)
    V_smooth = smooth.V_of_x(solver.x)
    E_smooth = solver.levels(V_smooth, N)
    V_true, _ = fit_valley(solver, V_smooth, zeros, tol=1e-9, verbose=False)
    inside = solver.x < float(smooth.x_of_V(zeros[-1]))
    wiggle_true = (V_true - V_smooth)[inside]

    result = {"N": N}
    print("Part B", flush=True)
    result["part_b_one_wave_per_zero"] = part_b(zeros_all)
    (OUT / "summary.json").write_text(json.dumps(result, indent=2))
    print("Part A", flush=True)
    result["part_a_primes_only_valleys"] = part_a(solver, V_smooth, E_smooth, zeros, wiggle_true, inside)
    (OUT / "summary.json").write_text(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
