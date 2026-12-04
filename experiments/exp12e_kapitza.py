"""Experiment 12, part E: the drift again, with the pair terms kept ("fast-ripple" form of second order).

exp12d found that the formula with the squares only (sum of delta_l^2 / 2(E_l - E_n)) gives the right
sign and size of the drift but is 10-45 % too large. Here the cross terms between the new ripples are kept.

Theory. For a slow wave function a fast ripple W_fast(x) acts, to second order, as the potential
-<G^2>, where G is the integral of the ripple (dG/dx = W_fast) and <.> is the average over the fast
oscillation (Kapitza). The first-order law is W1 = dG/dx with G = sum_l delta_l g_l,
g_l = cos(theta_l) / k_l. The valley has to cancel the potential, so adding the levels N1 < l <= N2
raises the blurred valley, where these ripples are fast, by

    rise(x) = blur[ dG(x)^2 ],      dG = sum_{N1 < l <= N2} delta_l g_l(x)          ("full")

The squares alone, blur[ sum delta_l^2 g_l^2 ], are the simple formula of exp12d ("squares").
The difference is the cross terms delta_l delta_l' g_l g_l'. There is also the cross term with the
old ripples, blur[ 2 G_old dG ] ("old x new").

    PYTHONPATH=src NUMBA_NUM_THREADS=4 .venv/bin/python experiments/exp12e_kapitza.py

Output: results/exp12/kapitza.json, log on stdout.
"""

from __future__ import annotations

import json

import numpy as np
from scipy.ndimage import gaussian_filter1d

from zv import RESULTS, smooth
from zv import second_order as so

OUT = RESULTS / "exp12"
SRC = RESULTS / "exp7"
DX = 0.0005
X_MAX = 22.0
WINDOWS = [(2.0, 10.0), (10.0, 20.0)]
BLURS = [0.05, 0.2]


def load(kind, N):
    stored = {"zeros": 0, "picket": 0, "transplant": 0}
    if kind in stored:
        d = np.load(SRC / f"valley_{kind}_{N}_{stored[kind]}.npz")
    else:
        d = np.load(OUT / f"drift_valley_{kind}_{N}.npz")
    keep = d["x"] <= X_MAX + 1.0
    return d["x"][keep], (d["V"] - d["V_smooth"])[keep], d["levels"]


def main():
    grid = np.arange(0.0, X_MAX + DX / 2, DX)
    Vs = smooth.V_of_x_fast(np.maximum(grid, 1e-12))
    families = {
        "zeros": [n for n in (500, 1000, 2000, 5000, 10000, 20000, 50000, 100000) if (SRC / f"valley_zeros_{n}_0.npz").exists()],
        "transplant": [500, 2000, 10000, 50000],
        "guefast": [n for n in (500, 1000, 2000, 5000, 10000, 20000) if (OUT / f"drift_valley_guefast_{n}.npz").exists()],
    }
    summary = {"dx": DX, "families": {}}
    for kind, sizes in families.items():
        if len(sizes) < 2:
            continue
        print(f"== {kind}", flush=True)
        w, lev = {}, None
        for N in sizes:
            x, wig, lev_N = load(kind, N)
            w[N] = np.interp(grid, x, wig)
            lev = lev_N  # the lists are nested; keep the longest
        N_top = sizes[-1]
        cnt = np.arange(1, N_top + 1) - 0.5
        c_count, E_c, V0c = so.count_offset_reference(lev)
        if abs(c_count) > 0.02:  # transplant: constant offset of the level count goes into the reference (see exp12a)
            E_ref, V_ref = E_c, smooth.V_of_x_fast(np.maximum(grid, 1e-12), V0=V0c)
        else:
            E_s = so.smooth_levels(N_top)
            c = float(np.mean(lev - E_s))
            E_ref, V_ref = E_s + c, Vs + c
        delta = lev - E_ref
        rows = []
        for N1, N2 in zip(sizes[:-1], sizes[1:]):
            new = np.zeros(N_top)
            new[N1:N2] = delta[N1:N2]
            old = np.zeros(N_top)
            old[:N1] = delta[:N1]
            G = so.uniform_G(E_ref[:N2], np.vstack([new[:N2], old[:N2]]), V_ref, DX, count=cnt[:N2])
            dG, G_old = G[0], G[1]
            squares = so.uniform_G(E_ref[:N2], new[:N2] ** 2, V_ref, DX, count=cnt[:N2], square=True)
            row = {"N_small": N1, "N_large": N2, "simple_formula": float(np.sum(delta[N1:N2] ** 2 / (2 * E_ref[N1:N2]))), "windows": []}
            for lo, hi in WINDOWS:
                sel = (grid >= lo) & (grid <= hi)
                for sig in BLURS:
                    f = lambda y: gaussian_filter1d(y, sig / DX, mode="nearest")[sel]  # noqa: E731
                    meas, full, sq, cross_old = f(w[N2] - w[N1]), f(dG**2), f(squares), f(2 * G_old * dG)
                    row["windows"].append({"x_from": lo, "x_to": hi, "blur": sig, "measured_mean": float(meas.mean()), "squares_mean": float(sq.mean()), "full_mean": float(full.mean()),
                                           "old_x_new_mean": float(cross_old.mean()), "measured_rms_about_mean": float(meas.std()),
                                           "corr_measured_with_full": float(np.corrcoef(meas, full)[0, 1]), "corr_measured_with_full_plus_old_x_new": float(np.corrcoef(meas, full + cross_old)[0, 1])})
            rows.append(row)
            q = next(v for v in row["windows"] if v["x_from"] == 2.0 and v["blur"] == 0.2)
            print(f"  {N1:6d} -> {N2:6d} (x 2-10, blur 0.2): measured {q['measured_mean']:+.4f} | squares only {q['squares_mean']:+.4f} | with pair terms {q['full_mean']:+.4f} | old x new {q['old_x_new_mean']:+.4f}", flush=True)
        ratio = lambda key: float(np.mean([next(v for v in r["windows"] if v["x_from"] == 2.0 and v["blur"] == 0.2)["measured_mean"] /  # noqa: E731
                                           next(v for v in r["windows"] if v["x_from"] == 2.0 and v["blur"] == 0.2)[key] for r in rows]))
        summary["families"][kind] = {"sizes": sizes, "count_offset_in_reference": c_count if abs(c_count) > 0.02 else None, "steps": rows,
                                     "mean_ratio_measured_over_squares": ratio("squares_mean"), "mean_ratio_measured_over_full": ratio("full_mean")}
        print(f"  mean ratio measured / prediction: squares only {summary['families'][kind]['mean_ratio_measured_over_squares']:.3f}, with pair terms {summary['families'][kind]['mean_ratio_measured_over_full']:.3f}", flush=True)
    # ------------------------------------------------------------------ how far does the drift go, with the pair terms kept
    # Near the centre g_l = +-sin(2 Phi_l) / k_l with alternating sign, so the mean of dG^2 is
    #     sum_l P_l / (2 density_l^2 E_l),    P = sum_j C(j) (-1)^j = power of u_n = density x shift at the alternating ("Nyquist") frequency,
    # C(j) = correlation of u_n and u_(n+j). The squares alone are the same with P replaced by C(0) = mean of u^2.
    # If P is constant, the sum is  P * pi * ln ln(E / 2 pi) + constant.
    from zv.zeros import load_zeros_float

    z = load_zeros_float(100000)
    E = so.smooth_levels(len(z))
    rho = so.level_density(E)
    u = (z - E) * rho
    sign = (-1.0) ** np.arange(len(z))
    M = 200
    hann = np.hanning(M)
    blocks = []
    for a, b in ((500, 1000), (1000, 3000), (3000, 10000), (10000, 30000), (30000, 100000)):
        seg = [(i, i + M) for i in range(a, b - M + 1, M // 2)]
        P_alt = float(np.mean([np.sum(hann * (u * sign)[i:j]) ** 2 / np.sum(hann**2) for i, j in seg]))
        var = float(np.mean([np.sum(hann**2 * (u[i:j] - np.sum(hann * u[i:j]) / hann.sum()) ** 2) / np.sum(hann**2) for i, j in seg]))
        blocks.append({"levels_from": a, "levels_to": b, "segments": len(seg), "mean_square_u": var, "power_at_alternating_frequency": P_alt,
                       "standard_error_of_power": float(np.std([np.sum(hann * (u * sign)[i:j]) ** 2 / np.sum(hann**2) for i, j in seg]) / np.sqrt(len(seg) / 2)), "ratio": P_alt / var})
        print(f"  levels {a:6d}-{b:6d}: mean square of density x shift {var:.4f}, power at the alternating frequency {P_alt:.4f} (+-{blocks[-1]['standard_error_of_power']:.4f}), ratio {P_alt / var:.3f}", flush=True)
    P = float(np.mean([q["power_at_alternating_frequency"] for q in blocks[1:]]))
    lnln = lambda e: float(np.log(np.log(e / (2 * np.pi))))  # noqa: E731
    checks = []
    fam = summary["families"].get("zeros")
    if fam:
        for r in fam["steps"]:
            N1, N2 = r["N_small"], r["N_large"]
            q = next(v for v in r["windows"] if v["x_from"] == 2.0 and v["blur"] == 0.2)
            checks.append({"N_small": N1, "N_large": N2, "measured": q["measured_mean"], "with_pair_terms": q["full_mean"],
                           "one_number_law": float(np.sum(P / (2 * rho[N1:N2] ** 2 * E[N1:N2]))) if N2 <= len(E) else None, "P_pi_lnln_form": P * np.pi * (lnln(E[N2 - 1]) - lnln(E[N1 - 1])),
                           "constant_implied_by_measured_step": q["measured_mean"] / (np.pi * (lnln(E[N2 - 1]) - lnln(E[N1 - 1])))})
            print(f"  {N1:6d} -> {N2:6d}: measured {q['measured_mean']:+.4f}; one-number law sum P / (2 density^2 E) = {checks[-1]['one_number_law']:+.4f}; constant implied by the measured step {checks[-1]['constant_implied_by_measured_step']:.4f}", flush=True)
    extrap = []
    N_ref = fam["sizes"][-1] if fam else 50000
    E_ref_top = float(E[N_ref - 1])
    for lg in (6, 9, 12, 22, 100):
        Nn = 10.0**lg
        Et = 2 * np.pi * Nn / np.log(Nn)
        for _ in range(60):
            Et = 2 * np.pi * (Nn - 7 / 8) / np.log(Et / (2 * np.pi * np.e))
        extrap.append({"log10_N": lg, "E_top": float(Et), "extra_rise_after_reference_N": P * np.pi * (lnln(Et) - lnln(E_ref_top)),
                       "rise_per_doubling_of_N": float(P * np.pi * np.log(2.0) / np.log(Et / (2 * np.pi)) * (1 + 1 / np.log(Et / (2 * np.pi))))})
        print(f"  N = 10^{lg}: extra rise after N = {N_ref}: {extrap[-1]['extra_rise_after_reference_N']:+.3f}; per doubling of N {extrap[-1]['rise_per_doubling_of_N']:.4f}", flush=True)
    summary["how_far"] = {"blocks": blocks, "P_used": P, "reference_N": N_ref, "steps": checks, "extrapolation": extrap}
    (OUT / "kapitza.json").write_text(json.dumps(summary, indent=1))


if __name__ == "__main__":
    main()
