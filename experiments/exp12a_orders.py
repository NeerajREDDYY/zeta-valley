"""Experiment 12, part A: the valley order by order in the level shifts.

Idea. Take reference levels E_n (the smooth levels) and the level shifts delta_n. Build the valley
for the levels E_n + eps * delta_n for several eps (dressing method, same grid). Then

    V(eps) = V(0) + eps W1 + eps^2 W2 + eps^3 W3 + eps^4 W4 + ...

and W1 .. W4 follow from the valleys at eps = +-e1, +-e2 (Richardson). This is a measurement of the
first-order, second-order, ... parts of the valley with no theory in it. They are compared with

    first order      W1  ?=  sum_n 2 delta_n sin(theta_n)                  (plain wave law)
                     W1  ?=  d/dx sum_n delta_n g_n(x)                     (uniform form)
    second order     W2  ?=  d/dx sum_n d_n g_n(x),
                     d_n = sum_{l != n} F(n,l) delta_l^2 / (2 (E_l - E_n))  (F = 1 for l > n)

Level lists: zeros (zeta), transplant (zeros 50,001+ moved down), guefast (random-matrix levels
whose level shifts have had their long waves removed: Gaussian low-pass in energy with response
exp(-(omega/omega_c)^2/2), omega_c = 0.25, subtracted). The raw random-matrix lists of Experiment 7
have a large slow part of the shifts (rms 0.8, mean 0.7) for which an expansion around the smooth
valley does not converge; see NOTES.md.

    PYTHONPATH=src NUMBA_NUM_THREADS=4 .venv/bin/python experiments/exp12a_orders.py KIND N [omega_c]

Outputs: results/exp12/orders_<kind>_<N>.json and .npz
"""

from __future__ import annotations

import json
import os
import sys
import time

import numpy as np
from scipy.interpolate import CubicSpline
from scipy.linalg import eigh
from scipy.ndimage import gaussian_filter1d

from zv import RESULTS, smooth
from zv import second_order as so
from zv.solver import Solver

OUT = RESULTS / "exp12"
BLURS = [0.0, 0.05, 0.1, 0.2]
SEED = {"zeros": 0, "transplant": 0, "gue": 1, "guefast": 1, "picket": 0}


def rms(y):
    return float(np.sqrt(np.mean(np.asarray(y) ** 2)))


def corr(a, b):
    return float(np.corrcoef(a, b)[0, 1])


def share_ms(pred, true):
    """Share of the mean square of `true` (its mean included) that `pred` removes."""
    return float(1.0 - np.sum((pred - true) ** 2) / np.sum(true**2))


def share_var(pred, true):
    """Convention of Experiment 10: residual against the variance of `true`."""
    return float(1.0 - np.sum((pred - true) ** 2) / np.sum((true - true.mean()) ** 2))


# ------------------------------------------------------------------------------------------------
# matrix model for all orders (levels = eigenvalues of diag(E) + a_{(n+m)/2} within each parity)
# ------------------------------------------------------------------------------------------------
def hankel_eigs(E, a, want_jacobian=False):
    N = len(E)
    w_all = np.zeros(N)
    J = np.zeros((N, N)) if want_jacobian else None
    for p in (0, 1):
        idx = np.arange(p, N, 2)
        nb = len(idx)
        i = np.arange(nb)
        l = p + i[:, None] + i[None, :]
        M = np.where(l < N, a[np.minimum(l, N - 1)], 0.0) + np.diag(E[idx])
        if want_jacobian:
            w, v = eigh(M)
            for r in range(nb):
                c = np.convolve(v[:, r], v[:, r])
                L = min(len(c), N - p)
                J[idx[r], p : p + L] = c[:L]
        else:
            w = eigh(M, eigvals_only=True)
        w_all[idx] = w
    return (w_all, J) if want_jacobian else w_all


def hankel_solve(E, target, a0, tol=1e-10):
    """Newton iteration, reached in four steps from the reference levels (continuation). err = inf if it fails."""
    a = np.zeros_like(a0)
    err = np.inf
    for frac in (0.25, 0.5, 0.75, 1.0):
        goal = E + frac * (target - E)
        a = a + 0.25 * a0 if frac > 0.25 else 0.25 * a0
        for _ in range(30):
            w, J = hankel_eigs(E, a, True)
            r = w - goal
            err = float(np.abs(r).max())
            if err < tol or not np.isfinite(err) or err > 1e3:
                break
            a = a - np.linalg.solve(J, r)
        if not err < 1e-6:
            return np.full_like(a0, np.nan), np.inf
    return a, err


def main():
    kind = sys.argv[1]
    N = int(sys.argv[2])
    omega_c = float(sys.argv[3]) if len(sys.argv) > 3 else (0.25 if kind == "guefast" else 0.0)
    OUT.mkdir(parents=True, exist_ok=True)
    tag = f"{kind}_{N}" + (f"_wc{omega_c:g}" if (omega_c > 0 and kind != "guefast") else "")
    t_start = time.time()

    base_kind = "gue" if kind == "guefast" else kind
    stored = RESULTS / "exp7" / f"valley_{base_kind}_{N}_{SEED[kind]}.npz"
    levels = np.load(stored)["levels"] if stored.exists() else so.levels_for(base_kind, N, SEED[kind])
    E_s = so.smooth_levels(N)
    delta_raw = levels - E_s
    count_reference = None
    if kind == "guefast":
        # random-matrix levels with the long waves of the level shifts removed: levels := smooth + fast part
        slow_removed, delta = so.split_slow_fast(delta_raw, E_s, omega_c)
        levels = E_s + delta
        slow = np.zeros(N)
        removed_rms = float(slow_removed.std())
    elif omega_c > 0:
        slow, delta = so.split_slow_fast(delta_raw, E_s, omega_c)
        removed_rms = 0.0
    else:
        # a constant shift of all levels is an exact symmetry (valley + constant): it goes into the reference
        slow = np.full(N, delta_raw.mean())
        delta = delta_raw - slow
        removed_rms = 0.0
        c_count, E_c, V0c = so.count_offset_reference(levels)
        if abs(c_count) > 0.02:
            # the list is offset by a constant in the level COUNT (transplant: +0.15 levels), which is a slow shift
            # c / density in energy. Reference: levels at count n - 1/2 + c, valley = Wu-Sprung valley with moved bottom.
            count_reference = (c_count, V0c)
            slow = E_c - E_s
            delta = levels - E_c
            print(f"{tag}: constant offset of the level count {c_count:+.4f} put into the reference (bottom of the reference valley {V0c:.4f})", flush=True)
    split_reference = bool(np.ptp(slow) > 0)
    E_ref = E_s + slow
    count = np.arange(1, N + 1) - 0.5
    gaps = np.diff(E_ref)
    worst = float(np.max(np.abs(np.diff(delta)) / gaps))
    e2 = min(0.3, 0.6 / worst)
    if os.environ.get("EXP12A_E2"):  # check of the order separation with other step sizes: output gets the suffix _e<value>
        e2 = float(os.environ["EXP12A_E2"])
        tag += f"_e{e2:g}"
    e1 = e2 / 2
    print(f"{tag}: rms shift raw {delta_raw.std():.3f} (mean {delta_raw.mean():+.3f}), slow part rms {slow.std():.3f}, fast part rms {delta.std():.3f}; "
          f"rms of fast shift x density {np.std(delta * so.level_density(E_s)):.3f}; eps = +-{e1:.3f}, +-{e2:.3f}", flush=True)

    # ---------------------------------------------------------------- builds on one grid
    top = max(levels[-1], E_ref[-1] + e2 * abs(delta[-1])) + 0.5
    h, L, step, x_turn = so.grid_for(top, N, gap=float(np.min(np.diff(levels)[-3:])))
    if N <= 2000:
        h, step = h / 2, step * 2
    eps_list = [0.0, e1, -e1, e2, -e2, 1.0]
    V = {}
    for e in eps_list:
        t = time.time()
        x, V[e] = so.build_on_grid(E_ref + e * delta, h, L, step, x_keep=x_turn + 3.0)
        print(f"  eps {e:+.3f}: built in {time.time() - t:.1f} s", flush=True)
    dx = float(x[1] - x[0])
    Vs = smooth.V_of_x_fast(np.maximum(x, 1e-12))

    def odd(e):
        return (V[e] - V[-e]) / (2 * e)

    def even(e):
        return (V[e] + V[-e] - 2 * V[0.0]) / (2 * e * e)

    W1 = (4 * odd(e1) - odd(e2)) / 3
    W3 = (odd(e2) - odd(e1)) / (e2**2 - e1**2)
    W2 = (4 * even(e1) - even(e2)) / 3
    W4 = (even(e2) - even(e1)) / (e2**2 - e1**2)
    full = V[1.0] - V[0.0]  # everything the fast shifts do
    W0 = V[0.0] - Vs - (0.0 if split_reference else slow[0])  # reference valley minus smooth valley (the "picket" floor)

    # ---------------------------------------------------------------- potential used for the phases
    if split_reference:
        if count_reference is not None:
            V_ref = smooth.V_of_x_fast(np.maximum(x, 1e-12), V0=count_reference[1])
        else:
            V_ref = Vs + so.uniform_law(E_s, slow, Vs, dx)
            V_ref = np.maximum.accumulate(V_ref)
            V_ref = V_ref + 1e-9 * np.arange(len(V_ref))  # strictly increasing
        inner = x < 0.8 * x_turn
        ref_check = rms((gaussian_filter1d(V[0.0], 0.1 / dx) - gaussian_filter1d(V_ref, 0.1 / dx))[inner])
        print(f"  reference valley: blurred built reference minus (smooth + first-order slow part): rms {ref_check:.4f}", flush=True)
    else:
        V_ref, ref_check = Vs + slow[0], None

    # ---------------------------------------------------------------- predictions
    d_H = so.repulsion_shift(delta, E_ref, orbit_fraction=False)
    d_F = so.repulsion_shift(delta, E_ref, orbit_fraction=True)
    t = time.time()
    W1n = so.wave_sums(E_ref, delta, V_ref, dx, count=count)
    U = so.uniform_law(E_ref, np.vstack([delta, d_H, d_F]), V_ref, dx, count=count)
    W1u, W2H, W2F = U
    print(f"  wave sums in {time.time() - t:.1f} s", flush=True)

    # explicit pair terms: G = sum_n delta_n g_n, cross part of G^2 = sum_{n != m} delta_n delta_m g_n g_m
    G = so.uniform_G(E_ref, delta, V_ref, dx, count=count)
    cross = G**2 - so.uniform_G(E_ref, delta**2, V_ref, dx, count=count, square=True)

    amps = {"delta": delta, "d_H": d_H, "d_F": d_F, "slow": slow}
    extra_fields = {}
    summary = {"kind": kind, "N": N, "omega_c": omega_c, "eps": [e1, e2], "x_turn": x_turn, "dx": dx,
               "rms_shift_raw": float(delta_raw.std()), "mean_shift_raw": float(delta_raw.mean()), "rms_shift_slow": float(slow.std()),
               "rms_shift_fast": float(delta.std()), "rms_fast_shift_times_density": float(np.std(delta * so.level_density(E_s))),
               "worst_gap_ratio": worst, "reference_check_rms": ref_check, "rms_slow_part_removed": removed_rms,
               "count_offset_in_reference": count_reference[0] if count_reference else None}

    # ---------------------------------------------------------------- exact level moments (small N)
    if N <= 2000:
        k_max = np.sqrt(E_ref[-1])
        dxg = 0.85 / k_max
        sol = Solver(int(x[-1] / dxg), dxg)
        f = lambda y: CubicSpline(x, y)(sol.x)  # noqa: E731
        E_dvr, D = sol.levels(f(V[0.0]), N - 1, vectors=True)
        M = int(0.8 * N)
        mom = {k: D @ f(w) for k, w in (("m1", W1), ("m2", W2), ("m3", W3), ("m4", W4))}
        summary["level_moments"] = {
            "levels_used": M,
            "reference_level_error_max": float(np.abs(E_dvr - E_ref[: N - 1])[:M].max()),
            "m1_minus_delta_rms": float(np.std((mom["m1"] - delta[: N - 1])[:M])),
            "rms_m2": rms(mom["m2"][:M]), "rms_m3": rms(mom["m3"][:M]), "rms_m4": rms(mom["m4"][:M]),
            "m2_vs_d_H": {"corr": corr(mom["m2"][:M], d_H[:M]), "rms_diff": float(np.std((mom["m2"] - d_H[: N - 1])[:M])), "mean_diff": float(np.mean((d_H[: N - 1] - mom["m2"])[:M]))},
            "m2_vs_d_F": {"corr": corr(mom["m2"][:M], d_F[:M]), "rms_diff": float(np.std((mom["m2"] - d_F[: N - 1])[:M])), "mean_diff": float(np.mean((d_F[: N - 1] - mom["m2"])[:M]))},
        }
        amps.update(mom)
        print("  exact second-order level shifts (moments of W2) against the formula:", json.dumps(summary["level_moments"]), flush=True)

        # matrix model, all orders
        hk = {}
        for e in (e1, -e1, e2, -e2, 1.0):
            hk[e], err = hankel_solve(E_ref, E_ref + e * delta, e * delta)
            if not np.isfinite(err):
                print(f"  matrix model: no solution found at eps = {e}", flush=True)
        ho = lambda e: (hk[e] - hk[-e]) / (2 * e)  # noqa: E731
        he = lambda e: (hk[e] + hk[-e]) / (2 * e * e)  # noqa: E731
        a2 = (4 * he(e1) - he(e2)) / 3
        a3 = (ho(e2) - ho(e1)) / (e2**2 - e1**2)
        a4 = (he(e2) - he(e1)) / (e2**2 - e1**2)
        a_all = hk[1.0] - delta
        summary["matrix_model_levels"] = {
            "a2_vs_m2_corr": corr(a2[:M], mom["m2"][:M]), "a3_vs_m3_corr": corr(a3[:M], mom["m3"][:M]), "a4_vs_m4_corr": corr(a4[:M], mom["m4"][:M]),
            "rms_a3": rms(a3[:M]), "rms_a4": rms(a4[:M]),
        }
        m2_full = np.append(mom["m2"], d_F[-1])  # exact second-order level shifts (top level: formula)
        Um = so.uniform_law(E_ref, np.vstack([np.nan_to_num(a_all), np.nan_to_num(a_all - a2 + d_F), np.nan_to_num(a3), np.nan_to_num(a4), m2_full]), V_ref, dx, count=count)
        if not np.all(np.isfinite(a_all)):
            Um[:4] = np.nan
        extra_fields = {"model_all": Um[0], "model_all_F": Um[1], "model_W3": Um[2], "model_W4": Um[3], "W2_from_exact_moments": Um[4]}
        amps.update({"a2": a2, "a3": a3, "a4": a4, "a_all": a_all})
        print("  matrix model:", json.dumps(summary["matrix_model_levels"]), flush=True)

    # ---------------------------------------------------------------- statistics by window and blur
    windows = [("abs", lo, hi) for lo, hi in ((2.0, 10.0), (10.0, 30.0), (30.0, 60.0)) if hi <= 0.8 * x_turn]
    windows.append(("rel", 0.1 * x_turn, 0.5 * x_turn))
    rows = []
    for wtype, lo, hi in windows:
        sel = (x >= lo) & (x <= hi)
        for sig in BLURS:
            f = (lambda y: y[sel]) if sig == 0 else (lambda y: gaussian_filter1d(y, sig / dx, mode="nearest")[sel])
            w0, w1, w2, w3, w4, fu = (f(y) for y in (W0, W1, W2, W3, W4, full))
            w1n, w1u, w2h, w2f, cr = (f(y) for y in (W1n, W1u, W2H, W2F, cross))
            left = w2 - w2f
            slope = float(np.sum(left * (cr - cr.mean())) / np.sum((cr - cr.mean()) ** 2))
            r_nl = fu - w1  # all orders >= 2 (measured)
            r_task = fu - w1n  # full response minus the plain first-order law
            row = {
                "window": wtype, "x_from": float(lo), "x_to": float(hi), "blur": sig,
                "rms_reference_minus_smooth": rms(w0 - w0.mean()), "mean_reference_minus_smooth": float(w0.mean()),
                "rms_full": rms(fu), "rms_W1": rms(w1), "rms_W2": rms(w2), "mean_W2": float(w2.mean()), "rms_W3": rms(w3), "mean_W3": float(w3.mean()),
                "rms_W4": rms(w4), "mean_W4": float(w4.mean()),
                "rms_beyond_first_order": rms(r_nl), "mean_beyond_first_order": float(r_nl.mean()),
                "rms_after_W2": rms(r_nl - w2), "rms_after_W2_W3": rms(r_nl - w2 - w3), "rms_after_W2_W3_W4": rms(r_nl - w2 - w3 - w4),
                "W1_plain_law": {"corr": corr(w1, w1n), "rms_resid": rms(w1 - w1n)},
                "W1_uniform_law": {"corr": corr(w1, w1u), "rms_resid": rms(w1 - w1u)},
                "W2_formula_H": {"corr": corr(w2, w2h), "share_ms": share_ms(w2h, w2), "share_var": share_var(w2h, w2), "mean_pred": float(w2h.mean())},
                "W2_formula_F": {"corr": corr(w2, w2f), "share_ms": share_ms(w2f, w2), "share_var": share_var(w2f, w2), "mean_pred": float(w2f.mean()), "rms_resid": rms(w2 - w2f)},
                "W2_pair_terms": {"corr_leftover_with_cross_part_of_G2": corr(left, cr), "fitted_slope": slope,
                                  "share_ms_formula_plus_fitted_pair_terms": share_ms(w2f + slope * (cr - cr.mean()), w2)},
                "beyond_first_order_explained": {"by_W2_measured": share_ms(w2, r_nl), "by_W2_formula_F": share_ms(w2f, r_nl), "corr_W2_formula_F": corr(w2f, r_nl)},
                "R_plain": {"rms": rms(r_task), "mean": float(r_task.mean()), "rms_over_rms_full": rms(r_task) / rms(fu),
                            "share_ms_by_W2_formula_F": share_ms(w2f, r_task), "corr_W2_formula_F": corr(w2f, r_task),
                            "share_ms_by_W2F_plus_uniform_correction": share_ms(w2f + w1u - w1n, r_task),
                            "rms_after_W2F_plus_uniform_correction": rms(r_task - w2f - (w1u - w1n))},
            }
            if extra_fields:
                w2x = f(extra_fields["W2_from_exact_moments"])
                row["W2_from_exact_level_shifts"] = {"corr": corr(w2, w2x), "share_ms": share_ms(w2x, w2)}
            if extra_fields and np.all(np.isfinite(extra_fields["model_all"])):
                ma, maf, m3, m4 = (f(extra_fields[k]) for k in ("model_all", "model_all_F", "model_W3", "model_W4"))
                row["matrix_model"] = {"beyond_first_order_share_ms": share_ms(ma, r_nl), "beyond_first_order_share_ms_with_F": share_ms(maf, r_nl),
                                       "corr": corr(maf, r_nl), "W3_share_ms": share_ms(m3, w3), "W4_share_ms": share_ms(m4, w4)}
            rows.append(row)
            if sig in (0.0, 0.05, 0.2):
                print(f"  x {lo:6.1f}-{hi:6.1f} blur {sig:4.2f}: rms W1 {row['rms_W1']:7.3f} W2 {row['rms_W2']:6.3f} W3 {row['rms_W3']:6.3f} W4 {row['rms_W4']:6.3f} | "
                      f"W1 law plain {row['W1_plain_law']['corr']:.4f} uniform {row['W1_uniform_law']['corr']:.4f} | W2 formula corr {row['W2_formula_F']['corr']:.3f} share {row['W2_formula_F']['share_ms']:.3f} "
                      f"(H: {row['W2_formula_H']['share_ms']:.3f}) mean {row['mean_W2']:+.3f} pred {row['W2_formula_F']['mean_pred']:+.3f} | beyond first order rms {row['rms_beyond_first_order']:.3f}: "
                      f"W2 measured {row['beyond_first_order_explained']['by_W2_measured']:.3f}, formula {row['beyond_first_order_explained']['by_W2_formula_F']:.3f}"
                      + (f", matrix model {row['matrix_model']['beyond_first_order_share_ms_with_F']:.3f}" if "matrix_model" in row else ""), flush=True)
    summary["rows"] = rows
    summary["seconds"] = time.time() - t_start
    (OUT / f"orders_{tag}.json").write_text(json.dumps(summary, indent=1))
    f32 = lambda y: np.asarray(y, dtype=np.float32)  # noqa: E731
    np.savez_compressed(OUT / f"orders_{tag}.npz", x=x, V_ref=f32(V_ref - Vs), W0=f32(W0), W1=f32(W1), W2=f32(W2), W3=f32(W3), W4=f32(W4), full=f32(full),
                        W1_plain=f32(W1n), W1_uniform=f32(W1u), W2_H=f32(W2H), W2_F=f32(W2F), G2_cross=f32(cross), E_ref=E_ref, levels=levels,
                        **{f"amp_{k}": v for k, v in amps.items()}, **{k: f32(v) for k, v in extra_fields.items()})
    print(f"{tag}: done in {time.time() - t_start:.0f} s", flush=True)


if __name__ == "__main__":
    main()
