"""Experiment 12, part D: the slow drift of the blurred valley when levels are added.

Claim to test. Adding the levels N1 < l <= N2 adds ripples with amplitudes delta_l. To second order
each ripple pushes every lower level n down by delta_l^2 / (2 (E_l - E_n)). The valley has to give
this back, so its blurred height near the centre rises by about

    drift(N1 -> N2)  =  sum_{N1 < l <= N2} delta_l^2 / (2 E_l)          ("simple formula")

More exactly drift(x) = W2[N2](x) - W2[N1](x) with W2[N] = d/dx sum_n d_n g_n(x) (see exp12a, "formula").

Parts
  1. zeta zeros, stored valleys of Experiment 7 (nested by construction): measured against predicted.
  2. evenly spaced levels (picket), stored valleys: delta = 0, so no drift is predicted.
  3. transplant (stored, nested).
  4. random-matrix levels, nested lists cut from the 50,000-level list of Experiment 7:
       gue      as they are (slow part of the shifts included)
       guefast  slow part removed (smooth level + fast part)
     These valleys are built here (only x <= 50 is kept).
  5. how far does the drift go: sum over the first 100,000 zeros, and an extrapolation.

    PYTHONPATH=src NUMBA_NUM_THREADS=4 .venv/bin/python experiments/exp12d_drift.py [build|analyse]

Outputs: results/exp12/drift.json, drift_valley_<kind>_<N>.npz, log on stdout.
"""

from __future__ import annotations

import json
import sys
import time

import numpy as np
from scipy.ndimage import gaussian_filter1d

from zv import RESULTS, smooth
from zv import second_order as so
from zv.zeros import load_zeros_float

OUT = RESULTS / "exp12"
SRC = RESULTS / "exp7"
OMEGA_C = 0.25
GRID_DX = 0.0005
X_MAX = 45.0
BLURS = [0.05, 0.2]
GUE_SIZES = [500, 1000, 2000, 5000, 10000, 20000]


def rms(y):
    return float(np.sqrt(np.mean(np.asarray(y) ** 2)))


def gue_lists():
    """Raw and long-wave-free shifts of the 50,000 random-matrix levels of Experiment 7."""
    lev = np.load(SRC / "valley_gue_50000_1.npz")["levels"]
    E_s = so.smooth_levels(len(lev))
    raw = lev - E_s
    slow, fast = so.split_slow_fast(raw, E_s, OMEGA_C)
    return E_s, raw, slow, fast


def build_missing():
    E_s, raw, slow, fast = gue_lists()
    for kind, shift in (("guefast", fast), ("gue", raw)):
        for N in GUE_SIZES:
            path = OUT / f"drift_valley_{kind}_{N}.npz"
            if path.exists():
                continue
            t = time.time()
            lev = E_s[:N] + shift[:N]
            h, L, step, x_turn = so.grid_for(lev[-1], N, gap=float(lev[-1] - lev[-2]))
            x, V = so.build_on_grid(lev, h, L, step, x_keep=min(X_MAX + 5.0, x_turn + 3.0))
            np.savez_compressed(path, x=x, V=V, V_smooth=smooth.V_of_x_fast(np.maximum(x, 1e-12)), levels=lev, x_turn=x_turn)
            print(f"built {kind} N={N} in {time.time() - t:.0f} s (h = {h:.2e})", flush=True)


def load_valley(kind, N):
    stored = {"zeros": 0, "picket": 0, "transplant": 0}
    if kind in stored:
        d = np.load(SRC / f"valley_{kind}_{N}_{stored[kind]}.npz")
        x_turn = json.loads(str(d["meta"]))["x_turn"]
    else:
        d = np.load(OUT / f"drift_valley_{kind}_{N}.npz")
        x_turn = float(d["x_turn"])
    return d["x"], d["V"] - d["V_smooth"], d["levels"], x_turn


def analyse():
    grid = np.arange(0.0, X_MAX + GRID_DX / 2, GRID_DX)
    Vs = smooth.V_of_x_fast(np.maximum(grid, 1e-12))
    E_s_g, raw_g, slow_g, fast_g = gue_lists()
    families = {
        "zeros": [n for n in (500, 1000, 2000, 5000, 10000, 20000, 50000, 100000) if (SRC / f"valley_zeros_{n}_0.npz").exists()],
        "picket": [500, 2000, 10000],
        "transplant": [500, 2000, 10000, 50000],
        "guefast": [n for n in GUE_SIZES if (OUT / f"drift_valley_guefast_{n}.npz").exists()],
        "gue": [n for n in GUE_SIZES if (OUT / f"drift_valley_gue_{n}.npz").exists()],
    }
    summary = {"blur_widths": BLURS, "omega_c": OMEGA_C, "families": {}}
    for kind, sizes in families.items():
        if len(sizes) < 2:
            continue
        print(f"== {kind}", flush=True)
        data = {}
        for N in sizes:
            x, w, lev, x_turn = load_valley(kind, N)
            E_s = so.smooth_levels(N)
            delta = lev - E_s
            # which shifts enter the second-order formula: the fast part. For gue: low-pass removed. For the others: only the
            # mean shift of the longest list is removed (a constant shift of all levels just moves the valley up or down).
            if kind == "gue":
                d2 = fast_g[:N]
            else:
                if "offset" not in data:
                    lev_big = load_valley(kind, sizes[-1])[2]
                    data["offset"] = float(np.mean(lev_big - so.smooth_levels(len(lev_big))))
                d2 = delta - data["offset"]
            i_hi = int(min(len(grid), np.searchsorted(grid, 0.8 * x_turn)))
            c_count, E_c, V0c = so.count_offset_reference(lev)
            if kind != "gue" and abs(c_count) > 0.02:
                # constant offset of the level COUNT (transplant: +0.15 levels): the second-order formula is applied
                # relative to the Wu-Sprung valley with moved bottom (see exp12a)
                d2 = lev - E_c
                d_F = so.repulsion_shift(d2, E_c, orbit_fraction=True)
                V_c = smooth.V_of_x_fast(np.maximum(grid, 1e-12), V0=V0c)
                cnt = np.arange(1, N + 1) - 0.5
                U = np.vstack([so.uniform_law(E_s, delta, Vs, GRID_DX, i_lo=0, i_hi=i_hi), so.uniform_law(E_c, d_F, V_c, GRID_DX, i_lo=0, i_hi=i_hi, count=cnt)])
                data["count_offset"] = c_count
            else:
                d_F = so.repulsion_shift(d2, E_s, orbit_fraction=True)
                U = so.uniform_law(E_s, np.vstack([delta, d_F]), Vs, GRID_DX, i_lo=0, i_hi=i_hi)
            data[N] = {"w": np.interp(grid, x, w), "x_turn": x_turn, "delta": delta, "d2": d2, "E": E_s, "W1u": U[0], "W2": U[1], "i_hi": i_hi}
            print(f"  N={N}: rms shift {delta.std():.3f}, used in formula {np.std(d2):.3f}", flush=True)
        offset = data.pop("offset", 0.0)
        count_offset = data.pop("count_offset", None)
        rows, levels_rows = [], []
        for N1, N2 in zip(sizes[:-1], sizes[1:]):
            a, b = data[N1], data[N2]
            new = slice(N1, N2)
            simple = float(np.sum(b["d2"][new] ** 2 / (2 * b["E"][new])))
            simple_raw = float(np.sum(b["delta"][new] ** 2 / (2 * b["E"][new])))
            row = {"N_small": N1, "N_large": N2, "simple_formula": simple, "simple_formula_with_all_of_the_shift": simple_raw, "windows": []}
            for lo, hi in ((2.0, 10.0), (10.0, 20.0), (20.0, 40.0)):
                if hi > 0.75 * a["x_turn"]:
                    continue
                sel = (grid >= lo) & (grid <= hi)
                V_mid = float(Vs[sel].mean())
                for sig in BLURS:
                    f = lambda y: gaussian_filter1d(y, sig / GRID_DX, mode="nearest")  # noqa: E731
                    diff = (f(b["w"]) - f(a["w"]))[sel]
                    n_hi = a["i_hi"]
                    pred2 = (f(b["W2"][:n_hi]) - f(a["W2"][:n_hi]))[sel[:n_hi]]
                    pred1 = (f(b["W1u"][:n_hi]) - f(a["W1u"][:n_hi]))[sel[:n_hi]]
                    row["windows"].append({
                        "x_from": lo, "x_to": hi, "blur": sig, "mean_V_smooth": V_mid,
                        "measured_mean": float(diff.mean()), "measured_rms_about_mean": float(diff.std()),
                        "first_order_mean": float(pred1.mean()), "first_order_rms": float(pred1.std()),
                        "formula_mean": float(pred2.mean()),
                        "formula_plus_first_order_mean": float((pred1 + pred2).mean()),
                        "rms_after_formula_and_first_order": rms(diff - pred1 - pred2),
                        "simple_formula_at_local_energy": float(np.sum(b["d2"][new] ** 2 / (2 * (b["E"][new] - V_mid)))),
                    })
            rows.append(row)
            w0 = [q for q in row["windows"] if q["x_from"] == 2.0]
            print(f"  {N1:6d} -> {N2:6d}: simple formula {simple:+.4f}" + "".join(
                f" | blur {q['blur']}: measured {q['measured_mean']:+.4f} formula {q['formula_mean']:+.4f} (+1st order {q['formula_plus_first_order_mean']:+.4f})" for q in w0), flush=True)
        # absolute height of the blurred valley near the centre
        for N in sizes:
            a = data[N]
            sel = (grid >= 2.0) & (grid <= 10.0)
            f = lambda y: gaussian_filter1d(y, 0.2 / GRID_DX, mode="nearest")  # noqa: E731
            levels_rows.append({"N": N, "mean_blurred_wiggle_x_2_10": float(f(a["w"])[sel].mean()), "formula_mean_W2": float(f(a["W2"])[sel[: a["i_hi"]]].mean()),
                                "first_order_mean": float(f(a["W1u"])[sel[: a["i_hi"]]].mean()),
                                "sum_delta2_over_2E": float(np.sum(a["d2"] ** 2 / (2 * a["E"])))})
            print(f"  N={N}: mean of blurred wiggle (x 2-10, blur 0.2) {levels_rows[-1]['mean_blurred_wiggle_x_2_10']:+.4f}; formula: second order {levels_rows[-1]['formula_mean_W2']:+.4f}, first order {levels_rows[-1]['first_order_mean']:+.4f}", flush=True)
        summary["families"][kind] = {"sizes": sizes, "mean_shift_removed": offset, "count_offset_in_reference": count_offset, "steps": rows, "heights": levels_rows}

    # ------------------------------------------------------------ 5: how far does it go
    z = load_zeros_float(100000)
    E = so.smooth_levels(len(z))
    delta = z - E
    rho = so.level_density(E)
    term = delta**2 / (2 * E)
    cum = np.cumsum(term)
    octaves = []
    edges = [1, 10, 30, 100, 300, 1000, 3000, 10000, 30000, 100000]
    for a, b in zip(edges[:-1], edges[1:]):
        s = slice(a - 1, b)
        octaves.append({"levels_from": a, "levels_to": b, "mean_E": float(E[s].mean()), "mean_square_shift": float(np.mean(delta[s] ** 2)),
                        "mean_square_shift_times_density": float(np.mean((delta[s] * rho[s]) ** 2)), "sum_term": float(term[s].sum())})
    # model: <(rho delta)^2> = a + b ln ln(E / 2 pi), b = 1 / (2 pi^2) (Selberg), a fitted on levels 1000..100000
    s = slice(999, None)
    lnln = np.log(np.log(E[s] / (2 * np.pi)))
    b_th = 1 / (2 * np.pi**2)
    a_fit = float(np.mean((delta[s] * rho[s]) ** 2 - b_th * lnln))
    slope_free, const_free = np.polyfit(np.array([np.mean(np.log(np.log(E[i:j] / (2 * np.pi)))) for i, j in ((999, 3000), (3000, 10000), (10000, 30000), (30000, 100000))]),
                                        np.array([np.mean((delta[i:j] * rho[i:j]) ** 2) for i, j in ((999, 3000), (3000, 10000), (10000, 30000), (30000, 100000))]), 1)

    def model_cum(E_top, E_from):
        # sum delta^2 / (2 E) = integral of rho <delta^2> / (2E) dE = integral of pi (a + b ln u) / u du, u = ln(E / 2 pi)
        u1, u0 = np.log(E_top / (2 * np.pi)), np.log(E_from / (2 * np.pi))
        return float(np.pi * (a_fit * (np.log(u1) - np.log(u0)) + 0.5 * b_th * (np.log(u1) ** 2 - np.log(u0) ** 2)))

    check = {"model_levels_10000_to_100000": model_cum(E[-1], E[9999]), "data_levels_10000_to_100000": float(cum[-1] - cum[9999])}
    extrap = []
    for lg in (5, 6, 9, 12, 22, 100):
        # height of zero number 10^lg (rough: N = (E / 2 pi) ln(E / 2 pi e))
        Nn = 10.0**lg
        Et = 2 * np.pi * Nn / np.log(Nn)
        for _ in range(60):
            Et = 2 * np.pi * (Nn - 7 / 8) / np.log(Et / (2 * np.pi * np.e))
        extrap.append({"log10_N": lg, "E_top": float(Et), "total_sum_from_level_1": float(cum[-1] + model_cum(Et, E[-1])) if lg > 5 else float(cum[-1]),
                       "per_doubling_at_top": float(np.pi * (a_fit + b_th * np.log(np.log(Et / (2 * np.pi)))) / np.log(Et / (2 * np.pi)) * np.log(2.0) * (1 + 1 / np.log(Et / (2 * np.pi))))})
    summary["how_far"] = {"cumulative_sum_at": {str(n): float(cum[n - 1]) for n in (500, 1000, 2000, 5000, 10000, 20000, 50000, 100000)},
                          "by_range": octaves, "fit_a": a_fit, "theory_b": b_th, "free_fit_slope": float(slope_free), "free_fit_const": float(const_free),
                          "model_check": check, "extrapolation": extrap}
    print("== how far:", json.dumps(summary["how_far"]["cumulative_sum_at"]), flush=True)
    print("   fit a =", a_fit, "free slope", slope_free, "theory slope", b_th, "check", check, flush=True)
    for q in extrap:
        print("   ", q, flush=True)
    (OUT / "drift.json").write_text(json.dumps(summary, indent=1))


if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else "all"
    OUT.mkdir(parents=True, exist_ok=True)
    if mode in ("build", "all"):
        build_missing()
    if mode in ("analyse", "all"):
        analyse()
