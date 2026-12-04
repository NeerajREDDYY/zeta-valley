"""Experiment 12, part F: checks of the order-by-order measurement.

1. Step size. exp12a separates the orders with eps = +-0.15, +-0.30. Here the fields W1..W4 of a
   second run with eps = +-0.10, +-0.20 (made with EXP12A_E2=0.2) are compared with them.
2. Grid. For N <= 2000 exp12a uses half the grid step of Experiment 7. The stored valley of
   Experiment 7 (normal step) is compared with V(eps = 1) of exp12a on the same points.

    EXP12A_E2=0.2 PYTHONPATH=src .venv/bin/python experiments/exp12a_orders.py zeros 500
    PYTHONPATH=src .venv/bin/python experiments/exp12f_checks.py

Output: results/exp12/checks.json, log on stdout.
"""

from __future__ import annotations

import json

import numpy as np
from scipy.interpolate import CubicSpline
from scipy.ndimage import gaussian_filter1d

from zv import RESULTS

OUT = RESULTS / "exp12"


def rms(y):
    return float(np.sqrt(np.mean(np.asarray(y, dtype=float) ** 2)))


def main():
    out = {"step_size": [], "grid": []}
    for kind, N in (("zeros", 500), ("zeros", 1000)):
        a_path, b_path = OUT / f"orders_{kind}_{N}.npz", OUT / f"orders_{kind}_{N}_e0.2.npz"
        if not (a_path.exists() and b_path.exists()):
            continue
        a, b = np.load(a_path), np.load(b_path)
        x = a["x"]
        dx = float(x[1] - x[0])
        xb = b["x"]  # the second run has a slightly different grid: cubic interpolation to the first
        n_b = int(np.searchsorted(xb, 32.0))
        for lo, hi in ((2.0, 10.0), (10.0, 30.0)):
            sel = (x >= lo) & (x <= hi)
            for sig in (0.0, 0.05, 0.2):
                f = (lambda y: y.astype(float)[sel]) if sig == 0 else (lambda y: gaussian_filter1d(y.astype(float), sig / dx)[sel])
                row = {"kind": kind, "N": N, "x_from": lo, "x_to": hi, "blur": sig}
                for k in ("W1", "W2", "W3", "W4"):
                    ya, yb = f(a[k]), f(CubicSpline(xb[:n_b], b[k][:n_b].astype(float))(np.minimum(x, xb[n_b - 1])))
                    row[k] = {"rms": rms(ya), "rms_difference": rms(ya - yb), "corr": float(np.corrcoef(ya, yb)[0, 1]), "mean_a": float(ya.mean()), "mean_b": float(yb.mean())}
                out["step_size"].append(row)
                print(f"step size, {kind} {N} x {lo:.0f}-{hi:.0f} blur {sig}: " + "; ".join(f"{k} rms {row[k]['rms']:.3f} difference {row[k]['rms_difference']:.4f} corr {row[k]['corr']:.5f}" for k in ("W1", "W2", "W3", "W4")), flush=True)
    for kind, N in (("zeros", 500), ("zeros", 1000), ("zeros", 2000), ("zeros", 5000)):
        a_path, s_path = OUT / f"orders_{kind}_{N}.npz", RESULTS / "exp7" / f"valley_{kind}_{N}_0.npz"
        if not (a_path.exists() and s_path.exists()):
            continue
        a, s = np.load(a_path), np.load(s_path)
        x = a["x"]
        # V(eps = 1) of exp12a = smooth + (reference - smooth) + full
        mine = a["W0"].astype(float) + a["full"].astype(float)
        theirs = np.interp(x, s["x"], s["V"] - s["V_smooth"])
        for lo, hi in ((2.0, 10.0), (10.0, 30.0)):
            sel = (x >= lo) & (x <= hi)
            row = {"kind": kind, "N": N, "x_from": lo, "x_to": hi, "rms_wiggle": rms(theirs[sel]), "rms_difference": rms((mine - theirs)[sel]), "mean_difference": float((mine - theirs)[sel].mean())}
            out["grid"].append(row)
            print(f"grid, {kind} {N} x {lo:.0f}-{hi:.0f}: rms of the wiggle {row['rms_wiggle']:.3f}, exp12a build minus stored valley of Experiment 7: rms {row['rms_difference']:.5f}, mean {row['mean_difference']:+.5f}", flush=True)
    # ---- 3. kernels add up to one; cut grid; level moments with the uniform WKB wave functions
    from zv import smooth
    from zv import second_order as so

    N = 2000
    d = np.load(RESULTS / "exp7" / f"valley_zeros_{N}_0.npz")
    x, Vs, lev = d["x"], d["V_smooth"], d["levels"]
    dx = float(x[1] - x[0])
    x_turn = json.loads(str(d["meta"]))["x_turn"]
    E = so.smooth_levels(N)
    delta = lev - E
    i_hi = int(np.searchsorted(x, 0.8 * x_turn))
    one = so.uniform_law(E, np.ones(N), Vs, dx, i_lo=0, i_hi=i_hi)
    sel = x[:i_hi] >= 2.0
    blurred = gaussian_filter1d(one, 0.05 / dx)
    out["kernels_add_up_to_one"] = {"N": N, "x_from": 2.0, "x_to": float(x[i_hi - 1]), "mean": float(one[sel].mean()), "rms_deviation_unblurred": rms(one[sel] - 1.0),
                                    "rms_deviation_blur_0.05": rms(blurred[sel] - 1.0), "plain_wave_law_mean_for_comparison": float(so.wave_sums(E, np.ones(N), Vs, dx)[:i_hi][sel].mean())}
    print("sum of all kernels (should be 1):", json.dumps(out["kernels_add_up_to_one"]), flush=True)
    d_F = so.repulsion_shift(delta, E, orbit_fraction=True)
    j_hi, j_cut = int(np.searchsorted(x, 36.0)), int(np.searchsorted(x, 45.0))
    full = so.uniform_law(E, np.vstack([delta, d_F]), Vs, dx, i_lo=0, i_hi=j_hi)
    cut = so.uniform_law(E, np.vstack([delta, d_F]), Vs[:j_cut], dx, i_lo=0, i_hi=j_hi)
    out["cut_grid"] = {"N": N, "grid_cut_at": 45.0, "compared_up_to": 36.0,
                       "first_order": {"rms": rms(full[0]), "rms_difference": rms(full[0] - cut[0]), "corr": float(np.corrcoef(full[0], cut[0])[0, 1])},
                       "second_order": {"rms": rms(full[1]), "rms_difference": rms(full[1] - cut[1]), "corr": float(np.corrcoef(full[1], cut[1])[0, 1])}}
    print("grid cut at x = 45 against the full grid:", json.dumps(out["cut_grid"]), flush=True)
    rows = []
    for N in (500, 1000, 2000):
        f = OUT / f"orders_zeros_{N}.npz"
        if not f.exists():
            continue
        a = np.load(f)
        if "amp_m2" not in a:
            continue
        xa = a["x"]
        dxa = float(xa[1] - xa[0])
        V_ref = smooth.V_of_x_fast(np.maximum(xa, 1e-12)) + a["V_ref"].astype(float)
        M = int(0.8 * N)
        cnt = np.arange(1, M + 1) - 0.5
        m = so.level_moments(a["E_ref"][:M], V_ref, dxa, np.vstack([a["W1"].astype(float), a["W2"].astype(float)]), count=cnt)
        m = np.atleast_2d(m)
        ex1, ex2 = a["amp_delta"][:M], a["amp_m2"][:M]
        ok = np.isfinite(m[1]) & np.isfinite(ex2)
        rows.append({"N": N, "levels": int(ok.sum()), "W1_moments_rms_difference_from_shifts": rms((m[0] - ex1)[ok]), "rms_shift": rms(ex1[ok]),
                     "W2_moments_rms_difference_from_exact": rms((m[1] - ex2)[ok]), "rms_exact_W2_moment": rms(ex2[ok])})
        print("level moments with uniform WKB wave functions against the exact ones:", json.dumps(rows[-1]), flush=True)
    out["level_moments"] = rows
    (OUT / "checks.json").write_text(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
