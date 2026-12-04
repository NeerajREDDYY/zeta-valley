"""Experiment 12, part B: the residual R = (true wiggle) - (first-order law) of the stored valleys,
and how much of it the second-order formula explains.

Uses the valleys of Experiment 7 (results/exp7/valley_<kind>_<N>_<seed>.npz).

    W_true = V - V_smooth
    W1     = sum_n 2 delta_n sin(theta_n)                       plain first-order law
    W1u    = d/dx sum_n delta_n g_n(x)                          uniform first-order law
    W2     = d/dx sum_n d_n g_n(x),  d_n = sum_l F(n,l) delta_l^2 / (2 (E_l - E_n))
    R      = W_true - W1,     prediction for R:  W2 + (W1u - W1)

For gue the level shifts have a large slow part. It is put into the reference (levels E_n + slow_n,
valley V_smooth + first-order slow part), and the fast part is treated as above ("split").
The plain numbers (no split) are also stored for gue.

    PYTHONPATH=src NUMBA_NUM_THREADS=4 .venv/bin/python experiments/exp12b_residual.py KIND N [split omega_c]

Outputs: results/exp12/residual_<kind>_<N>[_split].json and fields_<kind>_<N>[_split].npz
"""

from __future__ import annotations

import json
import sys
import time

import numpy as np
from scipy.ndimage import gaussian_filter1d

from zv import RESULTS
from zv import second_order as so

OUT = RESULTS / "exp12"
SRC = RESULTS / "exp7"
BLURS = [0.0, 0.05, 0.1, 0.2]
SEED = {"zeros": 0, "transplant": 0, "gue": 1, "picket": 0}


def rms(y):
    return float(np.sqrt(np.mean(np.asarray(y) ** 2)))


def corr(a, b):
    return float(np.corrcoef(a, b)[0, 1]) if np.std(a) > 0 and np.std(b) > 0 else float("nan")


def share_ms(pred, true):
    return float(1.0 - np.sum((pred - true) ** 2) / np.sum(true**2))


def share_var(pred, true):
    return float(1.0 - np.sum((pred - true) ** 2) / np.sum((true - true.mean()) ** 2))


def main():
    kind, N = sys.argv[1], int(sys.argv[2])
    split = len(sys.argv) > 3 and sys.argv[3] == "split"
    omega_c = float(sys.argv[4]) if len(sys.argv) > 4 else 0.25
    seed = int(SEED[kind])
    tag = f"{kind}_{N}" + ("_split" if split else "")
    t0 = time.time()
    d = np.load(SRC / f"valley_{kind}_{N}_{seed}.npz")
    meta = json.loads(str(d["meta"]))
    x, Vs, levels = d["x"], d["V_smooth"], d["levels"]
    W_true = d["V"] - Vs
    dx = float(x[1] - x[0])
    assert abs(x[0]) < 1e-12 and np.allclose(np.diff(x), dx)
    x_turn = meta["x_turn"]
    i_hi = int(np.searchsorted(x, 0.85 * x_turn))
    E_s = so.smooth_levels(N)
    delta_raw = levels - E_s
    count = np.arange(1, N + 1) - 0.5

    if split:
        slow, delta = so.split_slow_fast(delta_raw, E_s, omega_c)
        E_ref = E_s + slow
        W_slow = so.uniform_law(E_s, slow, Vs, dx)  # first-order (classical) effect of the slow part, whole grid
        V_ref = np.maximum.accumulate(Vs + W_slow) + 1e-9 * np.arange(len(Vs))
    else:
        # a constant shift of all levels is an exact symmetry (valley + constant): it goes into the reference
        c = float(delta_raw.mean())
        slow, delta, E_ref, V_ref, W_slow = np.full(N, c), delta_raw - c, E_s + c, Vs + c, np.full(len(Vs), c)
        c_count, E_c, V0c = so.count_offset_reference(levels)
        if abs(c_count) > 0.02:
            # constant offset of the level COUNT (transplant: +0.15 levels): reference = Wu-Sprung valley with moved bottom
            from zv import smooth

            V_ref = smooth.V_of_x_fast(np.maximum(x, 1e-12), V0=V0c)
            slow, delta, E_ref, W_slow = E_c - E_s, levels - E_c, E_c, V_ref - Vs
            print(f"{tag}: constant offset of the level count {c_count:+.4f} put into the reference (bottom {V0c:.4f})", flush=True)
    print(f"{tag}: {len(x)} grid points, rms shift raw {delta_raw.std():.3f}, slow {slow.std():.3f}, fast {delta.std():.3f}", flush=True)

    t = time.time()
    W1 = so.wave_sums(E_ref, delta, V_ref, dx, count=count)[:i_hi] + W_slow[:i_hi]
    print(f"  plain law in {time.time() - t:.0f} s", flush=True)
    d_F = so.repulsion_shift(delta, E_ref, orbit_fraction=True)
    d_H = so.repulsion_shift(delta, E_ref, orbit_fraction=False)
    t = time.time()
    U = so.uniform_law(E_ref, np.vstack([delta, d_F]), V_ref, dx, i_lo=0, i_hi=i_hi, count=count)
    W1u, W2 = U[0] + W_slow[:i_hi], U[1]
    print(f"  uniform law and second order in {time.time() - t:.0f} s", flush=True)
    xs, W_true = x[:i_hi], W_true[:i_hi]
    R = W_true - W1
    pred = W2 + (W1u - W1)

    summary = {"kind": kind, "N": N, "split": split, "omega_c": omega_c if split else None, "x_turn": x_turn, "dx": dx,
               "rms_shift_raw": float(delta_raw.std()), "mean_shift_raw": float(delta_raw.mean()), "rms_shift_slow": float(slow.std()), "rms_shift_fast": float(delta.std()),
               "rms_shift_times_density": float(np.std(delta * so.level_density(E_s))),
               "rms_d": float(d_F.std()), "mean_d_first_20_levels": float(d_F[:20].mean()), "mean_d_H_first_20_levels": float(d_H[:20].mean()),
               "sum_delta2_over_2E": float(np.sum(delta**2 / (2 * E_ref)))}
    windows = [("abs", lo, hi) for lo, hi in ((2.0, 10.0), (10.0, 30.0), (30.0, 60.0), (20.0, 40.0)) if hi <= 0.8 * x_turn]
    windows.append(("rel", 0.1 * x_turn, 0.5 * x_turn))
    rows = []
    for wtype, lo, hi in windows:
        sel = (xs >= lo) & (xs <= hi)
        for sig in BLURS:
            f = (lambda y: y[sel]) if sig == 0 else (lambda y: gaussian_filter1d(y, sig / dx, mode="nearest")[sel])
            w, w1, w1u, w2, r, p = (f(y) for y in (W_true, W1, W1u, W2, R, pred))
            row = {"window": wtype, "x_from": float(lo), "x_to": float(hi), "blur": sig,
                   "rms_W": rms(w - w.mean()), "mean_W": float(w.mean()),
                   "first_order_plain": {"corr": corr(w, w1), "share_var": share_var(w1, w)},
                   "first_order_uniform": {"corr": corr(w, w1u), "share_var": share_var(w1u, w)},
                   "with_second_order": {"corr": corr(w, w1u + w2), "share_var": share_var(w1u + w2, w), "share_ms": share_ms(w1u + w2, w)},
                   "rms_R": rms(r), "mean_R": float(r.mean()), "rms_R_over_rms_W": rms(r) / rms(w - w.mean()),
                   "rms_R_uniform": rms(w - w1u), "mean_W2_formula": float(w2.mean()), "rms_W2_formula": rms(w2),
                   "R_explained": {"corr": corr(r, p), "corr_W2_only": corr(r, w2), "share_ms": share_ms(p, r), "share_var": share_var(p, r), "rms_after": rms(r - p),
                                   "rms_reduction_percent": 100 * (1 - rms(r - p) / rms(r))}}
            rows.append(row)
            if sig in (0.0, 0.05, 0.2):
                print(f"  x {lo:6.1f}-{hi:6.1f} blur {sig:4.2f}: rms W {row['rms_W']:7.3f} R {row['rms_R']:6.3f} ({100 * row['rms_R_over_rms_W']:5.1f}%) mean R {row['mean_R']:+.3f} (formula {row['mean_W2_formula']:+.3f}) | "
                      f"first order share plain {row['first_order_plain']['share_var']:.3f} uniform {row['first_order_uniform']['share_var']:.3f} with 2nd {row['with_second_order']['share_var']:.3f} | "
                      f"R explained: corr {row['R_explained']['corr']:.3f} share {row['R_explained']['share_ms']:.3f} rms after {row['R_explained']['rms_after']:.3f}", flush=True)
    summary["rows"] = rows

    # where in the valley does R live? profile in ten bins of x / x_turn
    profile = []
    edges = np.linspace(0.02, 0.85, 11)
    for sig in (0.0, 0.05):
        f = (lambda y: y) if sig == 0 else (lambda y: gaussian_filter1d(y, sig / dx, mode="nearest"))
        w, r, p = f(W_true), f(R), f(pred)
        for a, b in zip(edges[:-1], edges[1:]):
            sel = (xs >= a * x_turn) & (xs < b * x_turn)
            if sel.sum() < 10:
                continue
            profile.append({"blur": sig, "x_over_xturn_from": float(a), "x_over_xturn_to": float(b), "rms_W": rms(w[sel] - w[sel].mean()), "rms_R": rms(r[sel]),
                            "mean_R": float(r[sel].mean()), "rms_R_after_second_order": rms((r - p)[sel]), "corr": corr(r[sel], p[sel])})
    summary["profile"] = profile
    summary["seconds"] = time.time() - t0
    (OUT / f"residual_{tag}.json").write_text(json.dumps(summary, indent=1))
    f32 = lambda y: np.asarray(y, dtype=np.float32)  # noqa: E731
    np.savez_compressed(OUT / f"fields_{tag}.npz", dx=dx, x_turn=x_turn, top_level=meta["top_level"], W_true=f32(W_true), W1_plain=f32(W1), W1_uniform=f32(W1u), W2=f32(W2),
                        V_smooth=Vs[:i_hi], delta=delta, slow=slow, d_F=d_F, d_H=d_H, E_ref=E_ref)
    print("  profile (blur 0): " + "  ".join(f"{q['x_over_xturn_from']:.2f}:{q['rms_R'] / q['rms_W']:.2f}" for q in profile if q["blur"] == 0.0), flush=True)
    print(f"{tag}: done in {time.time() - t0:.0f} s", flush=True)


if __name__ == "__main__":
    main()
