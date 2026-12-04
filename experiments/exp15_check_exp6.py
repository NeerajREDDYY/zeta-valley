"""Experiment 15, check: the new pipeline against the zeta windows of experiment 6.

    PYTHONPATH=src .venv/bin/python experiments/exp15_check_exp6.py

results/exp6/predictions_<window>.npz hold, for the windows "1001-2000" and "1e4", the positions predicted
with the sharp prime sum for the cut-offs of experiment 6. The same zeros are in results/exp15/pred/zeta.npz.
A sharp sum is the same for all cut-offs between two prime powers, so the cut-offs 2, 3, 5, 7, 11, 13,
20 (= 19 here), 30 (= 29), 50 (= 49) can be compared zero by zero.

Output: results/exp15/check_exp6.json
"""

from __future__ import annotations

import json

import numpy as np

from zv import RESULTS
from zv import primesum as ps

OUT = RESULTS / "exp15"
PAIRS = [(2, 2), (3, 3), (5, 5), (7, 7), (11, 11), (13, 13), (20, 19), (30, 29), (50, 49)]


def main():
    d = np.load(OUT / "pred" / "zeta.npz")
    result = {}
    for window in ("1001-2000", "1e4"):
        old = np.load(RESULTS / "exp6" / f"predictions_{window}.npz")
        n = old["n"].astype(int)
        rows = n - 1
        assert np.abs(d["zero"][rows] - old["zero"]).max() < 1e-6
        gap_old = ps.mean_spacing(old["zero"])
        out = []
        for x_old, x_new in PAIRS:
            c = int(np.nonzero(d["cut_last"] == x_new)[0][0])
            e_old = (old[f"sharp_{x_old}"] - old["zero"]) / gap_old
            e_new = d["err"][rows, c]
            ok = np.isfinite(e_old) & np.isfinite(e_new)
            out.append({"X_exp6": x_old, "X_here": x_new, "rms_exp6": float(np.sqrt(np.mean(e_old[ok] ** 2))),
                        "rms_here": float(np.sqrt(np.mean(e_new[ok] ** 2))), "largest_difference_in_gaps": float(np.abs(e_old[ok] - e_new[ok]).max()),
                        "zeros_compared": int(ok.sum())})
            print(f"window {window}: X = {x_old:3d}: rms error exp6 {out[-1]['rms_exp6']:.5f}, here {out[-1]['rms_here']:.5f}; "
                  f"largest difference zero by zero {out[-1]['largest_difference_in_gaps']:.1e} gaps ({ok.sum()} zeros)")
        result[window] = out
    # part 2: the high windows of experiment 6 (zeta near zero 10^5 ... 10^10) against the finer curve of experiment 15
    from zv import lfun

    g = json.loads((OUT / "reference_curve.json").read_text())
    curve = lfun.curve_fn(g["u"], g["rms_error"])
    n_all, _, _ = ps.prime_power_terms(10**7)
    edges = np.array([0.1, 0.2, 0.3, 0.45, 0.6, 0.8, 1.0, 1.3, 1.6, 2.0])
    result["high_windows"] = {}
    print("\nzeta at great height (prediction files of experiment 6, sharp sum), ratio to the reference curve (experiment 13 values)")
    for window in ("1e4", "1e5", "1e6", "1e8", "1e10"):
        old = np.load(RESULTS / "exp6" / f"predictions_{window}.npz")
        zero = old["zero"]
        cuts = sorted(int(k.split("_")[1]) for k in old.files if k.startswith("sharp_"))
        pos = np.array([np.searchsorted(n_all, c, side="right") for c in cuts])
        last = np.sqrt(n_all[pos - 1].astype(float) * n_all[np.minimum(pos, len(n_all) - 1)].astype(float))  # X* of the paper
        Lw = np.log(zero / (2 * np.pi))
        err = np.stack([(old[f"sharp_{c}"] - zero) * Lw / (2 * np.pi) for c in cuts], axis=1)
        u = np.log(last.astype(float))[None, :] / Lw[:, None]
        t = lfun.bin_ratios(err, u, curve, edges=edges, min_points=200)
        result["high_windows"][window] = {"L_mean": float(Lw.mean()), "zeros": int(len(zero)), "bins": t}
        print(f"  window {window}: {len(zero)} zeros, L = ln(t / 2 pi) = {Lw.mean():.2f}")
        for b in t:
            print(f"     u {b['u_lo']:.2f}-{b['u_hi']:.2f}: ratio {b['ratio']:.3f} +- {b['ratio_err']:.3f}   ({b['points']} points)")
    # part 3: the new zero lists against the lists of experiment 4 (heights below 790)
    result["zeros_against_exp4"] = {}
    print("\nnew zero lists against the lists of experiment 4 (real characters mod 3, 4, 5, heights below 790)")
    for name in ("chi3", "chi4", "chi5"):
        new = OUT / "zeros" / f"{name}.npz"
        if not new.exists():
            continue
        z_new = np.load(new)["zeros"]
        z_old = np.array(json.loads((RESULTS / "exp4" / "zeros" / f"{name}.json").read_text())["online"])
        k = int(np.searchsorted(z_new, z_old[-1] + 1e-6))
        same = k == len(z_old)
        diff = float(np.abs(z_new[:k] - z_old).max()) if same else float("nan")
        result["zeros_against_exp4"][name] = {"zeros": len(z_old), "same_number": bool(same), "largest_difference": diff}
        print(f"  {name}: {len(z_old)} zeros in experiment 4, {k} here below the same height; largest difference {diff:.1e}")
    (OUT / "check_exp6.json").write_text(json.dumps(result, indent=1))


if __name__ == "__main__":
    main()
