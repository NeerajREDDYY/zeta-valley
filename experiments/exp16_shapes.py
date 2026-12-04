"""Experiment 16, step 5: the shape test (which cut-off shape gives the smallest error), redone.

    PYTHONPATH=src:experiments .venv/bin/python experiments/exp16_shapes.py

Family: weight 1 for ln n <= a ln X, then linear in ln n down to 0 at n = X (a = 1 sharp cut,
a = 1/2 Gonek's taper with parameter sqrt(X), a = 0 triangle).
Windows: 10000 zeros from zero number 10^6 (X = 10^4, 10^6, 10^8) and 2000 zeros from zero number
10^10 (X = 10^4, 10^6, 10^7, 10^8). For every (window, X, a):
    measured     rms and median of |error| of the prime sum over all zeros, block-bootstrap errors
    RMT          direct random-matrix prediction at the same a and the same u_max (rmt.json)
    recipe       the same weight applied to the true zeros of the window (from collapse.json),
                 compared with the prime sum on the same (central 70%) zeros
    gain         rms(a) / rms(sharp) with a paired bootstrap error; the same from the random-matrix samples
Needs rmt.json, rmt_samples.npy, collapse.json, window_*.npz.   Output: results/exp16/shapes.json
"""

from __future__ import annotations

import json

import numpy as np

import exp16_common as c
from exp16_collapse import NEW_X, new_window

RMT = json.loads((c.OUT / "rmt.json").read_text())
COLL = json.loads((c.OUT / "collapse.json").read_text())


def main():
    st = np.load(c.OUT / "rmt_samples.npy")
    keys = list(RMT["cuts"].keys())
    res = {"cases": [], "block_size_check": []}
    for label, Xs in NEW_X.items():
        w = new_window(label)
        n = len(w["zero"])
        inv = float(np.mean(1 / np.log(w["zero"] / (2 * np.pi))))
        for X in Xs:
            u = np.log(X) * inv
            E = {a: (w[f"sharp_{X:g}_8"] if a == 1 else w[f"fam_{X:g}_{a:g}"]) for a in c.A_GRID}
            u_sharp = np.log(c.effective_cut(X)) * inv
            idx = {a: keys.index(f"{a:g}|{c.ukey(u_sharp if a == 1 else u)}") for a in c.A_GRID}
            tot = st.sum(axis=0)
            loo = tot[None] - st
            ns = st.shape[0]
            rows = []
            for a in c.A_GRID:
                e = E[a]
                v, se = c.boot_stat(lambda ix: [c.rms(e[ix]), c.med(e[ix]), c.rms(e[ix]) / c.rms(E[1.0][ix])], n)
                r = RMT["cuts"][keys[idx[a]]]
                g = np.sqrt(tot[idx[a], 1] / tot[idx[a], 0] / (tot[idx[1.0], 1] / tot[idx[1.0], 0]))
                gl = np.sqrt(loo[:, idx[a], 1] / loo[:, idx[a], 0] / (loo[:, idx[1.0], 1] / loo[:, idx[1.0], 0]))
                g_se = float(np.sqrt((ns - 1) / ns * ((gl - gl.mean()) ** 2).sum()))
                name = f"sharp {c.largest_prime_power(X)}" if a == 1 else f"a={a:g} X={X:g}"
                col = next(q for q in COLL["high"] if q["window"] == label and q["source"] == "exp16" and q["cut"] == name)
                rows.append({"a": a, "rms": v[0], "rms_se": se[0], "median": v[1], "median_se": se[1], "gain": v[2], "gain_se": se[2],
                             "rmt_rms": r["rms"], "rmt_rms_se": r["rms_se"], "rmt_median": r["median"], "rmt_median_se": r["median_se"],
                             "rmt_gain": float(g), "rmt_gain_se": g_se,
                             "ratio_rmt": v[0] / r["rms"], "ratio_rmt_se": float(np.hypot(se[0] / r["rms"], v[0] * r["rms_se"] / r["rms"] ** 2)),
                             "ratio_rmt_median": v[1] / r["median"], "ratio_rmt_median_se": float(np.hypot(se[1] / r["median"], v[1] * r["median_se"] / r["median"] ** 2)),
                             "ratio_recipe": col["ratio_recipe"], "ratio_recipe_se": col["ratio_recipe_se"],
                             "ratio_recipe_median": col["ratio_recipe_median"], "ratio_recipe_median_se": col["ratio_recipe_median_se"],
                             "correlation_with_recipe": col["correlation"], "no_crossing": int(np.isnan(e).sum()),
                             "largest_abs_error": float(np.nanmax(np.abs(e)))})
            best = min(rows, key=lambda q: q["rms"])
            best_rmt = min(rows, key=lambda q: q["rmt_rms"])
            res["cases"].append({"window": label, "zeros": n, "X": X, "u_max": u, "rows": rows,
                                 "best_a_measured": best["a"], "best_a_rmt": best_rmt["a"],
                                 "best_a_measured_median": min(rows, key=lambda q: q["median"])["a"],
                                 "best_a_rmt_median": min(rows, key=lambda q: q["rmt_median"])["a"]})
            print(f"\nwindow {label} ({n} zeros), X = {X:g}, u_max = {u:.3f}: best a measured {best['a']:g}, random matrices {best_rmt['a']:g}")
            print("     a     rms     +-      RMT     +-     ratio  +-    | median   RMT med  ratio  +-    | rms/sharp +-    RMT     +-    | to recipe +-   corr  | largest")
            for q in rows:
                print(f"  {q['a']:5.3f}  {q['rms']:.5f} {q['rms_se']:.5f} {q['rmt_rms']:.5f} {q['rmt_rms_se']:.5f}  {q['ratio_rmt']:.3f} {q['ratio_rmt_se']:.3f}  | "
                      f"{q['median']:.5f} {q['rmt_median']:.5f}  {q['ratio_rmt_median']:.3f} {q['ratio_rmt_median_se']:.3f}  |  {q['gain']:.3f} {q['gain_se']:.3f}   {q['rmt_gain']:.3f} {q['rmt_gain_se']:.3f}  |  "
                      f"{q['ratio_recipe']:.3f} {q['ratio_recipe_se']:.3f}  {q['correlation_with_recipe']:.3f} | {q['largest_abs_error']:.3f}")
    # does the bootstrap error depend on the block length?
    w = new_window("1e6")
    for key in ("sharp_10000_8", "sharp_1e+06_8", "fam_1e+06_0.25"):
        e = w[key]
        row = {"column": key}
        for block in (1, 5, 25, 100, 400):
            v, se = c.boot_stat(lambda ix: c.rms(e[ix]), len(e), block=block)
            row[f"block_{block}"] = float(se / v)
        # scatter of the rms between the ten consecutive blocks of 1000 zeros
        parts = np.array([c.rms(e[i:i + 1000]) for i in range(0, len(e), 1000)])
        row["scatter_between_blocks_of_1000"] = float(parts.std(ddof=1) / parts.mean())
        res["block_size_check"].append(row)
        print("\nrelative bootstrap error of the rms,", key, {k: round(v, 4) for k, v in row.items() if k != "column"})
    (c.OUT / "shapes.json").write_text(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
