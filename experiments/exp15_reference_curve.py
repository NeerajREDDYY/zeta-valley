"""Experiment 15, reference curve used in all tables: the random-matrix curve of experiment 13.

Experiment 13 (results/exp13/summary.json) gives the random-matrix error curve from 200 samples of 8000
GUE levels (statistical error about 0.1 %, crossing refined, so no grid bias), but only at 24 values of u.
The curve of experiments/exp15_gue_curve.py (48 samples of 2000 levels, recipe of experiment 6c) has 75
values of u and errors of 0.25 to 0.5 %.

Here the two are combined: at the 19 values of u between 0.1 and 3 that both have, the ratio
c = E(exp 13) / E(exp 15 samples) is formed; it is interpolated linearly in ln u and multiplies the fine
curve. So the reference curve goes exactly through the values of experiment 13, and between them it has
the shape measured here. For u >= 1 the result is compared with the closed formula of experiment 13,
E_lin(u) sqrt(1 + c/u), c = -0.05317, at every value of u (a check of the interpolation).

    PYTHONPATH=src .venv/bin/python experiments/exp15_reference_curve.py

Output: results/exp15/reference_curve.json
"""

from __future__ import annotations

import json

import numpy as np

from zv import RESULTS, rmt_curve

OUT = RESULTS / "exp15"
PAIR_C = -0.05317  # close-pair coefficient of experiment 13 (results/exp13/NOTES.md, 1.6)


def main():
    g = json.loads((OUT / "gue_curve.json").read_text())
    u_fine, e_fine, rel_fine = np.array(g["u"]), np.array(g["rms_error"]), np.array(g["relative_standard_error"])
    table = json.loads((RESULTS / "exp13" / "summary.json").read_text())["final_table"]
    nodes = []
    for row in table:
        hit = np.nonzero(np.abs(u_fine - row["u"]) < 1e-6)[0]
        if len(hit) == 1 and 0.1 - 1e-9 <= row["u"] <= 3.0 + 1e-9:
            i = int(hit[0])
            nodes.append({"u": row["u"], "exp13": row["E_mc"], "exp13_err": row["E_mc_err"], "exp15_samples": float(e_fine[i]),
                          "exp15_rel_err": float(rel_fine[i]), "ratio": row["E_mc"] / float(e_fine[i])})
    u_n = np.array([n["u"] for n in nodes])
    c_n = np.array([n["ratio"] for n in nodes])
    c_fine = np.exp(np.interp(np.log(u_fine), np.log(u_n), np.log(c_n)))  # constant outside [0.1, 3]
    e_ref = e_fine * c_fine
    print(f"{len(nodes)} common values of u; exp13 / exp15-samples between {c_n.min():.4f} and {c_n.max():.4f}, "
          f"mean {c_n.mean():.4f}, rms deviation from 1: {np.sqrt(np.mean((c_n - 1) ** 2)):.4f}")
    for n in nodes:
        print(f"   u = {n['u']:.2f}: exp13 {n['exp13']:.6f} +- {n['exp13_err']:.6f}   exp15 samples {n['exp15_samples']:.6f} "
              f"(+- {100 * n['exp15_rel_err']:.2f} %)   ratio {n['ratio']:.4f}")
    check = []
    for u, e in zip(u_fine, e_ref):
        if 1.0 - 1e-9 <= u <= 3.0 + 1e-9:
            f = float(np.ravel(rmt_curve.E_lin_sharp(float(u)))[0] * np.sqrt(1 + PAIR_C / u))
            check.append({"u": float(u), "reference": float(e), "formula": f, "ratio": float(e / f)})
    r = np.array([c["ratio"] for c in check])
    print(f"u >= 1: reference curve / corrected formula of exp13 at {len(check)} values of u: between {r.min():.4f} and {r.max():.4f}, "
          f"mean {r.mean():.4f}")
    for c in check:
        print(f"   u = {c['u']:.4f}: reference {c['reference']:.6f}   formula {c['formula']:.6f}   ratio {c['ratio']:.4f}")
    result = {"source": "experiment 13 Monte Carlo (200 x 8000 GUE levels) at the common values of u; shape in between from "
                        "results/exp15/gue_curve.json", "u": u_fine.tolist(), "rms_error": e_ref.tolist(),
              "correction_factor": c_fine.tolist(), "nodes": nodes, "check_against_formula": check,
              "formula_ratio_min": float(r.min()), "formula_ratio_max": float(r.max())}
    (OUT / "reference_curve.json").write_text(json.dumps(result, indent=1))


if __name__ == "__main__":
    main()
