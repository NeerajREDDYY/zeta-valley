"""Experiment 28, step 6: compare our numbers with two public tables.

    PYTHONPATH=src:experiments ./.venv/bin/python experiments/exp28_public.py

The public numbers below are copied from writeup/lit_update_dec24.md (sections 3.3 and 3.4), which quotes
  (1) M. Osman, GitHub report of 14 August 2026: C = |error of the first zero| / lowest eigenvalue, even state,
      at (c, N) = (13, 100), (17, 100), (19, 120), (23, 120);
  (2) rStation paper 80, table "actual / (3.2)": the ratio of the true error of a zero to the simple estimate
      L mu_1 / (gamma F'(gamma)^2), at u = 0.4, 1.0, 1.4, 1.58, 1.65, where u = gamma / (2 pi d) = 2 x.
      In our letters this ratio is C_k (our C_k = I_k + T_k; paper 80 calls the two parts "lambda I_k" and "S_k").
We did not read the two sources ourselves. Everything on our side comes from results/exp28/runs/.

Needs the runs zeros_c13_N100, zeros_c17_N100, zeros_c19_N120, zeros_c23_N120 (exp28_ground.py and exp28_zeros.py).
Writes results/exp28/public_compare.json.
"""
from __future__ import annotations

import json
import math
import os

import numpy as np
from flint import arb, ctx

import exp28_common as cm

RUNS = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "results", "exp28", "runs")
OUT = os.path.join(os.path.dirname(RUNS), "public_compare.json")

OSMAN = {(13, 100): 7005.193, (17, 100): 8052.033, (19, 120): 8441.326, (23, 120): 9097.646}
PAPER80_U = [0.4, 1.0, 1.4, 1.58, 1.65]
PAPER80_RATIO = [1.04, 1.18, 1.47, 1.77, 2.0]
CONVERGED = {5: 240, 8: 240, 13: 240, 20: 240, 30: 280, 40: 400, 50: 520}


def load(c, N):
    return json.load(open(os.path.join(RUNS, "zeros_c%d_N%d.json" % (c, N))))


def first_zero(c, N):
    ctx.prec = 2048
    d = load(c, N)
    r = d["rows"][0]
    eps = arb(d["eps"])
    delta = arb(r["delta"])
    z = arb(r["z"])
    f1 = arb(r["F1"])
    ratio = delta / eps
    return {"c": c, "N": N, "eps": float(eps), "delta_1": float(delta), "delta_1_over_eps": float(ratio),
            "C_1": float(arb(r["C_meas"])), "z_F1_squared": float(z * f1 * f1),
            "C_1_over_z_F1_squared": float(arb(r["C_meas"]) / (z * f1 * f1))}


def main():
    res = {"source_of_public_numbers": "writeup/lit_update_dec24.md, sections 3.3 and 3.4 (we did not read the sources ourselves)"}
    print("=" * 100)
    print("PUBLIC 1. Osman's table: C = |error of the first zero| / lowest eigenvalue (even state)")
    print("=" * 100)
    print("   c     N     eps (ours)       z1 - gamma1 (ours)   ratio (ours)     Osman        ours/Osman - 1")
    rows = []
    for (c, N), pub in OSMAN.items():
        f = first_zero(c, N)
        f["osman"] = pub
        f["ours_over_osman_minus_1"] = f["delta_1_over_eps"] / pub - 1
        rows.append(f)
        print("  %3d   %3d    %.6e     %.6e         %.4f      %.3f     %+.2e" % (
            c, N, f["eps"], f["delta_1"], f["delta_1_over_eps"], pub, f["ours_over_osman_minus_1"]))
    res["osman"] = rows
    print("   The same ratio at c = 13 for other matrix sizes (it is C_1 / (z_1 F'(z_1)^2); C_1 is our constant):")
    print("     N     ratio (ours)    C_1            z_1 F'(z_1)^2")
    rows = []
    for N in (40, 60, 90, 100, 120, 240, 480):
        f = first_zero(13, N)
        rows.append(f)
        print("    %3d    %.4f      %.9f    %.6e" % (N, f["delta_1_over_eps"], f["C_1"], f["z_F1_squared"]))
    res["osman_ratio_c13_other_sizes"] = rows
    print("   The same ratio at the converged sizes of the other cut-offs:")
    rows = []
    for c, N in ((5, 240), (8, 240), (20, 240), (30, 280), (40, 400), (50, 520)):
        f = first_zero(c, N)
        rows.append(f)
        print("    c = %2d  N = %3d   ratio %.4f    C_1 %.9f" % (c, N, f["delta_1_over_eps"], f["C_1"]))
    res["osman_ratio_other_cutoffs"] = rows

    print()
    print("=" * 100)
    print("PUBLIC 2. rStation paper 80, table 'actual / (3.2)' at u = 2x; in our letters this is C_k = I_k + T_k")
    print("          (paper 80: real odd Dirichlet characters, effective cut-off d; ours: zeta, cut-off c)")
    print("=" * 100)
    xs = [u / 2 for u in PAPER80_U]
    out = {"u": PAPER80_U, "x": xs, "paper80_actual_over_3_2": PAPER80_RATIO, "ours": {}}
    print("    u      x       paper 80   " + "".join("c=%-9d" % c for c in CONVERGED) + "  (our C_k, interpolated in the zeros)")
    tab = {}
    for c, N in CONVERGED.items():
        d = load(c, N)
        edge = d["edge_4pic"]
        rr = [r for r in d["rows"] if float(r["gamma"]) < edge]
        x = np.array([float(r["z"]) / edge for r in rr])
        C = np.array([float(r["C_meas"]) for r in rr])
        I = np.array([float(r["I"]) for r in rr])
        Cx = np.array([float(r["C_exact"]) for r in rr])
        def at(v, y):
            # value at x = v, by straight-line interpolation between the two neighbouring zeros; NaN outside the range
            return float(np.interp(v, x, y)) if x[0] <= v <= x[-1] else float("nan")

        tab[c] = {"C": [at(v, C) for v in xs], "I": [at(v, I) for v in xs], "T": [at(v, Cx - I) for v in xs],
                  "C_exact_over_C_meas_minus_1": [at(v, Cx / C - 1) for v in xs]}
        out["ours"][str(c)] = tab[c]
    for i, (u, xv, p) in enumerate(zip(PAPER80_U, xs, PAPER80_RATIO)):
        print("   %.2f   %.3f    %.2f       " % (u, xv, p) + "".join("%-11.4f" % tab[c]["C"][i] for c in CONVERGED))
    print("   our integral part I_k at the same places (paper 80 takes this part as 1 'to within 0.5%'):")
    for i, (u, xv) in enumerate(zip(PAPER80_U, xs)):
        print("   %.2f   %.3f               " % (u, xv) + "".join("%-11.6f" % tab[c]["I"][i] for c in CONVERGED))
    print("   our C_exact / C_meas - 1 at the same places (paper 80: its formula (3.2') 'matches to 0.3%' for u in [0.4, 1.58]):")
    for i, (u, xv) in enumerate(zip(PAPER80_U, xs)):
        print("   %.2f   %.3f               " % (u, xv) + "".join("%-+11.1e" % tab[c]["C_exact_over_C_meas_minus_1"][i] for c in CONVERGED))
    res["paper80"] = out
    with open(OUT, "w") as f:
        json.dump(res, f, indent=1)
    print("written", OUT)


if __name__ == "__main__":
    main()
