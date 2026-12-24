"""Experiment 28, step 5: what is left after the first-order correction with the exact C_k.

    PYTHONPATH=src:experiments ./.venv/bin/python experiments/exp28_second_order.py 13:240 30:280

The identity of the report is exact in the form
    2 z_k^2 F(gamma_k)^2 / (eps (z_k^2 - gamma_k^2)) = I_k + T_k = C_k        (C_exact).
The correction formula  z_k - eps C_k / (z_k F'(z_k)^2)  uses F(gamma_k) = -F'(z_k) delta_k, which
is only the first term of a Taylor series. So even with the exact C_k an error is left:

    e2 = delta_k - eps C_exact / (z_k F'(z_k)^2)      predicted:  delta_k^2 (F''/F' - 1/(2 z_k)).

Here e2 is computed at the full working precision (it is far below the 40 digits stored by
exp28_zeros.py) and compared with the prediction.
Output: results/exp28/runs/second_c<c>_N<N>.json
"""
from __future__ import annotations

import json
import math
import sys

from flint import arb, ctx

import exp28_common as cm


def run(c: int, N: int):
    G = cm.Ground(c, N)
    d = json.load(open(cm.RUNS / ("zeros_c%d_N%d.json" % (c, N))))
    edge = 4 * math.pi * c
    rows = []
    for r in d["rows"]:
        g, z = arb(r["gamma"]), arb(r["z"])
        if float(g.mid()) > edge:
            break
        delta = z - g
        f1, f2 = G.F_d1_d2_at_zero(z)
        fg = G.F(g)
        c_exact = 2 * z * z * fg * fg / (G.eps * (z * z - g * g))
        e2 = delta - G.eps * c_exact / (z * f1 * f1)
        pred = delta * delta * (f2 / f1 - 1 / (2 * z))
        rows.append({"k": r["k"], "gamma": float(g.mid()), "delta": cm.s40(delta), "e2": cm.s40(e2), "e2_predicted": cm.s40(pred),
                     "e2_over_predicted": float((e2 / pred).mid()), "e2_rel_radius": cm.rel_radius(e2),
                     "digits_before": -float(abs(delta).log().mid()) / math.log(10),
                     "digits_after": -float(abs(e2).log().mid()) / math.log(10)})
    (cm.RUNS / ("second_c%d_N%d.json" % (c, N))).write_text(json.dumps({"cutoff": c, "N": N, "prec_bits": G.prec, "rows": rows}))
    sel = [rows[0], rows[len(rows) // 2], rows[-1]]
    print("c=%d N=%d: %d zeros; e2/predicted at the first, middle, last zero: %s; digits before -> after: %s" % (
        c, N, len(rows), ", ".join("%.6f" % r["e2_over_predicted"] for r in sel),
        "; ".join("%.1f -> %.1f" % (r["digits_before"], r["digits_after"]) for r in sel)), flush=True)


def main():
    for a in sys.argv[1:]:
        v = a.split(":")
        run(int(v[0]), int(v[1]))


if __name__ == "__main__":
    main()
