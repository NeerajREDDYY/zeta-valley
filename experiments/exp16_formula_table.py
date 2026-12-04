"""Experiment 16, step 8: one table with the random-matrix curve from three sources.

    PYTHONPATH=src:experiments .venv/bin/python experiments/exp16_formula_table.py

Columns: the simulation of this experiment (rmt.json: GUE, 240 x 2000 levels), the simulation of
experiment 13 (results/exp13/summary.json: GUE, 200 x 8000 levels), the linear-response formula
E_lin(u) of experiment 13 (zv.rmt_curve.E_lin_sharp), the same with the close-pair correction
sqrt(1 + c/u), c = -0.05317 (u >= 1 only), and the limit 1 / (4 sqrt(3) pi u^2).

Output: results/exp16/formula_table.json and the printed table.
"""

from __future__ import annotations

import json

import numpy as np

from zv import RESULTS
from zv import rmt_curve as rc

import exp16_common as c

C_PAIR = -0.05317
LIMIT = 1 / (4 * np.sqrt(3) * np.pi)


def main():
    rmt = json.loads((c.OUT / "rmt.json").read_text())["cuts"]
    e13 = {round(r["u"], 3): r for r in json.loads((RESULTS / "exp13" / "summary.json").read_text())["final_table"]}
    rows = []
    print("    u     this exp.   +-        exp. 13    +-        E_lin      corrected   limit      this/corrected  this/limit")
    for u in [0.1, 0.25, 0.5, 0.75, 1.0, 1.5, 2.0, 3.0, 4.0, 5.0, 6.0, 8.0, 10.0, 12.0, 16.0]:
        r = rmt[f"1|{c.ukey(u)}"]
        lin = float(np.atleast_1d(rc.E_lin_sharp(np.array([u])))[0])
        corr = lin * np.sqrt(1 + C_PAIR / u) if u >= 1 else None
        o = e13.get(round(u, 3))
        row = {"u": u, "E_exp16": r["rms"], "E_exp16_se": r["rms_se"], "E_exp13": o["E_mc"] if o else None,
               "E_exp13_se": o["E_mc_err"] if o else None, "E_lin": lin, "E_corrected": corr, "limit": LIMIT / u**2}
        rows.append(row)
        print(f"  {u:5.2f}  {r['rms']:.6f}  {r['rms_se']:.6f}  " + (f"{o['E_mc']:.6f}  {o['E_mc_err']:.6f}" if o else "    --        --   ")
              + f"  {lin:.6f}  " + (f"{corr:.6f}" if corr else "   --   ") + f"  {LIMIT / u**2:.6f}  "
              + (f"   {r['rms'] / corr:.4f}" if corr else "      --") + f"        {r['rms'] / (LIMIT / u**2):.4f}")
    (c.OUT / "formula_table.json").write_text(json.dumps(rows, indent=1))


if __name__ == "__main__":
    main()
