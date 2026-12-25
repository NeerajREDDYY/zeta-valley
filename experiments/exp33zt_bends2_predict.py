"""Experiment 33, part 44: what the summed law says for the bends below 8, 9, 10, 11, 12 (reads NO measured data).

    PYTHONPATH=src:experiments ./.venv/bin/python experiments/exp33zt_bends2_predict.py

For each k: rms of the law's curvature on the part below k (c = k - 17/64 .. k - 1/64, straight line removed), for
single waves only (a = 0), with Moebius pair waves (a = 1) and with a = 1.3 (F33.57), denominators up to 30.
Output: results/exp33/bends2_prediction.json and .txt
"""
import json
from pathlib import Path

import numpy as np

from exp33zg_chirp import d2, grid
from exp33zi_bend_weights import factor
from exp33zk_ramanujan import P, mu

OUT = Path(__file__).resolve().parents[1] / "results" / "exp33"
res = {}
lines = ["Law's bend below k (rms of the curvature, c = k - 17/64 .. k - 1/64, straight line removed); no measured data",
         "    k     single waves only     pairs a = 1.0     pairs a = 1.3     0.35 x (a = 1.3)"]
for k in (8, 9, 10, 11, 12):
    c = grid(k); cc = c[1:-1]; lo = cc < k - 1e-9
    cache = {m: d2(P(m, c), 1 / 64) for m in range(1, 31) if m == 1 or mu(m)}
    row = {}
    for a in (0.0, 1.0, 1.3):
        w2 = cache[1].copy()
        for m in range(2, 31):
            if mu(m):
                w2 += mu(m) * a ** len(factor(m)) * cache[m]
        y = w2[lo] - np.polyval(np.polyfit(cc[lo], w2[lo], 1), cc[lo])
        row["%.1f" % a] = {"rms": float(y.std()), "law_d2": w2.tolist()}
    res[str(k)] = row
    lines.append("   %2d        %7.1f             %7.1f           %7.1f            %7.1f" % (k, row["0.0"]["rms"], row["1.0"]["rms"], row["1.3"]["rms"], 0.35 * row["1.3"]["rms"]))
(OUT / "bends2_prediction.json").write_text(json.dumps(res, indent=1))
(OUT / "bends2_prediction.txt").write_text("\n".join(lines) + "\n")
print("\n".join(lines))
