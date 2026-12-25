"""Experiment 33, part 43: the fine runs near 8, 9, 10, 11, 12 against the summed law (after the registered reading of F33.51).

    PYTHONPATH=src:experiments ./.venv/bin/python experiments/exp33zs_bends2_law.py

EXPLORATION, to be run only after the registered outcome of F33.51 has been read.
Only the part BELOW the whole number k is used (it did not depend on the matrix size in the check of F33.56).
For each k: the measured bend (rms of the curvature below k, straight line removed) as a part of the law's bend, and the
correlation, for three laws: single waves only; single + pair waves with Moebius weights (a = 1); the same with a = 1.3
(F33.57).  Also the rise R of F33.41 alone.  Denominators up to 30, numbers up to 600 times the denominator.
Output: results/exp33/bends2_law.txt
"""
import json
from pathlib import Path

import numpy as np

from exp33zg_chirp import corr, d2, grid
from exp33zi_bend_weights import factor
from exp33zk_ramanujan import P, mu

OUT = Path(__file__).resolve().parents[1] / "results" / "exp33"


def main():
    res = json.load(open(OUT / "bends2.json"))
    out = []

    def pr(s=""):
        out.append(s)
        print(s)

    pr("zeta near 8, 9, 10, 11, 12 (fine runs of F33.51): the part below k against the summed law. EXPLORATION after the registered reading.")
    pr("in each cell: measured bend / law's bend (correlation)")
    pr("    k     rise R     single waves only      with pairs, a = 1.0      with pairs, a = 1.3")
    for k in sorted({v["m"] for v in res.values()}):
        rows = sorted((v["j"], v["ln_eps"]) for v in res.values() if v["m"] == k)
        if len(rows) < 29:
            pr("   %2d   not complete" % k)
            continue
        c = grid(k); cc = c[1:-1]; lo = cc < k - 1e-9
        m2 = d2(np.array([r[1] for r in rows]), 1 / 64)
        R = m2[16] - m2[12]          # d2(k - h) - d2(k - 5h): index i <-> j = -17 + i  (first version had 17 and 13, one step off; corrected 25 December 12:18)
        x = m2[lo] - np.polyval(np.polyfit(cc[lo], m2[lo], 1), cc[lo])
        cache = {m: d2(P(m, c), 1 / 64) for m in range(1, 31) if m == 1 or mu(m)}
        cells = []
        for a in (0.0, 1.0, 1.3):
            w2 = cache[1].copy()
            for m in range(2, 31):
                if mu(m):
                    w2 += mu(m) * a ** len(factor(m)) * cache[m]
            y = w2[lo] - np.polyval(np.polyfit(cc[lo], w2[lo], 1), cc[lo])
            cells.append("%5.2f (%+.2f)" % (x.std() / y.std(), corr(x, y)))
        pr("   %2d   %+7.1f       %s           %s             %s" % (k, R, cells[0], cells[1], cells[2]))
    (OUT / "bends2_law.txt").write_text("\n".join(out) + "\n")


if __name__ == "__main__":
    main()
