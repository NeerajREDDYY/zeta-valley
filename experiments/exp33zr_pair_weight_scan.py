"""Experiment 33, part 42: how strong must the pair waves be for the bend below 6 to be as weak as measured?

    PYTHONPATH=src:experiments ./.venv/bin/python experiments/exp33zr_pair_weight_scan.py

EXPLORATION on data read before (fine runs of zeta near 5, 6, 7; results/exp33/bends.json).
Total law = single waves + sum over squarefree m = 2..30 of w(m) x pair waves of the denominator m, with
w(m) = mu(m) a^(number of primes in m).  a = 1 is the Moebius weight; Hardy's weight would be a_p = p/(p-1) for each prime.
For each a: the measured bend as a part of the law's bend (rms of the curvature below k, straight line removed), for k = 5, 6, 7,
and the ratio of the value at 6 to the mean of the values at 5 and 7.  If the law had the right weights, the three parts would be equal.
Output: results/exp33/pair_weight_scan.txt
"""
import json
from pathlib import Path

import numpy as np

from exp33zg_chirp import corr, d2, grid
from exp33zi_bend_weights import factor
from exp33zk_ramanujan import P, mu

OUT = Path(__file__).resolve().parents[1] / "results" / "exp33"


def main():
    res = json.load(open(OUT / "bends.json"))
    out = []

    def pr(s=""):
        out.append(s)
        print(s)

    cache = {}
    meas = {}
    for k in (5, 6, 7):
        c = grid(k)
        rows = sorted((v["j"], v["ln_eps"]) for v in res.values() if v["m"] == k)
        meas[k] = d2(np.array([r[1] for r in rows]), 1 / 64)
        for m in range(1, 31):
            if m == 1 or mu(m):
                cache[(k, m)] = d2(P(m, c), 1 / 64)
    pr("zeta near 5, 6, 7 (matrix size 240): measured bend below k as a part of the law's bend, for pair weights w(m) = mu(m) a^(number of primes in m), denominators up to 30. EXPLORATION.")
    pr("     a      k = 5     k = 6     k = 7     value at 6 / mean of 5 and 7     correlations below k")
    for a in (0.0, 0.5, 1.0, 1.1, 1.2, 1.3, 1.5, 2.0):
        part = {}; cr = {}
        for k in (5, 6, 7):
            cc = grid(k)[1:-1]
            lo = cc < k - 1e-9
            w2 = cache[(k, 1)].copy()
            for m in range(2, 31):
                if mu(m):
                    w2 += mu(m) * a ** len(factor(m)) * cache[(k, m)]
            x = meas[k][lo] - np.polyval(np.polyfit(cc[lo], meas[k][lo], 1), cc[lo])
            y = w2[lo] - np.polyval(np.polyfit(cc[lo], w2[lo], 1), cc[lo])
            part[k] = x.std() / y.std(); cr[k] = corr(x, y)
        pr("   %4.1f     %5.2f     %5.2f     %5.2f              %5.2f                    %+.2f  %+.2f  %+.2f" % (a, part[5], part[6], part[7], part[6] / (0.5 * (part[5] + part[7])), cr[5], cr[6], cr[7]))
    (OUT / "pair_weight_scan.txt").write_text("\n".join(out) + "\n")


if __name__ == "__main__":
    main()
