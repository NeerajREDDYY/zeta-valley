"""Experiment 33, part 49: the bend below a whole number, split into "ordinary waves" and "the waves of large numbers".  EXPLORATION.

    PYTHONPATH=src:experiments ./.venv/bin/python experiments/exp33zy_two_parts.py [nsplit]

In zeta the composite numbers keep about 0.1 of the single-wave law's bend (F33.72).  Is that the ordinary waves of the
small numbers (which are real and strong) and not a bend?  Test: on the part below k, with a straight line removed from
everything, fit   measured curvature = a x (law, numbers 2..nsplit) + b x (law, numbers nsplit+1..600).
If the idea is right, a is about the usual wave size (0.5 to 0.8) at every k, and b is large below primes, smaller
below prime powers and near zero below composite numbers.  Systems: every window in results/exp33/bend_table data.
Output: results/exp33/two_parts.txt
"""
import math
import sys
from pathlib import Path

import numpy as np

import exp33o_phase_law as ph
from exp33zu_char_bends_pairs import chi_arr, d2, grid_c
from exp33zi_bend_weights import factor
from exp33zv_bend_table import kind, rows_of

OUT = Path(__file__).resolve().parents[1] / "results" / "exp33"


def part(name, c, n1, n2):
    cond, C, vals, rng = ph.FAM[name]
    n = np.arange(n1, n2 + 1)
    ch = chi_arr(name, n)
    n = n[ch != 0]; ch = ch[ch != 0]
    xs = (n + 1 / n) / 2
    W = np.zeros(len(c))
    for i, cc in enumerate(c):
        d = cc / cond
        r0 = np.arctan(math.pi / (2 * np.log(2 * cc * xs))) / (2 * math.pi)
        phase = -C + (C + 0.25) * (2 / math.pi) * np.arcsin(1 / xs) - r0 - 0.125
        A = (math.sqrt(2) / math.pi) / (np.sqrt(d) * xs * (xs * xs - 1) ** 0.25)
        W[i] = np.sum(ch * A * np.cos(2 * np.pi * (d * (n - 1 / n) + phase)) / np.sqrt(n))
    return W


def main(nsplit, names):
    out = []
    table = []

    def pr(s=""):
        out.append(s)
        print(s)

    pr("Bend below k split in two: measured curvature = a x (law of the numbers 2..%d) + b x (law of the numbers %d..600), part below k, straight line removed. EXPLORATION." % (nsplit, nsplit + 1))
    pr("explained = part of the variance of the measured curvature that the two-part fit explains")
    for name in names:
        cond = ph.FAM[name][0]
        pr("   %s:" % name)
        pr("       k     d    kind            a (ordinary waves)   b (large numbers)   explained")
        for k, (N, v) in rows_of(name).items():
            if not ph.chi(name, k):
                continue
            c = grid_c(k); cc = c[1:-1]; lo = cc < k - 1e-9
            det = lambda z: z[lo] - np.polyval(np.polyfit(cc[lo], z[lo], 1), cc[lo])
            y = det(d2(v)); A = np.column_stack([det(d2(part(name, c, 2, nsplit))), det(d2(part(name, c, nsplit + 1, 600)))])
            coef, *_ = np.linalg.lstsq(A, y, rcond=None)
            ex = 1 - ((y - A @ coef) ** 2).sum() / (y ** 2).sum()
            pr("      %2d   %5.2f  %-12s        %+6.2f              %+6.2f            %5.1f%%" % (k, k / cond, kind(k), coef[0], coef[1], 100 * ex))
            f = factor(k)
            table.append({"system": name, "k": k, "d": k / cond, "kind": kind(k), "power": int(list(f.values())[0]) if len(f) == 1 else 0,
                          "a": float(coef[0]), "b": float(coef[1]), "explained": float(ex), "N": N})
    (OUT / "two_parts.txt").write_text("\n".join(out) + "\n")
    if len(names) > 1:
        import json
        (OUT / "two_parts.json").write_text(json.dumps(table, indent=1))


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 12, sys.argv[2:] or ["zeta", "chi4", "chi3", "chi5"])
