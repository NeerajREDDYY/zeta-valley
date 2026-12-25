"""Experiment 33, part 51: matrix-size check for windows of the batch at larger cut-offs (registered as F33.86 (A)).

    PYTHONPATH=src:experiments ./.venv/bin/python experiments/exp33zza_size_check_batch.py chi4 27,29 450

Reads the second-size runs  results/exp33/char_bends_<name>size<N>_<k>*.json  (written by exp33zh_char_bends.py with a tag
that the table script does not pick up) and the first-size runs (through exp33zv_bend_table.rows_of), and prints for both
sizes: the rms ratio s with its correlation, the two parts a and b (split 12), and the curvature step by step below k.
Output: results/exp33/size_check_batch_<name>.txt
"""
import json
import sys
from pathlib import Path

import numpy as np

import exp33o_phase_law as ph
from exp33zu_char_bends_pairs import d2, grid_c
from exp33zv_bend_table import rows_of
from exp33zy_two_parts import part

OUT = Path(__file__).resolve().parents[1] / "results" / "exp33"


def measures(name, k, v):
    c = grid_c(k); cc = c[1:-1]; lo = cc < k - 1e-9
    det = lambda z: z[lo] - np.polyval(np.polyfit(cc[lo], z[lo], 1), cc[lo])
    y = det(d2(v))
    law = det(d2(part(name, c, 2, 600)))
    A = np.column_stack([det(d2(part(name, c, 2, 12))), det(d2(part(name, c, 13, 600)))])
    coef, *_ = np.linalg.lstsq(A, y, rcond=None)
    return float(y.std() / law.std()), float(np.corrcoef(y, law)[0, 1]), float(coef[0]), float(coef[1]), d2(v)[lo]


if __name__ == "__main__":
    name, ks, N2 = sys.argv[1], [int(x) for x in sys.argv[2].split(",")], int(sys.argv[3])
    suffix = sys.argv[4] if len(sys.argv) > 4 else ""
    out = []

    def pr(s=""):
        out.append(s); print(s)

    old = rows_of(name)
    pr("%s: the same windows at two matrix sizes.  s = rms of the curvature below k (line removed) over the same for the single-wave law; a, b = the two parts (numbers 2..12, 13..600)" % name)
    res = {}
    for k in ks:
        vals = []
        for path in sorted(OUT.glob("char_bends_%ssize%d_%d*.json" % (name, N2, k))):
            vals += [x for x in json.load(open(path)).values() if x["m"] == k and x["N"] == N2]
        r = dict((x["j"], x["ln_eps"]) for x in vals)
        # the measures use the part below k only: the cut-offs j = -18 .. 0 (the second difference at j = -17 .. -1)
        if not all(j in r for j in range(-18, 1)) or not all(x["simple_even"] for x in vals):
            pr("   k = %d: %d runs at size %d: the 19 cut-offs up to k are not complete" % (k, len(r), N2)); continue
        N1, v1 = old[k]
        v2 = np.array([r.get(j, float("nan")) for j in range(-18, 11)])
        m1 = measures(name, k, v1); m2 = measures(name, k, v2)
        if len(r) < 29:
            pr("   (k = %d, size %d: only the %d cut-offs up to j = %d were run; the measures use those up to k)" % (k, N2, len(r), max(r)))
        pr("   k = %d (d = %.2f):" % (k, k / ph.FAM[name][0]))
        pr("      size %4d:  s = %.3f (correlation %+.3f)   a = %+.3f   b = %+.3f" % (N1, m1[0], m1[1], m1[2], m1[3]))
        pr("      size %4d:  s = %.3f (correlation %+.3f)   a = %+.3f   b = %+.3f      b changes by %+.1f%%" % (N2, m2[0], m2[1], m2[2], m2[3], 100 * (m2[3] / m1[3] - 1)))
        pr("      curvature below k, steps of 1/64 (from 17/64 below to 1/64 below):")
        pr("         size %4d:  %s" % (N1, " ".join("%+6.1f" % x for x in m1[4])))
        pr("         size %4d:  %s" % (N2, " ".join("%+6.1f" % x for x in m2[4])))
        res[k] = {"N1": N1, "N2": N2, "s1": m1[0], "s2": m2[0], "b1": m1[3], "b2": m2[3], "a1": m1[2], "a2": m2[2]}
    (OUT / ("size_check_batch_%s%s.txt" % (name, suffix))).write_text("\n".join(out) + "\n")
    (OUT / ("size_check_batch_%s%s.json" % (name, suffix))).write_text(json.dumps(res, indent=1))
