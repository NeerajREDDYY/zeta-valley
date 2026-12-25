"""Experiment 33, part 30: does the curve ln eps of zeta bend sharply just below EVERY whole-number cut-off, or only
below prime powers?

    PYTHONPATH=src:experiments ./.venv/bin/python experiments/exp33zd_bends.py run 5,6,7 240
    PYTHONPATH=src:experiments ./.venv/bin/python experiments/exp33zd_bends.py outcome

For each whole number m: cut-offs m - 18/64 ... m + 10/64 in steps of 1/64, ONE fixed matrix size for all of them (so
that no step of the matrix size disturbs the second differences), plain certified program at 256 bits.
Measure B(m) = largest |second difference| among the grid points m - 8/64 ... m - 1/64, divided by the median of
|second difference| over the grid points of the same window outside m - 8/64 ... m + 2/64.
Registered (F33.41): see the log.   States: results/exp33/bends.json.   Output: results/exp33/bends.txt
"""
import json
import sys
import time
from fractions import Fraction
from pathlib import Path

import numpy as np

OUT = Path(__file__).resolve().parents[1] / "results" / "exp33"
PATH = OUT / "bends.json"


def run(ms, N):
    from zv import ccm
    res = json.load(open(PATH)) if PATH.exists() else {}
    for m in ms:
        for j in range(-18, 11):
            cq = Fraction(m) + Fraction(j, 64)
            key = "%s|%d" % (cq, N)
            if key in res:
                continue
            t0 = time.time()
            with ccm.working_precision(256):
                tab = ccm.weil_tables(cq, N)
                gs = ccm.ground_state(cq, N, tab)
                v = float(gs["even_eigs"][0].log().mid())
                ok = bool(gs["simple_even"])
            res[key] = {"c": float(cq), "m": m, "j": j, "N": N, "ln_eps": v, "simple_even": ok, "seconds": time.time() - t0}
            print("c=%s N=%d: done in %.0f s (simple and even: %s)" % (cq, N, time.time() - t0, ok), flush=True)
            PATH.write_text(json.dumps(res, indent=1))


def outcome():
    res = json.load(open(PATH))
    out = []

    def pr(s=""):
        out.append(s)
        print(s)

    pr("zeta: second differences of ln eps (times 64^2) near whole-number cut-offs, one fixed matrix size per window")
    for m in sorted({v["m"] for v in res.values()}):
        for N in sorted({v["N"] for v in res.values() if v["m"] == m}):
            rows = sorted((v["j"], v["ln_eps"]) for v in res.values() if v["m"] == m and v["N"] == N)
            if len(rows) < 29:
                pr("   m = %d, size %d: only %d of 29 cut-offs yet" % (m, N, len(rows)))
                continue
            j = np.array([r[0] for r in rows]); v = np.array([r[1] for r in rows])
            d2 = (v[2:] - 2 * v[1:-1] + v[:-2]) * 64 ** 2
            jj = j[1:-1]
            near = (jj >= -8) & (jj <= -1)
            far = (jj < -8) | (jj > 2)
            B = float(np.max(np.abs(d2[near])) / np.median(np.abs(d2[far])))
            pr("   m = %d (size %d, all proved simple and even: %s):  B = %.1f   (largest |curvature| just below m: %.0f at c = m%+d/64; median away from m: %.1f)"
               % (m, N, all(x["simple_even"] for x in res.values() if x["m"] == m and x["N"] == N), B, np.max(np.abs(d2[near])), int(jj[near][np.argmax(np.abs(d2[near]))]), np.median(np.abs(d2[far]))))
            pr("        curvature from m - 12/64 to m + 6/64:  " + "  ".join("%+.0f" % x for x in d2[(jj >= -12) & (jj <= 6)]))
    (OUT / "bends.txt").write_text("\n".join(out) + "\n")


if __name__ == "__main__":
    if sys.argv[1] == "run":
        run([int(x) for x in sys.argv[2].split(",")], int(sys.argv[3]))
    else:
        outcome()
