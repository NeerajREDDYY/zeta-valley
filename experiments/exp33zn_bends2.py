"""Experiment 33, part 39: fine runs of zeta near the cut-offs 8, 9, 10, 11, 12 (prime powers and not).

    PYTHONPATH=src:experiments ./.venv/bin/python experiments/exp33zn_bends2.py run 8:290,9:390,10:510,11:650,12:810
    PYTHONPATH=src:experiments ./.venv/bin/python experiments/exp33zn_bends2.py outcome

As exp33zd_bends.py (c = m - 18/64 ... m + 10/64, step 1/64, one fixed matrix size per window), but with the fast certified
program at 1024 bits (ccm.ground_state_fast), which the larger matrices need.  Data: results/exp33/bends2.json.
Measures (F33.41): d2 = second difference of ln eps times 64^2; jump J(m) = d2(m + h) - d2(m - h); rise R(m) = d2(m - h) - d2(m - 5h).
Output: results/exp33/bends2.txt
"""
import gc
import json
import sys
import time
from fractions import Fraction
from pathlib import Path

import numpy as np

OUT = Path(__file__).resolve().parents[1] / "results" / "exp33"
PATH = OUT / "bends2.json"
BITS = 1024


def run(spec):
    from zv import ccm
    res = json.load(open(PATH)) if PATH.exists() else {}
    for m, N in spec:
        for j in range(-18, 11):
            cq = Fraction(m) + Fraction(j, 64)
            key = "%s|%d" % (cq, N)
            if key in res:
                continue
            t0 = time.time()
            with ccm.working_precision(BITS):
                tab = ccm.weil_tables(cq, N)
                gs = ccm.ground_state_fast(cq, N, tab)
                v = float(gs["even_eigs"][0].log().mid())
                ok = bool(gs["simple_even"])
            res[key] = {"c": float(cq), "m": m, "j": j, "N": N, "ln_eps": v, "simple_even": ok, "seconds": time.time() - t0}
            print("c=%s N=%d: done in %.0f s (simple and even: %s)" % (cq, N, time.time() - t0, ok), flush=True)
            PATH.write_text(json.dumps(res, indent=1))
            del tab, gs          # free the big tables before the next run (memory only; no change of the computation)
            gc.collect()


def curv(res, m):
    rows = sorted((v["j"], v["ln_eps"]) for v in res.values() if v["m"] == m)
    if len(rows) < 29:
        return None
    j = np.array([r[0] for r in rows]); v = np.array([r[1] for r in rows])
    return dict(zip(j[1:-1].tolist(), ((v[2:] - 2 * v[1:-1] + v[:-2]) * 64 ** 2).tolist()))


def outcome():
    res = json.load(open(PATH))
    out = []

    def pr(s=""):
        out.append(s)
        print(s)

    pr("zeta: second differences of ln eps (times 64^2) near whole-number cut-offs, one fixed matrix size per window, fast certified program")
    JR = {}
    for m in sorted({v["m"] for v in res.values()}):
        d2 = curv(res, m)
        if d2 is None:
            pr("   m = %d: not complete yet" % m)
            continue
        N = [v["N"] for v in res.values() if v["m"] == m][0]
        ok = all(v["simple_even"] for v in res.values() if v["m"] == m)
        J = d2[1] - d2[-1]; R = d2[-1] - d2[-5]
        JR[m] = (J, R)
        pr("   m = %2d (size %d, all proved simple and even: %s):  J = %+7.1f   R = %+7.1f" % (m, N, ok, J, R))
        pr("        curvature from m - 12/64 to m + 6/64:  " + "  ".join("%+.0f" % d2[j] for j in range(-12, 7)))
    pr()
    for comp, nb in ((10, (8, 9, 11)), (12, (9, 11))):
        if comp in JR and all(k in JR for k in nb):
            sJ = min(abs(JR[k][0]) for k in nb); sR = min(abs(JR[k][1]) for k in nb)
            pr("   %d (not a prime power) against the prime powers %s:  |J| / smallest |J| = %.2f;   |R| / smallest |R| = %.2f" % (comp, ", ".join(map(str, nb)), abs(JR[comp][0]) / sJ, abs(JR[comp][1]) / sR))
    (OUT / "bends2.txt").write_text("\n".join(out) + "\n")


if __name__ == "__main__":
    if sys.argv[1] == "run":
        run([tuple(int(x) for x in s.split(":")) for s in sys.argv[2].split(",")])
    else:
        outcome()
