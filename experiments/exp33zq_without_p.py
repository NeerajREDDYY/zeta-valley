"""Experiment 33, part 41: zeta's form with the term of ONE prime power left out, just above that prime power.

    PYTHONPATH=src:experiments ./.venv/bin/python experiments/exp33zq_without_p.py run 5 240
    PYTHONPATH=src:experiments ./.venv/bin/python experiments/exp33zq_without_p.py show 5

EXPLORATION.  Below the prime p the matrix of zeta does not contain the term of p.  The matrix "without the term of p"
taken above p is the smooth continuation of the matrix below p.  Its lowest eigenvalue eps~(c) continues the curve
below p smoothly, and the difference to zeta's own eps(c) shows what the new term does.
Cut-offs p + j/64, j = -2 .. 12 (below p both must agree); one fixed matrix size; plain certified program, 256 bits.
Data: results/exp33/without_p.json; output: results/exp33/without_p_<p>.txt
"""
import json
import sys
import time
from fractions import Fraction
from pathlib import Path

import numpy as np

OUT = Path(__file__).resolve().parents[1] / "results" / "exp33"
PATH = OUT / "without_p.json"


def run(p, N):
    from flint import arb
    from zv import ccm
    from zv import ccm_general as cg
    res = json.load(open(PATH)) if PATH.exists() else {}
    spec = cg.LSpec("zeta_without_%d" % p, 0, 1, 1, lambda cutoff: [(k, arb(q).log()) for k, q in ccm.prime_powers(cutoff) if k != p],
                    values=None, description="zeta's form with the term of %d left out" % p)
    full = cg.zeta_spec()
    for j in range(-2, 13):
        cq = Fraction(p) + Fraction(j, 64)
        key = "%d|%s|%d" % (p, cq, N)
        if key in res:
            continue
        t0 = time.time()
        row = {"p": p, "j": j, "c": float(cq), "N": N}
        with ccm.working_precision(256):
            for name, sp in (("without", spec), ("zeta", full)):
                tab = cg.general_tables(sp, cq, N)
                gs = ccm.ground_state(None, N, tab)
                row[name + "_even"] = float(gs["even_eigs"][0].mid())
                row[name + "_odd"] = float(gs["odd_eigs"][0].mid())
        row["seconds"] = time.time() - t0
        res[key] = row
        print("p=%d c=%s N=%d: without %+.6e (odd %+.3e), zeta %+.6e   (%.0f s)" % (p, cq, N, row["without_even"], row["without_odd"], row["zeta_even"], row["seconds"]), flush=True)
        PATH.write_text(json.dumps(res, indent=1))


def show(p):
    res = json.load(open(PATH))
    rows = sorted((v["j"], v) for v in res.values() if v["p"] == p)
    out = ["zeta's form with the term of %d left out, just above %d (matrix size %d): lowest eigenvalue of the even block, without / with the term" % (p, p, rows[0][1]["N"]),
           "   j    c - p     without the term     zeta            without / zeta - 1     4 pi sqrt(p (c - p))    odd block without"]
    for j, v in rows:
        d = j / 64
        r = v["without_even"] / v["zeta_even"] - 1
        out.append("  %3d   %+.5f   %+.6e    %+.6e    %+.6e      %s      %+.3e" % (j, d, v["without_even"], v["zeta_even"], r, ("%6.3f" % (4 * np.pi * np.sqrt(p * d))) if d > 0 else "   -  ", v["without_odd"]))
    print("\n".join(out))
    (OUT / ("without_p_%d.txt" % p)).write_text("\n".join(out) + "\n")


if __name__ == "__main__":
    if sys.argv[1] == "run":
        run(int(sys.argv[2]), int(sys.argv[3]))
    else:
        show(int(sys.argv[2]))
