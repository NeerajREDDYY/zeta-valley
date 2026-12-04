"""Experiment 17, part 2: the full certified zeta pipeline of Experiment 3
(zv.ccm.run_adaptive, method "fast", unchanged code) at matrix sizes that
Experiment 3 did not reach.  One run per invocation, cached.

    PYTHONPATH=src ./.venv/bin/python experiments/exp17_zeta_largeN.py CUTOFF N PREC

Output: results/exp17/runs/zetafull_c{c}_N{N}.json (lowest eigenvalue, errors
of the first 50 zeros with certified radii).
"""
from __future__ import annotations

import json
import sys
import time
from fractions import Fraction
from pathlib import Path

from flint import arb

from zv import ccm

OUT = Path(__file__).resolve().parents[1] / "results" / "exp17" / "runs"


def main():
    cutoff, N, prec = Fraction(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
    OUT.mkdir(parents=True, exist_ok=True)
    path = OUT / ("zetafull_c%s_N%d.json" % (str(cutoff).replace("/", "_"), N))
    if path.exists():
        print("cached", path)
        return
    t0 = time.time()
    res, attempts = ccm.run_adaptive(cutoff, N, prec, 50, "fast")
    with ccm.working_precision(res["prec_bits"]):
        out = {"cutoff": str(cutoff), "N": N, "prec_bits": res["prec_bits"],
               "attempts": [list(a) for a in attempts], "method": "fast",
               "simple_even_certified": bool(res["simple_even"]),
               "lowest_eigenvalue": res["even_eigs"][0].mid().str(15, radius=False),
               "lowest_eigenvalue_radius": res["even_eigs"][0].rad().str(3, radius=False),
               "other_eigenvalues_exceed": res["sigma"].str(6, radius=False) if "sigma" in res else None,
               "errors": [e.mid().str(12, radius=False) for e in res["errors"]],
               "error_radii": [e.rad().str(3, radius=False) for e in res["errors"]],
               "seconds": round(time.time() - t0, 1)}
    path.write_text(json.dumps(out, indent=1))
    print(cutoff, N, out["lowest_eigenvalue"], out["errors"][0], out["errors"][49], out["seconds"], flush=True)


if __name__ == "__main__":
    main()
