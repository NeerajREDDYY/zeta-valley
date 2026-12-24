"""Experiment 19, part 1: Connes ground states at large matrix size, stored with many digits.

For each cut-off c the script computes the certified ground state of the Weil matrix at two
matrix sizes (N and 2N, both above the size rule N* = 2 c ln c of experiment 17) and stores
the smallest eigenvalue, the eigenvector xi and the first zero errors with 60 digits.
Part 2 (exp19_analysis.py) reads these files.

    PYTHONPATH=src .venv/bin/python experiments/exp19_runs.py

Time: about 10 to 30 minutes on 12 processes. Outputs go to results/exp19/runs/.
"""

from __future__ import annotations

import json
import math
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed

from zv import RESULTS
from zv import ccm

OUT = RESULTS / "exp19" / "runs"
CUTOFFS = [5, 8, 13, 20, 30, 40, 50]
DIGITS = 60


def size_for(c: int) -> int:
    """A matrix size well above N* = 2 c ln c, rounded up to a multiple of 40, at least 240."""
    n = 2.6 * c * math.log(c)
    return max(240, int(math.ceil(n / 40.0)) * 40)


def one(job):
    c, N = job
    path = OUT / ("c%d_N%d.json" % (c, N))
    if path.exists():
        return c, N, 0.0, "kept"
    t0 = time.time()
    res, attempts = ccm.run_adaptive(c, N=N, prec=1024, nzeros=20, method="fast")
    with ccm.working_precision(res["prec_bits"]):
        s = lambda x: x.mid().str(DIGITS, radius=False)
        out = {
            "cutoff": c, "N": N, "prec_bits": res["prec_bits"], "attempts": [list(a) for a in attempts],
            "L": s(res["L"]),
            "smallest_eigenvalue": s(res["even_eigs"][0]),
            "xi": [s(x) for x in res["xi"]],
            "zero_errors": [s(e) for e in res["errors"]],
            "seconds": time.time() - t0,
        }
    path.write_text(json.dumps(out))
    return c, N, time.time() - t0, "done"


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    jobs = []
    for c in CUTOFFS:
        n = size_for(c)
        jobs += [(c, n), (c, 2 * n)]
    jobs.sort(key=lambda j: -j[1])
    print("jobs:", jobs, flush=True)
    with ProcessPoolExecutor(12) as pool:
        futures = [pool.submit(one, j) for j in jobs]
        for f in as_completed(futures):
            c, N, sec, what = f.result()
            print("cut-off %d  N %d  %s  %.0f s" % (c, N, what, sec), flush=True)


if __name__ == "__main__":
    sys.exit(main())
