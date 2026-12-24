"""Experiment 24, part 1 (phase 2, dig 1): the error of every zero, all the way up to height 4 pi c.

Experiment 19 stored the errors of the first 20 zeros only. Here the certified ground state is
computed again and the zeros of its transform are compared, one by one, with the zeta zeros up to
about 1.15 x 4 pi c, with the sign of each difference kept.

    PYTHONPATH=src ./.venv/bin/python experiments/exp24_runs.py

Outputs go to results/exp24/runs/. Part 2 is exp24_analysis.py.
"""
from __future__ import annotations

import json
import math
import time
from concurrent.futures import ProcessPoolExecutor, as_completed

from zv import RESULTS
from zv import ccm
from zv.zeros import load_zeros_float

OUT = RESULTS / "exp24" / "runs"
JOBS = [(5, 240), (8, 240), (13, 240), (20, 240), (30, 280), (40, 400), (50, 520)]
DIGITS = 60


def one(job):
    c, N = job
    path = OUT / ("c%d_N%d.json" % (c, N))
    if path.exists():
        return c, N, 0.0, "kept"
    t0 = time.time()
    zf = load_zeros_float(4000)
    nz = min(int((zf < 1.15 * 4 * math.pi * c).sum()), N - 2)
    res, attempts = ccm.run_adaptive(c, N=N, prec=1024, nzeros=nz, method="fast", rel_radius=1e-6)
    with ccm.working_precision(res["prec_bits"]):
        s = lambda x: x.mid().str(DIGITS, radius=False)
        out = {
            "cutoff": c, "N": N, "prec_bits": res["prec_bits"], "attempts": [list(a) for a in attempts],
            "L": s(res["L"]), "smallest_eigenvalue": s(res["even_eigs"][0]),
            "true_zeros": [s(g) for g in res["true_zeros"]],
            "signed_errors": [s(z - g) for z, g in zip(res["zeros"], res["true_zeros"])],
            "all_zeros_of_transform": [x.mid().str(30, radius=False) for x in res["zeros"]],
            "seconds": time.time() - t0,
        }
    path.write_text(json.dumps(out))
    return c, N, time.time() - t0, "done"


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    with ProcessPoolExecutor(max_workers=len(JOBS)) as ex:
        futs = {ex.submit(one, j): j for j in JOBS}
        for f in as_completed(futs):
            try:
                c, N, sec, what = f.result()
                print("c = %2d  N = %4d  %s  %.0f s" % (c, N, what, sec), flush=True)
            except Exception as exc:  # keep the other runs
                print("job %r failed: %r" % (futs[f], exc), flush=True)


if __name__ == "__main__":
    main()
