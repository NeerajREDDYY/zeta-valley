"""Extra matrix sizes for small cut-offs (to see how the measured G depends on N).
Uses the project library read-only; writes only to the scratch folder.

    PYTHONPATH=src python t1_extraN.py 5:120 5:960 13:1920 40:400:4096:700
    (cutoff:N[:precision bits[:digits stored]])
"""
import json
import sys
import time
from concurrent.futures import ProcessPoolExecutor

from zv import ccm

HERE = "results/exp24/theory_helper"


def one(job):
    c, N, prec, digits = job
    t0 = time.time()
    with ccm.working_precision(prec):
        tab = ccm.weil_tables(c, N)
        gs = ccm.ground_state_fast(c, N, tab)
        s = lambda x: x.mid().str(digits, radius=False)
        out = {"cutoff": c, "N": N, "prec_bits": prec, "L": s(tab["L"]),
               "smallest_eigenvalue": s(gs["even_eigs"][0]), "xi": [s(x) for x in gs["xi"]],
               "simple_even": bool(gs["simple_even"]), "seconds": time.time() - t0}
    json.dump(out, open(HERE + "/extraN_c%d_N%d.json" % (c, N), "w"))
    return c, N, prec, time.time() - t0


if __name__ == "__main__":
    jobs = []
    for a in sys.argv[1:]:
        v = [int(x) for x in a.split(":")]
        jobs.append((v[0], v[1], v[2] if len(v) > 2 else 1024, v[3] if len(v) > 3 else 60))
    with ProcessPoolExecutor(len(jobs)) as pool:
        for f in pool.map(one, jobs):
            print("done", f, flush=True)
