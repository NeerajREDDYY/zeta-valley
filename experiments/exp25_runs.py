"""Experiment 25, part 1 (phase 3): the certified ground state at large matrix sizes.

Experiment 24 left one question open: the true ground state differs from the prolate guess by a
small extra factor exp(kappa s^2) (s = t/c), and for cut-offs 13 and above the measured kappa was
still moving when the matrix size N grew. Here the ground state is computed at much larger N so
that the limit N -> infinity can be read off.

    PYTHONPATH=src ./.venv/bin/python experiments/exp25_runs.py 13:480 20:480 30:560
    (cutoff:N[:precision bits])

Each run writes results/exp25/runs/c<cutoff>_N<N>.json with the whole ground-state vector "xi".

MEMORY WARNING. One run needs about 0.8 GB x (N/480)^2 x (bits/1024): N = 960 needs 3.2 GB,
N = 1920 needs 13 GB, N = 2880 needs 29 GB. On 17 December 2026 three large runs started together
used about 80 GB and crashed the machine. The script now runs the jobs one after the other,
refuses a job whose estimate is above EXP25_MAX_GB (default 3), and waits before each job until
the machine has that much memory really free plus a reserve of 8 GB (it gives up after 6 hours).
"""
from __future__ import annotations

import json
import os
import subprocess
import sys
import time

from zv import RESULTS
from zv import ccm

OUT = RESULTS / "exp25" / "runs"
DIGITS = int(os.environ.get("EXP25_DIGITS", "80"))      # digits stored for each number
MAX_GB = float(os.environ.get("EXP25_MAX_GB", "3"))
EST_FACTOR = float(os.environ.get("EXP25_EST_FACTOR", "1"))   # measured peak / estimate was about 0.64 at c = 80 (8.3 GB against 12.9)
STEP = float(os.environ.get("EXP25_STEP", "2"))        # factor for the precision after a failed check


def estimate_gb(N, prec):
    """Peak memory of one run, from the measured 0.8 GB at N = 480 and 1024 bits."""
    return EST_FACTOR * 0.8 * (N / 480.0) ** 2 * (prec / 1024.0)


def avail_gb():
    """Memory that a new job can really get: free + speculative + purgeable + half of the file cache.
    (The system's own "free percentage" also counts idle memory of running programs, which cannot be
    given away without swapping, so it is not used: on 24 December 2026 it showed 75% while 5 GB were unused.)"""
    out = subprocess.run(["vm_stat"], capture_output=True, text=True).stdout
    page = 16384
    val = {}
    for line in out.splitlines():
        if "page size of" in line:
            page = int(line.split("page size of")[1].split()[0])
        elif ":" in line:
            k, v = line.split(":", 1)
            try:
                val[k.strip().strip('"')] = int(v.strip().rstrip("."))
            except ValueError:
                pass
    pages = val.get("Pages free", 0) + val.get("Pages speculative", 0) + val.get("Pages purgeable", 0) + val.get("File-backed pages", 0) // 2
    return pages * page / 1073741824.0


def wait_for_room(need, reserve=float(os.environ.get("EXP25_RESERVE_GB", "8")), hours=6.0):
    t0 = time.time()
    while avail_gb() - need < reserve:
        if time.time() - t0 > hours * 3600:
            return False
        time.sleep(60)
    return True


def one(job):
    c, N, prec = job
    path = OUT / ("c%d_N%d.json" % (c, N))
    if path.exists():
        return c, N, prec, 0.0, "kept"
    t0 = time.time()
    while True:
        try:
            with ccm.working_precision(prec):
                tab = ccm.weil_tables(c, N)
                gs = ccm.ground_state_fast(c, N, tab)
                s = lambda x: x.mid().str(DIGITS, radius=False)
                out = {
                    "cutoff": c, "N": N, "prec_bits": prec, "L": s(tab["L"]),
                    "smallest_eigenvalue": s(gs["even_eigs"][0]),
                    "eigenvalue_radius": float(gs["even_eigs"][0].rad()),
                    "xi": [s(x) for x in gs["xi"]],
                    "xi_max_radius": max(float(x.rad()) for x in gs["xi"]),
                    "simple_even": bool(gs["simple_even"]),
                    "seconds": time.time() - t0,
                }
            break
        except (ValueError, ZeroDivisionError) as exc:
            print("  c=%d N=%d: %d bits not enough (%s), raising" % (c, N, prec, exc), flush=True)
            prec = int(prec * STEP)
            if prec > 16384 or estimate_gb(N, prec) > MAX_GB:
                print("  c=%d N=%d: %d bits would need %.1f GB, above the limit; giving up" % (c, N, prec, estimate_gb(N, prec)), flush=True)
                raise
    path.write_text(json.dumps(out))
    return c, N, prec, time.time() - t0, "done"


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    jobs = []
    for a in sys.argv[1:]:
        v = [int(x) for x in a.split(":")]
        jobs.append((v[0], v[1], v[2] if len(v) > 2 else 1024))
    for job in jobs:                       # one after the other, never in parallel
        c, N, prec = job
        need = estimate_gb(N, prec)
        if need > MAX_GB:
            print("c=%d N=%d prec=%d: NOT RUN, needs about %.1f GB (limit %.1f GB, set EXP25_MAX_GB to change)"
                  % (c, N, prec, need, MAX_GB), flush=True)
            continue
        if not (OUT / ("c%d_N%d.json" % (c, N))).exists() and not wait_for_room(need):
            print("c=%d N=%d prec=%d: NOT RUN, no room for %.1f GB within 6 hours" % (c, N, prec, need), flush=True)
            continue
        note = RESULTS / "memreserve.json"          # tells tools/memcheck.py how much this job will take
        note.write_text(json.dumps({"pid": os.getpid(), "gb": need, "job": "c=%d N=%d" % (c, N)}))
        try:
            c, N, prec, sec, what = one(job)
        except (ValueError, ZeroDivisionError) as exc:
            print("c=%d N=%d prec=%d: FAILED (%s)" % (c, N, prec, exc), flush=True)
            continue
        finally:
            note.unlink(missing_ok=True)
        print("c=%d N=%d prec=%d: %s in %.0f s" % (c, N, prec, what, sec), flush=True)


if __name__ == "__main__":
    main()
