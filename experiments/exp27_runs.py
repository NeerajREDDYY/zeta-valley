"""Experiment 27, part 1: the ladder of low states. Full certified spectrum of the Weil matrix.

For a cut-off c and a matrix size N the Weil matrix (basis V_n, |n| <= N) splits into an even block
((N+1) x (N+1)) and an odd block (N x N). This script computes, with the project library and in ball
arithmetic, ALL eigenvalues of both blocks and the eigenvectors of the low states, and stores them
with many digits. Part 2 (exp27_analysis.py) does all the tests.

Run (project root, project interpreter; one job = one cut-off, one size, one precision):

    PYTHONPATH=src ./.venv/bin/python experiments/exp27_runs.py 13 240 1024

Without arguments it runs the whole list JOBS, one after the other (never in parallel: memory).
Measured cost (c = 13): N = 120, 1024 bits: 10 s, 0.17 GB; N = 240, 1024 bits: 80 s, 0.54 GB.
Memory grows like N^2 x bits. Measure a smaller case before a larger one, and for a run above 1 GB
ask tools/memcheck.py first.

Output: results/exp27/runs/c<c>_N<N>.json with
  even_eigs, odd_eigs : every eigenvalue (midpoint, 40 digits) and the radius of its certified ball,
  even_vecs, odd_vecs : unit eigenvectors of the low states in the block basis
                        (even: e_0 = V_0, e_n = (V_n + V_-n)/sqrt2; odd: o_n = (V_n - V_-n)/sqrt2),
                        midpoints with all digits of the working precision.
"""
from __future__ import annotations

import json
import resource
import sys
import time

from flint import arb

from zv import RESULTS
from zv import ccm

OUT = RESULTS / "exp27" / "runs"
# (cut-off, N, bits). N = 240 is the main size for cut-offs 5 to 20 (4 c ln c = 32, 67, 133, 240) and
# N = 360 for cut-off 30 (4 c ln c = 408; N = 408 would need about 3.8 GB, too close to the 4 GB budget);
# the smaller N is the convergence check; (13, 400) is a third, larger size for one cut-off. Bits: at least 3.5 * log2(1/eps_0) + 300 (needed for part 2, H4).
JOBS = [(5, 120, 1024), (5, 240, 1024), (8, 120, 1024), (8, 240, 1024),
        (13, 140, 1024), (13, 240, 1024), (20, 160, 1536), (20, 240, 1536),
        (30, 240, 2048), (30, 360, 2048), (13, 400, 1024)]
# extra run for the stability check of H4 (same matrix, twice the precision):  exp27_runs.py 8 120 2048
KEEP_BELOW = 0.5      # keep the eigenvectors of all states with eigenvalue below this ...
KEEP_EXTRA = 4        # ... and this many more


def block_spectrum(M, digits):
    """Certified eigenvalues of one block and unit real eigenvectors of its low states."""
    vals, vecs = ccm.certified_spectrum(M, vectors=True)
    n_low = sum(1 for v in vals if v < KEEP_BELOW)
    keep = min(len(vals), n_low + KEEP_EXTRA)
    eigs = [{"mid": v.mid().str(40, radius=False), "rad": "%.3e" % float(v.rad())} for v in vals]
    out_vecs = []
    for k in range(keep):
        x = vecs[k]
        # the eigenvector is real up to a complex factor: divide by its largest component
        big = max(range(len(x)), key=lambda i: float(abs(x[i]).mid()))
        xs = [v / x[big] for v in x]
        imag = max(float(v.imag.abs_upper()) for v in xs)
        re = [v.real for v in xs]
        nrm = sum((v * v for v in re), arb(0)).sqrt()
        re = [v / nrm for v in re]
        first = next(v for v in re if not v.contains(0))
        if first < 0:
            re = [-v for v in re]
        out_vecs.append({"k": k, "x": [v.mid().str(digits, radius=False) for v in re],
                         "max_radius": "%.3e" % max(float(v.rad()) for v in re),
                         "imag_bound": "%.3e" % imag})
    return eigs, out_vecs, n_low


def one(c, N, bits):
    # a run with another precision than the one in JOBS gets the number of bits in its name
    name = "c%d_N%d.json" % (c, N) if (c, N, bits) in JOBS else "c%d_N%d_b%d.json" % (c, N, bits)
    path = OUT / name
    if path.exists():
        print("c = %d N = %d: file exists, kept" % (c, N), flush=True)
        return
    t0 = time.time()
    digits = int(bits * 0.30103) + 3
    with ccm.working_precision(bits):
        tab = ccm.weil_tables(c, N)
        E, Om = ccm.parity_blocks(c, N, tab)
        L = tab["L"].mid().str(digits, radius=False)
        del tab
        ev, evec, n_e = block_spectrum(E, digits)
        del E
        t1 = time.time()
        ov, ovec, n_o = block_spectrum(Om, digits)
        del Om
    out = {"cutoff": c, "N": N, "prec_bits": bits, "digits": digits, "L": L,
           "even_eigs": ev, "odd_eigs": ov, "even_vecs": evec, "odd_vecs": ovec,
           "even_below_half": n_e, "odd_below_half": n_o,
           "seconds": time.time() - t0, "maxrss_MB": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6}
    path.write_text(json.dumps(out))
    print("c = %2d N = %3d bits = %d: even block %.0f s, odd block %.0f s, peak memory %.0f MB; "
          "lowest even %s, lowest odd %s; states kept %d even, %d odd" % (
              c, N, bits, t1 - t0, time.time() - t1, out["maxrss_MB"], ev[0]["mid"][:14], ov[0]["mid"][:14],
              len(evec), len(ovec)), flush=True)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    if len(sys.argv) == 4:
        jobs = [tuple(int(a) for a in sys.argv[1:4])]
    else:
        jobs = JOBS
    for c, N, bits in jobs:
        one(c, N, bits)


if __name__ == "__main__":
    main()
