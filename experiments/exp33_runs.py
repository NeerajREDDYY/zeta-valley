"""Experiment 33, part 1: lowest states at cut-offs between 5 and 20, at matrix sizes chosen in units of
the last no-weight place N_1 (F32.16), so that the value for an infinite matrix can be read off with the
common curve of F32.21.

    PYTHONPATH=src:experiments ./.venv/bin/python experiments/exp33_runs.py plan 9 10 11 12
    PYTHONPATH=src:experiments ./.venv/bin/python experiments/exp33_runs.py run 9:430 9:620 10:550 [max_gb]

"plan c ...": prints N_1 and the sizes at z = N/N_1 = 2.4, 3.5, 4.7 with the memory each needs.
"run c:N ...": certified lowest state (1024 bits, program of experiment 25), one job after the other, written to
results/exp33/runs/c<c>_N<N>.json.  A job is refused if its memory (measured rule: N^2 x (2050 + 1.1 bits) bytes)
is above max_gb (last argument, default 3) or if less than that plus 6 GB is really free.
"""
import math
import sys
import time

import exp25_runs as r
from zv import RESULTS

OUT = RESULTS / "exp33" / "runs"
BITS = 1024


def lead(x):
    w = math.acosh(x)
    return math.exp(-w) - math.cosh(w) * math.log1p(math.exp(-2.0 * w))


def n1(c, k=1, n=4):
    """Matrix size where the level offset m = 2 c I(x) - (2n+1)/(4 pi) arcsin(1/x) + r0 equals k."""
    r0 = 0.07
    x = None
    for _ in range(30):
        lo, hi = 1.0001, 1e5
        for _ in range(200):
            mid = math.sqrt(lo * hi)
            if 2 * c * lead(mid) - (2 * n + 1) / (4 * math.pi) * math.asin(1 / mid) + r0 > k:
                lo = mid
            else:
                hi = mid
        x = lo
        r0 = math.atan(math.pi / (2 * math.log(x * 4 * math.pi * c / (2 * math.pi)))) / (2 * math.pi)
    return x * 2 * c * math.log(c)


def need_gb(N, bits=BITS):
    return N * N * (2050 + 1.1 * bits) / 1073741824.0


def main():
    a = sys.argv[1:]
    if a[0] == "plan":
        for c in map(int, a[1:]):
            N1 = n1(c)
            sizes = [int(round(z * N1 / 10.0)) * 10 for z in (2.4, 3.5, 4.7)]
            print("c = %2d: N_1 = %6.1f   sizes %s   memory %s GB" % (c, N1, sizes, ["%.1f" % need_gb(N) for N in sizes]))
        return
    jobs = [x for x in a[1:] if ":" in x]
    max_gb = float(a[-1]) if ":" not in a[-1] else 3.0
    OUT.mkdir(parents=True, exist_ok=True)
    r.OUT = OUT
    r.MAX_GB = 99.0          # the limit is applied here, with the measured rule
    for j in jobs:
        c, N = map(int, j.split(":"))
        need = need_gb(N)
        if need > max_gb:
            print("c=%d N=%d: not run (needs %.1f GB, limit %.1f)" % (c, N, need, max_gb), flush=True)
            continue
        waited = 0
        while r.avail_gb() < need + 6.0 and waited < 3600:
            time.sleep(30)
            waited += 30
        if r.avail_gb() < need + 6.0:
            print("c=%d N=%d: not run (not enough free memory after one hour)" % (c, N), flush=True)
            continue
        c_, N_, prec, sec, what = r.one((c, N, BITS))
        print("c=%d N=%d prec=%d: %s in %.0f s" % (c_, N_, prec, what, sec), flush=True)


if __name__ == "__main__":
    main()
