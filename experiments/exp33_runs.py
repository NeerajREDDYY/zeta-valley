"""Experiment 33, part 1: lowest states at cut-offs between 5 and 20, at matrix sizes chosen in units of
the last no-weight place N_1 (F32.16), so that the value for an infinite matrix can be read off with the
common curve of F32.21.

    PYTHONPATH=src:experiments ./.venv/bin/python experiments/exp33_runs.py plan 9 10 11 12
    PYTHONPATH=src:experiments ./.venv/bin/python experiments/exp33_runs.py run 9:430 9:620 10:550 [max_gb]

"plan c ...": prints N_1 and the sizes at z = N/N_1 = 2.4, 3.5, 4.7 with the memory each needs.
"scan first last step [max_gb [z,z,..]]": cut-offs first, first+step, ..., last (exact fractions such as 7.25); sizes at the given z (default 2.4,3.5,4.7).
"fixed first last step N,N,N": the same matrix sizes at every cut-off (for small cut-offs, where N_1 is tiny).
"run c:N ...": certified lowest state (1024 bits, program of experiment 25), one job after the other, written to
results/exp33/runs/c<c>_N<N>.json.  A job is refused if its memory (measured rule: N^2 x (2050 + 1.1 bits) bytes)
is above max_gb (last argument, default 3) or if less than that plus 6 GB is really free.
"""
import json
import math
import sys
import time
from fractions import Fraction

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


def label(cq):
    return str(cq.numerator) if cq.denominator == 1 else ("%g" % float(cq)).replace(".", "p")


def one_frac(cq, N):
    """Certified lowest state for a cut-off given as an exact fraction; same file layout as exp25_runs.one."""
    from zv import ccm
    path = OUT / ("c%s_N%d.json" % (label(cq), N))
    if path.exists():
        return 0.0, "kept"
    t0 = time.time()
    try:
        with ccm.working_precision(BITS):
            tab = ccm.weil_tables(cq, N)
            gs = ccm.ground_state_fast(cq, N, tab)
            s = lambda x: x.mid().str(r.DIGITS, radius=False)
            out = {"cutoff": str(cq), "N": N, "prec_bits": BITS, "L": s(tab["L"]),
                   "smallest_eigenvalue": s(gs["even_eigs"][0]), "eigenvalue_radius": float(gs["even_eigs"][0].rad()),
                   "xi": [s(x) for x in gs["xi"]], "xi_max_radius": max(float(x.rad()) for x in gs["xi"]),
                   "simple_even": bool(gs["simple_even"]), "seconds": time.time() - t0}
    except (ValueError, ZeroDivisionError) as exc:
        return time.time() - t0, "FAILED the certificate at %d bits (%s)" % (BITS, exc)
    path.write_text(json.dumps(out))
    return time.time() - t0, "done"


def one_small(cq, N, bits=256):
    """The same for small cut-offs (below 4), where the lowest eigenvalue is not tiny and the fast program cannot
    certify: the plain certified program (whole spectrum of both parity blocks) at 256 bits."""
    from zv import ccm
    path = OUT / ("c%s_N%d.json" % (label(cq), N))
    if path.exists():
        return 0.0, "kept"
    t0 = time.time()
    with ccm.working_precision(bits):
        tab = ccm.weil_tables(cq, N)
        gs = ccm.ground_state(cq, N, tab)
        s = lambda x: x.mid().str(60, radius=False)
        out = {"cutoff": str(cq), "N": N, "prec_bits": bits, "L": s(tab["L"]),
               "smallest_eigenvalue": s(gs["even_eigs"][0]), "eigenvalue_radius": float(gs["even_eigs"][0].rad()),
               "xi": [s(x) for x in gs["xi"]], "xi_max_radius": max(float(x.rad()) for x in gs["xi"]),
               "simple_even": bool(gs["simple_even"]), "seconds": time.time() - t0, "program": "ground_state (plain)"}
    path.write_text(json.dumps(out))
    return time.time() - t0, "done"


def main():
    a = sys.argv[1:]
    if a[0] == "plan":
        for c in map(int, a[1:]):
            N1 = n1(c)
            sizes = [int(round(z * N1 / 10.0)) * 10 for z in (2.4, 3.5, 4.7)]
            print("c = %2d: N_1 = %6.1f   sizes %s   memory %s GB" % (c, N1, sizes, ["%.1f" % need_gb(N) for N in sizes]))
        return
    if a[0] == "scan":           # scan first last step [max_gb]: cut-offs in equal steps, sizes at z = 2.4, 3.5, 4.7
        first, last, step = Fraction(a[1]), Fraction(a[2]), Fraction(a[3])
        max_gb = float(a[4]) if len(a) > 4 else 2.0
        zs = tuple(float(x) for x in a[5].split(",")) if len(a) > 5 else (2.4, 3.5, 4.7)
        OUT.mkdir(parents=True, exist_ok=True)
        cq = first
        while cq <= last:
            N1 = n1(float(cq))
            for z in zs:
                N = int(round(z * N1 / 10.0)) * 10
                if need_gb(N) > max_gb:
                    print("c=%s N=%d: not run (needs %.1f GB, limit %.1f)" % (cq, N, need_gb(N), max_gb), flush=True)
                    continue
                waited = 0
                while r.avail_gb() < need_gb(N) + 6.0 and waited < 3600:
                    time.sleep(30)
                    waited += 30
                sec, what = one_frac(cq, N)
                print("c=%s N=%d (z = %.1f): %s in %.0f s" % (cq, N, z, what, sec), flush=True)
            cq += step
        return
    if a[0] == "fixed":          # fixed first last step N,N,N : the same matrix sizes at every cut-off (small cut-offs)
        first, last, step = Fraction(a[1]), Fraction(a[2]), Fraction(a[3])
        sizes = [int(x) for x in a[4].split(",")]
        OUT.mkdir(parents=True, exist_ok=True)
        cq = first
        while cq <= last:
            for N in sizes:
                if need_gb(N) > 3.0 or r.avail_gb() < need_gb(N) + 6.0:
                    print("c=%s N=%d: not run (memory)" % (cq, N), flush=True)
                    continue
                sec, what = one_small(cq, N)
                print("c=%s N=%d: %s in %.0f s" % (cq, N, what, sec), flush=True)
            cq += step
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
