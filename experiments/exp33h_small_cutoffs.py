"""Experiment 33, part 10: rho(c) at small cut-offs, c = 1.25 to 4 in steps of 1/32.  Do the waves switch on with the primes?

    PYTHONPATH=src:experiments ./.venv/bin/python experiments/exp33h_small_cutoffs.py

Below c = 2 the Weil form of the window has no prime term at all; from 2 to 3 only the prime 2; from 3 to 4 the
primes 2 and 3; from 4 on also 4 = 2^2.  If the waves of rho(c) are made by the primes (F33.6), rho must be smooth
below 2 and wavy above.
States: results/exp33/runs/c<label>_N{80,120,180}.json (plain certified program, 256 bits).  The limit of ln eps for
an infinite matrix is taken directly: power-law tail through the three sizes.  rho = eps_inf / delta_4
(results/exp33/guess/c<label>.json).
Registered thresholds (F33.9, written before the scan was run):
  (1) roughness = rms of the second differences of rho (step 1/32) / mean of rho;  roughness on [1.25, 2) is at most
      one third of the roughness on [2, 3);
  (2) on [2, 4], cubic trend removed, one wave with the fixed frequency 1.5 explains at least 40%, and the best
      single frequency lies between 1.3 and 1.7.
Output: results/exp33/small_cutoffs.txt, .json
"""
import json
import math
from fractions import Fraction
from pathlib import Path

import mpmath as mp
import numpy as np

ROOT = Path(__file__).resolve().parents[1] / "results"
mp.mp.dps = 60
out = []


def pr(s=""):
    print(s, flush=True)
    out.append(s)


def label(cq):
    return str(cq.numerator) if cq.denominator == 1 else ("%g" % float(cq)).replace(".", "p")


SIZES = (80, 120, 180)
rows = []
cq = Fraction(5, 4)
while cq <= 4:
    lab = label(cq)
    fs = [ROOT / "exp33" / "runs" / ("c%s_N%d.json" % (lab, N)) for N in SIZES]
    g = ROOT / "exp33" / "guess" / ("c%s.json" % lab)
    if all(f.exists() for f in fs) and g.exists():
        v = [float(mp.log(mp.mpf(json.load(open(f))["smallest_eigenvalue"]))) for f in fs]
        ok = all(json.load(open(f))["simple_even"] for f in fs)
        a, b, d = SIZES
        ratio = (v[0] - v[1]) / (v[1] - v[2])
        fn = lambda p: ratio - (a ** -p - b ** -p) / (b ** -p - d ** -p)
        lo, hi = 0.3, 8.0
        if fn(lo) * fn(hi) < 0:
            for _ in range(80):
                mid = 0.5 * (lo + hi)
                lo, hi = (mid, hi) if fn(lo) * fn(mid) > 0 else (lo, mid)
            p = 0.5 * (lo + hi)
        else:
            p = 2.1
        A = (v[1] - v[2]) / (b ** -p - d ** -p)
        lim = v[2] - A * d ** -p
        ld4 = json.load(open(g))["ln_delta4"]
        rows.append({"c": float(cq), "ln_eps": v, "power": p, "limit": lim, "left": v[2] - lim, "ln_delta4": ld4, "rho": math.exp(lim - ld4), "simple_even": ok})
    cq += Fraction(1, 32)
cs = np.array([r["c"] for r in rows])
rho = np.array([r["rho"] for r in rows])
pr("rho(c) for an infinite matrix at small cut-offs (%d cut-offs from %g to %g).  All lowest eigenvalues proved simple and even: %s" % (len(rows), cs[0], cs[-1], all(r["simple_even"] for r in rows)))
pr("")
pr("      c     ln eps(180)   tail power   limit        left     ln delta_4     rho")
for r in rows:
    pr("  %7.5f  %11.6f    %5.2f   %11.6f  %8.6f  %11.6f  %8.4f" % (r["c"], r["ln_eps"][2], r["power"], r["limit"], r["left"], r["ln_delta4"], r["rho"]))


def rough(lo, hi):
    m = (cs >= lo - 1e-9) & (cs < hi - 1e-9)
    y = rho[m]
    d2 = y[2:] - 2 * y[1:-1] + y[:-2]
    return float(np.sqrt(np.mean(d2 ** 2)) / np.mean(y)), int(m.sum())


def wave(lo, hi, deg, fs):
    m = (cs >= lo - 1e-9) & (cs <= hi + 1e-9)
    c, y = cs[m], rho[m]
    y = y - np.polyval(np.polyfit(c, y, deg), c)
    res = []
    for f in fs:
        A = np.vstack([np.cos(2 * np.pi * f * c), np.sin(2 * np.pi * f * c), np.ones(len(c))]).T
        co = np.linalg.lstsq(A, y, rcond=None)[0]
        res.append(1 - np.var(y - A @ co) / np.var(y))
    return np.array(res), float(y.std() / np.mean(rho[m]))


pr("")
R = {}
for lo, hi in ((1.25, 2), (2, 3), (3, 4.0001)):
    R[lo] = rough(lo, hi)
    pr("roughness on [%g, %g): %.5f  (%d cut-offs)" % (lo, min(hi, 4), R[lo][0], R[lo][1]))
grid = np.arange(0.3, 5.001, 0.01)
pg, rel = wave(2, 4, 3, grid)
best = float(grid[int(np.argmax(pg))])
e15 = float(wave(2, 4, 3, [1.5])[0][0])
rng = np.random.default_rng(3)
rnd = sorted(float(wave(2, 4, 3, [f])[0][0]) for f in rng.uniform(0.5, 4.0, 2000))
pr("on [2, 4], cubic trend removed: rms of the wave / mean = %.4f;  fixed frequency 1.5 explains %.1f%%;  best single frequency %.2f (%.1f%%);  a random frequency: median %.1f%%, 95th percentile %.1f%%"
   % (rel, 100 * e15, best, 100 * float(pg.max()), 100 * rnd[1000], 100 * rnd[1900]))
pg1, rel1 = wave(1.25, 1.97, 3, grid)
pr("on [1.25, 2), cubic trend removed: rms of the wave / mean = %.5f" % rel1)
ok1 = R[1.25][0] <= R[2][0] / 3
ok2 = e15 >= 0.40 and 1.3 <= best <= 1.7
pr("")
pr("Registered test (1): roughness below 2 is %.5f, between 2 and 3 it is %.5f, ratio %.2f  ->  %s" % (R[1.25][0], R[2][0], R[1.25][0] / R[2][0], "HELD" if ok1 else "FAILED"))
pr("Registered test (2): fixed 1.5 explains %.1f%% on [2, 4]; best frequency %.2f  ->  %s" % (100 * e15, best, "HELD" if ok2 else "FAILED"))
(ROOT / "exp33" / "small_cutoffs.json").write_text(json.dumps({"rows": rows, "roughness": {str(k): v for k, v in R.items()}, "explained_1p5": e15, "best_frequency": best}, indent=1))
(ROOT / "exp33" / "small_cutoffs.txt").write_text("\n".join(out) + "\n")
