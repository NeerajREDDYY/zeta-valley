"""Experiment 29e: the levels of the Connes spectrum FAR above the end of the method.

Run (about 2 to 4 minutes per cut-off, under 0.2 GB):

    PYTHONPATH=src ./.venv/bin/python experiments/exp29e_far_levels.py 5 results/exp24/theory_helper/extraN_c5_N1920.json

Input: a stored lowest state at matrix size 1920, and results/exp29/levels_N480.json (only to fix
the numbering of the zeros).  Output: results/exp29/far_levels_c<c>.json and a printed table.

What is tested.  F29.7 gives the offset of level number n from ring position n as

    m(x) = 2 c I(x) - 9/(4 pi) arcsin(1/x) + r0,      x = t / (4 pi c),

with a rest r0 that was not derived.  Far above the end the lowest state is governed by its
behaviour at the two ends of the window.  There it vanishes like A / sqrt(ln(1/r)) (r = distance
from the end; edge law, proved by Botha, Zenodo 10.5281/zenodo.23834265, and before him on
rStation, paper 67).  The Fourier transform of such an end is  (1/(i t)) (ln(t/2 pi) - eps + i pi/2)^(-1/2),
which gives the wave  sin(t L/2 - theta),  theta = (1/2) arctan( pi / (2 ln(t / 2 pi)) ).
So the prediction for the rest is

    r0(t) = theta / pi = (1 / 2 pi) arctan( pi / (2 ln(t / 2 pi)) ),

a slowly falling function (0.09 at t = 60, 0.05 at t = 1000), not a constant.
"""
import json
import math
import sys
from pathlib import Path

import mpmath as mp
import numpy as np

ROOT = Path(__file__).resolve().parent.parent
c = int(sys.argv[1])
d = json.loads(Path(sys.argv[2]).read_text())
mp.mp.prec = 420
L = mp.mpf(d["L"])
xi = [mp.mpf(v) for v in d["xi"]]
N = len(xi) - 1
step = 2 * mp.pi / L
tj2 = [(step * j) ** 2 for j in range(N + 1)]


def S(t):
    s = xi[0] / t
    t2 = t * t
    for j in range(1, N + 1):
        s += xi[j] * 2 * t / (t2 - tj2[j])
    return s


def lead(x):
    w = math.acosh(x)
    return math.exp(-w) - math.cosh(w) * math.log1p(math.exp(-2.0 * w))


old = np.sort(np.array([float(v) for v in json.loads((ROOT / "results" / "exp29" / "levels_N480.json").read_text())["levels"][str(c)]]))
fstep = float(step)
T = 4 * math.pi * c
kJ = int(T / fstep) + 1
kref = 300
nref = int(np.sum(old < kref * fstep)) + 1            # number of the zero that lies in ring interval (kref, kref + 1)
sgn = [1 if v > 0 else -1 for v in xi]
ktop = int(0.5 * N)
ks = [k for k in range(max(kJ + 2, 20), ktop) if k < 320 or k % 3 == 0]
# Numbering.  The zero in ring interval (kref, kref + 1) gets its true number from the full list at
# matrix size 480.  From there the number goes up by one per ring interval, EXCEPT where the offset m
# passes a whole number: there the ripple from the prime powers makes zeros cross the ring points
# back and forth (intervals with two zeros and with none), and the count shifts by one in total.
# m itself is continuous, so the shift is removed by continuity (below: 'unwrap').
doubles = sum(1 for k in range(max(kJ + 2, 20), ktop) if sgn[k] != sgn[k + 1])
rows = []
for k in ks:
    if sgn[k] != sgn[k + 1]:
        continue                                        # two zeros or none here: not used
    lo, hi = step * (k + mp.mpf(10) ** -12), step * (k + 1 - mp.mpf(10) ** -12)
    slo = sgn[k]
    for _ in range(34):
        mid = (lo + hi) / 2
        if (S(mid) > 0) == (slo > 0):
            lo = mid
        else:
            hi = mid
    z = float((lo + hi) / 2)
    n = nref + (k - kref)
    m = z / fstep - n
    x = z / T
    rest = m - 2 * c * lead(x) + 9 / (4 * math.pi) * math.asin(1 / x)
    rows.append((k, z, x, m, rest))
rows = np.array(rows)
# unwrap: follow the rest outwards from the reference interval and remove whole-number steps
order = np.argsort(np.abs(rows[:, 0] - kref))
last = {+1: None, -1: None}
for i in order:
    side = +1 if rows[i, 0] >= kref else -1
    ref = last[side] if last[side] is not None else rows[i, 4]
    shift = round(rows[i, 4] - ref)
    rows[i, 3] -= shift
    rows[i, 4] -= shift
    last[side] = rows[i, 4] if last[side] is None else 0.8 * last[side] + 0.2 * rows[i, 4]
rows = rows[rows[:, 2] >= 3.0]                    # nearer the end the test of F29.7 (exp29b) applies
print("cut-off %d, matrix size %d, %d levels from ring %d to %d (x = %.2f to %.1f); zero in interval %d has number %d; %d ring intervals with a sign change (two zeros or none)" % (
    c, N, len(rows), rows[0, 0], rows[-1, 0], rows[0, 2], rows[-1, 2], kref, nref, doubles))
print("   x range        levels   mean rest    scatter   edge-law prediction   mean offset m   main terms alone")
edges = [3.0, 4, 5, 7, 10, 14, 20, 28, 40, 60, 90]
out = []
for a, b in zip(edges[:-1], edges[1:]):
    sel = (rows[:, 2] >= a) & (rows[:, 2] < b)
    if sel.sum() < 4:
        continue
    t = rows[sel, 1]
    pred = float(np.mean(np.arctan(math.pi / (2 * np.log(t / (2 * math.pi)))) / (2 * math.pi)))
    r = rows[sel, 4]
    print("  %5.1f - %5.1f    %4d     %+.3f      %.3f        %+.3f              %+.3f          %+.3f" % (
        a, b, sel.sum(), r.mean(), r.std(), pred, rows[sel, 3].mean(), (rows[sel, 3] - r).mean()))
    out.append({"x_from": a, "x_to": b, "levels": int(sel.sum()), "mean_rest": float(r.mean()), "scatter": float(r.std()), "edge_law_prediction": pred, "mean_offset": float(rows[sel, 3].mean())})
(ROOT / "results" / "exp29" / ("far_levels_c%d.json" % c)).write_text(json.dumps({"cutoff": c, "N": N, "bins": out, "levels": [[int(r[0]), r[1], r[3], r[4]] for r in rows]}, indent=0))
