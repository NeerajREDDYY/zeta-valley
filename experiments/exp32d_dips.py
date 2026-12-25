"""Experiment 32, part 4: where the true state has no weight on the ring, from the level formula.

    PYTHONPATH=src ./.venv/bin/python experiments/exp32d_dips.py

F29.7: above the end the zero number n of the transform F sits at ring position n + m(x),
    m(x) = 2 c I(x) - 9/(4 pi) arcsin(1/x) + r0,   I(x) = e^-w - cosh w ln(1 + e^-2w),  x = cosh w = t/(4 pi c),
    r0 = (1/2 pi) arctan(pi / (2 ln(t/2 pi)))      (edge-law phase, F29.10).
When m is a whole number k the zeros of F lie ON the ring points, so the coefficients xi_j of the
state (xi_j is F at ring point j) are nearly zero there.  For large c: m = 2 pi c^2 / t, so the places
are t = 2 pi c^2 / k, that is matrix size N = c^2 ln c / k.
Part A prints the predicted places.  Part B measures the coefficient profile of the stored large
states (rms of j^2 xi_j in blocks) and lists its dips.  Nothing is fitted.
Output: results/exp32/dips.txt
"""
import json
import math
from pathlib import Path

import mpmath as mp

ROOT = Path(__file__).resolve().parents[1] / "results"
mp.mp.dps = 40
out = []


def pr(s=""):
    print(s, flush=True)
    out.append(s)


def lead(x):
    w = math.acosh(x)
    return math.exp(-w) - math.cosh(w) * math.log1p(math.exp(-2.0 * w))


def m(c, x, r0):
    return 2 * c * lead(x) - 9 / (4 * math.pi) * math.asin(1 / x) + r0


def place(c, k):
    r0 = 0.07
    x = None
    for _ in range(30):
        lo, hi = 1.0001, 1e5
        if m(c, lo, r0) < k:
            return None
        for _ in range(200):
            mid = math.sqrt(lo * hi)
            if m(c, mid, r0) > k:
                lo = mid
            else:
                hi = mid
        x = lo
        r0 = math.atan(math.pi / (2 * math.log(x * 4 * math.pi * c / (2 * math.pi)))) / (2 * math.pi)
    return x


pr("PART A. Matrix sizes N_k where the level formula gives the offset k (N = x 2 c ln c); in brackets N_k / (c^2 ln c / k)")
pred = {}
for c in (5, 6, 7, 8, 13, 20, 30, 50, 100):
    row = []
    for k in range(1, 16):
        x = place(c, k)
        if x is None:
            continue
        N = x * 2 * c * math.log(c)
        pred.setdefault(c, {})[k] = N
        if k <= 4:
            row.append("k=%d: %.0f (%.2f)" % (k, N, N * k / (c * c * math.log(c))))
    pr("   c = %3d:  " % c + "   ".join(row))
pr("")
pr("PART B. Dips of the coefficient profile of the stored states.  Profile: rms of j^2 xi_j in blocks whose width is 6% of N.")
pr("        A dip (found blind, without using part A) is a block that is the lowest within a factor 1.3 on both sides")
pr("        and lower than 0.6 of the highest block on each side within that range.  Places closer together than a factor 1.3")
pr("        (k = 4 and higher) cannot be told apart by this rule, so only k = 1, 2, 3 are a fair test.")
FILES = [(5, "exp24/theory_helper/extraN_c5_N1920.json"), (8, "exp24/theory_helper/extraN_c8_N1920.json"),
         (13, "exp24/theory_helper/extraN_c13_N1920.json"), (20, "exp25/runs/c20_N1920.json"), (30, "exp25/runs/c30_N1440.json"),
         # added after the first version of this table: the two larger states computed on 25 December 2026
         (20, "exp25/runs/c20_N2400.json"), (30, "exp25/runs/c30_N1920.json")]
found = {}
for c, p in FILES:
    d = json.load(open(ROOT / p))
    xi = [abs(mp.mpf(x)) for x in d["xi"]]
    c2 = c * c * math.log(c)
    edges = [2 * c * math.log(c) * 1.02]
    top = min(len(xi) - 1, 2.5 * c2)
    while edges[-1] < top:
        edges.append(max(edges[-1] * 1.06, edges[-1] + 1))
    prof = []
    for a, b in zip(edges[:-1], edges[1:]):
        js = [q for q in range(int(math.ceil(a)), int(math.ceil(b))) if q < len(xi)]
        if js:
            prof.append((math.sqrt(a * b), math.sqrt(sum(float(xi[q]) ** 2 * q ** 4 for q in js) / len(js))))
    dips = []
    for i, (n0, v0) in enumerate(prof):
        left = [v for n, v in prof if n0 / 1.3 <= n < n0]
        right = [v for n, v in prof if n0 < n <= n0 * 1.3]
        if not left or not right or prof[-1][0] < n0 * 1.3:
            continue
        if v0 <= min(left) and v0 <= min(right) and v0 < 0.6 * max(left) and v0 < 0.6 * max(right):
            dips.append((n0, v0 / math.sqrt(max(left) * max(right))))
    pr("   c = %d (matrix %d; profile from N = %.0f to %.0f):" % (c, len(xi) - 1, prof[0][0], prof[-1][0]))
    key = "%d_N%d" % (c, len(xi) - 1)
    found[key] = []
    for n0, depth in dips:
        k, Np = min(pred[c].items(), key=lambda kv: abs(math.log(kv[1] / n0)))
        pr("        dip at N = %6.0f (depth %.2f)   nearest predicted place: k = %d at %6.0f   measured / predicted = %.2f"
           % (n0, depth, k, Np, n0 / Np))
        found[key].append({"N": n0, "depth": depth, "k": k, "predicted": Np})
    missed = [k for k, Np in pred[c].items() if k <= 3 and prof[0][0] * 1.3 < Np < prof[-1][0] / 1.3
              and not any(f["k"] == k and abs(math.log(f["N"] / Np)) < 0.2 for f in found[key])]
    if missed:
        pr("        predicted places k <= 3 inside the profile with NO dip found: k = %s" % missed)
(ROOT / "exp32" / "dips.json").write_text(json.dumps({"predicted": pred, "found": found}, indent=1))
(ROOT / "exp32" / "dips.txt").write_text("\n".join(out) + "\n")
