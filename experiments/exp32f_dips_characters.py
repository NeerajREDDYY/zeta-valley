"""Experiment 32, part 6: the places with no weight, for the relatives of zeta (Dirichlet characters).

    PYTHONPATH=src ./.venv/bin/python experiments/exp32f_dips_characters.py

F32.16 says for zeta: the coefficients of the lowest state nearly vanish at the matrix sizes where the level
offset m is a whole number k.  For a character with conductor q the level formula (exp29c) is the same with
d = c / q in place of c and the index n = 1 (odd) or 0 (even) in place of 4:
    m(x) = 2 d I(x) - (2n+1)/(4 pi) arcsin(1/x) + r0,   x = t/(4 pi d),
so the places should be near N_k = d^2 ln c / k  (NOT c^2 ln c / k).  This script reads the states made by
exp32g (matrix 320, all coefficients kept), finds the dips of j^2 |xi_j| blind with the rule of exp32d, and
compares.  Nothing is fitted.
Output: results/exp32/dips_characters.txt
"""
import json
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1] / "results"
out = []


def pr(s=""):
    print(s, flush=True)
    out.append(s)


def lead(x):
    w = math.acosh(x)
    return math.exp(-w) - math.cosh(w) * math.log1p(math.exp(-2.0 * w))


def m(d, n, x, r0):
    return 2 * d * lead(x) - (2 * n + 1) / (4 * math.pi) * math.asin(1 / x) + r0


def place(d, n, k):
    r0 = 0.07
    x = None
    for _ in range(30):
        lo, hi = 1.0001, 1e5
        if m(d, n, lo, r0) < k:
            return None
        for _ in range(200):
            mid = math.sqrt(lo * hi)
            if m(d, n, mid, r0) > k:
                lo = mid
            else:
                hi = mid
        x = lo
        r0 = math.atan(math.pi / (2 * math.log(x * 4 * math.pi * d / (2 * math.pi)))) / (2 * math.pi)
    return x


# The stored states of experiment 30 keep the ring only up to x = 1.6 (too short: first try, no place in range).
# So the states are taken from exp32g (matrix 320, all coefficients kept).
SRC = ROOT / "exp32" / "char_states"
RUNS = sorted(p.stem for p in SRC.glob("*.json"))
pr("Dips of j^2 |xi_j| in the lowest states of five relatives of zeta (exp32g, matrix 320), found blind, against the places from the level formula")
pr("with d = c / conductor.  'zeta rule' = the place the same k would have if c were NOT divided by the conductor.")
pr("Blocks: 6% wide (at least one ring point).  A dip is the lowest block within a factor 1.3 on both sides and lower than")
pr("0.6 of the highest block on each side.  Only places with both sides inside the stored range can be found.")
pr("")
res = {}
ratios = []
for name in RUNS:
    dd = json.load(open(SRC / (name + ".json")))
    c, q, par = float(dd["cutoff"]), int(dd["conductor"]), int(dd["parity"])
    d = c / q
    n = 4 if q == 1 else (1 if par == 1 else 0)
    L = math.log(c)
    ring = dd["states"][0]["ring_ln_abs_F_over_F0"]
    J = len(ring) - 1
    pred = {}
    for k in range(1, 12):
        x = place(d, n, k)
        if x is not None:
            pred[k] = x * 2 * d * L
    edges = [2 * d * L * 1.02]
    while edges[-1] < J:
        edges.append(max(edges[-1] * 1.06, edges[-1] + 1))
    prof = []
    for a, b in zip(edges[:-1], edges[1:]):
        js = [j for j in range(int(math.ceil(a)), int(math.ceil(b))) if j <= J]
        if js:
            prof.append((math.sqrt(a * b), math.sqrt(sum(math.exp(2 * ring[j]) * j ** 4 for j in js) / len(js))))
    dips = []
    for n0, v0 in prof:
        left = [v for nn, v in prof if n0 / 1.3 <= nn < n0]
        right = [v for nn, v in prof if n0 < nn <= n0 * 1.3]
        if not left or not right or prof[-1][0] < n0 * 1.3 or prof[0][0] > n0 / 1.3:
            continue
        if v0 <= min(left) and v0 <= min(right) and v0 < 0.6 * max(left) and v0 < 0.6 * max(right):
            dips.append((n0, v0 / math.sqrt(max(left) * max(right))))
    lo, hi = prof[0][0] * 1.3, prof[-1][0] / 1.3
    inside = {k: v for k, v in pred.items() if lo < v < hi and k <= 3}
    pr("%-18s conductor %d, d = %4.1f, index %d, stored ring up to j = %d; a dip can be found between N = %.0f and %.0f"
       % (name, q, d, n, J, lo, hi))
    pr("     predicted places k <= 3 in that range: " + (", ".join("k=%d: %.0f" % kv for kv in inside.items()) or "none")
       + "      (all: " + ", ".join("k=%d: %.0f" % kv for kv in list(pred.items())[:5]) + ")")
    row = []
    for n0, depth in dips:
        k, Np = min(pred.items(), key=lambda kv: abs(math.log(kv[1] / n0)))
        zr = c * c * L / k
        pr("     dip at N = %5.0f (depth %.2f)   nearest predicted: k = %d at %5.0f   measured / predicted = %.2f   (zeta rule for this k: %.0f)"
           % (n0, depth, k, Np, n0 / Np, zr))
        row.append({"N": n0, "depth": depth, "k": k, "predicted": Np})
        if q > 1 and k <= 3:
            ratios.append(n0 / Np)
    if not dips:
        pr("     no dip found")
    missed = [k for k, Np in inside.items() if not any(r["k"] == k and abs(math.log(r["N"] / Np)) < 0.2 for r in row)]
    if missed:
        pr("     predicted places in range with NO dip found: k = %s" % missed)
    res[name] = {"conductor": q, "d": d, "index": n, "predicted": pred, "found": row, "missed": missed}
pr("")
if ratios:
    pr("Characters, dips with k <= 3: %d found; measured / predicted between %.2f and %.2f" % (len(ratios), min(ratios), max(ratios)))
(ROOT / "exp32" / "dips_characters.json").write_text(json.dumps(res, indent=1))
(ROOT / "exp32" / "dips_characters.txt").write_text("\n".join(out) + "\n")
