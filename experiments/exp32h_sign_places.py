"""Experiment 32, part 8: a sharper way to find the places with no weight.

    PYTHONPATH=src ./.venv/bin/python experiments/exp32h_sign_places.py

Added AFTER the block-dip test (exp32d, exp32f) had been looked at; it is a second, sharper reading of the
same states, not a registered test.  Reason: zero number n of F sits at ring position n + m, so the sign of
F at ring point j is (-1)^(j - ceil m), and the coefficient xi_j = (-1)^j F(t_j)/F(0) xi_0 has a FIXED sign
while m stays between two whole numbers and changes sign where m passes a whole number k.  The side waves of
the prime powers oscillate in j, so a running mean (window +-4%, at least +-3 points) removes them.
The script lists the sign changes of the running mean of j^2 xi_j and compares them with the places of the
level formula (zeta: exp32d part A; characters: the same formula with d = c / conductor).  Nothing is fitted.
Output: results/exp32/sign_places.txt, .json
"""
import json
import math
from pathlib import Path

import mpmath as mp
import numpy as np

ROOT = Path(__file__).resolve().parents[1] / "results"
mp.mp.dps = 40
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


def crossings(y, start):
    N = len(y) - 1
    sm = np.full(N + 1, np.nan)
    for q in range(start, N + 1):
        h = max(3, int(0.04 * q))
        if q + h > N:
            break
        sm[q] = y[q - h:q + h + 1].mean()
    cross = []
    for q in range(1, N):
        if np.isfinite(sm[q]) and np.isfinite(sm[q + 1]) and sm[q] * sm[q + 1] < 0:
            cross.append(q + abs(sm[q]) / (abs(sm[q]) + abs(sm[q + 1])))
    groups = []
    for x in cross:                       # crossings closer than 3% are one place (odd number) or noise (even number)
        if groups and x / groups[-1][-1] < 1.03:
            groups[-1].append(x)
        else:
            groups.append([x])
    last = start
    for q in range(N, 0, -1):
        if np.isfinite(sm[q]):
            last = q
            break
    return [float(np.median(g)) for g in groups if len(g) % 2 == 1], last


ZETA = [(5, "exp24/theory_helper/extraN_c5_N1920.json"), (8, "exp24/theory_helper/extraN_c8_N1920.json"),
        (13, "exp24/theory_helper/extraN_c13_N960.json"), (13, "exp24/theory_helper/extraN_c13_N1920.json"),
        (20, "exp24/theory_helper/extraN_c20_N960.json"), (20, "exp25/runs/c20_N1920.json"), (20, "exp25/runs/c20_N2400.json"),
        (30, "exp25/runs/c30_N1440.json"), (30, "exp25/runs/c30_N1920.json")]
res = {}
pr("Sign changes of the running mean of j^2 xi_j, against the places N_k of the level formula.  ratio = measured / formula.")
pr("")
pr("ZETA (index 4)")
for c, p in ZETA:
    d = json.load(open(ROOT / p))
    xi = [mp.mpf(x) for x in d["xi"]]
    N = len(xi) - 1
    y = np.array([float(xi[q] * q * q / xi[0]) for q in range(N + 1)])
    L = math.log(c)
    pred = {k: place(c, 4, k) * 2 * c * L for k in range(1, 40) if place(c, 4, k)}
    cr, last = crossings(y, int(2 * c * L * 1.05))
    rows = []
    for x in cr:
        k, Np = min(pred.items(), key=lambda kv: abs(math.log(kv[1] / x)))
        rows.append({"N": x, "k": k, "formula": Np, "ratio": x / Np})
    low = [r for r in rows if r["k"] <= 6]
    pr("   c = %2d, matrix %4d (running mean ends at %d):  " % (c, N, last)
       + "   ".join("k=%d: %.0f / %.0f = %.3f" % (r["k"], r["N"], r["formula"], r["ratio"]) for r in sorted(low, key=lambda r: -r["k"])))
    res["zeta_c%d_N%d" % (c, N)] = rows
pr("")
pr("RELATIVES (states of exp32g, matrix 320; index 1 for odd characters and the fake zeta, 0 for the even character chi5)")
SRC = ROOT / "exp32" / "char_states"
for path in sorted(SRC.glob("*.json")):
    d = json.load(open(path))
    st = d["states"][0]
    if "ring_sign_xi" not in st:
        pr("   %s: no signs stored yet" % path.stem)
        continue
    c, q, par = float(d["cutoff"]), int(d["conductor"]), int(d["parity"])
    dd = c / q
    n = 1 if par == 1 else 0
    L = math.log(c)
    lnr, sg = st["ring_ln_abs_F_over_F0"], st["ring_sign_xi"]
    y = np.array([0.0 if lnr[j] is None else sg[j] * math.exp(lnr[j]) * j * j for j in range(len(lnr))])
    pred = {k: place(dd, n, k) * 2 * dd * L for k in range(1, 12) if place(dd, n, k)}
    cr, last = crossings(y, int(2 * dd * L * 1.05))
    rows = []
    for x in cr:
        k, Np = min(pred.items(), key=lambda kv: abs(math.log(kv[1] / x)))
        rows.append({"N": x, "k": k, "formula": Np, "ratio": x / Np})
    pr("   %-16s d = %g (running mean ends at %d):  " % (path.stem, dd, last)
       + "   ".join("k=%d: %.0f / %.0f = %.3f" % (r["k"], r["N"], r["formula"], r["ratio"]) for r in sorted(rows, key=lambda r: -r["k"]))
       + "      [if c were not divided: first place at %.0f]" % (c * c * L))
    res[path.stem] = rows
(ROOT / "exp32" / "sign_places.json").write_text(json.dumps(res, indent=1))
(ROOT / "exp32" / "sign_places.txt").write_text("\n".join(out) + "\n")
