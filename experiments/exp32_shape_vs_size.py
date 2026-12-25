"""Experiment 32: does the shape of the extra factor depend on the matrix size?

    PYTHONPATH=src ./.venv/bin/python experiments/exp32_shape_vs_size.py

The extra factor is D(s) = ln G_measured - ln G_B  (true lowest state against the prolate guess B),
s = t/c, x = s/(4 pi), sin p = x.  Two simple forms start like delta x^2/8:
    (A)  -delta ln cos(p/2)          (B)  -(delta/4) ln cos p
The second referee found: form (A) is flat to 1.3% only in one run (c = 20, N = 1920).  Question here:
is the drift in the other runs an effect of the matrix size (u = N/N*, N* = 2 c ln c)?
For every stored state with a stored prolate guess we print delta at s = 1 and the ratio of the
"delta" at s = 4, 8, 10 to the one at s = 1, for both forms.  A good form gives ratios 1.
Only stored states are read; nothing is fitted.   Output: results/exp32/shape_vs_size.txt / .json
(The profile function is the one of results/exp25_theory/t8_shape.py.)
"""
import json
import math
import sys
from pathlib import Path

import mpmath as mp

ROOT = Path(__file__).resolve().parents[1] / "results"
sys.path.insert(0, str(ROOT / "exp25_theory"))
from common import Xi  # noqa: E402

mp.mp.dps = 60
Xi0 = Xi(0)
SV = (1.0, 2.0, 4.0, 6.0, 8.0, 10.0)


def profile(c, path):
    T = json.load(open(ROOT / "exp24" / "theory_helper" / ("t3_c%d.json" % c)))
    sub = T["sub"]
    rows = {r["j"] // sub: r for r in T["rows"] if r["j"] % sub == 0}
    B0 = mp.mpf(rows[0]["B_re"])
    L = mp.log(c)
    d = json.load(open(ROOT / path))
    xs = d.get("xi", d.get("xi_unit"))
    res = []
    for S in SV:
        j = int(round(S * c * float(L) / (2 * math.pi)))
        if j not in rows or j >= len(xs):
            res.append(None)
            continue
        t = 2 * mp.pi * j / L
        X = Xi(t) / Xi0
        gm = (-1) ** j * mp.mpf(xs[j]) / mp.mpf(xs[0]) / X
        gB = mp.mpf(rows[j]["B_re"]) / B0 / X
        res.append((float(t) / c, float(mp.log(gm / gB))))
    return res


def d_eps(path):
    v = json.load(open(ROOT / path))["smallest_eigenvalue"]
    if isinstance(v, dict):
        v = v.get("mid", v.get("value"))
    return float(mp.log(mp.mpf(v)))


def local_power(n, y):
    """Power p with y = a + b n^-p through three points (bisection); nan if the steps do not shrink."""
    (n1, n2, n3), (y1, y2, y3) = n, y
    if (y1 - y2) * (y2 - y3) <= 0:
        return float("nan")
    r = (y1 - y2) / (y2 - y3)
    f = lambda p: (n1 ** -p - n2 ** -p) / (n2 ** -p - n3 ** -p) - r
    lo, hi = 0.01, 12.0
    if f(lo) * f(hi) > 0:
        return float("nan")
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if f(lo) * f(mid) <= 0:
            hi = mid
        else:
            lo = mid
    return 0.5 * (lo + hi)


def fA(s):
    return -math.log(math.cos(math.asin(s / (4 * math.pi)) / 2))


def fB(s):
    return -0.25 * math.log(math.cos(math.asin(s / (4 * math.pi))))


RUNS = (
    (5, ("exp24/theory_helper/extraN_c5_N120.json", "exp19/runs/c5_N240.json", "exp19/runs/c5_N480.json",
         "exp24/theory_helper/extraN_c5_N960.json", "exp24/theory_helper/extraN_c5_N1920.json")),
    (8, ("exp24/theory_helper/extraN_c8_N120.json", "exp19/runs/c8_N240.json", "exp19/runs/c8_N480.json",
         "exp24/theory_helper/extraN_c8_N960.json", "exp24/theory_helper/extraN_c8_N1920.json")),
    (13, ("exp24/theory_helper/extraN_c13_N120.json", "exp19/runs/c13_N240.json", "exp19/runs/c13_N480.json",
          "exp24/theory_helper/extraN_c13_N960.json", "exp25/runs/c13_N1440.json",
          "exp24/theory_helper/extraN_c13_N1920.json")),
    (20, ("exp19/runs/c20_N240.json", "exp19/runs/c20_N480.json", "exp24/theory_helper/extraN_c20_N960.json",
          "exp25/runs/c20_N1920.json", "exp25/runs/c20_N2400.json")),
    (30, ("exp19/runs/c30_N280.json", "exp19/runs/c30_N560.json", "exp25/runs/c30_N960.json",
          "exp25/runs/c30_N1440.json", "exp25/runs/c30_N1920.json")),
    (40, ("exp19/runs/c40_N400.json", "exp19/runs/c40_N800.json")),
    (50, ("exp19/runs/c50_N520.json", "exp19/runs/c50_N1040.json")),
    (100, ("exp25/runs/c100_N924.json",)),
)

lines = []
store = []


def pr(s=""):
    print(s, flush=True)
    lines.append(s)


pr("Shape of the extra factor D(s) against the matrix size.  u = N/N*, N* = 2 c ln c.")
pr("delta_A(s) = D/(-ln cos(p/2)),  delta_B(s) = D/(-(1/4) ln cos p);  ratios are delta(s)/delta(s=1).")
pr("")
pr("   c      N      u    delta_A(1)   A: s=4    s=8    s=10    |  B: s=4    s=8    s=10")
for c, paths in RUNS:
    for path in paths:
        if not (ROOT / path).exists():
            continue
        N = int(path.split("_N")[1].split(".")[0])
        u = N / (2 * c * math.log(c))
        P = profile(c, path)
        if P[0] is None:
            continue
        s1, D1 = P[0]
        a1, b1 = D1 / fA(s1), D1 / fB(s1)
        ra, rb = [], []
        for k in (2, 4, 5):
            if P[k] is None:
                ra.append(float("nan"))
                rb.append(float("nan"))
                continue
            s, D = P[k]
            ra.append(D / fA(s) / a1)
            rb.append(D / fB(s) / b1)
        pr("%4d  %5d  %5.1f   %8.4f    %7.3f %7.3f %7.3f   |  %7.3f %7.3f %7.3f"
           % (c, N, u, a1, ra[0], ra[1], ra[2], rb[0], rb[1], rb[2]))
        ev = d_eps(path)
        store.append({"c": c, "N": N, "u": u, "file": path, "ln_eps": ev, "delta_A_s1": a1, "delta_B_s1": b1,
                      "ratio_A_s4_s8_s10": ra, "ratio_B_s4_s8_s10": rb,
                      "profile": [p for p in P if p is not None]})
    pr("")

pr("How fast do ln eps and delta_A(1) settle when the matrix grows?  Local power p from three sizes in a row")
pr("(y = a + b N^-p through the three points; 'limit' is the a of that fit; nan = steps do not shrink).")
pr("")
pr("   c     sizes                 ln eps: p    limit          delta_A(1): p   limit")
for c in sorted({r["c"] for r in store}):
    rows = [r for r in store if r["c"] == c]
    for i in range(len(rows) - 2):
        tr = rows[i:i + 3]
        n = [float(r["N"]) for r in tr]
        out = []
        for key in ("ln_eps", "delta_A_s1"):
            y = [r[key] for r in tr]
            p = local_power(n, y)
            if p != p:
                out.append((p, p))
            else:
                b = (y[1] - y[2]) / (n[1] ** -p - n[2] ** -p)
                out.append((p, y[2] - b * n[2] ** -p))
        pr("%4d   %5d %5d %5d       %6.2f   %11.5f          %6.2f   %8.4f"
           % (c, n[0], n[1], n[2], out[0][0], out[0][1], out[1][0], out[1][1]))
    pr("")

(ROOT / "exp32" / "shape_vs_size.txt").write_text("\n".join(lines) + "\n")
(ROOT / "exp32" / "shape_vs_size.json").write_text(json.dumps(store, indent=1))
