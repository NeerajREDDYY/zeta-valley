"""Experiment 33, part 2: the two key numbers of the true lowest state for an infinite matrix, cut-off by cut-off.

    PYTHONPATH=src ./.venv/bin/python experiments/exp33_limits.py

rho   = lowest eigenvalue / delta_4 (delta_4: the classical reference value, exact, from exp31_prolate.py delta4)
delta = strength of the extra factor at s = t/c = 1:  delta_A(1) = ln(true state / prolate guess) / (-ln cos(p/2)), sin p = s/(4 pi)
        (prolate guess on the ring points from exp31_prolate.py, files results/exp31/runs/modelB_c<c>.json)

Method (F32.21): z = N / N_1 with N_1 the last no-weight place from the level formula.  The share still left,
f(z), is taken from c = 5 and c = 8 (limits firm).  For another cut-off every pair of stored sizes with
1.6 < z < 13 gives a scale and a limit of ln eps.  Reported: the middle value and the spread over all pairs and
both reference curves.  delta for an infinite matrix: straight line in ln eps through the two largest sizes,
continued to the limit of ln eps.  Nothing else is fitted.
Output: results/exp33/limits.txt, .json
"""
import glob
import json
import math
from pathlib import Path

import mpmath as mp
import numpy as np

ROOT = Path(__file__).resolve().parents[1] / "results"
mp.mp.dps = 50
out = []


def pr(s=""):
    print(s, flush=True)
    out.append(s)


def lead(x):
    w = math.acosh(x)
    return math.exp(-w) - math.cosh(w) * math.log1p(math.exp(-2.0 * w))


def n1(c, k=1, n=4):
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


D4 = json.load(open(ROOT / "exp31" / "runs" / "delta4_exact.json"))


def load(c):
    """{N: (ln eps, delta_A(1))} from every stored state of this cut-off."""
    mb = ROOT / "exp31" / "runs" / ("modelB_c%d.json" % c)
    B = json.load(open(mb)) if mb.exists() else None
    L = math.log(c)
    j1 = int(round(c * L / (2 * math.pi)))
    s1 = 2 * math.pi * j1 / L / c
    fA = -math.log(math.cos(math.asin(s1 / (4 * math.pi)) / 2))
    pts = {}
    for pat in ("exp33/runs/c%d_N*.json", "exp25/runs/c%d_N*.json", "exp24/theory_helper/extraN_c%d_N*.json",
                "exp32/scan/c%d_N*.json", "exp19/runs/c%d_N*.json"):
        for f in sorted(glob.glob(str(ROOT / (pat % c)))):
            d = json.load(open(f))
            if "xi" not in d or "smallest_eigenvalue" not in d:
                continue
            N = int(d["N"])
            if N in pts:
                continue
            le = float(mp.log(mp.mpf(d["smallest_eigenvalue"])))
            dl = float("nan")
            if B is not None and j1 < len(d["xi"]) and j1 < len(B["ln_abs_B_over_B0"]):
                gm = (-1) ** j1 * mp.mpf(d["xi"][j1]) / mp.mpf(d["xi"][0])
                if gm * B["sign"][j1] > 0:
                    dl = (float(mp.log(abs(gm))) - B["ln_abs_B_over_B0"][j1]) / fA
            pts[N] = (le, dl)
    return dict(sorted(pts.items())), s1


REF = {}
for c in (5, 8):
    pts, _ = load(c)
    a, b, d = (pts[n][0] for n in (480, 960, 1920))
    p = math.log((a - b) / (b - d)) / math.log(2.0)
    REF[c] = {"N1": n1(c), "lim": d - (b - d) / (2.0 ** p - 1.0), "ns": np.array(sorted(pts)), "vs": np.array([pts[n][0] for n in sorted(pts)])}


def f(ref, z):
    R = REF[ref]
    ex = np.log(R["vs"] - R["lim"])
    base = math.exp(np.interp(math.log(1.652 * R["N1"]), np.log(R["ns"]), ex))
    return math.exp(np.interp(math.log(z * R["N1"]), np.log(R["ns"]), ex)) / base


pr("Values for an infinite matrix, read off with the common curve.  z = N / N_1.")
pr("")
pr("   c    N_1    sizes used (z)                                   ln eps limit (spread)      left at largest   rho_inf (range)        delta at largest   slope   delta_inf")
res = {}
for c in (5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 20):
    pts, s1 = load(c)
    N1 = n1(c)
    use = [n for n in pts if 1.6 < n / N1 < 13]
    if c in (5, 8):          # many sizes stored: take a coarse ladder
        want = [2.4, 3.5, 4.7, 6.0, 9.0, 12.0]
        use = sorted({min(use, key=lambda n: abs(n / N1 - z)) for z in want})
    if c in (6, 7):
        want = [2.0, 2.8, 3.7, 4.7, 5.6, 12.0, 18.0]
        allz = [n for n in pts if 1.6 < n / N1 < 20]
        use = sorted({min(allz, key=lambda n: abs(n / N1 - z)) for z in want})
    if len(use) < 2:
        continue
    lims = []
    for ref in (5, 8):
        if ref == c:
            continue
        for i in range(len(use)):
            for j in range(i + 1, len(use)):
                a, b = use[i], use[j]
                fa, fb = f(ref, a / N1), f(ref, b / N1)
                X = (pts[a][0] - pts[b][0]) / (fa - fb)
                lims.append(pts[a][0] - X * fa)
    lims.sort()
    lim = float(np.median(lims))
    q = max(1, len(lims) // 10)
    lo, hi = (lims[q], lims[-q - 1]) if len(lims) > 4 else (lims[0], lims[-1])
    big = use[-1]
    left = pts[big][0] - lim
    ld4 = D4[str(c)]["ln_delta4"] if str(c) in D4 else None
    rho = math.exp(lim - ld4) if ld4 is not None else float("nan")
    rlo, rhi = (math.exp(lo - ld4), math.exp(hi - ld4)) if ld4 is not None else (float("nan"), float("nan"))
    a, b = use[-2], use[-1]
    slope = (pts[a][1] - pts[b][1]) / (pts[a][0] - pts[b][0])
    dinf = pts[b][1] - slope * left
    pr("  %2d  %6.1f  %-46s  %10.5f (%.5f)   %8.5f     %7.4f (%.4f-%.4f)   %7.4f          %5.2f   %6.4f"
       % (c, N1, " ".join("%d(%.1f)" % (n, n / N1) for n in use)[:46], lim, hi - lo, left, rho, rlo, rhi, pts[big][1], slope, dinf))
    res[c] = {"N1": N1, "sizes": use, "ln_eps": [pts[n][0] for n in use], "delta": [pts[n][1] for n in use], "limit": lim,
              "limit_lo": lo, "limit_hi": hi, "rho_inf": rho, "rho_lo": rlo, "rho_hi": rhi, "slope": slope, "delta_inf": dinf, "s1": s1}
(ROOT / "exp33").mkdir(exist_ok=True)
(ROOT / "exp33" / "limits.json").write_text(json.dumps(res, indent=1))
(ROOT / "exp33" / "limits.txt").write_text("\n".join(out) + "\n")
