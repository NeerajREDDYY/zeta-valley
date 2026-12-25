"""Experiment 32, part 9: one common curve for the settling of the lowest eigenvalue after the last no-weight place.

    PYTHONPATH=src ./.venv/bin/python experiments/exp32i_common_curve.py

z = N / N_1, where N_1 is the last place with no weight (level formula, exp32d part A; about c^2 ln c).
f(z) = [ln eps(N) - limit] / [ln eps(1.652 N_1) - limit]   (the share of the way that is still left).
Part 1: f(z) at c = 5 and c = 8, where the limit is firm (matrix up to 1920 = 60 and 16 times N_1).
Part 2: c = 13.  Three stored sizes (960, 1440, 1920) and two unknowns (scale X, limit): every pair of sizes
        gives a limit; if the curve is common, the three limits agree.  Prediction for matrix 2400.
Part 3: c = 20.  Two sizes after 1.652 N_1 (1920, 2400): scale and limit, and numbers for 2880 and 3840.
Part 4: outcome, if results/exp25/runs/c13_N2400.json exists.
Nothing is fitted except the two numbers (scale, limit) per cut-off named above.
Output: results/exp32/common_curve.txt, .json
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


def lneps(path):
    d = json.load(open(path))
    return int(d["N"]), float(mp.log(mp.mpf(d["smallest_eigenvalue"])))


data = {}
for c in (5, 8, 13, 20):
    pts = {}
    for pat in ("exp32/scan/c%d_N*.json", "exp24/theory_helper/extraN_c%d_N*.json", "exp25/runs/c%d_N*.json", "exp19/runs/c%d_N*.json"):
        for f in sorted(glob.glob(str(ROOT / (pat % c)))):
            try:
                n, v = lneps(f)
            except (KeyError, ValueError):
                continue
            pts.setdefault(n, v)
    data[c] = dict(sorted(pts.items()))
pred = json.load(open(ROOT / "exp32" / "dips.json"))["predicted"]
N1 = {c: pred[str(c)]["1"] for c in data}

# limits at c = 5 and 8: power law through the three largest sizes 480, 960, 1920
LIM = {}
for c in (5, 8):
    a, b, d = (data[c][n] for n in (480, 960, 1920))
    p = math.log((a - b) / (b - d)) / math.log(2.0)
    LIM[c] = d - (b - d) / (2.0 ** p - 1.0)
    pr("c = %d: N_1 = %.1f, %d sizes, power through 480, 960, 1920 = %.2f, limit of ln eps = %.5f" % (c, N1[c], len(data[c]), p, LIM[c]))


def f(c, z):
    ns = np.array(sorted(data[c]))
    ex = np.log(np.array([data[c][n] for n in ns]) - LIM[c])
    base = math.exp(np.interp(math.log(1.652 * N1[c]), np.log(ns), ex))
    return math.exp(np.interp(math.log(z * N1[c]), np.log(ns), ex)) / base


pr("")
pr("PART 1. Share of the way still left, f(z), z = N / N_1 (1 at z = 1.652 by definition)")
ZS = (1.652, 2.065, 2.478, 3.305, 4.0, 5.0, 6.0, 8.0, 12.0)
pr("   z      " + "  ".join("%7.3f" % z for z in ZS))
for c in (5, 8):
    pr("   c = %d  " % c + "  ".join("%7.4f" % f(c, z) for z in ZS))
res = {"N1": N1, "limits_5_8": LIM, "f": {str(c): {str(z): f(c, z) for z in ZS} for c in (5, 8)}}

pr("")
pr("PART 2. c = 13 (N_1 = %.1f): stored sizes 960, 1440, 1920 are z = %.3f, %.3f, %.3f; matrix 2400 is z = %.3f"
   % (N1[13], 960 / N1[13], 1440 / N1[13], 1920 / N1[13], 2400 / N1[13]))
E = data[13]
preds = []
for c in (5, 8):
    fs = {n: f(c, n / N1[13]) for n in (960, 1440, 1920, 2400)}
    for a, b in ((960, 1440), (1440, 1920), (960, 1920)):
        X = (E[a] - E[b]) / (fs[a] - fs[b])
        lim = E[a] - X * fs[a]
        e24 = lim + X * fs[2400]
        preds.append(e24)
        pr("   curve of c = %d, sizes %4d and %4d:  scale X = %.5f   limit = %.5f   ln eps(2400) = %.6f   fall from 1920 = %.5f"
           % (c, a, b, X, lim, e24, E[1920] - e24))
a, b, d = E[960], E[1440], E[1920]
lo, hi = 0.3, 5.0
for _ in range(200):
    p = 0.5 * (lo + hi)
    g = (a - b) / (b - d) - (960.0 ** -p - 1440.0 ** -p) / (1440.0 ** -p - 1920.0 ** -p)
    if g > 0:
        lo = p
    else:
        hi = p
bb = (b - d) / (1440.0 ** -p - 1920.0 ** -p)
limp = d - bb * 1920.0 ** -p
e24p = limp + bb * 2400.0 ** -p
pr("   power law through 960, 1440, 1920:   power %.3f               limit = %.5f   ln eps(2400) = %.6f   fall from 1920 = %.5f"
   % (p, limp, e24p, d - e24p))
pr("   common curve: ln eps(2400) between %.6f and %.6f (fall %.5f to %.5f);  power law: %.6f (fall %.5f)"
   % (max(preds), min(preds), d - max(preds), d - min(preds), e24p, d - e24p))
res["c13"] = {"curve_predictions_ln_eps_2400": preds, "power_law_prediction": e24p, "power": p, "power_law_limit": limp}

pr("")
pr("PART 3. c = 20 (N_1 = %.1f): 1920 and 2400 are z = %.3f and %.3f" % (N1[20], 1920 / N1[20], 2400 / N1[20]))
E20 = data[20]
if 2400 in E20:
    step = E20[1920] - E20[2400]
    for c in (5, 8):
        f19, f24, f28, f38 = (f(c, n / N1[20]) for n in (1920, 2400, 2880, 3840))
        X = step / (f19 - f24)
        lim = E20[1920] - X * f19
        pr("   curve of c = %d:  fall 1920 -> 2400 = %.6f,  scale X = %.5f,  limit of ln eps = %.4f  (%.4f below the value at 1920);"
           "  ln eps(2880) = %.4f, ln eps(3840) = %.4f" % (c, step, X, lim, E20[1920] - lim, lim + X * f28, lim + X * f38))
        res.setdefault("c20", {})[str(c)] = {"X": X, "limit": lim, "ln_eps_2880": lim + X * f28, "ln_eps_3840": lim + X * f38}

p13 = ROOT / "exp25" / "runs" / "c13_N2400.json"
if p13.exists():
    n, v = lneps(p13)
    pr("")
    pr("PART 4. Outcome at c = 13, matrix 2400: ln eps = %.6f, fall from 1920 = %.5f" % (v, E[1920] - v))
    pr("   common curve said %.6f to %.6f; power law said %.6f" % (max(preds), min(preds), e24p))
    res["c13"]["measured_ln_eps_2400"] = v

# PART 5 (added 25 December 2026, 06:45, before the runs at matrix 960): the curve used as a tool at c = 6 and c = 7,
# where only small matrices are stored (up to 300 and 390).
pr("")
pr("PART 5. c = 6 and c = 7: limit and the value at matrix 960, from the stored small sizes and the common curve")
for c, sizes in ((6, (100, 150, 200, 250, 300)), (7, (140, 180, 230, 300, 390))):
    pts = {}
    for fpath in sorted(glob.glob(str(ROOT / ("exp32/scan/c%d_N*.json" % c)))):
        n, v = lneps(fpath)
        pts[n] = v
    n1 = pred[str(c)]["1"]
    ns = np.array(sorted(pts))
    vs = np.array([pts[n] for n in ns])

    def Ec(N):
        return float(np.interp(N, ns, vs))
    lims, e960 = [], []
    for ref in (5, 8):
        pairs = list(zip(sizes[:-1], sizes[1:])) + [(sizes[0], sizes[-1])]
        for a_, b_ in pairs:
            fa, fb = f(ref, a_ / n1), f(ref, b_ / n1)
            X = (Ec(a_) - Ec(b_)) / (fa - fb)
            lim = Ec(a_) - X * fa
            lims.append(lim)
            e960.append(lim + X * f(ref, 960 / n1))
    lims_s, e_s = sorted(lims), sorted(e960)
    # the usual way: power law through the three largest stored sizes
    a3, b3, d3 = sizes[-3], sizes[-2], sizes[-1]
    ea, eb, ed = Ec(a3), Ec(b3), Ec(d3)
    lo, hi = 0.3, 6.0
    for _ in range(200):
        pw = 0.5 * (lo + hi)
        g = (ea - eb) / (eb - ed) - (a3 ** -pw - b3 ** -pw) / (b3 ** -pw - d3 ** -pw)
        if g > 0:
            lo = pw
        else:
            hi = pw
    bb = (eb - ed) / (b3 ** -pw - d3 ** -pw)
    limp = ed - bb * d3 ** -pw
    pr("   c = %d (N_1 = %.1f; sizes %s, z = %.2f to %.2f; ln eps at %d = %.6f):" % (c, n1, sizes, sizes[0] / n1, sizes[-1] / n1, d3, ed))
    pr("      common curve, 10 pairs: limit %.5f to %.5f (middle 8: %.5f to %.5f);  ln eps(960) = %.5f to %.5f (middle 8: %.5f to %.5f)"
       % (lims_s[0], lims_s[-1], lims_s[1], lims_s[-2], e_s[0], e_s[-1], e_s[1], e_s[-2]))
    pr("      power law through %d, %d, %d: power %.2f, limit %.5f, ln eps(960) = %.5f" % (a3, b3, d3, pw, limp, limp + bb * 960.0 ** -pw))
    res["c%d" % c] = {"limits": lims, "ln_eps_960_curve": e960, "power": pw, "power_law_limit": limp, "ln_eps_960_power_law": limp + bb * 960.0 ** -pw}
    p960 = ROOT / "exp25" / "runs" / ("c%d_N960.json" % c)
    if p960.exists():
        n, v = lneps(p960)
        pr("      OUTCOME: ln eps(960) = %.6f" % v)
        res["c%d" % c]["measured_ln_eps_960"] = v
(ROOT / "exp32" / "common_curve.json").write_text(json.dumps(res, indent=1))
(ROOT / "exp32" / "common_curve.txt").write_text("\n".join(out) + "\n")
