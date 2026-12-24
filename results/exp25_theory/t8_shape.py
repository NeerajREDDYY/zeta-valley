"""T8: the shape in height of the extra factor  D(s) = ln G_meas - ln G_B  (measured ground state against the prolate guess B).
Candidates:  (i) kappa s^2;  (ii) -delta ln cos(p/2)  (a change of the index);  (iii) delta' sin^2(p/2) (a change of the cut-off);
(iv) -delta'' ln cos p.   sin p = x = s/(4 pi).   For each run: delta_i(s) = D(s)/shape_i(s) at several s; a good shape gives a constant.
Also the limit N -> infinity for c = 20 by Aitken (N = 480, 960, 1920), mode by mode.     Output: t8_shape.txt
"""
import json, math, sys
import mpmath as mp
import numpy as np
sys.path.insert(0, "results/exp25_theory")
from common import Xi
ROOT = "results/"
mp.mp.dps = 60
out = open(ROOT + "exp25_theory/t8_shape.txt", "w")
def pr(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); out.write(s + "\n")
Xi0 = Xi(0)
def profile(c, path, svals):
    T = json.load(open(ROOT + "exp24/theory_helper/t3_c%d.json" % c))
    sub = T["sub"]; rows = {r["j"] // sub: r for r in T["rows"] if r["j"] % sub == 0}
    B0 = mp.mpf(rows[0]["B_re"]); L = mp.log(c)
    d = json.load(open(ROOT + path)); xs = d.get("xi", d.get("xi_unit"))
    res = []
    for S in svals:
        j = int(round(S * c * float(L) / (2 * math.pi)))
        if j not in rows or j >= len(xs):
            res.append((S, float("nan"))); continue
        t = 2 * mp.pi * j / L
        X = Xi(t) / Xi0
        gm = (-1) ** j * mp.mpf(xs[j]) / mp.mpf(xs[0]) / X
        gB = mp.mpf(rows[j]["B_re"]) / B0 / X
        res.append((float(t) / c, float(mp.log(gm / gB))))
    return res
shapes = (("kappa s^2", lambda s: s * s),
          ("-ln cos(p/2)", lambda s: -math.log(math.cos(math.asin(s / (4 * math.pi)) / 2))),
          ("2 sin^2(p/2)", lambda s: 2 * math.sin(math.asin(s / (4 * math.pi)) / 2) ** 2),
          ("-(1/4) ln cos p", lambda s: -0.25 * math.log(math.cos(math.asin(s / (4 * math.pi))))))
svals = (1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 9.0, 10.0, 11.0, 11.5)
runs = ((5, "exp24/theory_helper/extraN_c5_N1920.json"), (8, "exp24/theory_helper/extraN_c8_N1920.json"),
        (13, "exp24/theory_helper/extraN_c13_N1920.json"), (20, "exp25/runs/c20_N1920.json"), (30, "exp25/runs/c30_N1440.json"),
        (40, "exp19/runs/c40_N800.json"), (50, "exp19/runs/c50_N1040.json"))
store = {}
for c, path in runs:
    P = profile(c, path, svals); store[c] = P
    pr("c = %d   (%s)" % (c, path))
    pr("      s:                  " + " ".join("%9.2f" % s for s, _ in P))
    pr("      D(s) = ln(G/G_B):   " + " ".join("%9.5f" % v for _, v in P))
    for name, f in shapes:
        vals = [v / f(s) for s, v in P]
        k = 1263.309 if name == "kappa s^2" else 1.0       # 128 pi^2: turns kappa into the same unit as delta
        pr("      D / (%-15s) %s: " % (name, "x 128 pi^2" if k != 1 else "          ") + " ".join("%9.4f" % (k * v) for v in vals)
           + "    spread (max/min) = %.3f" % (max(vals) / min(vals)))
    pr("")
pr("c = 20: limit N -> infinity mode by mode (Aitken on N = 480, 960, 1920), then divided by -ln cos(p/2)")
P = [profile(20, p, svals) for p in ("exp19/runs/c20_N480.json", "exp24/theory_helper/extraN_c20_N960.json", "exp25/runs/c20_N1920.json")]
line = []
for i in range(len(svals)):
    s = P[2][i][0]; a, b, cc = P[0][i][1], P[1][i][1], P[2][i][1]
    d1, d2 = b - a, cc - b
    lim = cc - d2 * d2 / (d2 - d1)
    line.append((s, lim, lim / shapes[1][1](s), math.log(d1 / d2) / math.log(2)))
pr("      s:                  " + " ".join("%9.2f" % t[0] for t in line))
pr("      D limit:            " + " ".join("%9.5f" % t[1] for t in line))
pr("      delta = D/(-ln cos(p/2)): " + " ".join("%9.4f" % t[2] for t in line))
pr("      power p of 1/N:     " + " ".join("%9.2f" % t[3] for t in line))
