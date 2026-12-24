"""How does the gap between the measured ground state and the prolate guess depend on the matrix size N?
kappa_N = [ln G_meas(N) - ln G_B] / s^2 averaged over the first modes with s < 3, and at s near 8;
also eps(N)/delta_4."""
import glob
import json
import re
import sys

import mpmath as mp
import numpy as np

sys.path.insert(0, "results/exp24/theory_helper")
from common import HERE, Xi, load_runs

mp.mp.dps = 60
runs = load_runs()
for path in glob.glob(str(HERE / "extraN_c*_N*.json")):
    c, N = map(int, re.search(r"c(\d+)_N(\d+)", path).groups())
    d = json.load(open(path))
    if N in runs.get(c, {}):
        continue
    d["xi"] = [mp.mpf(x) for x in d["xi"]]
    d["L"] = mp.mpf(d["L"]); d["eps"] = mp.mpf(d["smallest_eigenvalue"])
    runs[c][N] = d
Xi0 = Xi(0)
for c in sorted(runs):
    T = json.load(open(HERE / ("t3_c%d.json" % c)))
    sub = T["sub"]
    rows = {r["j"] // sub: r for r in T["rows"] if r["j"] % sub == 0}
    B0 = mp.mpf(rows[0]["B_re"]); d4 = mp.mpf(T["delta4"])
    L = mp.log(c)
    js = [j for j in range(1, 400) if float(2 * mp.pi * j / L) / c < 3.0]
    j8 = int(round(8.0 * c * float(L) / (2 * np.pi)))
    X = {j: Xi(2 * mp.pi * j / L) / Xi0 for j in js + [j8]}
    print("c = %d" % c)
    prev = None
    for N in sorted(runs[c]):
        d = runs[c][N]
        xi = d["xi"]
        def dl(j):
            gm = (-1) ** j * xi[j] / xi[0] / X[j]
            gB = mp.mpf(rows[j]["B_re"]) / B0 / X[j]
            return float(mp.log(gm / gB))
        s2 = lambda j: (float(2 * mp.pi * j / L) / c) ** 2
        kap = float(np.mean([dl(j) / s2(j) for j in js]))
        k8 = dl(j8) / s2(j8) if j8 < N else float("nan")
        line = "   N = %5d  eps/delta_4 = %8.4f   kappa(s<3) = %.4e   kappa(s=8) = %.4e" % (
            N, float(d["eps"] / d4), kap, k8)
        if prev:
            line += "   step in kappa: %.3e   step in eps/delta_4: %.4f" % (kap - prev[0], float(d["eps"] / d4) - prev[1])
        prev = (kap, float(d["eps"] / d4))
        print(line)
