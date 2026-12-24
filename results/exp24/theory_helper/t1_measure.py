"""T1: from the stored ground states compute G_c(t_j) and phi_c(s) = (1/c) ln G_c(s c).

Writes t1_G.json: for each c and N the lists t_j, sign(G), ln|G|, and ln|xi_j/xi_0|.
"""
import json
import sys

import mpmath as mp

sys.path.insert(0, "results/exp24/theory_helper")
from common import HERE, Xi, load_runs

runs = load_runs()
Xi0 = Xi(0)
out = {}
for c in sorted(runs):
    for N in sorted(runs[c]):
        d = runs[c][N]
        xi, L = d["xi"], d["L"]
        tmax = 16.0 * c
        jmax = min(N, int(tmax * float(L) / (2 * mp.pi)))
        rec = {"L": float(L), "eps": mp.nstr(d["eps"], 30), "t": [], "sign": [], "lnabsG": [], "lnabs_xi": [],
               "lnabs_Xi": []}
        for j in range(1, jmax + 1):
            t = 2 * mp.pi * j / L
            X = Xi(t) / Xi0
            r = (-1) ** j * xi[j] / xi[0]
            g = r / X
            rec["t"].append(float(t))
            rec["sign"].append(1 if g > 0 else -1)
            rec["lnabsG"].append(float(mp.log(abs(g))))
            rec["lnabs_xi"].append(float(mp.log(abs(r))))
            rec["lnabs_Xi"].append(float(mp.log(abs(X))))
        out["%d_%d" % (c, N)] = rec
        print(c, N, "done", flush=True)
(HERE / "t1_G.json").write_text(json.dumps(out))
