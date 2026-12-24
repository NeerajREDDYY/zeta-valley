"""Experiment 28c: the closed form of the constant C_k, tested on Dirichlet characters.

Run (one second):

    PYTHONPATH=src ./.venv/bin/python experiments/exp28c_closed_form_characters.py

Input: the full runs of experiment 26 (results/exp26/runs/<family>_d*_c*_N*_p*.json), which store for
every zero below 4 pi d the measured constant C and the exact lattice sum J (called I_k in
experiment 28).  Output: results/exp28/closed_form_characters.json and a printed table.

Claim (FINDINGS F28.8, with d = cut-off / conductor in place of c):

    C_k - I_k = 1/sqrt(1 - x_k^2) - 1,      x_k = gamma_k / (4 pi d).
"""
import glob
import json
import math
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
files = [g for g in sorted(glob.glob(str(ROOT / "results" / "exp26" / "runs" / "*.json"))) if "/eps_" not in g and "/odd_" not in g]
bins = ((0, .3), (.3, .5), (.5, .7), (.7, .8), (.8, .9))
print("T_k = C_k - I_k against 1/sqrt(1 - x^2) - 1: median ratio in bins of x; worst |C/(I + formula) - 1|")
print("%-28s zeros  %s   worst(x<0.5) worst(x<0.7)" % ("run", "  ".join("%.1f-%.1f" % b for b in bins)))
seen, by_d, out = set(), {}, {}
for f in files:
    d = json.loads(Path(f).read_text())
    key = (d["spec"], d["d"], d["N"])
    if key in seen:
        continue
    seen.add(key)
    dd = float(d["d"])
    x = np.array([float(z["gamma"]) for z in d["zeros"]]) / (4 * math.pi * dd)
    C = np.array([float(z["C"]) for z in d["zeros"]])
    J = np.array([float(z["J"]) for z in d["zeros"]])
    ok = x < 0.97
    x, C, J = x[ok], C[ok], J[ok]
    f0 = 1 / np.sqrt(1 - x * x) - 1
    T = C - J
    med = [float(np.median(T[(x >= lo) & (x < hi) & (f0 > 1e-4)] / f0[(x >= lo) & (x < hi) & (f0 > 1e-4)])) if ((x >= lo) & (x < hi) & (f0 > 1e-4)).sum() else None for lo, hi in bins]
    worst = [float(np.max(np.abs(C[x < h] / (J[x < h] + f0[x < h]) - 1))) for h in (0.5, 0.7)]
    name = Path(f).stem
    out[name] = {"family": d["spec"], "d": dd, "zeros": int(len(x)), "median_T_over_formula": dict(zip(["%g-%g" % b for b in bins], med)), "worst_error_of_C": {"x<0.5": worst[0], "x<0.7": worst[1]}}
    by_d.setdefault(dd, []).append((med, worst))
    print("%-28s %4d   %s    %.4f      %.4f" % (name, len(x), "  ".join("%7.3f" % v if v is not None else "    -  " for v in med), worst[0], worst[1]))
print()
for dd in sorted(by_d):
    a = np.array([[v if v is not None else np.nan for v in m] for m, w in by_d[dd]], dtype=float)
    b = np.array([w for m, w in by_d[dd]])
    print("d = %2d (%d runs): mean ratio per bin %s ; mean worst error of C: %.4f (x<0.5), %.4f (x<0.7)" % (dd, len(a), "  ".join("%.3f" % v for v in np.nanmean(a, axis=0)), b[:, 0].mean(), b[:, 1].mean()))
(ROOT / "results" / "exp28" / "closed_form_characters.json").write_text(json.dumps(out, indent=1))
print("\nwrote results/exp28/closed_form_characters.json")
