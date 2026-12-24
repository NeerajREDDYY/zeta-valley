"""Experiment 26b: the power of d in the lowest eigenvalue of the ODD block, refitted family by family.

Run (one second):

    PYTHONPATH=src ./.venv/bin/python experiments/exp26b_odd_block_refit.py

Input: results/exp26/runs/odd_<family>_d<d>_c<c>_k<k>_N<N>_p<bits>.json (experiment 26): the lowest
eigenvalue mu of the odd block for every whole d = c/q from 4 to 20, at matrix sizes k = N/(d ln d)
of about 4 and 8 for every d, 16 for d up to 10-16 and 32 for the smallest d.
Output: results/exp26/odd_block_refit.json and a printed table.

Model:  -ln mu = 4 pi d - p ln d + C.  rStation paper 80 states p = 9/2 for real odd characters.
The script fits p freely (least squares over d = 4..20) in three ways:
  (a) the largest matrix available at each d (this mixes relative sizes: 32 at small d, 8 at large d);
  (b) the same relative size k = 8 at every d;
  (c) an estimate for an infinite matrix: Aitken's rule on ln mu over the last three sizes where
      three exist; where only k = 4 and 8 exist, ln mu(8) minus the mean correction "8 to infinity"
      found at the d >= 8 that have three sizes (the correction grows with d up to about d = 8 and
      is flat after that in the data we have).
It also prints the spread of C over d when p is fixed to the candidate half-integers.
"""
import glob
import json
import math
import re
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
RUNS = ROOT / "results" / "exp26" / "runs"
data = {}
for f in glob.glob(str(RUNS / "odd_*.json")):
    r = json.loads(Path(f).read_text())
    data.setdefault(r["spec"], {}).setdefault(int(r["d"]), {})[int(r["kappa"])] = math.log(float(r["mu_odd"])) if float(r["mu_odd"]) > 0 else None
    if data[r["spec"]][int(r["d"])][int(r["kappa"])] is None:      # below double range: read the exponent from the string
        m, e = r["mu_odd"].split("e")
        data[r["spec"]][int(r["d"])][int(r["kappa"])] = math.log(float(m)) + int(e) * math.log(10.0)

CAND = {"chi3": (3.5, 4.5), "chi4": (3.5, 4.5), "chi7": (3.5, 4.5), "chi5": (2.5, 4.5), "chi8": (2.5, 4.5), "zeta": (6.5, 4.5)}
out = {}


def fit(D, lnmu):
    y = -np.array(lnmu) - 4 * math.pi * D                     # = -p ln d + C
    (p, C), *_ = np.linalg.lstsq(np.column_stack([-np.log(D), np.ones_like(D)]), y, rcond=None)
    return float(p), y


print("free power p in  -ln mu = 4 pi d - p ln d + C   (odd block, d = 4..20)")
print("family   p (a) largest   p (b) k = 8   p (c) infinite   rms of C over d for fixed p, ways (a) / (b) / (c)")
for fam in sorted(data):
    ds = sorted(data[fam])
    D = np.array(ds, float)
    largest = [data[fam][d][max(data[fam][d])] for d in ds]
    k8 = [data[fam][d][8] for d in ds]
    aitken = {}
    for d in ds:
        ks = sorted(data[fam][d])
        if len(ks) >= 3:
            x1, x2, x3 = (data[fam][d][k] for k in ks[-3:])
            den = (x3 - x2) - (x2 - x1)
            aitken[d] = x3 - (x3 - x2) ** 2 / den if abs(den) > 1e-14 else x3
    plateau = float(np.mean([data[fam][d][8] - aitken[d] for d in aitken if d >= 8]))
    inf = [aitken[d] if d in aitken else data[fam][d][8] - plateau for d in ds]
    res = {}
    for name, v in (("largest", largest), ("k8", k8), ("infinite", inf)):
        p, y = fit(D, v)
        res[name] = {"p": p, "rms_of_C": {str(q): float(np.std(y + q * np.log(D))) for q in CAND[fam]}}
    out[fam] = {"d": ds, "correction_8_to_infinity_plateau": plateau, **res}
    print("%-6s   %.2f            %.2f          %.2f             " % (fam, res["largest"]["p"], res["k8"]["p"], res["infinite"]["p"])
          + "   ".join("p = %.1f: %.2f / %.2f / %.2f" % (q, res["largest"]["rms_of_C"][str(q)], res["k8"]["rms_of_C"][str(q)], res["infinite"]["rms_of_C"][str(q)]) for q in CAND[fam]))
(ROOT / "results" / "exp26" / "odd_block_refit.json").write_text(json.dumps(out, indent=1))
print("wrote results/exp26/odd_block_refit.json")
