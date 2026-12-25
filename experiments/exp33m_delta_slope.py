"""Experiment 33, part 14: are the two key numbers independent?  delta (strength of the extra factor) against the
slope and the value of ln rho.

    PYTHONPATH=src ./.venv/bin/python experiments/exp33m_delta_slope.py

Fit on the fine scan c = 4 to 10 (step 1/16; quadratic trends removed; slope by central differences):
    wave of delta = a * (wave of d ln rho / dc) + b * (wave of ln rho).
Look-ahead test on c = 10 to 12 (step 1/8; linear trends removed; the same a and b, nothing refitted).
Registered (F33.14, before the scan 10.125 to 11.875 is read): correlation of the predicted and the measured wave of
delta on the 15 inner cut-offs 10.125 to 11.875 at least 0.6: HELD; below 0.3: FAILED; between: weak.
Output: results/exp33/delta_slope.txt
"""
import json
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1] / "results"
out = []


def pr(s=""):
    print(s, flush=True)
    out.append(s)


lim = json.load(open(ROOT / "exp33" / "limits.json"))


def series(cs):
    return np.log(np.array([lim["%g" % c]["rho_inf"] for c in cs])), np.array([lim["%g" % c]["delta_inf"] for c in cs])


def waves(cs, deg):
    lr, dl = series(cs)
    h = cs[1] - cs[0]
    sl = (lr[2:] - lr[:-2]) / (2 * h)
    ci = cs[1:-1]
    det = lambda y: y - np.polyval(np.polyfit(ci, y, deg), ci)
    return ci, det(dl[1:-1]), det(sl), det(lr[1:-1])


fine = np.array(sorted(float(k) for k in lim if 4 <= float(k) <= 10 and abs(float(k) * 16 - round(float(k) * 16)) < 1e-9))
ci, d, s, v = waves(fine, 2)
A = np.vstack([s, v]).T
co = np.linalg.lstsq(A, d, rcond=None)[0]
pr("Fit on c = 4 to 10 (%d inner points): wave of delta = %.4f x slope %+.4f x ln rho;  explains %.1f%%;  correlation of delta with the slope alone %+.3f, with ln rho alone %+.3f"
   % (len(ci), co[0], co[1], 100 * (1 - np.var(d - A @ co) / np.var(d)), float(np.corrcoef(d, s)[0, 1]), float(np.corrcoef(d, v)[0, 1])))
# the same on the two halves, as a check that the two numbers are stable
for lo, hi in ((4, 7), (7, 10)):
    m = (ci >= lo) & (ci <= hi)
    c2 = np.linalg.lstsq(A[m], d[m], rcond=None)[0]
    pr("   half %g to %g: %.4f x slope %+.4f x ln rho (explains %.1f%%);  the other half's numbers explain %.1f%% here"
       % (lo, hi, c2[0], c2[1], 100 * (1 - np.var(d[m] - A[m] @ c2) / np.var(d[m])),
          100 * (1 - np.var(d[m] - A[m] @ np.linalg.lstsq(A[~m], d[~m], rcond=None)[0]) / np.var(d[m]))))
new = np.array([10 + k / 8 for k in range(0, 17)])
if all("%g" % c in lim for c in new):
    cj, d2, s2, v2 = waves(new, 1)
    pred = co[0] * s2 + co[1] * v2
    cc = float(np.corrcoef(pred, d2)[0, 1])
    pr("")
    pr("Look-ahead on c = 10 to 12 (step 1/8, %d inner points), nothing refitted:" % len(cj))
    pr("   c:         " + " ".join("%7.3f" % x for x in cj))
    pr("   predicted: " + " ".join("%+7.3f" % x for x in pred))
    pr("   measured:  " + " ".join("%+7.3f" % x for x in d2))
    pr("   correlation %+.3f;  rms error %.4f against rms of the measured wave %.4f" % (cc, float(np.sqrt(np.mean((pred - d2) ** 2))), float(d2.std())))
    pr("   REGISTERED VERDICT: %s" % ("HELD" if cc >= 0.6 else ("FAILED" if cc < 0.3 else "weak")))
else:
    pr("")
    pr("Look-ahead on c = 10 to 12: scan not complete yet.")
(ROOT / "exp33" / "delta_slope.txt").write_text("\n".join(out) + "\n")
