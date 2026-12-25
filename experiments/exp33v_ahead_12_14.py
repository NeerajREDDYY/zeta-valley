"""Experiment 33, part 22: a second look-ahead test of the whole-wave formula for zeta, on c = 12 to 14.

    PYTHONPATH=src:experiments ./.venv/bin/python experiments/exp33v_ahead_12_14.py predict     (before the scan; reads no measured value)
    PYTHONPATH=src:experiments ./.venv/bin/python experiments/exp33v_ahead_12_14.py outcome

Measured: ln eps at ONE matrix size for every cut-off (the stored size closest to 2.4 times the last no-weight place),
c = 4 to 14 on the grid of sixteenths that exists, cubic trend removed.  Formula: exp33p_wave_formula.formula("zeta", c)
(F33.21: prime powers up to 16, pair waves with r - 1/r >= 0.4, K = 0.70), with the same trend removed.
Registered (F33.27): correlation on the NEW cut-offs (12 < c <= 14, not 13) at least 0.7 -> HELD, below 0.4 -> FAILED.
Output: results/exp33/ahead_12_14_prediction.json, results/exp33/ahead_12_14.txt
"""
import glob
import json
import math
import re
import sys
from pathlib import Path

import numpy as np

import exp33_runs as runs
import exp33p_wave_formula as wf

OUT = Path(__file__).resolve().parents[1] / "results" / "exp33"


def rows(lo, hi):
    by = {}
    for f in glob.glob(str(OUT / "runs" / "c*_N*.json")):
        m = re.match(r"c(\d+)(?:p(\d+))?_N(\d+)\.json", Path(f).name)
        c = float(m.group(1) + "." + (m.group(2) or "0"))
        if lo - 1e-9 <= c <= hi + 1e-9 and abs(c * 16 - round(c * 16)) < 1e-9:
            by.setdefault(c, []).append((int(m.group(3)), f))
    out = []
    for c in sorted(by):
        want = 2.4 * runs.n1(c)
        N, f = min(by[c], key=lambda t: abs(t[0] - want))
        if abs(N / want - 1) < 0.08:
            out.append((c, math.log(float(json.load(open(f))["smallest_eigenvalue"])), N))
    return out


if __name__ == "__main__":
    if sys.argv[1] == "predict":
        d = np.arange(12 + 1 / 16, 14 + 1e-9, 1 / 16)
        w = wf.formula("zeta", d)
        (OUT / "ahead_12_14_prediction.json").write_text(json.dumps({"c": d.tolist(), "W": w.tolist()}, indent=1))
        print("formula stored for %d cut-offs from %g to %g; largest at c = %s; smallest at c = %s"
              % (len(d), d[0], d[-1], ", ".join("%g" % d[i] for i in np.argsort(-w)[:4]), ", ".join("%g" % d[i] for i in np.argsort(w)[:4])))
    else:
        r = rows(4, 14)
        d = np.array([x[0] for x in r])
        le = np.array([x[1] for x in r])
        y = wf.detr(d, le)
        w = wf.detr(d, wf.formula("zeta", d))
        w1 = wf.detr(d, wf.formula("zeta", d, pairs=False))
        new = (d > 12.0001) & (np.abs(d - 13) > 1e-6)
        lines = ["zeta, ln eps at one matrix size (2.4 times the last no-weight place), c = 4 to 14: %d points, %d NEW ones above 12" % (len(d), int(new.sum()))]
        if new.sum() >= 8:
            cc = float(np.corrcoef(w[new], y[new])[0, 1])
            lines.append("   correlation formula / measured on the NEW points: %.3f   (single waves only: %.3f;  all points: %.3f)"
                         % (cc, float(np.corrcoef(w1[new], y[new])[0, 1]), float(np.corrcoef(w, y)[0, 1])))
            lines.append("   rms on the new points: formula %.4f, measured %.4f" % (float(w[new].std()), float(y[new].std())))
            lines.append("   REGISTERED (at least 0.7 HELD, below 0.4 FAILED)  ->  %s" % ("HELD" if cc >= 0.7 else ("FAILED" if cc < 0.4 else "weak")))
            import exp33zb_formula3 as f3
            w3 = wf.detr(d, f3.formula3("zeta", d, pair_curve=True))
            c3 = float(np.corrcoef(w3[new], y[new])[0, 1])
            lines.append("   formula 3 (F33.37: every term times t/(t + 1.74), t = cut-off / largest number of the term): correlation on the NEW points %.3f  (all points: %.3f); rms %.4f"
                         % (c3, float(np.corrcoef(w3, y)[0, 1]), float(w3[new].std())))
            lines.append("   REGISTERED for formula 3 (at least 0.7 HELD, below 0.4 FAILED)  ->  %s;   better than formula 1: %s" % ("HELD" if c3 >= 0.7 else ("FAILED" if c3 < 0.4 else "weak"), "yes" if c3 > cc else "no"))
        else:
            lines.append("   not enough new points yet")
        print("\n".join(lines))
        (OUT / "ahead_12_14.txt").write_text("\n".join(lines) + "\n")
