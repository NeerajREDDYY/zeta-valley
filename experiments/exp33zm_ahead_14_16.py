"""Experiment 33, part 38: a third look-ahead test for zeta, on new cut-offs above 14.

    PYTHONPATH=src:experiments ./.venv/bin/python experiments/exp33zm_ahead_14_16.py predict       (reads no measured value)
    PYTHONPATH=src:experiments ./.venv/bin/python experiments/exp33zm_ahead_14_16.py outcome [hi]  (default hi = 15.5)

Measured: ln eps at ONE matrix size per cut-off (2.4 times the last no-weight place), c = 4 to hi on the grid of sixteenths,
cubic trend removed.  Registered (F33.50): (1) formula 3 and (2) formula 1: correlation on the NEW cut-offs (c > 14);
(3) size and phase of the wave of 2 on the last two units of the scan (joint fit of the waves of 2..6 and the pairs 3/2, 7/5).
Output: results/exp33/ahead_14_16_prediction.json, results/exp33/ahead_14_16.txt
"""
import json
import sys

import numpy as np

import exp33p_wave_formula as wf
import exp33v_ahead_12_14 as v
import exp33y_which_cutoff as y
import exp33zb_formula3 as f3

OUT = v.OUT

if __name__ == "__main__":
    if sys.argv[1] == "predict":
        d = np.arange(14 + 1 / 16, 16 + 1e-9, 1 / 16)
        w1 = wf.formula("zeta", d)
        w3 = f3.formula3("zeta", d, pair_curve=True)
        (OUT / "ahead_14_16_prediction.json").write_text(json.dumps({"c": d.tolist(), "formula1": w1.tolist(), "formula3": w3.tolist()}, indent=1))
        print("formulas stored for %d cut-offs from %g to %g; formula 3 largest at c = %s; smallest at c = %s"
              % (len(d), d[0], d[-1], ", ".join("%g" % d[i] for i in np.argsort(-w3)[:4]), ", ".join("%g" % d[i] for i in np.argsort(w3)[:4])))
    else:
        hi = float(sys.argv[2]) if len(sys.argv) > 2 else 15.5
        r = v.rows(4, hi)
        d = np.array([x[0] for x in r]); le = np.array([x[1] for x in r])
        yv = wf.detr(d, le)
        new = d > 14.0001
        lines = ["zeta, ln eps at one matrix size (2.4 times the last no-weight place), c = 4 to %g: %d points, %d NEW ones above 14 (largest c = %g)" % (hi, len(d), int(new.sum()), d[-1])]
        if new.sum() >= 12:
            for name, w in (("formula 3", wf.detr(d, f3.formula3("zeta", d, pair_curve=True))), ("formula 1", wf.detr(d, wf.formula("zeta", d)))):
                cc = float(np.corrcoef(w[new], yv[new])[0, 1])
                lines.append("   %s: correlation on the NEW points %.3f (all points %.3f); rms on the new points: formula %.4f, measured %.4f   REGISTERED (at least 0.7 HELD, below 0.4 FAILED) -> %s"
                             % (name, cc, float(np.corrcoef(w, yv)[0, 1]), float(w[new].std()), float(yv[new].std()), "HELD" if cc >= 0.7 else ("FAILED" if cc < 0.4 else "weak")))
            lo = d[-1] - 2
            m = d >= lo - 1e-9
            ns = [2, 3, 4, 5, 6]
            fr = [n - 1 / n for n in ns] + [5 / 6, 7 / 5 - 5 / 7]
            got = y.joint_fit(d[m], wf.detr(d[m], le[m]), fr)
            cells = []
            for i, n in enumerate(ns[:4]):
                pm, am = y.model_wave("zeta", n, d[m])
                cells.append("n = %d: %.2f (%+.3f)" % (n, got[i][1] / am, (got[i][0] - pm + 0.5) % 1 - 0.5))
            lines.append("   sizes on c = %g to %g (%d points; in brackets phase minus the law's):  %s" % (lo, d[-1], int(m.sum()), ";  ".join(cells)))
            pm, am = y.model_wave("zeta", 2, d[m])
            s2 = got[0][1] / am
            lines.append("   wave of 2: size %.2f   REGISTERED bands: 'curve' 0.71 to 0.91, 'kappa' 0.48 to 0.68  ->  %s" % (s2, "curve" if 0.71 <= s2 <= 0.91 else ("kappa" if 0.48 <= s2 <= 0.68 else "neither")))
        else:
            lines.append("   not enough new points yet")
        print("\n".join(lines))
        (OUT / "ahead_14_16.txt").write_text("\n".join(lines) + "\n")
