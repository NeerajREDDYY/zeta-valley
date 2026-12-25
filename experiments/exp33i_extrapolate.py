"""Experiment 33, part 11: does the frequency law predict rho(c) and delta(c) AHEAD, beyond the range it was fitted on?

    PYTHONPATH=src ./.venv/bin/python experiments/exp33i_extrapolate.py            (prediction; outcome when the scan exists)

Fit on the fine scan c = 4 to 10 (97 cut-offs) plus the three whole cut-offs 11, 12, 13 (known before; they anchor the
slow trend):   y(c) = a + b ln c + sum over the fixed frequencies f of (A_f cos 2 pi f c + B_f sin 2 pi f c).
Two versions: "pair" (f = 1.5, 0.8333: the registered law) and "family" (also 2.667, 2.1, 0.583, 3.75, 1.067).
Prediction for the 14 new cut-offs 10.125, 10.25, ..., 11.875 (without 11).
Registered (F33.10, before the scan 10.125 to 11.875 is read): for rho, the correlation between the predicted and the
measured deviation from the slow trend (both taken about the fitted trend a + b ln c), "pair" version, is at least
0.6: HELD; below 0.3: FAILED; between: weak.  The same for delta, counted on its own.
Output: results/exp33/extrapolate.txt, .json
"""
import json
import math
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1] / "results"
out = []


def pr(s=""):
    print(s, flush=True)
    out.append(s)


def fr(r):
    return r - 1.0 / r


PAIR = [fr(2), fr(1.5)]
FAMILY = PAIR + [fr(3), fr(2.5), fr(4 / 3), fr(4), fr(5 / 3)]
lim = json.load(open(ROOT / "exp33" / "limits.json"))
fit_c = np.array(sorted(float(k) for k in lim if 4 <= float(k) <= 10 and abs(float(k) * 16 - round(float(k) * 16)) < 1e-9) + [11.0, 12.0, 13.0])
new_c = np.array([10 + k / 8 for k in range(1, 16) if k != 8])


def design(c, fs):
    return np.vstack([np.ones(len(c)), np.log(c)] + [f(2 * np.pi * q * c) for q in fs for f in (np.cos, np.sin)]).T


res = {"new_c": new_c.tolist()}
for name, lab in (("rho_inf", "rho"), ("delta_inf", "delta")):
    y = np.array([lim["%g" % v][name] for v in fit_c])
    pr("%s: fit on %d cut-offs (4 to 10, and 11, 12, 13)" % (lab, len(fit_c)))
    for vname, fs in (("pair", PAIR), ("family", FAMILY)):
        co = np.linalg.lstsq(design(fit_c, fs), y, rcond=None)[0]
        fit = design(fit_c, fs) @ co
        pred = design(new_c, fs) @ co
        trend = co[0] + co[1] * np.log(new_c)
        pr("   %-6s: trend %.3f %+.3f ln c;  explains %.1f%% of the variance about the trend on the fitted range;  rms left %.4f"
           % (vname, co[0], co[1], 100 * (1 - np.var(y - fit) / np.var(y - co[0] - co[1] * np.log(fit_c))), float(np.std(y - fit))))
        res["%s_%s" % (lab, vname)] = {"pred": pred.tolist(), "trend": trend.tolist()}
        have = all("%g" % v in lim for v in new_c)
        pr("       c:        " + " ".join("%7.3f" % v for v in new_c))
        pr("       predicted:" + " ".join("%7.3f" % v for v in pred))
        if have:
            meas = np.array([lim["%g" % v][name] for v in new_c])
            pr("       measured: " + " ".join("%7.3f" % v for v in meas))
            cc = float(np.corrcoef(pred - trend, meas - trend)[0, 1])
            pr("       OUTCOME: correlation of predicted and measured deviation from the trend: %+.3f;  rms error %.4f against rms of the measured deviation %.4f"
               % (cc, float(np.sqrt(np.mean((pred - meas) ** 2))), float(np.sqrt(np.mean((meas - trend) ** 2)))))
            res["%s_%s" % (lab, vname)].update({"measured": meas.tolist(), "correlation": cc})
            if vname == "pair":
                pr("       REGISTERED VERDICT (%s, pair): %s" % (lab, "HELD" if cc >= 0.6 else ("FAILED" if cc < 0.3 else "weak")))
    pr("")
(ROOT / "exp33" / "extrapolate.json").write_text(json.dumps(res, indent=1))
(ROOT / "exp33" / "extrapolate.txt").write_text("\n".join(out) + "\n")
