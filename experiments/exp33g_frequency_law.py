"""Experiment 33, part 9: registered test of the frequency law r - 1/r for the waves of rho(c) and delta(c)  (F33.6).

    PYTHONPATH=src ./.venv/bin/python experiments/exp33g_frequency_law.py [cmin cmax]

Reads results/exp33/limits.json (run exp33_limits.py first).  Quadratic trend removed.  Prints
  (1) the share of the wave explained by two waves with the FIXED frequencies 1.5 = 2 - 1/2 and 0.8333 = 3/2 - 2/3,
      and the same with more members of the family r - 1/r added;
  (2) the peaks of the periodogram;
  (3) for scale: two random frequencies (2000 tries), and the old guess 2 ln n.
Registered thresholds (F33.6, written before the scan 7.5625 to 10 was read): HELD if the fixed pair explains at
least 60% for rho and for delta AND the strongest peak of rho is in 1.44..1.56 AND another peak is in 0.77..0.89;
FAILED if the pair explains less than 40% for either; otherwise weak.
Output: results/exp33/frequency_law.txt, .json
"""
import json
import math
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1] / "results"
out = []


def pr(s=""):
    print(s, flush=True)
    out.append(s)


def fr(r):
    return r - 1.0 / r


cmin = float(sys.argv[1]) if len(sys.argv) > 1 else 4.0
cmax = float(sys.argv[2]) if len(sys.argv) > 2 else 10.0
lim = json.load(open(ROOT / "exp33" / "limits.json"))
cs = np.array(sorted(float(k) for k in lim if cmin - 1e-9 <= float(k) <= cmax + 1e-9 and abs(float(k) * 16 - round(float(k) * 16)) < 1e-9))
pr("Cut-offs %g to %g: %d values (step 1/16).  Quadratic trend removed." % (cs[0], cs[-1], len(cs)))
res = {}
for name, lab in (("rho_inf", "rho"), ("delta_inf", "delta")):
    y = np.array([lim["%g" % v][name] for v in cs])
    y = y - np.polyval(np.polyfit(cs, y, 2), cs)

    def expl(fs):
        A = np.vstack([f(2 * np.pi * q * cs) for q in fs for f in (np.cos, np.sin)] + [np.ones(len(cs))]).T
        co = np.linalg.lstsq(A, y, rcond=None)[0]
        return float(1 - np.var(y - A @ co) / np.var(y))

    grid = np.arange(0.3, 5.001, 0.01)
    pg = np.array([expl([q]) for q in grid])
    idx = [i for i in range(1, len(pg) - 1) if pg[i] > pg[i - 1] and pg[i] >= pg[i + 1]]
    idx = sorted(idx, key=lambda i: -pg[i])[:7]
    pair = expl([fr(2), fr(1.5)])
    rng = np.random.default_rng(7)
    rnd = sorted(expl(list(rng.uniform(0.4, 4.0, 2))) for _ in range(2000))
    pr("")
    pr("%s (rms of the wave %.4f):" % (lab, float(y.std())))
    pr("   fixed pair 1.5 and 0.8333:                 %.1f%%" % (100 * pair))
    pr("   one wave 1.5: %.1f%%;  one wave 0.8333: %.1f%%" % (100 * expl([fr(2)]), 100 * expl([fr(1.5)])))
    pr("   pair + 2.667 (r = 3):                      %.1f%%" % (100 * expl([fr(2), fr(1.5), fr(3)])))
    pr("   + 2.1 (r = 5/2):                           %.1f%%" % (100 * expl([fr(2), fr(1.5), fr(3), fr(2.5)])))
    pr("   + 0.583 (4/3) and 3.75 (4):                %.1f%%" % (100 * expl([fr(2), fr(1.5), fr(3), fr(2.5), fr(4 / 3), fr(4)])))
    pr("   + 1.067 (5/3) and 4.8 (5):                 %.1f%%" % (100 * expl([fr(2), fr(1.5), fr(3), fr(2.5), fr(4 / 3), fr(4), fr(5 / 3), fr(5)])))
    pr("   old guess 2 ln 2, 2 ln 3, 2 ln 4:          %.1f%%" % (100 * expl([2 * math.log(2), 2 * math.log(3), 2 * math.log(4)])))
    pr("   two random frequencies (2000 tries):       median %.1f%%, 95th percentile %.1f%%, 99th %.1f%%, best %.1f%%"
       % (100 * rnd[1000], 100 * rnd[1900], 100 * rnd[1980], 100 * rnd[-1]))
    pr("   peaks of the periodogram (frequency: share one wave explains): %s" % ", ".join("%.2f: %.0f%%" % (grid[i], 100 * pg[i]) for i in idx))
    res[lab] = {"pair": pair, "peaks": [(float(grid[i]), float(pg[i])) for i in idx], "random_99": rnd[1980]}
pk = res["rho"]["peaks"]
ok1 = res["rho"]["pair"] >= 0.60 and res["delta"]["pair"] >= 0.60
ok2 = 1.44 <= pk[0][0] <= 1.56 and any(0.77 <= f <= 0.89 for f, _ in pk)
bad = res["rho"]["pair"] < 0.40 or res["delta"]["pair"] < 0.40
pr("")
pr("Registered test: fixed pair explains %.1f%% (rho) and %.1f%% (delta); strongest peak of rho at %.2f; a peak in 0.77..0.89: %s"
   % (100 * res["rho"]["pair"], 100 * res["delta"]["pair"], pk[0][0], "yes" if any(0.77 <= f <= 0.89 for f, _ in pk) else "no"))
pr("VERDICT: %s" % ("HELD" if ok1 and ok2 else ("FAILED" if bad else "weak")))
(ROOT / "exp33" / "frequency_law.json").write_text(json.dumps(res, indent=1))
(ROOT / "exp33" / "frequency_law.txt").write_text("\n".join(out) + "\n")
