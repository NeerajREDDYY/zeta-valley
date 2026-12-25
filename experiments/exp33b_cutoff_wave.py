"""Experiment 33, part 4: are the swings of rho and delta with the cut-off waves of the prime powers?

    PYTHONPATH=src ./.venv/bin/python experiments/exp33b_cutoff_wave.py [cmin cmax]

Written BEFORE the fine scan (c = 4 ... 7.5 in steps of 1/16) was read (25 December 2026, 06:55, see FINDINGS F33).
Input: results/exp33/limits.json (run exp33_limits.py first): rho and delta for an infinite matrix at every cut-off.
Test: take away a polynomial of degree 2 in c, then the periodogram (least-squares amplitude of a wave of frequency f,
in cycles per unit of c).  Predicted places: f = 2 ln n for the prime powers n = 2, 3, 4, 5 (n = 5 only exists for
c > 5; n = 7 only above 7).  Control: n = 6.  HELD if the highest peaks of both periodograms lie at predicted places
(within 0.15) and the amplitude at the control is below half of the smallest prime-power peak.
Output: results/exp33/cutoff_wave.txt, .json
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


cmin = float(sys.argv[1]) if len(sys.argv) > 1 else 4.0
cmax = float(sys.argv[2]) if len(sys.argv) > 2 else 7.5
lim = json.load(open(ROOT / "exp33" / "limits.json"))
cs = sorted(float(k) for k in lim if cmin - 1e-9 <= float(k) <= cmax + 1e-9)
c = np.array(cs)
step = np.min(np.diff(c))
grid_ok = np.allclose(np.diff(c), step)
pr("cut-offs: %d values from %g to %g, step %g%s" % (len(c), c[0], c[-1], step, "" if grid_ok else "  (NOT an even grid)"))
res = {"c": cs}
FREQ = {n: 2 * math.log(n) for n in (2, 3, 4, 5, 6, 7)}
KIND = {2: "prime power", 3: "prime power", 4: "prime power", 5: "prime power (c > 5)", 6: "control", 7: "prime power (c > 7)"}
fs = np.arange(0.2, 0.5 / step - 0.2, 0.01)


def amp(y, f):
    A = np.vstack([np.cos(2 * math.pi * f * c), np.sin(2 * math.pi * f * c)]).T
    co = np.linalg.lstsq(A, y, rcond=None)[0]
    return float(np.hypot(*co))


verdicts = []
for name in ("rho_inf", "delta_inf"):
    y = np.array([lim["%g" % v][name] for v in cs])
    trend = np.polyval(np.polyfit(c, y, 2), c)
    r = y - trend
    P = np.array([amp(r, f) for f in fs])
    med = float(np.median(P))
    pr("")
    pr("%s: mean %.4f, smallest %.4f, largest %.4f; rms about the trend %.4f; median amplitude of the periodogram %.4f"
       % (name, y.mean(), y.min(), y.max(), r.std(), med))
    pr("   predicted places:    n   kind                  f = 2 ln n   largest amplitude within 0.15   / median")
    at = {}
    for n, f0 in FREQ.items():
        if f0 > fs[-1]:
            continue
        sel = np.abs(fs - f0) <= 0.15
        a = float(P[sel].max())
        at[n] = a
        pr("                        %d   %-20s  %6.3f        %.4f                          %5.1f" % (n, KIND[n], f0, a, a / med))
    peaks = [(P[i], fs[i]) for i in range(1, len(fs) - 1) if P[i] > P[i - 1] and P[i] >= P[i + 1]]
    peaks.sort(reverse=True)
    pr("   the eight highest peaks:")
    hits = []
    for a, f in peaks[:8]:
        n0 = min(FREQ, key=lambda n: abs(FREQ[n] - f))
        ok = abs(FREQ[n0] - f) <= 0.15
        hits.append((n0, ok))
        pr("      f = %.2f   amplitude %.4f (%4.1f x median)   nearest: n = %d at %.3f  (off by %+.2f)%s"
           % (f, a, a / med, n0, FREQ[n0], f - FREQ[n0], "" if ok else "   NOT at a predicted place"))
    top3 = hits[:3]
    primes_ok = all(ok and n in (2, 3, 4, 5) for n, ok in top3)
    control_ok = at.get(6, 0.0) < 0.5 * min(at[n] for n in (2, 3, 4, 5) if n in at)
    verdicts.append(primes_ok and control_ok)
    pr("   three highest peaks at prime-power places: %s;  control below half of the smallest prime-power peak: %s"
       % ("yes" if primes_ok else "NO", "yes" if control_ok else "NO"))
    res[name] = {"values": y.tolist(), "rms_about_trend": float(r.std()), "median": med, "at": at,
                 "peaks": [(float(f), float(a)) for a, f in peaks[:12]]}
pr("")
pr("VERDICT of the registered guess: %s" % ("HELD" if all(verdicts) else "FAILED"))
(ROOT / "exp33" / "cutoff_wave.json").write_text(json.dumps(res, indent=1))
(ROOT / "exp33" / "cutoff_wave.txt").write_text("\n".join(out) + "\n")
