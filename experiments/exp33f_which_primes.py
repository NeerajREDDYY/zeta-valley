"""Experiment 33, part 8: which primes make the waves of rho(c)?  A test inside the zero model of F33.4.

    PYTHONPATH=src:experiments ./.venv/bin/python experiments/exp33f_which_primes.py [cmin cmax]

The zero model P(c) = sum_k w_k 2 sin^2(pi d_k) is evaluated with made-up zeros:
    smooth zeros (no wobble at all), and smooth zeros moved by the wobble that a chosen set of primes makes,
        gamma = gamma_smooth - S_P(gamma_smooth) * 2 pi / ln(gamma_smooth / 2 pi),
        S_P(t) = -(1/pi) sum over p in the set, m = 1..M of sin(m t ln p) / (m p^(m/2))      (the classical prime sum for S(t)).
Each version is compared with the model for the true zeros and with the measured rho(c) (results/exp33/limits.json).
Nothing is fitted.
Output: results/exp33/which_primes.txt, .json
"""
import json
import math
import sys
from pathlib import Path

import numpy as np
from scipy.special import lambertw
from sympy import primerange

import exp33c_zero_model as zm

ROOT = Path(__file__).resolve().parents[1] / "results"
out = []


def pr(s=""):
    print(s, flush=True)
    out.append(s)


def smooth_zero(k):
    u = (k - 0.5 - 7 / 8) / math.e
    return 2 * math.pi * math.e * u / lambertw(u).real


G_TRUE = zm.G.copy()
G_SMOOTH = np.array([smooth_zero(k) for k in range(1, len(G_TRUE) + 1)])


def zeros_with(primes, M=6):
    t = G_SMOOTH
    S = np.zeros(len(t))
    for p in primes:
        lp = math.log(p)
        for m in range(1, M + 1):
            S -= np.sin(m * t * lp) / (m * p ** (m / 2.0)) / math.pi
    return t - S * 2 * math.pi / np.log(t / (2 * math.pi))


def model(G, cs):
    zm.G = G
    v = np.array([zm.P(c)[0] for c in cs])
    zm.G = G_TRUE
    return v


def pgram(c, y, fs):
    y = y - np.polyval(np.polyfit(c, y, 2), c)
    res = []
    for f in fs:
        A = np.vstack([np.cos(2 * np.pi * f * c), np.sin(2 * np.pi * f * c), np.ones(len(c))]).T
        co = np.linalg.lstsq(A, y, rcond=None)[0]
        res.append(1 - np.var(y - A @ co) / np.var(y))
    return np.array(res)


def top(fs, p, n=4):
    idx = [i for i in range(1, len(p) - 1) if p[i] > p[i - 1] and p[i] >= p[i + 1]]
    idx = sorted(idx, key=lambda i: -p[i])[:n]
    return ", ".join("%.2f (%.0f%%)" % (fs[i], 100 * p[i]) for i in idx)


if __name__ == "__main__":
    cmin = float(sys.argv[1]) if len(sys.argv) > 1 else 4.0
    cmax = float(sys.argv[2]) if len(sys.argv) > 2 else 7.5
    lim = json.load(open(ROOT / "exp33" / "limits.json"))
    cs = np.array(sorted(float(k) for k in lim if cmin - 1e-9 <= float(k) <= cmax + 1e-9 and abs(float(k) * 16 - round(float(k) * 16)) < 1e-9))
    rho = np.array([lim["%g" % v]["rho_inf"] for v in cs])
    r = rho / np.polyval(np.polyfit(cs, rho, 2), cs)
    fs = np.arange(0.3, 4.01, 0.02)
    Pt = model(G_TRUE, cs)
    pr("Cut-offs %g to %g (%d values).  Peaks: frequency in cycles per unit of c (share of the variance one wave explains)." % (cs[0], cs[-1], len(cs)))
    pr("  measured rho:                     peaks %s" % top(fs, pgram(cs, rho, fs)))
    pr("  model, true zeros:                correlation with measured %+.3f;  peaks %s" % (float(np.corrcoef(r, Pt)[0, 1]), top(fs, pgram(cs, Pt, fs))))
    sets = [("smooth zeros (no primes)", []), ("prime 2 only", [2]), ("prime 3 only", [3]), ("prime 5 only", [5]), ("primes 2, 3", [2, 3]),
            ("primes 2, 3, 5", [2, 3, 5]), ("primes 2, 3, 5, 7", [2, 3, 5, 7]), ("primes 3, 5, 7, ... up to 100 (no 2)", [p for p in primerange(3, 100)]),
            ("primes 2, 5, 7, ... up to 100 (no 3)", [p for p in primerange(2, 100) if p != 3]),
            ("all primes up to 20", list(primerange(2, 20))), ("all primes up to 100", list(primerange(2, 100))), ("all primes up to 1000", list(primerange(2, 1000)))]
    res = {}
    for name, ps in sets:
        G = zeros_with(ps) if ps else G_SMOOTH
        v = model(G, cs)
        rms = float(np.sqrt(np.mean((G[:300] - G_TRUE[:300]) ** 2 / (2 * math.pi / np.log(G_TRUE[:300] / (2 * math.pi))) ** 2)))
        c1, c2 = float(np.corrcoef(r, v)[0, 1]), float(np.corrcoef(Pt, v)[0, 1])
        pr("  %-38s zeros off by %.3f spacings (rms, first 300);  correlation with measured %+.3f, with the true-zero model %+.3f;  peaks %s"
           % (name + ":", rms, c1, c2, top(fs, pgram(cs, v, fs))))
        res[name] = {"corr_measured": c1, "corr_true_model": c2, "rms_spacings": rms}
    (ROOT / "exp33" / "which_primes.json").write_text(json.dumps(res, indent=1))
    (ROOT / "exp33" / "which_primes.txt").write_text("\n".join(out) + "\n")
