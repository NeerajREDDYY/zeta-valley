"""Experiment 33, part 36: how strong is the bend that the pair waves of one denominator make below a whole number?

    PYTHONPATH=src:experiments ./.venv/bin/python experiments/exp33zk_ramanujan.py

EXPLORATION (no measured data in part 1). Part 1: P_m(c) = sum over n > m, gcd(n, m) = 1, r = n/m up to 600, of term(r, c)/sqrt(n m).
Just below a whole number k all these waves are in step, and counting residues gives the GUESS
      bend of P_m below k  =  (c_m(k)/m) x bend of the single waves below k,      c_m(k) = Ramanujan's sum.
Checked here by regression of the curvature of P_m on the curvature of the singles on the part below k.
Part 2: with weights w(m) per denominator the total bend below k is  sum over m of w(m) c_m(k)/m.  Hardy's identity
      sum over m of mu(m) c_m(k)/phi(m) = (phi(k)/k) Lambda(k)
is zero unless k is a prime power.  So the weights w(m) = mu(m) m/phi(m) would leave bends only below prime powers.
Compared with the measured curvature near 5, 6, 7 (data read before): results/exp33/bends.json.
Output: results/exp33/ramanujan.txt
"""
import json
import math
from pathlib import Path

import numpy as np

from exp33zg_chirp import corr, d2, grid
from exp33zi_bend_weights import factor

OUT = Path(__file__).resolve().parents[1] / "results" / "exp33"
RMAX = 600


def mu(m):
    f = factor(m)
    if any(k > 1 for k in f.values()):
        return 0
    return (-1) ** len(f)


def phi(m):
    out = m
    for p in factor(m):
        out = out // p * (p - 1)
    return out


def ram(m, k):
    return round(sum(math.cos(2 * math.pi * a * k / m) for a in range(1, m + 1) if math.gcd(a, m) == 1))


def P(m, c, rmin=0.4):
    """pair waves of the denominator m (m = 1: the single waves), weight 1/sqrt(n m), no sign"""
    n = np.arange(m + 1, RMAX * m + 1)
    n = n[np.gcd(n, m) == 1]
    r = n / m
    keep = (r - 1 / r) >= rmin
    n = n[keep]; r = r[keep]
    xs = (r + 1 / r) / 2
    W = np.zeros(len(c))
    for i, cc in enumerate(c):
        r0 = np.arctan(math.pi / (2 * np.log(2 * cc * xs))) / (2 * math.pi)
        ph = -0.875 + 1.125 * (2 / math.pi) * np.arcsin(1 / xs) - r0 - 0.125
        A = (math.sqrt(2) / math.pi) / (np.sqrt(cc) * xs * (xs * xs - 1) ** 0.25)
        W[i] = np.sum(A * np.cos(2 * np.pi * (cc * (r - 1 / r) + ph)) / np.sqrt(n * m))
    return W


def main():
    out = []

    def pr(s=""):
        out.append(s)
        print(s)

    pr("Part 1 (no data). Bend of the pair waves of one denominator m below the whole number k, as a multiple of the bend of the single waves:")
    pr("regression slope of the curvature on the last 8 steps before k (step 1/64), against the guess c_m(k)/m")
    cache = {}
    for k in (5, 6, 7):
        c = grid(k)
        cc = c[1:-1]
        lo = (cc < k - 1e-9) & (cc > k - 8.5 / 64)
        s = d2(P(1, c), 1 / 64)
        cache[(k, 1)] = s
        line = "   k = %d:" % k
        for m in (2, 3, 5, 6, 7, 10):
            p = d2(P(m, c), 1 / 64)
            cache[(k, m)] = p
            slope = float(np.dot(p[lo], s[lo]) / np.dot(s[lo], s[lo]))
            line += "   m = %2d: %+.3f (guess %+.3f)" % (m, slope, ram(m, k) / m)
        pr(line)
    pr()
    pr("Part 2 (measured data of the fine runs near 5, 6, 7, read before; exploration).")
    pr("total = singles + sum over squarefree denominators m = 2..30 of w(m) x pair waves;  in each cell: correlation below k / measured : law below k / the same on the last 4 steps")
    res = json.load(open(OUT / "bends.json"))
    kinds = {"singles only": lambda m: 0.0, "Moebius w = mu(m)": lambda m: float(mu(m)), "Hardy w = mu(m) m/phi(m)": lambda m: mu(m) * m / phi(m)}
    tot = {}
    for k in (5, 6, 7):
        c = grid(k)
        for m in range(2, 31):
            if mu(m) and (k, m) not in cache:
                cache[(k, m)] = d2(P(m, c), 1 / 64)
    for name, w in kinds.items():
        line = "   %-26s" % name
        for k in (5, 6, 7):
            c = grid(k); cc = c[1:-1]
            rows = sorted((v["j"], v["ln_eps"]) for v in res.values() if v["m"] == k)
            v = np.array([r[1] for r in rows])
            m2 = d2(v, 1 / 64); a = m2 - np.polyval(np.polyfit(cc, m2, 1), cc)
            w2 = cache[(k, 1)].copy()
            for m in range(2, 31):
                if mu(m):
                    w2 += w(m) * cache[(k, m)]
            tot[(name, k)] = w2
            b = w2 - np.polyval(np.polyfit(cc, w2, 1), cc)
            lo = cc < k - 1e-9; last = (cc > k - 4.5 / 64) & lo
            line += "   k = %d: %+.3f / %.2f / %.2f" % (k, corr(a[lo], b[lo]), a[lo].std() / b[lo].std(), np.abs(a[last]).mean() / np.abs(b[last]).mean())
        pr(line)
    for k in (5, 6, 7):
        c = grid(k)
        rows = sorted((v["j"], v["ln_eps"]) for v in res.values() if v["m"] == k)
        m2 = d2(np.array([r[1] for r in rows]), 1 / 64)
        pr("   k = %d  measured:      %s" % (k, "  ".join("%+5.0f" % x for x in m2[5:24])))
        pr("   k = %d  Hardy weights: %s" % (k, "  ".join("%+5.0f" % x for x in tot[("Hardy w = mu(m) m/phi(m)", k)][5:24])))
    (OUT / "ramanujan.txt").write_text("\n".join(out) + "\n")


if __name__ == "__main__":
    main()
