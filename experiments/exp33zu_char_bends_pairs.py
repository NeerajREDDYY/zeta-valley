"""Experiment 33, part 45: bends below whole-number cut-offs in a character, the law WITH pair waves.

    PYTHONPATH=src:experiments ./.venv/bin/python experiments/exp33zu_char_bends_pairs.py predict chi3 4,5,7,8,10,11,13,14
    PYTHONPATH=src:experiments ./.venv/bin/python experiments/exp33zu_char_bends_pairs.py outcome chi3

Law (true cut-off c, d = c/conductor), for a pair weight a:
    singles:  sum over n = 2..600 of chi(n) term(n, d)/sqrt(n)
    pairs:    sum over squarefree denominators m = 2..30 of  mu(m) a^(number of primes in m) chi(m)
              x sum over n > m, gcd(n, m) = 1, n/m - m/n >= 0.4, n <= 600 m, of chi(n) term(n/m, d)/sqrt(n m)
a = 0: single waves only; a = 1: Moebius weights; a = 1.3: the value that made zeta's bends at 5, 6, 7 equal (F33.57).
"predict" reads NO measured data.  Measures (as in F33.58): B = mean of the curvature at j = -4..-1 minus its mean at
j = -17..-12 (steps of 1/64 below the whole number).
Outputs: results/exp33/char_bends_pairs_prediction_<name>.json/.txt, char_bends_pairs_<name>.txt
"""
import json
import math
import sys
from pathlib import Path

import numpy as np

import exp33o_phase_law as ph
from exp33zi_bend_weights import factor
from exp33zk_ramanujan import mu

OUT = Path(__file__).resolve().parents[1] / "results" / "exp33"
RMAX = 600
MMAX = 30
AS = (0.0, 1.0, 1.3)


def chi_arr(name, n):
    vals = ph.FAM[name][2]
    if vals is None:
        return np.ones(len(n))
    return np.array(vals)[(n - 1) % len(vals)]


def Pm(name, m, c):
    """waves of the denominator m (m = 1: single waves), weight chi(n)/sqrt(n m); no sign, no chi(m)"""
    cond, C, vals, rng = ph.FAM[name]
    n = np.arange(m + 1, RMAX * m + 1)
    n = n[np.gcd(n, m) == 1]
    ch = chi_arr(name, n)
    r = n / m
    keep = ((r - 1 / r) >= 0.4) & (ch != 0)
    n = n[keep]; r = r[keep]; ch = ch[keep]
    xs = (r + 1 / r) / 2
    W = np.zeros(len(c))
    for i, cc in enumerate(c):
        d = cc / cond
        r0 = np.arctan(math.pi / (2 * np.log(2 * cc * xs))) / (2 * math.pi)
        phase = -C + (C + 0.25) * (2 / math.pi) * np.arcsin(1 / xs) - r0 - 0.125
        A = (math.sqrt(2) / math.pi) / (np.sqrt(d) * xs * (xs * xs - 1) ** 0.25)
        W[i] = np.sum(ch * A * np.cos(2 * np.pi * (d * (r - 1 / r) + phase)) / np.sqrt(n * m))
    return W


def grid_c(m):
    return np.array([m + j / 64 for j in range(-18, 11)])


def d2(v, h=1 / 64):
    return (v[2:] - 2 * v[1:-1] + v[:-2]) / h ** 2


def B(x):
    return float(np.mean(x[13:17]) - np.mean(x[0:6]))


def laws(name, m):
    c = grid_c(m)
    cache = {1: d2(Pm(name, 1, c))}
    for k in range(2, MMAX + 1):
        if mu(k) and ph.chi(name, k):
            cache[k] = d2(Pm(name, k, c))
    res = {}
    for a in AS:
        w2 = cache[1].copy()
        for k in cache:
            if k > 1:
                w2 += mu(k) * a ** len(factor(k)) * ph.chi(name, k) * cache[k]
        res["%.1f" % a] = w2
    return res


def rms_below(m, x):
    cc = grid_c(m)[1:-1]; lo = cc < m - 1e-9
    return float((x[lo] - np.polyval(np.polyfit(cc[lo], x[lo], 1), cc[lo])).std())


def predict(name, ms):
    res = {}
    lines = ["%s: the law's bend B below the whole number k of the true cut-off (and rms of the curvature below k, line removed); no measured data" % name,
             "    k   chi(k)   single waves only      pairs a = 1.0        pairs a = 1.3"]
    for m in ms:
        L = laws(name, m)
        res[str(m)] = {a: {"law_d2": L[a].tolist(), "B": B(L[a]), "rms": rms_below(m, L[a])} for a in L}
        lines.append("   %2d    %+d     %+7.1f (%5.1f)      %+7.1f (%5.1f)      %+7.1f (%5.1f)" % (
            m, ph.chi(name, m), B(L["0.0"]), rms_below(m, L["0.0"]), B(L["1.0"]), rms_below(m, L["1.0"]), B(L["1.3"]), rms_below(m, L["1.3"])))
    (OUT / ("char_bends_pairs_prediction_%s.json" % name)).write_text(json.dumps(res, indent=1))
    (OUT / ("char_bends_pairs_prediction_%s.txt" % name)).write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


def outcome(name):
    if name in ("chi3", "chi4"):
        res = json.load(open(OUT / "char_bends.json"))
    else:
        res = {}
        for path in sorted(OUT.glob("char_bends_%s*.json" % name)):      # one file per process (tags)
            res.update(json.load(open(path)))
    pred = json.load(open(OUT / ("char_bends_pairs_prediction_%s.json" % name)))
    out = []

    def pr(s=""):
        out.append(s)
        print(s)

    pr("%s: measured bend B below the whole number k against the law's, for three pair weights (B measured / B law; in brackets rms measured / rms law and the correlation below k)" % name)
    pr("    k   chi(k)   B measured     single waves only            pairs a = 1.0               pairs a = 1.3")
    for m in sorted(int(k) for k in pred):
        rows = sorted((v["j"], v["ln_eps"]) for v in res.values() if v["name"] == name and v["m"] == m)
        if len(rows) < 29:
            pr("   %2d   only %d of 29 cut-offs yet" % (m, len(rows)))
            continue
        m2 = d2(np.array([r[1] for r in rows]))
        cc = grid_c(m)[1:-1]; lo = cc < m - 1e-9
        x = m2[lo] - np.polyval(np.polyfit(cc[lo], m2[lo], 1), cc[lo])
        cells = []
        for a in ("0.0", "1.0", "1.3"):
            w2 = np.array(pred[str(m)][a]["law_d2"])
            y = w2[lo] - np.polyval(np.polyfit(cc[lo], w2[lo], 1), cc[lo])
            cells.append("%+6.2f (%5.2f, %+.2f)" % (B(m2) / pred[str(m)][a]["B"], x.std() / y.std(), float(np.corrcoef(x, y)[0, 1])))
        pr("   %2d    %+d      %+7.1f      %s       %s       %s" % (m, ph.chi(name, m), B(m2), cells[0], cells[1], cells[2]))
    (OUT / ("char_bends_pairs_%s.txt" % name)).write_text("\n".join(out) + "\n")


if __name__ == "__main__":
    a = sys.argv[1:]
    if a[0] == "predict":
        predict(a[1], [int(x) for x in a[2].split(",")])
    else:
        outcome(a[1])
