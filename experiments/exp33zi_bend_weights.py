"""Experiment 33, part 34: which weights give the bends below the whole-number cut-offs 5, 6, 7?

    PYTHONPATH=src:experiments ./.venv/bin/python experiments/exp33zi_bend_weights.py

EXPLORATION AFTER THE OUTCOMES of F33.41 and F33.44 (the data in results/exp33/bends.json were read before).
The measured curvature of ln eps (step 1/64, one matrix size 240) against the curvature of the wave law summed
over n = 2..600 with different weights:
    all     every whole number, weight 1/sqrt(n)                      (the registered form of F33.44)
    pp      prime powers only, weight 1/(k p^(k/2))                   (the weights of ln zeta)
    mu      squarefree numbers only, weight mu(n)/sqrt(n)             (the weights of 1/zeta)
    low     every whole number up to 16 only, weight 1/sqrt(n)        (no far numbers)
Output: results/exp33/bend_weights.txt
"""
import json
from pathlib import Path

import numpy as np

import exp33p_wave_formula as wf
from exp33zg_chirp import corr, d2, grid

OUT = Path(__file__).resolve().parents[1] / "results" / "exp33"
NMAX = 600


def factor(n):
    f = {}
    p = 2
    while p * p <= n:
        while n % p == 0:
            f[p] = f.get(p, 0) + 1
            n //= p
        p += 1
    if n > 1:
        f[n] = f.get(n, 0) + 1
    return f


def weight(kind, n):
    f = factor(n)
    if kind == "all":
        return n ** -0.5
    if kind == "low":
        return n ** -0.5 if n <= 16 else 0.0
    if kind == "pp":
        if len(f) != 1:
            return 0.0
        (p, k), = f.items()
        return 1.0 / (k * p ** (k / 2))
    if kind == "mu":
        if any(k > 1 for k in f.values()):
            return 0.0
        return (-1) ** len(f) * n ** -0.5
    raise ValueError(kind)


def main():
    res = json.load(open(OUT / "bends.json"))
    out = []

    def pr(s=""):
        out.append(s)
        print(s)

    pr("zeta near the cut-offs 5, 6, 7 (matrix size 240, step 1/64). EXPLORATION after the outcomes of F33.41 and F33.44.")
    pr("curvature of the measured ln eps against the curvature of the wave law summed over n = 2..%d with four kinds of weights; a straight line taken out of both" % NMAX)
    pr("in each cell: correlation on the part below m / size ratio measured : law on the part below m / the same ratio on the last 4 steps before m")
    kinds = ("all", "pp", "mu", "low")
    terms = {}
    for m in (5, 6, 7):
        c = grid(m)
        rows = sorted((v["j"], v["ln_eps"]) for v in res.values() if v["m"] == m)
        v = np.array([r[1] for r in rows])
        cc = c[1:-1]
        m2 = d2(v, 1 / 64)
        a = m2 - np.polyval(np.polyfit(cc, m2, 1), cc)
        lo = cc < m - 1e-9
        last = (cc > m - 4.5 / 64) & lo
        line = "   m = %d:" % m
        for kind in kinds:
            W = np.zeros(len(c))
            for n in range(2, NMAX + 1):
                w = weight(kind, n)
                if w:
                    W += w * wf.term("zeta", n, c)
            w2 = d2(W, 1 / 64)
            b = w2 - np.polyval(np.polyfit(cc, w2, 1), cc)
            line += "   %s: %+.3f / %.2f / %.2f" % (kind, corr(a[lo], b[lo]), a[lo].std() / b[lo].std(), np.abs(a[last]).mean() / np.abs(b[last]).mean())
        pr(line)
    (OUT / "bend_weights.txt").write_text("\n".join(out) + "\n")


if __name__ == "__main__":
    main()
