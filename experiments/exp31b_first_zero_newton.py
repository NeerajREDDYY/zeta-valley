"""Experiment 31, independent check: the error of the first zero divided by the lowest eigenvalue.

    PYTHONPATH=src ./.venv/bin/python experiments/exp31b_first_zero_newton.py 90:810

Reads only the stored ground state results/exp25/runs/c<c>_N<N>.json (vector xi, length L, eigenvalue).
F(t) is proportional to sin(t L/2) S(t),  S(t) = xi_0/t + sum_{j>=1} xi_j 2t/(t^2 - t_j^2),  t_j = 2 pi j/L.
The first zero z_1 of S is found by Newton steps from the first zeta zero gamma_1 (mpmath, own code,
no use of the exp28/exp31 tools).  Prints (z_1 - gamma_1)/eps.   Output: results/exp31/first_zero_newton_c<c>_N<N>.txt
"""
import json
import sys
from pathlib import Path

import mpmath as mp

ROOT = Path(__file__).resolve().parents[1] / "results"


def val(v):
    if isinstance(v, dict):
        v = v.get("mid", v.get("value"))
    return mp.mpf(v)


def main():
    c, N = (int(a) for a in sys.argv[1].split(":"))
    d = json.load(open(ROOT / "exp25" / "runs" / ("c%d_N%d.json" % (c, N))))
    eps = val(d["smallest_eigenvalue"])
    digits = int(-mp.log10(eps)) + 80
    mp.mp.dps = digits
    eps = val(d["smallest_eigenvalue"])
    L = mp.log(c)
    xi = [mp.mpf(x) for x in d.get("xi", d.get("xi_unit"))]
    tj = [2 * mp.pi * j / L for j in range(len(xi))]

    def S(t):
        return xi[0] / t + mp.fsum(xi[j] * 2 * t / (t * t - tj[j] ** 2) for j in range(1, len(xi)))

    def dS(t):
        return -xi[0] / (t * t) + mp.fsum(xi[j] * (2 / (t * t - tj[j] ** 2) - 4 * t * t / (t * t - tj[j] ** 2) ** 2)
                                          for j in range(1, len(xi)))

    g1 = mp.im(mp.zetazero(1))
    z = g1
    for _ in range(6):
        step = S(z) / dS(z)
        z = z - step
        if abs(step) < mp.mpf(10) ** (-(digits - 20)):
            break
    ratio = (z - g1) / eps
    lines = ["c = %d  N = %d  stored precision %s bits, certified flag: %s" % (c, N, d.get("prec_bits"), d.get("simple_even")),
             "log10 eps = %s" % mp.nstr(mp.log10(eps), 12),
             "ln eps    = %s" % mp.nstr(mp.log(eps), 12),
             "(z_1 - gamma_1)/eps = %s" % mp.nstr(ratio, 12),
             "last Newton step / eps = %s" % mp.nstr(step / eps, 5)]
    for s in lines:
        print(s)
    (ROOT / "exp31" / ("first_zero_newton_c%d_N%d.txt" % (c, N))).write_text("\n".join(lines) + "\n")


main()
