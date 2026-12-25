"""Experiment 33, part 3: the prolate guess and the reference value delta_4 for cut-offs that need not be whole numbers.

    PYTHONPATH=src:experiments ./.venv/bin/python experiments/exp33_guess.py 7 7.25 7.5

The same formulas as exp31_prolate.py (model B), with the sum over the whole numbers n < c and the cut-off given
as an exact fraction (quarter steps are exact binary numbers, so the prolate code gets the same value).
Output: results/exp33/guess/c<label>.json with ln delta_4 and ln|B/B0|, sign of B/B0 on the ring points up to s = 2.2.
Small jobs (well below 1 GB).
"""
import json
import math
import sys
import time
from fractions import Fraction

from flint import acb, arb, fmpq

import exp31_common as ec

sys.path.insert(0, str(ec.HELPER))
import prolate as P  # noqa: E402

OUT = ec.RESULTS / "exp33" / "guess"
SMAX = 2.2


def label(cq: Fraction) -> str:
    return str(cq.numerator) if cq.denominator == 1 else ("%g" % float(cq)).replace(".", "p")


def guess(cq: Fraction):
    t0 = time.time()
    cf = float(cq)
    assert Fraction(cf) == cq, "use a cut-off that is an exact binary number (whole, half or quarter steps)"
    S = P.setup(cf if cq.denominator > 1 else int(cq), verbose=False)
    c = arb(fmpq(cq.numerator, cq.denominator))
    lam, L = c.sqrt(), c.log()
    E0, E4 = S["0"], S["4"]
    a4, a0 = E0["d"][0], -E4["d"][0]
    dn = [P.mid(a4 * x + a0 * y) for x, y in zip(E4["dn"], E0["dn"])]
    p = [P.mid(a4 * x + a0 * y) for x, y in zip(E4["p"], E0["p"])]
    J = len(p)
    nmax = math.ceil(cf) - 1                      # whole numbers n < c
    r2 = [(arb(n) / c) ** 2 for n in range(1, nmax + 1)]
    pw = [arb(1)] * nmax
    q = []
    for m in range(J):
        q.append(P.mid(p[m] * sum(pw, arb(0))))
        pw = [P.mid(x * y) for x, y in zip(pw, r2)]
    d4 = 1 - lam * arb(2).sqrt() * E4["d"][0] / E4["p"][0]
    jmax = int(SMAX * cf * float(L) / (2 * math.pi)) + 1
    half = arb(1) / 2
    lnB, sgn = [], []
    B0 = None
    for j in range(0, jmax + 1):
        t = 2 * arb.pi() * j / L
        w = acb(half, t)
        m = P.mellin_legendre(dn, w)
        lw = (w * lam.log()).exp()
        H = acb(0)
        for n in range(1, nmax + 1):
            H += (-w * arb(n).log()).exp()
        refl = acb(0)
        for mm in range(J):
            refl += q[mm] / (w + 2 * mm)
        B = lw * H * m - refl / lw
        if j == 0:
            B0 = B.real
        ratio = B.real / B0
        lnB.append(ec.lnf(ratio))
        sgn.append(1 if ratio > 0 else -1)
    out = {"cutoff": str(cq), "ln_delta4": ec.lnf(d4), "ln_abs_B_over_B0": lnB, "sign": sgn, "seconds": time.time() - t0}
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / ("c%s.json" % label(cq))).write_text(json.dumps(out))
    print("guess, c = %s: ln delta_4 = %.6f, %d ring points, %.1f s" % (cq, out["ln_delta4"], len(lnB), out["seconds"]), flush=True)


if __name__ == "__main__":
    for a in sys.argv[1:]:
        guess(Fraction(a))
