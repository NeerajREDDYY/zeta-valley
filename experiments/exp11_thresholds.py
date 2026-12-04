"""Experiment 11, part 2: the exact tipping points.

For a cut-off c and a matrix size N the Weil-form matrix of zeta has a tiny positive lowest
eigenvalue. Multiply the weight ln p of one prime by (1 + e). This script finds, for every prime
below the cut-off and for both signs of e, the smallest |e| that makes the lowest eigenvalue
negative ("the tipping point"), by bisection in ball arithmetic.

Part A: how the lowest eigenvalue depends on N (is the matrix size large enough?).
Part B: tipping points at cut-offs 8, 13 and 20, and at two matrix sizes for cut-off 13.

    PYTHONPATH=src .venv/bin/python experiments/exp11_thresholds.py

Output: results/exp11/thresholds.json
"""

from __future__ import annotations

import json
import time
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction

from flint import arb

from zv import RESULTS, ccm
from zv import ccm_general as cg

OUT = RESULTS / "exp11"
K_MAX = 140  # smallest error tried: 10^-140
STEPS = 7  # bisection steps inside one decade


def spec_with_error(prime, e: Fraction):
    def weights(cutoff):
        f = 1 + arb(e.numerator) / e.denominator
        return [(k, arb(pp).log() * (f if (prime is None or pp == prime) else 1)) for k, pp in ccm.prime_powers(cutoff)]

    return cg.LSpec(f"zeta_err_{prime}_{e}", 0, 1, 1, weights)


def eigen(cutoff, N, prime, e: Fraction):
    """(sign of the lowest eigenvalue, its midpoint as a string, parity of its eigenvector)."""
    spec = spec_with_error(prime, e) if e != 0 else cg.zeta_spec()
    res, _ = cg.run_general_adaptive(spec, Fraction(cutoff), N, prec=1024, max_prec=16384)
    with ccm.working_precision(res["prec_bits"]):
        eps = res["eps"]
        sign = 1 if eps > 0 else (-1 if eps < 0 else 0)
        return sign, eps.str(8), res["parity"]


def size_job(job):
    cutoff, N = job
    t0 = time.time()
    sign, text, parity = eigen(cutoff, N, None, Fraction(0))
    return {"cutoff": cutoff, "N": N, "lowest_eigenvalue": text, "parity": parity, "seconds": round(time.time() - t0)}


def as_fraction(x10: Fraction) -> Fraction:
    """10^(-x10) as a fraction good to 12 digits (x10 is a fraction with a small denominator)."""
    return Fraction(10 ** (-float(x10))).limit_denominator(10**160)


def threshold_job(job):
    """Smallest |e| = 10^-x with a negative lowest eigenvalue; x found by search over decades, then bisection."""
    cutoff, N, prime, sign = job
    t0 = time.time()
    lo, hi = 1, K_MAX  # eigenvalue negative at 10^-lo, positive at 10^-hi (checked below)
    s_lo = eigen(cutoff, N, prime, Fraction(sign, 10**lo))[0]
    s_hi = eigen(cutoff, N, prime, Fraction(sign, 10**hi))[0]
    if s_lo >= 0 or s_hi <= 0:
        return {"cutoff": cutoff, "N": N, "prime": prime, "sign": sign, "problem": f"no bracket: sign at 1e-{lo} is {s_lo}, at 1e-{hi} is {s_hi}"}
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if eigen(cutoff, N, prime, Fraction(sign, 10**mid))[0] < 0:
            lo = mid
        else:
            hi = mid
    a, b = Fraction(lo), Fraction(hi)  # negative at 10^-a, positive at 10^-b
    parity_at_flip = None
    for _ in range(STEPS):
        mid = (a + b) / 2
        s, _, parity = eigen(cutoff, N, prime, sign * as_fraction(mid))
        if s < 0:
            a, parity_at_flip = mid, parity
        else:
            b = mid
    if parity_at_flip is None:
        parity_at_flip = eigen(cutoff, N, prime, sign * as_fraction(a))[2]
    x = float((a + b) / 2)
    return {
        "cutoff": cutoff, "N": N, "prime": prime, "sign": sign,
        "digits_fixed": x, "tipping_error": 10 ** (-x), "bracket_log10": [-float(a), -float(b)],
        "parity_of_negative_state": parity_at_flip, "seconds": round(time.time() - t0),
    }


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    result = {"size_check": [], "thresholds": []}
    sizes = [(8, N) for N in (40, 60, 80, 120)] + [(13, N) for N in (60, 80, 120, 160, 200)] + [(20, N) for N in (80, 120, 160, 200)]
    cases = [(8, 60), (13, 80), (13, 160), (20, 120)]
    jobs = []
    for cutoff, N in cases:
        primes = sorted({p for _, p in ccm.prime_powers(Fraction(cutoff))})
        for p in primes + [None]:
            for sign in (1, -1):
                jobs.append((cutoff, N, p, sign))
    with ProcessPoolExecutor(max_workers=10) as ex:
        for r in ex.map(size_job, sizes):
            result["size_check"].append(r)
            print(r, flush=True)
            (OUT / "thresholds.json").write_text(json.dumps(result, indent=1))
        for r in ex.map(threshold_job, jobs):
            result["thresholds"].append(r)
            print(r, flush=True)
            (OUT / "thresholds.json").write_text(json.dumps(result, indent=1))


if __name__ == "__main__":
    main()
