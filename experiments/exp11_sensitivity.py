"""Experiment 11 (dig A): how small an error in the primes can the Weil-form matrix detect?

The matrix of Connes, Consani and Moscovici uses the weights ln p of the prime powers below the
cut-off. With the true weights its lowest eigenvalue is tiny and positive (3.5e-59 at cut-off 13)
and its ground state gives the zeta zeros to 55 digits. Here one weight is changed by a small
relative amount:

    weight of every power of the prime p  ->  ln p * (1 + e),   e = +-10^-k,

and we record the lowest eigenvalue (its sign, and the parity of its eigenvector) and the error
of the first approximate zero. Everything in ball arithmetic (zv.ccm_general).

    PYTHONPATH=src .venv/bin/python experiments/exp11_sensitivity.py

Outputs: results/exp11/sensitivity.json, results/exp11/fig1_sensitivity.png
"""

from __future__ import annotations

import json
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction

import flint
from flint import arb

from zv import RESULTS, ccm
from zv import ccm_general as cg

OUT = RESULTS / "exp11"
CUTOFF, N = Fraction(13), 80
EXPONENTS = [2, 5, 8] + list(range(10, 67))
TARGETS = [("all", None), ("p2", 2), ("p3", 3), ("p5", 5), ("p7", 7), ("p11", 11)]


def spec_with_error(prime, e: Fraction):
    """Zeta with the weight of one prime (or of all primes when prime is None) multiplied by 1 + e."""

    def weights(cutoff):
        f = 1 + arb(e.numerator) / e.denominator
        return [(k, arb(pp).log() * (f if (prime is None or pp == prime) else 1)) for k, pp in ccm.prime_powers(cutoff)]

    return cg.LSpec(f"zeta_err_{prime}_{e}", 0, 1, 1, weights)


def one(job):
    label, prime, sign, k = job
    e = Fraction(sign, 10**k) if k is not None else Fraction(0)
    t0 = time.time()
    spec = spec_with_error(prime, e) if k is not None else cg.zeta_spec()
    res, attempts = cg.run_general_adaptive(spec, CUTOFF, N, prec=1024, max_prec=4096)
    with ccm.working_precision(res["prec_bits"]):
        eps = res["eps"]
        gamma1 = flint.acb.zeta_zeros(1, 1)[0].imag
        z1 = res["zeros"][0]
        err1 = abs(z1 - flint.acb(gamma1))
        out = {
            "target": label,
            "sign": sign,
            "k": k,
            "relative_error_of_weight": float(e),
            "lowest_eigenvalue": float(eps.mid()) if abs(float(eps.mid())) > 1e-300 else 0.0,
            "lowest_eigenvalue_str": eps.str(8),
            "eigenvalue_sign": 1 if eps > 0 else (-1 if eps < 0 else 0),
            "ground_state_parity": res["parity"],
            "zeros_certified": bool(res["zeros_info"]["certified"]),
            "zeros_not_real": int(res["zeros_info"]["n_nonreal"]),
            "error_of_first_zero_str": err1.abs_upper().str(6) if hasattr(err1, "abs_upper") else str(err1),
            "prec_bits": res["prec_bits"],
            "seconds": time.time() - t0,
        }
    return out


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    jobs = [("true", None, 1, None)]
    for label, prime in TARGETS:
        for sign in (1, -1):
            for k in EXPONENTS:
                jobs.append((label, prime, sign, k))
    rows = []
    with ProcessPoolExecutor(max_workers=8) as ex:
        for r in ex.map(one, jobs):
            rows.append(r)
            print(f"{r['target']:5s} e={'+' if r['sign'] > 0 else '-'}1e-{r['k']}: eigenvalue {r['lowest_eigenvalue_str']:>22s} parity {r['ground_state_parity']:4s} first-zero error {r['error_of_first_zero_str']:>14s} certified {r['zeros_certified']} ({r['seconds']:.0f}s)", flush=True)
            (OUT / "sensitivity.json").write_text(json.dumps(rows, indent=1))


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "test":
        print(one(("true", None, 1, None)))
        print(one(("p2", 2, 1, 30)))
        print(one(("p2", 2, -1, 30)))
    else:
        main()
