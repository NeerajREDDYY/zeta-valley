"""Experiment 11, part 4: what happens to the zeros when a prime weight is wrong.

For a few relative errors e of the weight of the prime 2 (and of 11), at cut-off 13 and N = 80:
the lowest eigenvalue, the parity of its eigenvector, the first four zeros of the eigenvector's
transform, and the distance from each of the first three true zeta zeros to the nearest zero.
Shows that a wrong weight (a) moves the true zeros in proportion to e and (b) adds false zeros.

    PYTHONPATH=src .venv/bin/python experiments/exp11_false_zeros.py > results/exp11/false_zeros.log

Columns: prime, sign of e, k (|e| = 10^-k), eigenvalue, parity, number of zeros, first four zeros,
distances from the true zeros 1 to 3 to the nearest zero, number of non-real zeros.
"""

from fractions import Fraction
from concurrent.futures import ProcessPoolExecutor
import flint
import exp11_thresholds as t
from zv import ccm, ccm_general as cg

def run(job):
    prime, sign, k = job
    res, _ = cg.run_general_adaptive(t.spec_with_error(prime, Fraction(sign, 10**k)), Fraction(13), 80, prec=1024, max_prec=4096)
    with ccm.working_precision(res["prec_bits"]):
        g = [z.imag for z in flint.acb.zeta_zeros(1, 3)]
        zs = res["zeros"]
        near = [min((abs(z - flint.acb(gg)) for z in zs), key=lambda a: float(a.abs_upper())) for gg in g]
        return prime, sign, k, res["eps"].str(5), res["parity"], len(zs), [z.real.str(8) if hasattr(z, "real") else str(z) for z in zs[:4]], [a.abs_upper().str(4) for a in near], res["zeros_info"]["n_nonreal"]

if __name__ == "__main__":
    jobs = [(2, 1, k) for k in (10, 30, 50, 51, 52, 56)] + [(2, -1, k) for k in (10, 30, 52, 53, 54)] + [(11, 1, k) for k in (10, 22, 23)]
    with ProcessPoolExecutor(8) as ex:
        for r in ex.map(run, jobs):
            print(r, flush=True)
