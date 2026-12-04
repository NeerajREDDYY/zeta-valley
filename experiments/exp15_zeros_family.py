"""Experiment 15, step 1b: zeros at low height for families of real characters of large prime modulus.

    PYTHONPATH=src .venv/bin/python experiments/exp15_zeros_family.py FAMILY [processes]

FAMILY   moduli (primes nearest to the centre)   heights       values of L by
q100     8 primes near 100                       0 < t <= 300   Arb's Dirichlet L (Hurwitz zeta)
q1000    40 primes near 1000                     0 < t <= 93    approximate functional equation (lfun.RealCharAFE)
q10000   40 primes near 10^4                     0 < t <= 30    same
q100000  64 primes near 10^5                     0 < t <= 20    same   (the run was stopped after the 38 smallest moduli, to save time)
The character is the Legendre symbol (n/q). One cache file results/exp15/zeros/qNNNN.npz per character.
Every block of about 20 zeros is checked against the argument principle, as in exp15_zeros.py.
The script first checks RealCharAFE against Arb's Dirichlet L-function for q = 1009.
"""

from __future__ import annotations

import json
import sys
import time

import numpy as np

from zv import RESULTS, lfun
from zv import primesum as ps

OUT = RESULTS / "exp15" / "zeros"
FAMILIES = {
    "q100": {"centre": 100, "members": 8, "T": 300.0, "afe": False},
    "q1000": {"centre": 1000, "members": 40, "T": 93.0, "afe": True},
    "q10000": {"centre": 10**4, "members": 40, "T": 30.0, "afe": True},
    "q100000": {"centre": 10**5, "members": 64, "T": 20.0, "afe": True},
}


def moduli(centre, members):
    p = ps.primes_up_to(3 * centre)
    p = p[p > 2]
    order = np.argsort(np.abs(np.log(p / centre)), kind="stable")
    return sorted(int(v) for v in p[order[:members]])


def check_afe():
    a, b = lfun.RealCharAFE(1009), lfun.DirichletL(1009, 1008)
    worst = 0.0
    for t in (0.0, 0.7, 3.3, 17.9, 41.2, 88.8):
        za, zb = a.hardy(t), b.hardy(t)
        worst = max(worst, abs(abs(za) - abs(zb)) / abs(zb))
    la, lb = a.L(0.8, 12.3), b.L(0.8, 12.3)
    print(f"check of the approximate functional equation, q = 1009: largest relative difference of |Z| from Arb {worst:.1e}; "
          f"L(0.8 + 12.3i): {abs(la - lb):.1e}", flush=True)


def main():
    fam = sys.argv[1]
    procs = int(sys.argv[2]) if len(sys.argv) > 2 else 4
    spec = FAMILIES[fam]
    OUT.mkdir(parents=True, exist_ok=True)
    if spec["afe"]:
        check_afe()
    qs = moduli(spec["centre"], spec["members"])
    print(f"{fam}: moduli {qs}", flush=True)
    for q in qs:
        name = f"q{q}"
        path = OUT / f"{name}.npz"
        if path.exists():
            continue
        obj = lfun.RealCharAFE(q, name=name) if spec["afe"] else lfun.DirichletL(q, q - 1, name=name)
        info = lfun.cache_zeros(obj, path, 0.0, spec["T"], processes=procs, zeros_per_block=20 if spec["afe"] else 60,
                                extra={"q": q, "l": q - 1, "order": 2, "parity": obj.a, "arg_root_number": 0.0, "family": fam},
                                log=lambda s: None)
        print(f"  q = {q} (parity {obj.a}): found {info['found_total']} zeros to t = {info['t_end']:.2f}, expected {info['expected_total']}; "
              f"blocks {info['blocks']}, refined {info['blocks_refined']}, mismatched {len(info['mismatched_blocks'])}; "
              f"mean offset {info['mean_offset']:+.4f}; first zero {np.load(path)['zeros'][0]:.4f}; {info['seconds']:.0f} s", flush=True)


if __name__ == "__main__":
    main()
