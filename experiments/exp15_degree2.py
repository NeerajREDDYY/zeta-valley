"""Experiment 15, part 4 (stretch): a degree-2 L-function.

    PYTHONPATH=src .venv/bin/python experiments/exp15_degree2.py delta 450 [processes] [xmax]
    PYTHONPATH=src .venv/bin/python experiments/exp15_degree2.py e11 300 [processes] [xmax]

delta   Ramanujan's Delta = q prod (1 - q^n)^24, weight 12, level 1, root number +1
e11     the newform of the elliptic curve 11a = q prod (1 - q^n)^2 (1 - q^(11 n))^2, weight 2, level 11, root number +1

Zeros: sign changes of Z(t) = Lambda(1/2 + it)/|gamma factor|, with Lambda from the exact formula with
incomplete gamma functions (lfun.Degree2L, Arb, working precision 2.3 bits per unit of t plus guard bits),
every block checked against N(T) = theta(T)/pi + S(T). Then the prime-sum test as for the Dirichlet
L-functions, with coefficients alpha_p^m + beta_p^m and u = ln X / (2 pi * density of zeros).

Outputs: results/exp15/zeros/NAME.npz, .json; results/exp15/pred/NAME.npz
"""

from __future__ import annotations

import json
import sys
import time

import numpy as np

from zv import RESULTS, lfun
from zv import primesum as ps

sys.path.insert(0, str(RESULTS.parent / "experiments"))
from exp15_primetest import nominal_cuts  # noqa: E402

OUT = RESULTS / "exp15"
FORMS = {
    "delta": {"weight": 12, "level": 1, "eps": 1, "eta": {1: 24}},
    "e11": {"weight": 2, "level": 11, "eps": 1, "eta": {1: 2, 11: 2}},
}
KNOWN = {"delta": ("L(Delta, 6)", 0.792122838646), "e11": ("L(E, 1)", 0.2538418608559)}


def main():
    name, T = sys.argv[1], float(sys.argv[2])
    procs = int(sys.argv[3]) if len(sys.argv) > 3 else 4
    xmax = int(float(sys.argv[4])) if len(sys.argv) > 4 else 10**6
    spec = FORMS[name]
    t0 = time.time()
    A = lfun.eta_product_coeffs(spec["eta"], 1, xmax)
    print(f"{name}: {xmax} coefficients in {time.time() - t0:.0f} s; first ones {A[1:12]}", flush=True)
    half = (spec["weight"] - 1) / 2
    primes = ps.primes_up_to(xmax)
    a_norm = np.zeros(xmax + 1)
    for p in primes:
        a_norm[p] = float(A[int(p)]) / float(p) ** half
    print(f"   largest |a_p| (must be <= 2): {np.abs(a_norm).max():.6f}", flush=True)
    small = A[:20001]
    obj = lfun.Degree2L(name, spec["weight"], spec["level"], spec["eps"], small)
    centre = obj.L(0.5, 0.0)
    re, im, rad = obj.hardy_check(0.37 * T)
    print(f"   {KNOWN[name][0]} = {centre.real:.12f} (literature {KNOWN[name][1]}); Lambda on the line at t = {0.37 * T:.1f}: "
          f"real part {re:.6f}, imaginary part {im:.1e}, radius {rad:.1e}", flush=True)
    # direct Dirichlet series against the functional-equation formula, at s = 2 + 3i
    n = np.arange(1, 20001)
    an = np.array([float(A[int(k)]) / float(k) ** half for k in n])
    direct = complex(np.sum(an * n ** (-(2.0 + 3.0j))))
    print(f"   L(2 + 3i): formula {obj.L(2.0, 3.0):.9f}, Dirichlet series (20000 terms) {direct:.9f}", flush=True)

    zpath = OUT / "zeros" / f"{name}.npz"
    if not zpath.exists():
        info = lfun.cache_zeros(obj, zpath, 0.0, T, processes=procs, zeros_per_block=25,
                                extra={"weight": spec["weight"], "level": spec["level"], "eps": spec["eps"]},
                                log=lambda s: print(s, flush=True))
        print(f"   found {info['found_total']} zeros to t = {info['t_end']:.2f}, expected {info['expected_total']}; blocks {info['blocks']}, "
              f"refined {info['blocks_refined']}, mismatched {len(info['mismatched_blocks'])}; mean offset {info['mean_offset']:+.4f}; "
              f"{info['seconds']:.0f} s", flush=True)
    d = np.load(zpath)
    zero, index = d["zeros"], d["index"]
    print(f"   first zeros: {np.round(zero[:5], 6)}", flush=True)
    full = lfun.Degree2L(name, spec["weight"], spec["level"], spec["eps"], small, a_norm=a_norm)
    nn, omega, Acos, Bsin = full.prime_terms(xmax)
    r = lfun.prime_test(zero, index, full.smooth, full.density, nn, omega, Acos, Bsin, nominal_cuts(xmax))
    np.savez(OUT / "pred" / f"{name}.npz", zero=zero, index=index, q=0, **r)
    off = float(np.mean(full.smooth(zero) - (index - 0.5)))
    print(f"   {len(zero)} zeros, {len(nn)} prime powers up to {xmax}; mean offset of the smooth count {off:+.5f}; "
          f"error without primes {np.sqrt(np.nanmean(r['baseline'] ** 2)):.3f} gaps", flush=True)


if __name__ == "__main__":
    main()
