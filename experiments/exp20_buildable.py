"""Experiment 20: could the Connes system work as a real, imperfect physical thing?

No source we read describes the restricted Weil form as a physical system (see
writeup/novelty_book.md). This script tests the reading that would make it one, and asks
the question a builder would ask first: do the "dark lines" survive imperfections?

  A. "Hops". Check that the prime part of the matrix is exactly
         - sum over prime powers k < c of (ln p / sqrt k) * (shift by +ln k  +  shift by -ln k),
     cut to the segment of length L = ln c. So a prime power k moves the particle by ln k.
  B. "Energy = brightness at the zero frequencies". Check Weil's formula in our own
     normalisation: for any state x, (x, M x) = const * sum over zeta zeros of |spectrum of x|^2.
  C. The whole low-energy sector. Do the higher low states (2nd, 3rd, ... eigenvectors, even and
     odd) also have their dark lines at the zeta zeros?
  D. Imperfection. Change every prime weight by a random relative error of size eta (and,
     separately, the non-prime part by a factor 1 + eta). Where are the dark lines of the new
     lowest state?

Cut-off 13, N = 80 (above the size rule 2 c ln c = 67), 120 digits.

    PYTHONPATH=src .venv/bin/python experiments/exp20_buildable.py

Time: about 10 minutes. Outputs go to results/exp20/.
"""

from __future__ import annotations

import json
import math
import random
from fractions import Fraction

import flint
import mpmath as mp
import numpy as np
from flint import arb

from zv import RESULTS
from zv import ccm
from zv import ccm_general as cg
from zv.zeros import load_zeros_float

OUT = RESULTS / "exp20"
C, N = 13, 80
PREC_BITS = 640
mp.mp.dps = 120
NZ = 30                 # zeta zeros compared (up to height 101.3)
T_MAX = 103.0
STEP = 0.02


def to_mp(M):
    n = M.nrows()
    return mp.matrix(n, n, [mp.mpf(M[i, j].mid().str(150, radius=False)) for i in range(n) for j in range(n)]) \
        if False else _to_mp(M)


def _to_mp(M):
    n = M.nrows()
    A = mp.zeros(n, n)
    for i in range(n):
        for j in range(n):
            A[i, j] = mp.mpf(M[i, j].mid().str(150, radius=False))
    return A


def blocks(A):
    """Even block (basis V_0, (V_n + V_-n)/sqrt2) and odd block ((V_n - V_-n)/sqrt2)."""
    r2 = mp.sqrt(2)
    E = mp.zeros(N + 1, N + 1)
    Od = mp.zeros(N, N)
    E[0, 0] = A[N, N]
    for n in range(1, N + 1):
        E[0, n] = E[n, 0] = r2 * A[N, N + n]
        for m in range(1, N + 1):
            E[n, m] = A[N + n, N + m] + A[N + n, N - m]
            Od[n - 1, m - 1] = A[N + n, N + m] - A[N + n, N - m]
    return E, Od


def spectrum_fn(vec, parity, L):
    """The spectrum (Fourier transform) of a state, as a function of the height t."""
    p = [(2 * mp.pi * n / L) ** 2 for n in range(N + 1)]
    if parity == "even":
        xi0 = vec[0]
        xin = [v / mp.sqrt(2) for v in vec[1:]]

        def f(t):
            t = mp.mpf(t)
            w = t * t
            tot = xi0 / t
            for n in range(1, N + 1):
                tot += 2 * xin[n - 1] * t / (w - p[n])
            return mp.sin(t * L / 2) * tot
    else:
        xin = [v / mp.sqrt(2) for v in vec]

        def f(t):
            t = mp.mpf(t)
            w = t * t
            tot = mp.mpf(0)
            for n in range(1, N + 1):
                tot += 2 * xin[n - 1] * mp.sqrt(p[n]) / (w - p[n])
            return mp.sin(t * L / 2) * tot
    return f


def dark_lines(f):
    """Real zeros of f between 1 and T_MAX (sign changes on a grid, then refined)."""
    old = mp.mp.dps
    mp.mp.dps = 60
    try:
        roots = []
        t = mp.mpf("1.0037")
        prev_t, prev = t, f(t)
        while t < T_MAX:
            t += STEP
            cur = f(t)
            if (prev > 0) != (cur > 0):
                try:
                    roots.append(mp.findroot(f, (prev_t, t), solver="anderson", tol=mp.mpf(10) ** -45, maxsteps=200))
                except Exception:
                    roots.append((prev_t + t) / 2)
            prev_t, prev = t, cur
        return roots
    finally:
        mp.mp.dps = old


def compare(roots, gammas):
    errs = []
    used = set()
    for g in gammas:
        if roots:
            k = min(range(len(roots)), key=lambda i: abs(roots[i] - g))
            errs.append(abs(roots[k] - g))
            if abs(roots[k] - g) < 0.3:
                used.add(k)
        else:
            errs.append(mp.mpf(100))
    extra = [float(r) for i, r in enumerate(roots) if i not in used and r < float(gammas[-1]) + 0.2]
    f = [float(e) for e in errs]
    return {
        "zeros_within_1e-6": sum(e < 1e-6 for e in f),
        "zeros_within_1e-2": sum(e < 1e-2 for e in f),
        "worst_error_first_10": max(f[:10]),
        "median_error_first_30": float(np.median(f)),
        "log10_error_first_zero": float(mp.log10(errs[0])) if errs[0] > 0 else -60.0,
        "extra_dark_lines": extra,
    }


def lowest(A, how_many=1):
    E, Od = blocks(A)
    ev, vv = mp.eigsy(E)
    od, wv = mp.eigsy(Od)
    out = []
    for k in range(how_many):
        out.append(("even", k, ev[k], [vv[i, k] for i in range(N + 1)]))
        out.append(("odd", k, od[k], [wv[i, k] for i in range(N)]))
    return out


def noisy_spec(eta: Fraction, seed: int):
    rng = random.Random(seed)
    factors = {}

    def weights(cutoff):
        res = []
        for k, pp in ccm.prime_powers(cutoff):
            if pp not in factors:
                factors[pp] = 1 + arb(eta.numerator) / eta.denominator * arb(Fraction(rng.randint(-10**6, 10**6), 10**6).numerator) / 10**6
            res.append((k, arb(pp).log() * factors[pp]))
        return res

    return cg.LSpec("zeta_noisy_%s_%d" % (eta, seed), 0, 1, 1, weights)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    result = {"cutoff": C, "N": N}
    with ccm.working_precision(PREC_BITS):
        tab = ccm.weil_tables(C, N)
        L_arb = tab["L"]
        L = mp.mpf(L_arb.mid().str(150, radius=False))
        A_full = _to_mp(ccm.weil_matrix(C, N, tab))
        A_prime = _to_mp(ccm.weil_matrix(C, N, tab, pole=False, arch=False, primes=True))
        A_arch = _to_mp(ccm.weil_matrix(C, N, tab, pole=False, arch=True, primes=False))
        gammas = [mp.mpf(z.imag.mid().str(60, radius=False)) for z in flint.acb.zeta_zeros(1, NZ)]
        pps = ccm.prime_powers(C)
        hop = [(int(k), float(arb(pp).log().mid()) / math.sqrt(int(k))) for k, pp in pps]

    # ---- A. hops ----
    Lf = float(L)
    worst = 0.0
    yy = np.linspace(0.0, Lf, 200001)
    for a in range(-6, 7):
        for b in range(-6, 7):
            tot = 0.0 + 0.0j
            for k, wgt in hop:
                s = math.log(k)
                # <V_a, T_s V_b> + <V_a, T_-s V_b>, both cut to the segment
                m1 = yy >= s
                m2 = yy <= Lf - s
                i1 = np.trapezoid(np.exp(-2j * np.pi * a * yy[m1] / Lf) * np.exp(2j * np.pi * b * (yy[m1] - s) / Lf), yy[m1]) / Lf
                i2 = np.trapezoid(np.exp(-2j * np.pi * a * yy[m2] / Lf) * np.exp(2j * np.pi * b * (yy[m2] + s) / Lf), yy[m2]) / Lf
                tot -= wgt * (i1 + i2)
            worst = max(worst, abs(tot - float(A_prime[N + a, N + b])))
    result["A_hops"] = {"prime_powers_and_strengths": hop, "largest_difference_13x13_block": worst,
                        "largest_entry": max(abs(float(A_prime[N + a, N + b])) for a in range(-6, 7) for b in range(-6, 7))}
    print("A. hops: largest difference between the matrix and the hop formula: %.2e (largest entry %.3f)" % (
        worst, result["A_hops"]["largest_entry"]), flush=True)

    # ---- B. energy = brightness at the zeros ----
    zeros = load_zeros_float(100000)
    rng = np.random.default_rng(1)
    Ef = np.array([[float(v) for v in row] for row in blocks(A_full)[0].tolist()])
    pn = (2 * np.pi * np.arange(1, N + 1) / Lf) ** 2
    ratios = []
    for trial in range(6):
        x = rng.normal(size=N + 1) * np.exp(-0.5 * (np.arange(N + 1) / (4.0 + 2 * trial)) ** 2)
        energy = float(x @ Ef @ x)
        xi0, xin = x[0], x[1:] / math.sqrt(2)
        S = xi0 / zeros + (2 * xin[None, :] * zeros[:, None] / (zeros[:, None] ** 2 - pn[None, :])).sum(1)
        F = np.sin(zeros * Lf / 2) * S
        ratios.append(energy / float((F ** 2).sum()))
    result["B_energy_over_brightness"] = ratios
    print("B. energy / (sum over 100000 zeros of spectrum^2), six random states:", ", ".join("%.6f" % r for r in ratios), flush=True)

    # ---- C. the low-energy sector ----
    sector = []
    for parity, k, val, vec in lowest(A_full, how_many=7):
        info = compare(dark_lines(spectrum_fn(vec, parity, L)), gammas)
        info.update({"parity": parity, "index": k + 1, "log10_eigenvalue": float(mp.log10(abs(val))), "sign": int(mp.sign(val))})
        sector.append(info)
        print("C. %-4s state %d: eigenvalue 10^%.1f  zeros within 1e-6: %2d/%d  within 1e-2: %2d  extra dark lines: %d" % (
            parity, k + 1, info["log10_eigenvalue"], info["zeros_within_1e-6"], NZ, info["zeros_within_1e-2"],
            len(info["extra_dark_lines"])), flush=True)
    result["C_sector"] = sector

    # ---- D. imperfection ----
    noise = []
    for expo in (2, 3, 4, 6, 8, 12, 20, 30):
        eta = Fraction(1, 10 ** expo)
        with ccm.working_precision(PREC_BITS):
            A_noisy = _to_mp(cg.general_matrix(noisy_spec(eta, seed=7), Fraction(C), N))
        for label, A in (("prime weights", A_noisy), ("non-prime part", A_full + mp.mpf(10) ** (-expo) * A_arch)):
            states = lowest(A, how_many=1)
            parity, k, val, vec = min(states, key=lambda s: s[2])
            info = compare(dark_lines(spectrum_fn(vec, parity, L)), gammas)
            info.update({"what": label, "eta": 10.0 ** (-expo), "lowest_state_parity": parity,
                         "eigenvalue": mp.nstr(val, 6)})
            noise.append(info)
            print("D. error 1e-%d in %-14s: lowest state %s, eigenvalue %s, zeros within 1e-6: %2d/%d, within 1e-2: %2d, "
                  "first zero error 10^%.1f, extra lines %d" % (
                      expo, label, parity, mp.nstr(val, 4), info["zeros_within_1e-6"], NZ, info["zeros_within_1e-2"],
                      info["log10_error_first_zero"], len(info["extra_dark_lines"])), flush=True)
    result["D_imperfection"] = noise
    (OUT / "summary.json").write_text(json.dumps(result, indent=1))


if __name__ == "__main__":
    main()
