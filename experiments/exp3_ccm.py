"""Experiment 3: reproduce the Connes-Consani-Moscovici approximation of the
zeta zeros from the Euler factors of the primes up to a cutoff.

Run from the project folder:

    PYTHONPATH=src .venv/bin/python experiments/exp3_ccm.py            # everything
    PYTHONPATH=src .venv/bin/python experiments/exp3_ccm.py --quick    # checks + cutoffs 12, 13, 14 only
    PYTHONPATH=src .venv/bin/python experiments/exp3_ccm.py --fresh    # ignore cached runs
    ... --only 'c13_|c100_' --workers 5   # compute only the uncached runs matching the regex

Each (cutoff, N, method) run is cached in results/exp3/runs/ so that an
interrupted job can be resumed; --fresh recomputes everything.

Outputs (results/exp3/):
    summary.json                 every number quoted in NOTES.md
    errors_by_cutoff.csv         |z_k - gamma_k|, k = 1..50, one column per cutoff, N = 120
    errors_by_cutoff_largeN.csv  the same with N scaled with the cutoff (N ~ 8 * cutoff)
    n_convergence.csv            dependence on the truncation N
    comparison_published.csv     published (CCM table, Connes letter) against ours
    tables.md                    the tables quoted in NOTES.md, generated from the runs
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import os
import platform
import re
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from fractions import Fraction
from pathlib import Path

import flint
from flint import acb, arb

from zv import ccm

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "exp3"
RUNS = OUT / "runs"
MAX_WORKERS = 8
NZEROS = 50
FAILED = {}     # run key -> error message, for runs that could not be certified
SKIPPED = []    # run keys not computed because of --only

# ---------------------------------------------------------------------------
# Published numbers (copied from the arXiv TeX sources in papers/)
# ---------------------------------------------------------------------------
# CCM, arXiv:2511.22755, Section 6 table: "upper bound on the absolute value of
# the difference", N = 120, lambda^2 = 12, 13, 14, zeros 1..50.
CCM_TABLE = {
    "12": """3.41e-50 5.89e-47 5.18e-45 4.2e-42 7.84e-41 1.07e-38 9.42e-37 1.05e-35
             3.25e-33 2.99e-32 3.76e-31 1.87e-29 1.28e-27 4.47e-27 2.18e-25 2.76e-24
             2.3e-23 1.59e-22 1.59e-20 9.55e-20 2.36e-19 6.7e-18 5.24e-17 8.4e-16
             1.94e-15 2.42e-14 6.05e-13 1.26e-12 3.15e-12 2.72e-11 3.57e-10 1.7e-9
             2.33e-9 1.2e-7 2.89e-7 4.1e-7 9.11e-7 2.78e-6 3.53e-5 1.83e-4
             1.67e-4 2.97e-4 2.19e-3 4.35e-3 1.19e-2 1.27e-2 2.87e-2 1.43e-1
             1.98e-1 9.02e-2""",
    "13": """2.44e-55 4.5e-52 4.16e-50 3.65e-47 7.11e-46 1.06e-43 1.0e-41 1.19e-40
             4.12e-38 3.98e-37 5.5e-36 3.04e-34 2.29e-32 8.46e-32 4.82e-30 6.61e-29
             6.08e-28 4.66e-27 5.5e-25 3.54e-24 9.75e-24 3.31e-22 2.86e-21 5.32e-20
             1.33e-19 2.07e-18 5.94e-17 1.34e-16 4.09e-16 4.21e-15 6.61e-14 3.6e-13
             5.66e-13 4.03e-11 1.04e-10 1.85e-10 4.92e-10 1.94e-9 3.24e-8 2.0e-7
             2.12e-7 5.66e-7 5.49e-6 1.35e-5 5.3e-5 6.88e-5 3.01e-4 2.0e-3
             3.01e-3 2.04e-3""",
    "14": """1.07e-60 2.08e-57 2.0e-55 1.89e-52 3.81e-51 6.13e-49 6.17e-47 7.66e-46
             2.94e-43 2.96e-42 4.42e-41 2.68e-39 2.19e-37 8.43e-37 5.48e-35 8.02e-34
             8.02e-33 6.73e-32 9.11e-30 6.19e-29 1.86e-28 7.38e-27 6.89e-26 1.45e-24
             3.89e-24 7.23e-23 2.33e-21 5.58e-21 2.01e-20 2.39e-19 4.33e-18 2.62e-17
             4.6e-17 4.23e-15 1.16e-14 2.45e-14 7.53e-14 3.61e-13 7.44e-12 5.24e-11
             6.22e-11 2.23e-10 2.64e-9 7.51e-9 3.8e-8 5.65e-8 3.66e-7 2.98e-6
             5.34e-6 4.78e-6""",
}
# Connes, arXiv:2602.04022, "Letter to Riemann": primes <= 13; a footnote in
# section 6.1 says the trigonometric truncation used was N = 100.
CONNES_LETTER_13 = """2.60179e-55 4.80071e-52 4.43756e-50 3.89903e-47 7.59453e-46 1.13198e-43
    1.07245e-41 1.2694e-40 4.40141e-38 4.24869e-37 5.86724e-36 3.24443e-34
    2.44517e-32 9.02026e-32 5.13539e-30 7.04142e-29 6.47754e-28 4.96772e-27
    5.86016e-25 3.76751e-24 1.03779e-23 3.52722e-22 3.03977e-21 5.66201e-20
    1.41755e-19 2.19821e-18 6.31599e-17 1.42037e-16 4.34328e-16 4.47113e-15
    7.01522e-14 3.81989e-13 5.99581e-13 4.26414e-11 1.10653e-10 1.95651e-10
    5.20728e-10 2.05031e-9 3.42274e-8 2.10931e-7 2.23714e-7 5.95608e-7
    5.77737e-6 0.000141389 0.000556111 0.000720794 0.000314865 0.0209081
    0.00313565 0.00212727"""
# Groskin, arXiv:2605.20224 (unrefereed), Table "15-point c-sweep", N = 100,
# archimedean integral truncated at T = 800: (lambda_min_even, |gamma_1 error|).
GROSKIN_N100 = {
    "13": ("2.865e-59", "2.005e-55"), "14": ("4.835e-65", "3.541e-61"),
    "17": ("2.030e-80", "1.634e-76"), "19": ("1.265e-90", "1.070e-86"),
    "23": ("5.959e-107", "5.520e-103"), "29": ("4.366e-124", "4.587e-120"),
    "31": ("1.045e-128", "1.141e-124"), "37": ("4.670e-140", "5.686e-136"),
    "41": ("2.122e-146", "2.760e-142"), "43": ("2.519e-149", "3.379e-145"),
    "47": ("2.994e-154", "4.270e-150"), "53": ("9.615e-161", "1.493e-156"),
    "59": ("2.328e-166", "3.911e-162"), "61": ("5.063e-168", "8.722e-164"),
    "67": ("7.993e-173", "1.478e-168"),
}

# Groskin, Table "N-sweep at c = 100, T = 800" (label tab:c100-N-sweep):
# N -> smallest positive even eigenvalue; and Table tab:c100-gamma: number of
# matching digits of the first zero (floor(-log10 error)) where reported.
GROSKIN_C100 = {
    100: ("1.22e-191", None), 150: ("6.42e-248", 242),
    200: ("4.87e-295", None), 250: ("2.08e-334", 329),
}


# ---------------------------------------------------------------------------
# job lists
# ---------------------------------------------------------------------------
def start_prec(cutoff: Fraction, N: int) -> int:
    """First precision tried (bits); run_adaptive doubles it when needed."""
    c = float(cutoff)
    if c <= 24:
        return 1024
    if c <= 45 and N <= 330:
        return 2048
    if N <= 130:
        return 2048
    return 4096


def large_n(cutoff: Fraction) -> int:
    """Truncation for the 'large N' sweep: about 8 * cutoff, at least 240."""
    return max(240, 40 * math.ceil(8 * float(cutoff) / 40))


def job_lists(quick: bool):
    F = Fraction
    if quick:
        return {"accept": [(F(c), 120, "full") for c in (12, 13, 14)]
                + [(F(13), 100, "full"), (F(13), 120, "fast")],
                "sweep120": [], "largeN": [], "ladder": [], "groskin": []}
    accept = [(F(c), 120, "full") for c in (12, 13, 14)] \
        + [(F(13), 100, "full"), (F(13), 120, "fast")]
    sweep_cut = [F(c) for c in range(2, 41)] + [F(25, 2), F(27, 2)] \
        + [F(c) for c in (41, 43, 47, 53, 59, 61, 67, 100)]
    sweep120 = [(c, 120, "full") for c in sorted(sweep_cut)]
    large_cut = [F(c) for c in (12, 13, 14, 16, 18, 20, 22, 24, 26, 28, 30,
                                32, 36, 40, 50, 67)]
    largeN = [(c, large_n(c), "fast") for c in large_cut]
    ladder = [(F(13), n, "fast") for n in (20, 30, 40, 60, 80, 100, 160, 240,
                                           320, 480, 640)] \
        + [(F(30), n, "fast") for n in (80, 120, 160, 200, 240, 320, 400, 480)] \
        + [(F(67), n, "fast") for n in (100, 120, 150, 160, 200, 280, 360, 440, 540)] \
        + [(F(100), n, "fast") for n in sorted(GROSKIN_C100)]
    groskin = [(F(int(c)), 100, "fast") for c in GROSKIN_N100]
    return {"accept": accept, "sweep120": sweep120, "largeN": largeN,
            "ladder": ladder, "groskin": groskin}


def run_key(cutoff: Fraction, N: int, method: str) -> str:
    c = str(cutoff).replace("/", "_")
    return f"c{c}_N{N}_{method}"


# ---------------------------------------------------------------------------
# one run -> JSON-serialisable dict (executed in a worker process)
# ---------------------------------------------------------------------------
def _log10(x: arb) -> float:
    return float((abs(x.mid()).log() / arb(10).log()).mid())


def _sci(x: arb, digits: int = 12) -> str:
    return x.mid().str(digits, radius=False)


def do_run(cutoff_str: str, N: int, method: str, prec0: int):
    cutoff = Fraction(cutoff_str)
    t0 = time.time()
    res, attempts = ccm.run_adaptive(cutoff, N, prec0, NZEROS, method)
    prec = res["prec_bits"]
    with ccm.working_precision(prec):
        zeros = []
        # the matrix has only N positive approximating zeros: fewer than
        # NZEROS are available when N < NZEROS
        for k in range(min(NZEROS, len(res["errors"]))):
            z, g, e = res["zeros"][k], res["true_zeros"][k], res["errors"][k]
            lg = _log10(e)
            digits = min(int(prec * 0.30103) - 5, max(25, int(-lg) + 22))
            zeros.append({
                "k": k + 1,
                "approx": z.mid().str(digits, radius=False),
                "true": g.mid().str(digits, radius=False),
                "abs_error": _sci(e),
                "abs_error_radius": e.rad().str(3, radius=False),
                "log10_abs_error": round(lg, 4),
                "approx_radius": z.rad().str(3, radius=False),
            })
        n_low = 8
        even = res["even_eigs"]
        odd = res["odd_eigs"]
        out = {
            "key": run_key(cutoff, N, method),
            "cutoff": str(cutoff), "cutoff_float": float(cutoff),
            "N": N, "matrix_size": 2 * N + 1,
            "even_block_size": N + 1, "odd_block_size": N,
            "method": method,
            "prec_bits": prec, "prec_digits": int(prec * 0.30103),
            "precision_attempts": [list(a) for a in attempts],
            "L": res["L"].mid().str(30, radius=False),
            "prime_powers_used": [k for k, _ in res["prime_powers"]],
            "quadrature": "none (closed forms; see NOTES.md)",
            "series_terms": res["series_terms"],
            "series_tail_bound": res["series_tail_bound"],
            "lowest_eigenvalue": _sci(even[0], 15),
            "lowest_eigenvalue_radius": even[0].rad().str(3, radius=False),
            "lowest_eigenvalue_log10": round(_log10(even[0]), 4),
            "lowest_even_eigenvalues": [_sci(x) for x in even[:n_low]],
            "lowest_odd_eigenvalues": [_sci(x) for x in odd[:n_low]],
            "all_eigenvalues_certified_positive": bool(
                all(x > 0 for x in even) and all(x > 0 for x in odd))
            if method == "full" else True,
            "largest_eigenvalue": (_sci(max(even[-1], odd[-1], key=lambda t: float(t.mid())), 8)
                                   if method == "full" and odd else None),
            "smallest_eigenvalue_simple_and_even_certified": bool(res["simple_even"]),
            "zeros_certified": res["zeros_info"]["count"],
            "zero_start_prec_bits": res["zeros_info"]["start_prec_bits"],
            "zeros": zeros,
            "seconds": round(time.time() - t0, 1),
        }
        if method == "fast":
            out["sigma_separation_level"] = _sci(res["sigma"], 6)
            out["residual_bound"] = res["residual"].str(3, radius=False)
            out["inverse_iterations"] = res["inverse_iterations"]
            out["rqi_steps"] = res["rqi_steps"]
            out["note"] = ("fast method: only the smallest eigenvalue is computed; "
                           "all other eigenvalues of both parity blocks are proved "
                           "to exceed sigma_separation_level")
    return out


def precision_probe(cutoff_str: str, N: int, method: str, prec: int):
    """One fixed-precision run (no doubling): does it certify, and what does
    it give?  Used to show that the results do not depend on the precision."""
    t0 = time.time()
    try:
        res = ccm.run_cutoff(Fraction(cutoff_str), N, prec, NZEROS, method)
    except (ValueError, ZeroDivisionError) as exc:
        return {"prec_bits": prec, "prec_digits": int(prec * 0.30103),
                "certified": False, "message": str(exc)[:120],
                "seconds": round(time.time() - t0, 1)}
    with ccm.working_precision(prec):
        errs = res["errors"]
        rel = max(float((e.rad() / abs(e.mid())).abs_upper()) for e in errs)
        return {"prec_bits": prec, "prec_digits": int(prec * 0.30103),
                "certified": True,
                "series_terms": res["series_terms"],
                "lowest_eigenvalue": _sci(res["even_eigs"][0], 15),
                "abs_errors": [_sci(e, 15) for e in errs],
                "max_relative_radius_of_errors": rel,
                "seconds": round(time.time() - t0, 1)}


def check_precision_ladder(cutoff="13", N=120, method="full",
                           precs=(256, 384, 512, 664, 1024, 1536, 2048)):
    with ProcessPoolExecutor(max_workers=min(MAX_WORKERS, len(precs))) as ex:
        rows = list(ex.map(precision_probe, [cutoff] * len(precs), [N] * len(precs),
                           [method] * len(precs), precs))
    good = [r for r in rows if r["certified"]]
    ref = good[-1]["abs_errors"]
    for r in good:
        r["max_relative_difference_to_highest_precision"] = max(
            abs(float(x) / float(y) - 1) for x, y in zip(r["abs_errors"], ref))
        r["abs_error_zero_1"] = r["abs_errors"][0]
        r["abs_error_zero_50"] = r["abs_errors"][-1]
        del r["abs_errors"]
    return {"description": "cutoff %s, N = %d, method %s at fixed precisions; "
                           "664 bits = the 200 digits quoted by CCM" % (cutoff, N, method),
            "lowest_certifying_precision_bits": good[0]["prec_bits"] if good else None,
            "rows": rows}


def run_all(jobs, fresh: bool, only: str = None):
    """Run the jobs (cached), at most MAX_WORKERS at a time.

    `only`: regular expression; runs that are not cached and whose key does
    not match are skipped in this invocation (listed in SKIPPED)."""
    RUNS.mkdir(parents=True, exist_ok=True)
    results = {}
    todo = []
    for cutoff, N, method in jobs:
        key = run_key(cutoff, N, method)
        if key in results:
            continue
        path = RUNS / (key + ".json")
        if path.exists() and not fresh:
            results[key] = json.loads(path.read_text())
        elif only and not re.search(only, key):
            SKIPPED.append(key)
        elif key not in [t[0] for t in todo]:
            todo.append((key, cutoff, N, method))
    # most expensive first
    todo.sort(key=lambda t: -(t[2] ** 3) * start_prec(t[1], t[2]) ** 1.5)
    if todo:
        print(f"  {len(todo)} runs to compute, {len(results)} cached", flush=True)
    with ProcessPoolExecutor(max_workers=MAX_WORKERS) as ex:
        futs = {ex.submit(do_run, str(c), N, m, start_prec(c, N)): key
                for key, c, N, m in todo}
        for fut in as_completed(futs):
            key = futs[fut]
            try:
                out = fut.result()
            except Exception as exc:        # recorded, not hidden
                FAILED[key] = repr(exc)
                print(f"  FAILED {key}: {exc!r}", flush=True)
                continue
            (RUNS / (key + ".json")).write_text(json.dumps(out, indent=1))
            results[key] = out
            print(f"  done {key:22s} prec={out['prec_bits']:5d} "
                  f"eps0={out['lowest_eigenvalue'][:10]:>12s}.. "
                  f"err1={out['zeros'][0]['abs_error'][:8]}..e{out['zeros'][0]['abs_error'].split('e')[-1]} "
                  f"{out['seconds']:7.1f}s", flush=True)
    return results


# ---------------------------------------------------------------------------
# formula checks
# ---------------------------------------------------------------------------
def check_archimedean(cutoffs=(13, 30), dps=40):
    """Closed forms (digamma + series) against direct tanh-sinh quadrature of
    CCM eq. (4.4) for a few entries of W_R."""
    import mpmath as mp
    rows = []
    worst = 0.0
    pairs = [(0, 0), (1, 1), (5, 5), (40, 40), (0, 1), (1, 2), (3, -7),
             (10, 25), (-20, 20), (0, 60)]
    with ccm.working_precision(400):
        for c in cutoffs:
            tab = ccm.weil_tables(c, 60)
            al, ga, be = tab["alpha"], tab["gamma"], tab["beta"]

            def alpha(n):
                return al[n] if n >= 0 else -al[-n]
            for n, m in pairs:
                if n == m:
                    closed = 2 * ga[abs(n)] - 2 * be[abs(n)]
                    quad = ccm.arch_diag_quad(c, n, dps)
                else:
                    closed = (alpha(m) - alpha(n)) / (n - m)
                    quad = ccm.arch_offdiag_quad(c, n, m, dps)
                with mp.workdps(dps + 30):
                    closed_mp = mp.mpf(closed.mid().str(dps + 30, radius=False))
                    diff = abs(closed_mp - quad)
                    worst = max(worst, float(diff))
                    rows.append({"cutoff": c, "n": n, "m": m,
                                 "closed_form": mp.nstr(closed_mp, dps),
                                 "quadrature": mp.nstr(quad, dps),
                                 "abs_diff": float(diff)})
    return {"description": "W_R(V_n,V_m): closed form vs mpmath tanh-sinh "
                           "quadrature of CCM eq. (4.4)",
            "quadrature_dps": dps, "max_abs_diff": worst, "entries": rows}


def check_explicit_formula(cutoffs=(13, 14), nz=2000):
    """Matrix entries against the zero side of the explicit formula:
    tau[n,m] = sum over all zeros gamma of Vhat_n(gamma) Vhat_m(gamma),
    Vhat_n(s) = 2 L^{-1/2} sin(sL/2)/(s - 2 pi n/L)   (CCM eq. (5.25) and its proof).

    The sum over |gamma| <= T = gamma_nz is completed by a tail estimate.
    Using sin^2 = (1 - cos)/2, the zero density (1/2pi) log(t/2pi) and
    Landau's formula  sum_{0<gamma<=T} cos(gamma log x) ~ -(T/2pi) Lambda(x)/sqrt(x),
        tail = (4/L) (1/2pi) [log(T/2pi) + 1 + Lambda(c)/sqrt(c)] / T,
    where Lambda(c) != 0 only if the cutoff c itself is a prime power.
    Low precision, sanity level only (it checks every sign and constant).
    """
    with ccm.working_precision(80):
        gam = [float(z.imag.mid()) for z in acb.zeta_zeros(1, nz)]
    out = []
    worst = 0.0
    for cutoff in cutoffs:
        with ccm.working_precision(200):
            tab = ccm.weil_tables(cutoff, 12)
            T = ccm.weil_matrix(cutoff, 12, tab)
            L = float(tab["L"].mid())
            d = 2 * math.pi / L
            Tend = gam[-1]
            lam_c = sum(math.log(p) for k, p in ccm.prime_powers(cutoff) if k == cutoff)
            tail = (4 / L) * (math.log(Tend / (2 * math.pi)) + 1
                              + lam_c / math.sqrt(cutoff)) / (2 * math.pi * Tend)
            rows = []
            for n, m in [(0, 0), (1, 1), (0, 1), (2, -3), (5, 5), (10, 10), (-4, 9)]:
                s = 0.0
                for g in gam:
                    for gg in (g, -g):
                        s += (4 / L) * math.sin(gg * L / 2) ** 2 \
                            / ((gg - d * n) * (gg - d * m))
                entry = float(T[n + 12, m + 12].mid())
                diff = entry - (s + tail)
                worst = max(worst, abs(diff))
                rows.append({"n": n, "m": m, "matrix_entry": entry,
                             "sum_over_zeros": s, "tail_estimate": tail,
                             "difference": diff})
        out.append({"cutoff": cutoff, "Lambda_of_cutoff": lam_c, "entries": rows})
    return {"description": "tau[n,m] vs sum over the first %d zeta zeros "
                           "(+ mean-density tail with Landau term)" % nz,
            "zeros_used": nz, "max_abs_difference": worst,
            "expected_accuracy": "1e-5 or better (tail fluctuation)",
            "by_cutoff": out}


def check_ccm_printed_constants(cutoff=13, dps=40):
    """CCM's displays between eq. (4.11) and Proposition 4.3 are not mutually
    consistent as printed.  This evaluates them at L = log(cutoff):

      c_printed  = log(e^{L/2}+1) + (-2 log(e^L+1) - pi - log 4)/4 + atan(e^{L/2})
      w_printed  = (gamma + log 4pi)/2 - (1/2) log((e^L+1)/(e^L-1))
      cw_printed = (1/2) log((e^{L/2}-1)/(e^{L/2}+1)) + atan(e^{L/2}) - pi/4
                   + gamma/2 + (1/2) log(8 pi)

    against the two candidate integrals for c(L):
      I_printed = int_0^L (1 - e^{-x/2})/(e^x - e^{-x}) dx   (integrand as printed)
      I_needed  = int_0^L (e^{x/2} - 1)/(e^x - e^{-x}) dx    (what eq. (4.11) requires)
    """
    import mpmath as mp
    with mp.workdps(dps + 20):
        L = mp.log(cutoff)
        e2 = mp.exp(L / 2)
        eL = mp.exp(L)
        c_printed = mp.log(e2 + 1) + (-2 * mp.log(eL + 1) - mp.pi - mp.log(4)) / 4 + mp.atan(e2)
        w_printed = (mp.euler + mp.log(4 * mp.pi)) / 2 - mp.log((eL + 1) / (eL - 1)) / 2
        cw_printed = mp.log((e2 - 1) / (e2 + 1)) / 2 + mp.atan(e2) - mp.pi / 4 \
            + mp.euler / 2 + mp.log(8 * mp.pi) / 2
        I_printed = mp.quad(lambda x: -mp.expm1(-x / 2) / (2 * mp.sinh(x)) if x else mp.mpf(1) / 4, [0, L])
        I_needed = mp.quad(lambda x: mp.expm1(x / 2) / (2 * mp.sinh(x)) if x else mp.mpf(1) / 4, [0, L])
        return {
            "cutoff": cutoff,
            "c_printed": mp.nstr(c_printed, 20), "w_printed": mp.nstr(w_printed, 20),
            "cw_printed": mp.nstr(cw_printed, 20),
            "I_printed": mp.nstr(I_printed, 20), "I_needed": mp.nstr(I_needed, 20),
            "c_printed_minus_I_printed": float(c_printed - I_printed),
            "cw_printed_minus_(I_needed_plus_w_printed)": float(cw_printed - (I_needed + w_printed)),
            "(c_printed_plus_w_printed)_minus_cw_printed": float(c_printed + w_printed - cw_printed),
            "conclusion": "the printed closed form of c(L) integrates the printed integrand, "
                          "but eq. (4.11) needs I_needed; the printed c(L)+w(L) equals "
                          "I_needed + w(L) and is what the code uses",
        }


def check_structure(cutoff=13, N=20):
    """Symmetry, parity and rank-two pole term (CCM Lemmas 4.1, 5.1, 5.2)."""
    with ccm.working_precision(300):
        tab = ccm.weil_tables(cutoff, N)
        T = ccm.weil_matrix(cutoff, N, tab)
        n = 2 * N + 1
        sym = max(float(abs(T[i, j] - T[j, i]).abs_upper())
                  for i in range(n) for j in range(n))
        par = max(float(abs(T[i, j] - T[n - 1 - i, n - 1 - j]).abs_upper())
                  for i in range(n) for j in range(n))
        # divided-difference structure (CCM Lemma 5.1): (i-j) tau_ij = b_i - b_j
        b = [(i - N) * T[i, N] for i in range(n)]        # b_i - b_0 with b_0 = 0
        dd = max(float(abs((i - j) * T[i, j] - (b[i] - b[j])).abs_upper())
                 for i in range(n) for j in range(n) if i != j)
        odd_b = max(float(abs(b[i] + b[n - 1 - i]).abs_upper()) for i in range(n))
        # full matrix against the parity blocks: same lowest eigenvalue
        E, Om = ccm.parity_blocks(cutoff, N, tab)
        ev_full = ccm.certified_spectrum(T)
        ev_blocks = sorted(ccm.certified_spectrum(E) + ccm.certified_spectrum(Om),
                           key=lambda t: float(t.mid()))
        blocks_ok = all(a.overlaps(b_) for a, b_ in zip(ev_full, ev_blocks))
    return {"cutoff": cutoff, "N": N,
            "max_asymmetry": sym, "max_parity_violation": par,
            "max_divided_difference_violation": dd,
            "max_b_oddness_violation": odd_b,
            "full_spectrum_equals_union_of_parity_blocks": bool(blocks_ok)}


# ---------------------------------------------------------------------------
# tables
# ---------------------------------------------------------------------------
def cutoff_label(c: str) -> str:
    q = Fraction(c)
    return str(q.numerator) if q.denominator == 1 else str(float(q))


def err_of(r, k):
    """Absolute error of zero k (1-based) of a run, or None if the run has
    fewer than k approximating zeros (N < k)."""
    z = r["zeros"]
    return z[k - 1]["abs_error"] if k <= len(z) else None


def write_error_csv(path, runs, header_fmt):
    runs = sorted(runs, key=lambda r: r["cutoff_float"])
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["zero"] + [header_fmt(r) for r in runs])
        for k in range(NZEROS):
            w.writerow([k + 1] + [err_of(r, k + 1) or "" for r in runs])


def _e(x, digits=4):
    """Short scientific notation for a decimal string or float."""
    if x is None:
        return "-"
    xs = str(x)
    if "e" in xs:
        mant, ex = xs.split("e")
        return "%.*fe%d" % (digits - 1, float(mant), int(ex))
    v = float(xs)
    if v == 0:
        return "0"
    ex = math.floor(math.log10(abs(v)))
    return "%.*fe%d" % (digits - 1, v / 10 ** ex, ex)


def write_tables_md(path, summary, lists):
    """Markdown tables generated from the results (pasted into NOTES.md)."""
    runs = summary["runs"]
    L = []
    w = L.append

    def get(c, N, method):
        return runs.get(run_key(Fraction(c), N, method))

    w("# Experiment 3: generated tables\n")
    w("Generated by experiments/exp3_ccm.py on %s. Do not edit by hand.\n" % summary["date"])

    w("## A. Published against reproduced, N = 120 (CCM table, arXiv:2511.22755 section 6)\n")
    w("Absolute error of zero k. 'pub' = published (2 or 3 significant digits), 'ours' = this code.\n")
    w("| k | c=12 pub | c=12 ours | c=13 pub | c=13 ours | c=14 pub | c=14 ours |")
    w("|---|---|---|---|---|---|---|")
    pub = {c: CCM_TABLE[c].split() for c in CCM_TABLE}
    for k in (1, 2, 3, 4, 5, 10, 15, 20, 25, 30, 35, 40, 45, 48, 49, 50):
        row = ["%d" % k]
        for c in ("12", "13", "14"):
            r = get(c, 120, "full")
            row += [pub[c][k - 1], _e(r["zeros"][k - 1]["abs_error"], 5) if r else "-"]
        w("| " + " | ".join(row) + " |")
    acc = summary["acceptance"]
    w("")
    for c in ("12", "13", "14"):
        a_ = acc["ccm_table_N120"][c]
        w("- cutoff %s: ratio ours/published over all 50 zeros lies in [%.4f, %.4f]; "
          "%d of 50 within 1%%." % (c, a_["min_ratio_ours_over_published"],
                                   a_["max_ratio_ours_over_published"],
                                   a_["zeros_within_1_percent"]))
    w("")

    w("## B. Published against reproduced, cutoff 13, N = 100 (Connes, arXiv:2602.04022, letter)\n")
    w("| k | published | ours | ours/published |")
    w("|---|---|---|---|")
    pubL = CONNES_LETTER_13.split()
    r = get("13", 100, "full")
    if r:
        for k in (1, 2, 3, 10, 20, 30, 40, 43, 44, 45, 46, 47, 48, 49, 50):
            o = r["zeros"][k - 1]["abs_error"]
            w("| %d | %s | %s | %.5f |" % (k, pubL[k - 1], _e(o, 7), float(o) / float(pubL[k - 1])))
        a_ = acc["connes_letter_N100"]["13"]
        w("")
        w("- %d of 50 agree within 1%% (in fact to the 6 printed digits); zeros %s "
          "differ, each by a factor 10.000 (ratio 0.1000)."
          % (a_["zeros_within_1_percent"], a_["zeros_outside_1_percent"]))
    w("")

    w("## C. First zero at cutoff 13: all sources\n")
    w("| source | N | first-zero error | lowest eigenvalue |")
    w("|---|---|---|---|")
    w("| CCM abstract/introduction | not stated | 2.5e-55 | - |")
    w("| CCM section 6 table | 120 | 2.44e-55 | - |")
    w("| Connes letter | 100 | 2.60179e-55 | - |")
    w("| Groskin (T=800 quadrature) | 100 | 2.005e-55 | 2.865e-59 |")
    for N, m in ((100, "full"), (120, "full")):
        r = get("13", N, m)
        if r:
            w("| this work | %d | %s | %s |" % (N, _e(r["zeros"][0]["abs_error"], 6),
                                               _e(r["lowest_eigenvalue"], 6)))
    w("")

    def sweep_table(group, title, note):
        rs = [runs[run_key(c, N, m)] for c, N, m in lists[group]
              if run_key(c, N, m) in runs]
        if not rs:
            return
        w(title + "\n")
        w(note + "\n")
        w("| cutoff | N | bits | lowest eigenvalue | 2nd even | lowest odd | err 1 | err 10 | err 25 | err 50 |")
        w("|---|---|---|---|---|---|---|---|---|---|")
        for r in sorted(rs, key=lambda r: (r["cutoff_float"], r["N"])):
            ev, od = r["lowest_even_eigenvalues"], r["lowest_odd_eigenvalues"]
            z = r["zeros"]
            w("| %s | %d | %d | %s | %s | %s | %s | %s | %s | %s |" % (
                cutoff_label(r["cutoff"]), r["N"], r["prec_bits"],
                _e(r["lowest_eigenvalue"]),
                _e(ev[1]) if len(ev) > 1 else "(> %s)" % _e(r.get("sigma_separation_level")),
                _e(od[0]) if od else "(> %s)" % _e(r.get("sigma_separation_level")),
                _e(err_of(r, 1)), _e(err_of(r, 10)),
                _e(err_of(r, 25)), _e(err_of(r, 50))))
        w("")

    sweep_table("sweep120", "## D. Cutoff sweep at fixed N = 120 (the CCM setting)",
                "All eigenvalues of both parity blocks are certified positive in every row. "
                "Rows with cutoff above about 22 are limited by N, not by the cutoff (see F).")
    sweep_table("largeN", "## E. Cutoff sweep with N scaled with the cutoff (N about 8 x cutoff)",
                "Fast method: only the lowest eigenvalue is computed; '(> s)' means all other "
                "eigenvalues are proved to exceed s.")
    sweep_table("ladder", "## F. Dependence on the truncation N",
                "Same construction, same cutoff, different N.")

    g = summary.get("groskin_comparison_N100") or []
    if g:
        w("## G. Comparison with Groskin (arXiv:2605.20224, unrefereed), N = 100\n")
        w("Groskin truncates the archimedean integral at T = 800; this work uses closed forms (no T).\n")
        w("| cutoff | lowest eig. Groskin | lowest eig. ours | err 1 Groskin | err 1 ours | ours/Groskin |")
        w("|---|---|---|---|---|---|")
        for row in g:
            w("| %d | %s | %s | %s | %s | %.3f |" % (
                row["cutoff"], row["groskin_lambda_min"], _e(row["ours_lambda_min"]),
                row["groskin_err1"], _e(row["ours_err1"]), row["ratio_err1_ours_over_groskin"]))
        w("")

    g100 = summary.get("groskin_comparison_c100") or []
    if g100:
        w("## G2. Comparison with Groskin at cutoff 100 (his N-sweep, T = 800)\n")
        w("Groskin reports the smallest *positive* even eigenvalue (his T = 800 matrix has "
          "3 to 11 negative ones, which he attributes to the T truncation); here the lowest "
          "eigenvalue is certified positive and simple. 'digits' = floor(-log10 first-zero error).\n")
        w("| N | lowest eig. Groskin | lowest eig. ours | digits Groskin | digits ours | err 1 ours | bits |")
        w("|---|---|---|---|---|---|---|")
        for row in g100:
            w("| %d | %s | %s | %s | %d | %s | %d |" % (
                row["N"], row["groskin_lambda_min_T800"], _e(row["ours_lambda_min"]),
                row["groskin_first_zero_matching_digits"] or "-",
                row["ours_first_zero_matching_digits"], _e(row["ours_err1"]),
                row["ours_prec_bits"]))
        w("")

    lad = summary["checks"].get("precision_ladder")
    if lad:
        w("## I. Dependence on the working precision (%s)\n" % lad["description"])
        w("| bits | digits | certified | err 1 | err 50 | max relative radius | max rel. diff. to highest precision |")
        w("|---|---|---|---|---|---|---|")
        for r in lad["rows"]:
            if r["certified"]:
                w("| %d | %d | yes | %s | %s | %.1e | %.1e |" % (
                    r["prec_bits"], r["prec_digits"], _e(r["abs_error_zero_1"], 10),
                    _e(r["abs_error_zero_50"], 10), r["max_relative_radius_of_errors"],
                    r["max_relative_difference_to_highest_precision"]))
            else:
                w("| %d | %d | no: %s | - | - | - | - |" % (
                    r["prec_bits"], r["prec_digits"], r["message"]))
        w("")

    w("## H. Run time and precision\n")
    w("| run | bits | attempts | seconds (one worker) |")
    w("|---|---|---|---|")
    for k in sorted(runs, key=lambda k: -runs[k]["seconds"])[:12]:
        r = runs[k]
        w("| %s | %d | %s | %.0f |" % (k, r["prec_bits"],
                                     "; ".join("%d: %s" % (a, b[:40]) for a, b in r["precision_attempts"]),
                                     r["seconds"]))
    w("")
    w("Sum of run times over all %d runs: %.0f s of single-core time."
      % (len(runs), summary["total_cpu_seconds_of_runs"]))
    Path(path).write_text("\n".join(L) + "\n")


def main():
    global MAX_WORKERS
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--fresh", action="store_true")
    ap.add_argument("--only", default=None,
                    help="regex: compute only the uncached runs whose key matches")
    ap.add_argument("--workers", type=int, default=MAX_WORKERS)
    args = ap.parse_args()
    MAX_WORKERS = max(1, min(8, args.workers))     # never more than 8
    OUT.mkdir(parents=True, exist_ok=True)
    t_start = time.time()

    print("formula checks ...", flush=True)
    t0 = time.time()
    checks = {
        "archimedean_closed_form_vs_quadrature": check_archimedean(),
        "explicit_formula_zero_side": check_explicit_formula(),
        "matrix_structure": check_structure(),
        "ccm_printed_constants": check_ccm_printed_constants(),
    }
    checks["precision_ladder"] = check_precision_ladder()
    checks["seconds"] = round(time.time() - t0, 1)
    print("  arch closed form vs quadrature: max diff %.2e"
          % checks["archimedean_closed_form_vs_quadrature"]["max_abs_diff"])
    print("  explicit formula (zero side):   max diff %.2e"
          % checks["explicit_formula_zero_side"]["max_abs_difference"])
    print("  structure:", {k: v for k, v in checks["matrix_structure"].items()
                           if k not in ("cutoff", "N")}, flush=True)
    for r in checks["precision_ladder"]["rows"]:
        print("  precision %5d bits: %s" % (r["prec_bits"], (
            "certified, err1=%s, max rel. radius %.1e, rel. diff to highest %.1e"
            % (r["abs_error_zero_1"], r["max_relative_radius_of_errors"],
               r["max_relative_difference_to_highest_precision"]))
            if r["certified"] else "not certified (%s)" % r["message"]), flush=True)

    lists = job_lists(args.quick)
    all_jobs = [j for v in lists.values() for j in v]
    print("runs ...", flush=True)
    results = run_all(all_jobs, args.fresh, args.only)

    def get(c, N, method):
        return results[run_key(Fraction(c), N, method)]

    # ---- acceptance: published against ours ----
    comp_rows = []
    acceptance = {"ccm_table_N120": {}, "connes_letter_N100": {}}
    for c in ("12", "13", "14"):
        pub = [float(x) for x in CCM_TABLE[c].split()]
        ours = [float(z["abs_error"]) for z in get(c, 120, "full")["zeros"]]
        ratios = [o / p for o, p in zip(ours, pub)]
        acceptance["ccm_table_N120"][c] = {
            "first_zero_published": pub[0], "first_zero_ours": ours[0],
            "min_ratio_ours_over_published": min(ratios),
            "max_ratio_ours_over_published": max(ratios),
            "zeros_within_1_percent": sum(abs(r - 1) < 0.01 for r in ratios),
            "worst_zero_index": max(range(NZEROS), key=lambda k: abs(math.log(ratios[k]))) + 1,
        }
        for k in range(NZEROS):
            comp_rows.append(["CCM table (N=120)", c, 120, k + 1, pub[k],
                              get(c, 120, "full")["zeros"][k]["abs_error"],
                              "%.4f" % ratios[k]])
    pub = [float(x) for x in CONNES_LETTER_13.split()]
    ours = [float(z["abs_error"]) for z in get("13", 100, "full")["zeros"]]
    ratios = [o / p for o, p in zip(ours, pub)]
    acceptance["connes_letter_N100"]["13"] = {
        "first_zero_published": pub[0], "first_zero_ours": ours[0],
        "min_ratio_ours_over_published": min(ratios),
        "max_ratio_ours_over_published": max(ratios),
        "zeros_within_1_percent": sum(abs(r - 1) < 0.01 for r in ratios),
        "zeros_outside_1_percent": [k + 1 for k, r in enumerate(ratios) if abs(r - 1) >= 0.01],
    }
    for k in range(NZEROS):
        comp_rows.append(["Connes letter (N=100)", "13", 100, k + 1, pub[k],
                          get("13", 100, "full")["zeros"][k]["abs_error"],
                          "%.4f" % ratios[k]])
    first = acceptance["ccm_table_N120"]["13"]
    acceptance["passed"] = bool(
        0.5e-55 < first["first_zero_ours"] < 5e-55
        and all(0.9 < acceptance["ccm_table_N120"][c]["min_ratio_ours_over_published"]
                and acceptance["ccm_table_N120"][c]["max_ratio_ours_over_published"] < 1.1
                for c in ("12", "13", "14")))
    # two independent eigen-solvers / two precisions agree (ball overlap is
    # checked on the printed 12-digit values: relative difference)
    a, b = get("13", 120, "full"), get("13", 120, "fast")
    rel = max(abs(float(x["abs_error"]) / float(y["abs_error"]) - 1)
              for x, y in zip(a["zeros"], b["zeros"]))
    acceptance["full_vs_fast_method_c13_N120"] = {
        "prec_bits": [a["prec_bits"], b["prec_bits"]],
        "max_relative_difference_of_errors": rel,
        "lowest_eigenvalue": [a["lowest_eigenvalue"], b["lowest_eigenvalue"]]}
    with open(OUT / "comparison_published.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["source", "cutoff", "N", "zero", "published_error",
                    "our_error", "ratio_ours_over_published"])
        w.writerows(comp_rows)

    # ---- csv tables ----
    def have(group):
        return [results[run_key(c, N, m)] for c, N, m in lists[group]
                if run_key(c, N, m) in results]

    sweep = have("sweep120") or have("accept")[:3]
    write_error_csv(OUT / "errors_by_cutoff.csv", sweep,
                    lambda r: "c=%s" % cutoff_label(r["cutoff"]))
    if lists["largeN"]:
        write_error_csv(OUT / "errors_by_cutoff_largeN.csv", have("largeN"),
                        lambda r: "c=%s (N=%d)" % (cutoff_label(r["cutoff"]), r["N"]))
    with open(OUT / "n_convergence.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["cutoff", "N", "method", "prec_bits", "lowest_eigenvalue",
                    "err_1", "err_10", "err_20", "err_30", "err_40", "err_50"])
        for r in sorted(results.values(), key=lambda r: (r["cutoff_float"], r["N"], r["method"])):
            w.writerow([cutoff_label(r["cutoff"]), r["N"], r["method"], r["prec_bits"],
                        r["lowest_eigenvalue"]]
                       + [err_of(r, k) or "" for k in (1, 10, 20, 30, 40, 50)])

    # ---- Groskin comparison (N = 100) ----
    groskin = []
    for c, (lam, err) in GROSKIN_N100.items():
        key = run_key(Fraction(int(c)), 100, "fast")
        key_full = run_key(Fraction(int(c)), 100, "full")
        r = results.get(key) or results.get(key_full)
        if r is None:
            continue
        groskin.append({"cutoff": int(c), "N": 100,
                        "groskin_lambda_min": lam, "ours_lambda_min": r["lowest_eigenvalue"],
                        "groskin_err1": err, "ours_err1": r["zeros"][0]["abs_error"],
                        "ratio_err1_ours_over_groskin": float(r["zeros"][0]["abs_error"]) / float(err)})

    groskin100 = []
    for n, (lam, digits) in sorted(GROSKIN_C100.items()):
        r = results.get(run_key(Fraction(100), n, "fast"))
        if r is None:
            continue
        groskin100.append({"cutoff": 100, "N": n, "groskin_lambda_min_T800": lam,
                           "ours_lambda_min": r["lowest_eigenvalue"],
                           "groskin_first_zero_matching_digits": digits,
                           "ours_err1": r["zeros"][0]["abs_error"],
                           "ours_first_zero_matching_digits":
                               int(math.floor(-r["zeros"][0]["log10_abs_error"])),
                           "ours_prec_bits": r["prec_bits"]})

    summary = {
        "experiment": "exp3: Connes-Consani-Moscovici approximation of zeta zeros",
        "date": time.strftime("%Y-%m-%d %H:%M:%S"),
        "quick": args.quick,
        "environment": {"python": sys.version.split()[0],
                        "python_flint": flint.__version__,
                        "machine": platform.machine(), "max_workers": MAX_WORKERS,
                        "cpu_count": os.cpu_count()},
        "settings": {
            "zeros_compared": NZEROS,
            "true_zeros": "flint.acb.zeta_zeros (certified balls) at the working precision",
            "arithmetic": "Arb ball arithmetic; every listed error carries a certified radius",
            "quadrature": "none: archimedean term from digamma/trigamma closed forms plus "
                          "geometric series with a rigorous tail bound",
            "precision_rule": "start_prec(cutoff, N), doubled until every certification "
                              "succeeds and each error has relative radius < 1e-12",
        },
        "checks": checks,
        "acceptance": acceptance,
        "groskin_comparison_N100": groskin,
        "groskin_comparison_c100": groskin100,
        "failed_runs": FAILED,
        "skipped_runs": sorted(set(SKIPPED)),
        "total_wall_seconds_this_invocation": round(time.time() - t_start, 1),
        "total_cpu_seconds_of_runs": round(sum(r["seconds"] for r in results.values()), 1),
        "run_groups": {name: [run_key(c, N, m) for c, N, m in v] for name, v in lists.items()},
        "runs": {k: results[k] for k in sorted(results, key=lambda k: (
            results[k]["cutoff_float"], results[k]["N"], results[k]["method"]))},
    }
    (OUT / "summary.json").write_text(json.dumps(summary, indent=1))
    write_tables_md(OUT / "tables.md", summary, lists)

    print("\nacceptance:", "PASSED" if acceptance["passed"] else "FAILED")
    for c in ("12", "13", "14"):
        a_ = acceptance["ccm_table_N120"][c]
        print("  cutoff %s, N=120: first zero ours %.4e, published %.3g; "
              "ratio ours/published over 50 zeros in [%.4f, %.4f]"
              % (c, a_["first_zero_ours"], a_["first_zero_published"],
                 a_["min_ratio_ours_over_published"], a_["max_ratio_ours_over_published"]))
    a_ = acceptance["connes_letter_N100"]["13"]
    print("  cutoff 13, N=100: first zero ours %.5e, Connes letter %.6g; ratio in [%.4f, %.4f]"
          % (a_["first_zero_ours"], a_["first_zero_published"],
             a_["min_ratio_ours_over_published"], a_["max_ratio_ours_over_published"]))
    if FAILED:
        print("FAILED RUNS:", FAILED)
    if SKIPPED:
        print("SKIPPED RUNS (--only):", sorted(set(SKIPPED)))
    print("wrote", OUT / "summary.json")
    print("wall time %.0f s" % (time.time() - t_start))


if __name__ == "__main__":
    main()
