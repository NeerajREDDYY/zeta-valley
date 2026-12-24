"""Experiment 27, part 2: the ladder of low states. All tests (hypotheses H1 to H5).

Input: results/exp27/runs/*.json from exp27_runs.py (all eigenvalues, eigenvectors of the low states).
Run one stage at a time, from the project root, with the project interpreter:

    PYTHONPATH=src ./.venv/bin/python experiments/exp27_analysis.py <stage> [cut-offs]

Stages (each writes one or more JSON files into results/exp27/ and prints its tables):
    deltas   deficits delta_n of the prolate functions, n = 0 .. 4c + 16            -> deltas.json
    ladder   H1: eigenvalues against delta_n, counts, dependence on N               -> h1_ladder.json
    zeros    all zeros of the transform of every low state; H4 numbers              -> zeros_<run>.json
    shape    H2: transform = Xi x polynomial x G ?                                  -> h2_shape.json
    ortho    H3: false zeros against zeros of orthogonal polynomials                -> h3_ortho.json
    mix      H5: random mixes of the lowest K even states                           -> h5_mix.json
    check2x  H4 stability: the same zeros at twice the precision                    -> h4_check2x.json
    ndep     dependence of the zeros on the matrix size N (two or three sizes)      -> h4_ndep.json
    above    zeros above 4 pi c against the formula of F29.7 (post-processing)      -> h6_above.json
    summary  collects the key numbers                                               -> summary.json
    tables   prints the tables T1 to T16 of the report from summary.json
    figure   fig1_ladder.png
The stage "zeros" is the long one (c = 30, N = 360: 45 minutes with 3 workers). It saves after every state and
continues on a second call. EXP27_PROCS (default 3) sets the number of workers, EXP27_MINUTES (default 50) the
time limit of one call.

Words. c: cut-off. L = ln c. Ring heights t_j = 2 pi j / L. A state is a unit eigenvector xi of the Weil
matrix (even: xi_-j = xi_j, odd: xi_-j = -xi_j). Its transform is
    F(z) = 2 L^(-1/2) sin(z L / 2) S(z),   S(z) = sum_j xi_j / (z - t_j),      F(t_j) = L^(1/2) (-1)^j xi_j.
With w = z^2 and p_j = t_j^2:  even: z S(z) = h(w) = B + sum_{j>=1} 2 xi_j p_j / (w - p_j), B = sum of all xi_j;
odd: S(z) = h(w) = sum_{j>=1} 2 xi_j t_j / (w - p_j).  The zeros of h are the zeros of the transform other
than the ring points beyond the matrix size.
Xi(t) is Riemann's function xi(1/2 + i t). x = t / (4 pi c).
    g(x) = 2 pi (x arcsin x + sqrt(1 - x^2) - 1),   f1_n(x) = -(n + 1/2) ln cos(p/2) - (1/2) ln cos p, sin p = x.
All numbers here are numerical (midpoints of balls, high precision), not certified, except the eigenvalues.
"""
from __future__ import annotations

import json
import math
import os
import sys
import time
from multiprocessing import Pool

import mpmath as mp
import numpy as np
from flint import acb, acb_mat, arb, ctx

from zv import RESULTS

OUT = RESULTS / "exp27"
sys.path.insert(0, str(OUT))
import prolate as PRO  # noqa: E402  (results/exp27/prolate.py)

MAIN = {5: 240, 8: 240, 13: 240, 20: 240, 30: 360}       # main matrix size for each cut-off
CHECK = {5: 120, 8: 120, 13: 140, 20: 160, 30: 240}              # smaller size: convergence check
EXTRA = {13: 400}                                         # one cut-off with a third, larger size
MINUSCULE = 1e-2                                          # "low state": eigenvalue below this (as in ACL)
# Numbers printed in Andrews, Connes, La Gatta, arXiv:2611.13129 (tables of section 4), cut-off 5 and 13.
ACL = {"c5_minus_ln_eps_even1": {"240": 39.219, "480": 39.229, "960": 39.231},
       "c5_minus_ln_eps_odd1": {"240": 32.214, "480": 32.240, "960": 32.256},
       "c5_minus_ln_eps_even2_N960": 26.052, "c5_minus_ln_eps_odd2_N960": 20.175,
       "c5_minus_ln_delta": {"4": 41.185, "8": 27.235, "6": 33.833, "10": 21.261},
       "c5_ratio_even1_N960": 7.06, "c5_ratio_odd1_N960": 4.84, "c13_ratio_even1_N1920": 9.49,
       "c5_counts_even_odd": {"1e-10": [2, 1], "1e-05": [3, 2], "0.01": [4, 3]},
       "ratio_range_even": [1.40, 11.2], "ratio_range_odd": [1.51, 8.2]}


def cutoffs_from_args(default):
    if len(sys.argv) > 2:
        return [int(a) for a in sys.argv[2:]]
    return default


def have_run(c, N):
    return (OUT / "runs" / ("c%d_N%d.json" % (c, N))).exists()


def fl(x):
    """float of an arb (midpoint)."""
    return float(x.mid()) if isinstance(x, arb) else float(x)


def ln_abs(x):
    """ln |x| of an arb as a float (works for numbers far below 1e-308)."""
    return float(abs(x).mid().log())


class Run:
    """One stored run: eigenvalues and low eigenvectors, as high-precision numbers."""

    def __init__(self, stem):
        d = json.loads((OUT / "runs" / (stem + ".json")).read_text())
        self.stem, self.c, self.N, self.bits = stem, d["cutoff"], d["N"], d["prec_bits"]
        ctx.prec = self.bits
        self.L = arb(d["L"])
        self.dt = 2 * arb.pi() / self.L
        self.eigs = {p: [arb(e["mid"]) for e in d[p + "_eigs"]] for p in ("even", "odd")}
        self.rads = {p: [float(e["rad"]) for e in d[p + "_eigs"]] for p in ("even", "odd")}
        self.raw = {p: d[p + "_vecs"] for p in ("even", "odd")}
        self.t = [self.dt * n for n in range(self.N + 1)]
        self.p = [t * t for t in self.t]
        self.tf = [fl(t) for t in self.t]
        self.seconds, self.maxrss = d["seconds"], d["maxrss_MB"]

    def nstates(self, par):
        return len(self.raw[par])

    def xi(self, par, k):
        """Coefficients xi_0 .. xi_N in the basis V_n (xi_-n = +-xi_n); sum over all n of xi_n^2 = 1."""
        x = [arb(s) for s in self.raw[par][k]["x"]]
        s2 = arb(2).sqrt()
        if par == "even":
            return [x[0]] + [v / s2 for v in x[1:]]
        return [arb(0)] + [v / s2 for v in x]

    def n_low(self, par, level=MINUSCULE):
        return sum(1 for e in self.eigs[par] if e < level)


def h_parts(run, par, xi):
    """B and the coefficients of h(w) = B + sum_n co_n / (w - p_n)."""
    if par == "even":
        B = xi[0] + 2 * sum(xi[1:], arb(0))
        co = [2 * xi[n] * run.p[n] for n in range(1, run.N + 1)]
    else:
        B = arb(0)
        co = [2 * xi[n] * run.t[n] for n in range(1, run.N + 1)]
    return B, co


def h_eval(B, co, pp, w, zero):
    """h(w) and h'(w); `zero` is arb(0) or acb(0) and fixes the number type."""
    hv = zero + B
    dv = zero
    for cn, pn in zip(co, pp):
        r = 1 / (w - pn)
        hv += cn * r
        dv -= cn * r * r
    return hv, dv


def transform_at(run, par, B, co, z):
    """F(z) for a real z (arb) that is not a ring point."""
    hv, _ = h_eval(B, co, run.p[1:], z * z, arb(0))
    s = (z * run.L / 2).sin() * 2 / run.L.sqrt()
    return s * hv / z if par == "even" else s * hv


def g_closed(x):
    return 2 * math.pi * (x * math.asin(x) + math.sqrt(1 - x * x) - 1)


def f1(x, n):
    p = math.asin(x)
    return -(n + 0.5) * math.log(math.cos(p / 2)) - 0.5 * math.log(math.cos(p))


def xi_riemann(t):
    """Riemann's Xi(t) = xi(1/2 + i t) for a real t (arb or float); returns an arb (real)."""
    s = acb(arb("0.5"), arb(t))
    val = s * (s - 1) / 2 * (-(s / 2) * arb.pi().log()).exp() * (s / 2).gamma() * s.zeta()
    return val.real


def zeta_zeros_upto(T, bits):
    """Heights of the zeta zeros below T, as arb midpoints at the given precision."""
    old = ctx.prec
    ctx.prec = bits
    try:
        n = int(T / (2 * math.pi) * math.log(max(T, 30) / (2 * math.pi * math.e)) + 12)
        while True:
            zs = [z.imag.mid() for z in acb.zeta_zeros(1, n)]
            if fl(zs[-1]) > T:
                return [z for z in zs if fl(z) <= T]
            n = int(1.3 * n) + 5
    finally:
        ctx.prec = old


# ------------------------------------------------------------------------------------------------
# stage "deltas"
# ------------------------------------------------------------------------------------------------
def stage_deltas():
    path = OUT / "deltas.json"
    out = json.loads(path.read_text()) if path.exists() else {}
    for c in cutoffs_from_args(sorted(MAIN)):
        if str(c) in out:
            continue
        t0 = time.time()
        n_max = 4 * c + 16
        rows, info = PRO.deficits(c, n_max)
        out[str(c)] = {"n": [r["n"] for r in rows],
                       "ln_delta": [float(r["delta"].log()) for r in rows],
                       "delta": [r["delta"].str(25, radius=False) for r in rows],
                       "ln_fuchs_leading": [PRO.fuchs_leading(c, r["n"]) for r in rows],
                       "max_residual": max(r["residual"] for r in rows),
                       "largest_last_coefficient": max(r["last_coefficient"] for r in rows),
                       "digits": info["digits"], "legendre_terms": info["K"]}
        d = out[str(c)]
        print("deltas, c = %d: n = 0..%d, %d digits, %.0f s; largest residual %.1e; "
              "-ln delta_4 = %.3f, -ln delta_6 = %.3f, -ln delta_8 = %.3f; delta_4 / leading term = %.4f" % (
                  c, n_max, info["digits"], time.time() - t0, d["max_residual"], -d["ln_delta"][4], -d["ln_delta"][6],
                  -d["ln_delta"][8], math.exp(d["ln_delta"][4] - d["ln_fuchs_leading"][4])), flush=True)
    if "5" in out:
        d = out["5"]
        out["check_against_ACL_c5"] = {n: {"ours": -d["ln_delta"][int(n)], "ACL": v}
                                       for n, v in ACL["c5_minus_ln_delta"].items()}
        print("   check, c = 5, -ln delta_n, ours against ACL: " + "; ".join(
            "n=%s: %.3f / %.3f" % (n, v["ours"], v["ACL"]) for n, v in out["check_against_ACL_c5"].items()))
    path.write_text(json.dumps(out, indent=1))


def load_deltas():
    return json.loads((OUT / "deltas.json").read_text())


# ------------------------------------------------------------------------------------------------
# stage "ladder" (H1)
# ------------------------------------------------------------------------------------------------
PAIRINGS = {"even": {"4+4k (ACL)": lambda k: 4 + 4 * k, "4+2k (H1 as written)": lambda k: 4 + 2 * k},
            "odd": {"6+4k (ACL)": lambda k: 6 + 4 * k, "5+2k": lambda k: 5 + 2 * k, "3+2k": lambda k: 3 + 2 * k,
                    "2+4k": lambda k: 2 + 4 * k}}
LEVELS = [1e-40, 1e-35, 1e-30, 1e-25, 1e-20, 1e-16, 1e-12, 1e-10, 1e-5, 1e-3, 1e-2, 0.1]


def stage_ladder():
    deltas = load_deltas()
    out = {"ACL_published": ACL, "runs": {}}
    for c in cutoffs_from_args(sorted(MAIN)):
        lnd = deltas[str(c)]["ln_delta"]
        for N in sorted({CHECK.get(c, MAIN[c]), MAIN[c], EXTRA.get(c, MAIN[c])}):
            if not have_run(c, N):
                continue
            run = Run("c%d_N%d" % (c, N))
            res = {"cutoff": c, "N": N, "bits": run.bits, "seconds": run.seconds, "peak_memory_MB": run.maxrss}
            ln_eps = {p: [ln_abs(e) for e in run.eigs[p]] for p in ("even", "odd")}
            neg = {p: sum(1 for e in run.eigs[p] if e < 0) for p in ("even", "odd")}
            res["negative_eigenvalues"] = neg
            res["largest_relative_radius_low_states"] = max(
                run.rads[p][k] / math.exp(ln_eps[p][k]) for p in ("even", "odd") for k in range(run.n_low(p)))
            nlow = {p: run.n_low(p) for p in ("even", "odd")}
            res["low_states_below_1e-2"] = nlow
            # the ladder with the pairing of ACL
            rows = []
            for p in ("even", "odd"):
                for k in range(min(len(ln_eps[p]), nlow[p] + 2)):
                    n = (4 if p == "even" else 6) + 4 * k
                    rows.append({"parity": p, "k": k, "m": 2 * k + (p == "odd"), "n": n,
                                 "ln_eps": ln_eps[p][k], "log10_eps": ln_eps[p][k] / math.log(10),
                                 "ln_delta_n": lnd[n], "rho": math.exp(ln_eps[p][k] - lnd[n]),
                                 "k_over_c": k / c, "low": k < nlow[p]})
            rows.sort(key=lambda r: r["m"])
            res["ladder"] = rows
            # which pairing works
            pair = {}
            for p in ("even", "odd"):
                for name, fn in PAIRINGS[p].items():
                    rr = [ln_eps[p][k] - lnd[fn(k)] for k in range(nlow[p])]
                    pair[p + ": " + name] = {"rho_min": math.exp(min(rr)), "rho_max": math.exp(max(rr)),
                                             "spread_in_powers_of_ten": (max(rr) - min(rr)) / math.log(10)}
            res["pairings"] = pair
            # counts
            cnt = {}
            for lev in LEVELS:
                e = sum(1 for v in ln_eps["even"] if v < math.log(lev))
                o = sum(1 for v in ln_eps["odd"] if v < math.log(lev))
                d0 = sum(1 for n in range(0, len(lnd), 4) if lnd[n] < math.log(lev))
                d2 = sum(1 for n in range(2, len(lnd), 4) if lnd[n] < math.log(lev))
                cnt["%g" % lev] = {"even": e, "odd": o, "total": e + o, "two_c": 2 * c,
                                   "prolate_n_0_mod_4": d0, "prolate_n_2_mod_4": d2}
            res["counts"] = cnt
            # interlacing even(k) < odd(k) < even(k+1) on the low states
            ok = all(ln_eps["even"][k] < ln_eps["odd"][k] for k in range(nlow["odd"])) and all(
                ln_eps["odd"][k] < ln_eps["even"][k + 1] for k in range(min(nlow["odd"], nlow["even"] - 1)))
            res["interlacing_holds_on_low_states"] = bool(ok)
            # gap tests of ACL
            res["gap_even"] = {"ln_eps1_over_eps0": ln_eps["even"][1] - ln_eps["even"][0], "ln_delta8_over_delta4": lnd[8] - lnd[4]}
            res["gap_odd"] = {"ln_epsodd0_over_eps0": ln_eps["odd"][0] - ln_eps["even"][0], "ln_delta6_over_delta4": lnd[6] - lnd[4]}
            res["first_eigenvalue_above_the_ladder"] = {p: math.exp(ln_eps[p][nlow[p]]) for p in ("even", "odd")}
            res["ln_eps_all_low"] = {p: ln_eps[p][:nlow[p] + 2] for p in ("even", "odd")}
            out["runs"]["c%d_N%d" % (c, N)] = res
            print("\nH1, c = %d, N = %d (%d bits): %d even and %d odd states below 1e-2 (c = %d); negative eigenvalues: %d" % (
                c, N, run.bits, nlow["even"], nlow["odd"], c, neg["even"] + neg["odd"]))
            print("   m  parity k   n   log10(eps)   log10(delta_n)   rho = eps/delta_n")
            for r in rows:
                if r["low"]:
                    print("  %2d  %-4s %2d  %3d   %9.3f    %9.3f       %7.3f" % (
                        r["m"], r["parity"], r["k"], r["n"], r["log10_eps"], r["ln_delta_n"] / math.log(10), r["rho"]))
            for name, v in pair.items():
                print("   pairing %-28s rho from %.3g to %.3g (spread %.1f powers of ten)" % (
                    name, v["rho_min"], v["rho_max"], v["spread_in_powers_of_ten"]))
            print("   counts below 1e-12 / 1e-3 / 0.1 (even+odd): %d / %d / %d; 2c = %d; interlacing: %s" % (
                cnt["1e-12"]["total"], cnt["0.001"]["total"], cnt["0.1"]["total"], 2 * c, ok))
            print("   ln(eps_even1/eps_even0) = %.3f against ln(delta_8/delta_4) = %.3f; ln(eps_odd0/eps_even0) = %.3f against ln(delta_6/delta_4) = %.3f" % (
                res["gap_even"]["ln_eps1_over_eps0"], res["gap_even"]["ln_delta8_over_delta4"],
                res["gap_odd"]["ln_epsodd0_over_eps0"], res["gap_odd"]["ln_delta6_over_delta4"]))
    # dependence on N
    ndep = {}
    for c in sorted(MAIN):
        a, b = "c%d_N%d" % (c, CHECK.get(c, 0)), "c%d_N%d" % (c, MAIN[c])
        if a in out["runs"] and b in out["runs"] and a != b:
            ra, rb = out["runs"][a], out["runs"][b]
            rows = []
            for x, y in zip(ra["ladder"], rb["ladder"]):
                if x["low"] and y["low"]:
                    rows.append({"m": x["m"], "parity": x["parity"], "k": x["k"],
                                 "rho_small_N": x["rho"], "rho_main_N": y["rho"],
                                 "eps_small_over_eps_main": math.exp(x["ln_eps"] - y["ln_eps"])})
            ndep[str(c)] = {"N_small": ra["N"], "N_main": rb["N"], "rows": rows}
            print("\n   dependence on N, c = %d (N = %d against %d): eps(small N)/eps(main N) for m = 0, 1, 2, ...: " % (c, ra["N"], rb["N"])
                  + " ".join("%.3f" % r["eps_small_over_eps_main"] for r in rows))
    out["dependence_on_N"] = ndep
    # a third, larger size for one cut-off: how far is the main size from the limit?
    ndep3 = {}
    for c in sorted(EXTRA):
        a, b = "c%d_N%d" % (c, MAIN[c]), "c%d_N%d" % (c, EXTRA[c])
        if a in out["runs"] and b in out["runs"]:
            ra, rb = out["runs"][a], out["runs"][b]
            rows = [{"m": x["m"], "parity": x["parity"], "k": x["k"], "rho_main_N": x["rho"], "rho_larger_N": y["rho"],
                     "eps_main_over_eps_larger": math.exp(x["ln_eps"] - y["ln_eps"])}
                    for x, y in zip(ra["ladder"], rb["ladder"]) if x["low"] and y["low"]]
            ndep3[str(c)] = {"N_main": ra["N"], "N_larger": rb["N"], "rows": rows}
            print("\n   third size, c = %d (N = %d against %d): eps(main N)/eps(larger N) for m = 0, 1, 2, ...: " % (c, ra["N"], rb["N"])
                  + " ".join("%.4f" % r["eps_main_over_eps_larger"] for r in rows))
    out["dependence_on_N_third_size"] = ndep3
    # comparison with the published numbers of ACL at c = 5
    if "c5_N240" in out["runs"]:
        r = out["runs"]["c5_N240"]
        cmp_ = {"minus_ln_eps_even1_N240": {"ours": -r["ln_eps_all_low"]["even"][0], "ACL": ACL["c5_minus_ln_eps_even1"]["240"]},
                "minus_ln_eps_odd1_N240": {"ours": -r["ln_eps_all_low"]["odd"][0], "ACL": ACL["c5_minus_ln_eps_odd1"]["240"]},
                "minus_ln_eps_even2": {"ours_N240": -r["ln_eps_all_low"]["even"][1], "ACL_N960": ACL["c5_minus_ln_eps_even2_N960"]},
                "minus_ln_eps_odd2": {"ours_N240": -r["ln_eps_all_low"]["odd"][1], "ACL_N960": ACL["c5_minus_ln_eps_odd2_N960"]},
                "counts_even_odd": {lev: {"ours": [r["counts"]["%g" % float(lev)]["even"], r["counts"]["%g" % float(lev)]["odd"]], "ACL": v}
                                    for lev, v in ACL["c5_counts_even_odd"].items()}}
        out["comparison_with_ACL_c5"] = cmp_
        print("\n   c = 5, N = 240 against ACL: -ln eps_even(1) %.3f (ACL 39.219); -ln eps_odd(1) %.3f (ACL 32.214); "
              "-ln eps_even(2) %.3f (ACL, N = 960: 26.052); -ln eps_odd(2) %.3f (ACL, N = 960: 20.175)" % (
                  cmp_["minus_ln_eps_even1_N240"]["ours"], cmp_["minus_ln_eps_odd1_N240"]["ours"],
                  cmp_["minus_ln_eps_even2"]["ours_N240"], cmp_["minus_ln_eps_odd2"]["ours_N240"]))
    (OUT / "h1_ladder.json").write_text(json.dumps(out, indent=1))


# ------------------------------------------------------------------------------------------------
# stage "zeros" (all zeros of every low state; H4)
# ------------------------------------------------------------------------------------------------
_CACHE = {}


def _get_run(stem):
    if stem not in _CACHE:
        run = Run(stem)
        T = 1.3 * 4 * math.pi * run.c
        gam = zeta_zeros_upto(T, run.bits)
        many = zeta_zeros_upto(3540.0, 400)
        _CACHE[stem] = (run, gam, many)
    ctx.prec = _CACHE[stem][0].bits
    return _CACHE[stem]


def zeros_of_state(args):
    """All zeros of the transform of one state below 1.3 x 4 pi c, and the H4 numbers."""
    stem, par, k = args
    t_start = time.time()
    run, gam, many = _get_run(stem)
    c, N, bits = run.c, run.N, run.bits
    ctx.prec = bits
    xi = run.xi(par, k)
    eps = run.eigs[par][k]
    B, co = h_parts(run, par, xi)
    pp = run.p[1:]
    # starting values: eigenvalues of diag(p) - cc 1^T at reduced precision
    if par == "even":
        cc = [cn / B for cn in co]
    else:
        A = sum(co, arb(0))
        cc = [co[i] * pp[i] / A for i in range(N)]      # w h(w) = A (1 + sum cc_n / (w - p_n)); extra root w = 0
    ln_eps0 = ln_abs(run.eigs["even"][0])
    eig_bits = min(bits, int(256 + 1.5 * (-ln_eps0) / math.log(2)))
    ctx.prec = eig_bits
    M = acb_mat([[(pp[i].mid() if i == j else 0) - cc[i].mid() for j in range(N)] for i in range(N)])
    starts = [acb(e.real.mid(), e.imag.mid()) for e in M.eig(algorithm="approx")]
    ctx.prec = bits
    Wmax = (1.3 * 4 * math.pi * c) ** 2
    tol = arb(2) ** (-(bits - 40))
    loose = arb(2) ** (-(bits // 2))
    real_w, complex_w, negative_w, failures, dropped0 = [], [], [], 0, 0
    for w0 in starts:
        if float(abs(w0).mid()) > 1.2 * Wmax:
            continue
        if par == "odd" and float(abs(w0).mid()) < 1e-25:
            dropped0 += 1
            continue
        w = w0
        good = False
        for _ in range(100):
            hv, dv = h_eval(B, co, pp, w, acb(0))
            step = hv / dv
            if not step.is_finite():
                break
            w = w - step
            w = acb(w.real.mid(), w.imag.mid())
            if abs(step) < abs(w) * tol:
                good = True
                break
        if not good:
            hv, dv = h_eval(B, co, pp, w, acb(0))
            good = bool(abs(hv / dv) < abs(w) * loose)
        if not good:
            failures += 1
            continue
        if float(abs(w).mid()) > Wmax:
            continue
        if abs(w.imag) < abs(w) * loose:
            wr = w.real.mid()
            if wr > 0:
                real_w.append(wr)
            else:
                negative_w.append(float(wr))
        else:
            complex_w.append([float(w.real.mid()), float(w.imag.mid())])
    real_w.sort(key=fl)
    zs = [w.sqrt().mid() for w in real_w]
    zf = np.array([fl(z) for z in zs])
    min_sep = float(np.min(np.diff(zf))) if len(zf) > 1 else None
    # the sum over the other zeta zeros (Weil's explicit formula), at 512 bits
    ctx.prec = 512
    sqL = run.L.sqrt()
    weights = []
    for gm in many:
        Fv = transform_at(run, par, B, co, gm)
        weights.append(float((2 * Fv * Fv / eps).mid()))
    ctx.prec = bits
    weights = np.array(weights)
    manyf = np.array([fl(g) for g in many])
    weil_fraction = float(weights.sum())
    # matching with the zeta zeros, and the numbers of H4
    gf = np.array([fl(g) for g in gam])
    match = []
    matched_idx = set()
    for j, g in enumerate(gam):
        if gf[j] > 1.15 * 4 * math.pi * c or len(zs) == 0:
            break
        i = int(np.argmin(np.abs(zf - gf[j])))
        gap = min(gf[j] - gf[j - 1] if j > 0 else 1e9, gf[j + 1] - gf[j] if j + 1 < len(gf) else 1e9)
        z = zs[i]
        err = (z - g).mid()
        w = z * z
        _, dv = h_eval(B, co, pp, w, arb(0))
        s = (z * run.L / 2).sin() * 2 / sqL
        Fp = s * 2 * dv if par == "even" else s * 2 * z * dv
        C = err * z * Fp * Fp / eps
        J = xi[0] * xi[0]
        for n in range(1, N + 1):
            J += 2 * xi[n] * xi[n] * w / (w - run.p[n])
        zz = fl(z) ** 2
        sel = np.arange(len(manyf)) != j
        A_sum = float(np.sum(weights[sel] * zz / (manyf[sel] ** 2 - zz)))
        ratio = abs(fl(err)) / gap if abs(fl(err)) > 0 else math.exp(ln_abs(err)) / gap
        if ratio < 0.5:
            matched_idx.add(i)
        match.append({"j": j + 1, "gamma": float(gf[j]), "zero_index": i, "err": err.str(12, radius=False),
                      "ln_abs_err": ln_abs(err), "sign": 1 if err > 0 else -1, "gap": float(gap),
                      "err_over_gap": float(ratio), "C": fl(C), "J": fl(J), "A_sum": A_sum,
                      "ln_abs_Fprime": ln_abs(Fp)})

    def follow(q):
        n = 0
        for mrow in match:
            if mrow["err_over_gap"] < q:
                n += 1
            else:
                break
        return n

    n1, nh = follow(0.01), follow(0.5)
    top = match[nh - 1]["gamma"] if nh > 0 else 0.0
    false_idx = [i for i in range(len(zs)) if i not in matched_idx and zf[i] < top]
    four_pi_c = 4 * math.pi * c
    return {"parity": par, "k": k, "eps": eps.str(20, radius=False), "ln_eps": ln_abs(eps),
            "eig_bits": eig_bits, "roots_from_matrix": len(starts), "dropped_trivial_root": dropped0,
            "newton_failures": failures, "smallest_distance_between_real_zeros": min_sep,
            "real_zeros": [z.str(40, radius=False) for z in zs],
            "complex_w": complex_w, "negative_w": negative_w,
            "real_zeros_below_4pic": int(np.sum(zf < four_pi_c)), "zeta_zeros_below_4pic": int(np.sum(gf < four_pi_c)),
            "weil_fraction_3000_zeros": weil_fraction, "match": match,
            "followed_1pct": n1, "followed_half": nh,
            "follow_height_1pct": match[n1 - 1]["gamma"] if n1 > 0 else 0.0, "follow_height_half": top,
            "false_zeros": [zs[i].str(40, radius=False) for i in false_idx],
            "seconds": time.time() - t_start}


def stage_zeros(stems=None, processes=3):
    if stems is None:
        stems = ["c%d_N%d" % (c, MAIN[c]) for c in cutoffs_from_args(sorted(MAIN)) if have_run(c, MAIN[c])]
    for stem in stems:
        path = OUT / ("zeros_%s.json" % stem)
        if path.exists():
            print("zeros: %s exists, kept" % path.name)
            continue
        run = Run(stem)
        tasks = []
        for par in ("even", "odd"):
            keep = min(run.nstates(par), run.n_low(par, 0.5) + 2)
            tasks += [(stem, par, k) for k in range(keep)]
        t0 = time.time()
        # Results are saved state by state in a ".part" file. If the time limit is reached the stage stops
        # and the same command, run again, continues where it stopped (no job longer than 60 minutes).
        part = OUT / ("zeros_%s.part.json" % stem)
        res = json.loads(part.read_text()) if part.exists() else []
        have = {(r["parity"], r["k"]) for r in res}
        todo = [t for t in tasks if (t[1], t[2]) not in have]
        processes = int(os.environ.get("EXP27_PROCS", processes))
        limit = float(os.environ.get("EXP27_MINUTES", 50)) * 60
        stopped = False
        with Pool(processes=processes) as pool:
            for r in pool.imap_unordered(zeros_of_state, todo, chunksize=1):
                res.append(r)
                part.write_text(json.dumps(res))
                if time.time() - t0 > limit:
                    pool.terminate()
                    stopped = True
                    break
        if stopped:
            print("zeros, %s: time limit reached after %d of %d states; run the same command again to continue" % (
                stem, len(res), len(tasks)), flush=True)
            return
        res.sort(key=lambda r: (r["parity"], r["k"]))
        part.unlink(missing_ok=True)
        out = {"run": stem, "cutoff": run.c, "N": run.N, "bits": run.bits, "four_pi_c": 4 * math.pi * run.c,
               "states": {"even": [r for r in res if r["parity"] == "even"], "odd": [r for r in res if r["parity"] == "odd"]}}
        path.write_text(json.dumps(out))
        print("\nzeros, %s: %d states, %.0f s" % (stem, len(res), time.time() - t0))
        print("  parity k  log10(eps)  false zeros (real)                      complex  followed(1%)  up to x =   signs(+/-)  C range (followed)   Weil sum")
        for r in res:
            fol = [m for m in r["match"][:r["followed_1pct"]]]
            plus = sum(1 for m in fol if m["sign"] > 0)
            cr = (min(m["C"] for m in fol), max(m["C"] for m in fol)) if fol else (float("nan"), float("nan"))
            fz = " ".join("%.3f" % float(z) for z in r["false_zeros"][:8]) + (" ..." if len(r["false_zeros"]) > 8 else "")
            print("  %-4s %2d  %9.2f   %2d: %-38s %3d      %3d         %.3f      %3d/%-3d    %8.3g %8.3g    %.3f" % (
                r["parity"], r["k"], r["ln_eps"] / math.log(10), len(r["false_zeros"]), fz, len(r["complex_w"]),
                r["followed_1pct"], r["follow_height_1pct"] / (4 * math.pi * run.c), plus, len(fol) - plus, cr[0], cr[1],
                r["weil_fraction_3000_zeros"]), flush=True)


# ------------------------------------------------------------------------------------------------
# stage "shape" (H2)
# ------------------------------------------------------------------------------------------------
def ring_data(run, x_max=0.98):
    """ln|Xi(t_j)| and sign of Xi(t_j) at the ring points with t_j < x_max * 4 pi c."""
    ctx.prec = run.bits
    lnxi, sg = [], []
    for j in range(run.N + 1):
        if run.tf[j] >= x_max * 4 * math.pi * run.c:
            break
        v = xi_riemann(run.t[j])
        lnxi.append(ln_abs(v))
        sg.append(1 if v > 0 else -1)
    return np.array(lnxi), np.array(sg)


def stretch(x):
    """y(x) = cos(p/2)^-4, sin p = x: the factor that takes the place of 'n' in f1 (see the report)."""
    return math.cos(math.asin(x) / 2) ** -4


def model_lnG(c, x, par, k, name):
    n0 = 4 if par == "even" else 6
    if name == "exp(c g) only":
        return c * g_closed(x)
    if name == "n = 4 + 2k (H2 as written)":
        return c * g_closed(x) + f1(x, n0 + 2 * k)
    if name == "n = top index 4 + 4k":
        return c * g_closed(x) + f1(x, n0 + 4 * k)
    return c * g_closed(x) + f1(x, n0)        # "same G" and "same G, stretched variable"


MODELS = ["exp(c g) only", "same G (n = 4)", "n = 4 + 2k (H2 as written)", "n = top index 4 + 4k",
          "same G, stretched variable"]


def poly_fit(us, Rs, deg, dps=80):
    """Least squares with relative weights: minimise sum_j (P(u_j)/R_j - 1)^2. Returns roots and residuals."""
    mp.mp.dps = max(dps, 60 + 12 * deg)      # the normal equations lose about 3 digits per degree, twice
    umax = max(us)
    A = mp.matrix(len(us), deg + 1)
    for j, (u, R) in enumerate(zip(us, Rs)):
        for i in range(deg + 1):
            A[j, i] = (mp.mpf(u) / umax) ** i / R
    b = mp.matrix([1] * len(us))
    try:
        coef = mp.lu_solve(A.T * A, A.T * b)
    except ZeroDivisionError:
        return [], None
    res = [float(sum(coef[i] * (mp.mpf(u) / umax) ** i for i in range(deg + 1)) / R - 1) for u, R in zip(us, Rs)]
    roots = []
    if deg >= 1:
        try:
            rr = mp.polyroots([coef[i] for i in range(deg, -1, -1)], maxsteps=500, extraprec=400)
            roots = [complex(r * umax) for r in rr]
        except Exception:
            roots = []
    return roots, res


def stage_shape():
    path_out = OUT / "h2_shape.json"
    out = json.loads(path_out.read_text()) if path_out.exists() else {}
    for c in cutoffs_from_args(sorted(MAIN)):
        stem = "c%d_N%d" % (c, MAIN[c])
        zpath = OUT / ("zeros_%s.json" % stem)
        if not zpath.exists():
            continue
        zer = json.loads(zpath.read_text())
        run = Run(stem)
        lnxi, sgxi = ring_data(run)
        jn = len(lnxi)
        tf = np.array(run.tf[:jn])
        xf = tf / (4 * math.pi * c)
        res_c = []
        print("\nH2, c = %d (N = %d): largest |ln(remainder)| after dividing the ring values by Xi x G x (product over the false zeros)" % (c, run.N))
        print("  parity k  false zeros  sign ok   range x <=   " + "   ".join("%-12s" % m[:12] for m in MODELS) + "   fit: max rel. residual, degree k-1 / k / k+1")
        for par in ("even", "odd"):
            for st in zer["states"][par]:
                k = st["k"]
                if k >= run.n_low(par):
                    continue
                xi = run.xi(par, k)
                j0 = 0 if par == "even" else 1
                lnF = np.array([ln_abs(xi[j]) if j >= j0 else 0.0 for j in range(jn)]) + 0.5 * fl(run.L.log())
                sgF = np.array([(1 if xi[j] > 0 else -1) * (-1) ** j if j >= j0 else 1 for j in range(jn)])
                fz = np.array([float(z) for z in st["false_zeros"]])
                x_follow = st["follow_height_1pct"] / (4 * math.pi * c)      # the state follows the zeta zeros (1% of a gap) up to here
                x_top = min(0.9, x_follow)
                row = {"parity": par, "k": k, "false_zeros_found": len(fz), "x_follow_1pct": x_follow, "x_range": x_top, "models": {}}
                idx = [j for j in range(j0, jn) if xf[j] <= x_top]
                for name in MODELS:
                    st_var = name == "same G, stretched variable"
                    U = tf ** 2 * (np.array([stretch(x) for x in xf]) if st_var else 1.0)
                    Uz = fz ** 2 * (np.array([stretch(z / (4 * math.pi * c)) for z in fz]) if st_var else 1.0)
                    lnQ, sg = [], []
                    for j in idx:
                        v = lnF[j] - lnxi[j] - model_lnG(c, xf[j], par, k, name) - (math.log(tf[j]) if par == "odd" else 0.0)
                        s = sgF[j] * sgxi[j]
                        for uz in Uz:
                            v -= math.log(abs(1 - U[j] / uz))
                            s *= 1 if U[j] < uz else -1
                        lnQ.append(v)
                        sg.append(s)
                    lnQ = np.array(lnQ) - lnQ[0]
                    xs = xf[idx]
                    row["models"][name] = {"max_dev_x_le_0.3": float(np.max(np.abs(lnQ[xs <= 0.3]))) if np.any(xs <= 0.3) else None,
                                           "max_dev_x_le_0.5": float(np.max(np.abs(lnQ[xs <= 0.5]))) if np.any(xs <= 0.5) else None,
                                           "max_dev_whole_range": float(np.max(np.abs(lnQ))),
                                           "dev_at_x_0.25": float(np.interp(0.25, xs, lnQ)) if xs[-1] >= 0.25 else None,
                                           "dev_at_x_0.5": float(np.interp(0.5, xs, lnQ)) if xs[-1] >= 0.5 else None,
                                           "dev_at_end_of_range": float(lnQ[-1])}
                    if name == "same G (n = 4)":
                        row["sign_constant"] = bool(len(set(sg)) == 1)
                # "let the data choose the index": ln(remainder of the model exp(c g)) + (1/2) ln cos p
                #  =  constant + (n + 1/2) * (-ln cos(p/2)); least squares for the constant and n (plain variable t^2).
                U = tf ** 2
                yv, bv, xv = [], [], []
                for j in idx:
                    v = lnF[j] - lnxi[j] - c * g_closed(xf[j]) - (math.log(tf[j]) if par == "odd" else 0.0)
                    for z in fz:
                        v -= math.log(abs(1 - U[j] / z ** 2))
                    pj = math.asin(xf[j])
                    yv.append(v + 0.5 * math.log(math.cos(pj)))
                    bv.append(-math.log(math.cos(pj / 2)))
                    xv.append(xf[j])
                yv, bv, xv = np.array(yv), np.array(bv), np.array(xv)
                n_top = (4 if par == "even" else 6) + 4 * k
                row["free_index_fit"] = {"top_index": n_top}
                for label, sel in (("x_le_0.5", xv <= 0.5), ("whole_range", xv <= x_top + 1e-12)):
                    if np.sum(sel) < 6:
                        continue
                    A = np.vstack([np.ones(np.sum(sel)), bv[sel]]).T
                    sol = np.linalg.lstsq(A, yv[sel], rcond=None)[0]
                    resid = yv[sel] - A @ sol
                    fixed = yv[sel] - (n_top + 0.5) * bv[sel]
                    fixed = fixed - np.mean(fixed)
                    row["free_index_fit"][label] = {"n_fitted": float(sol[1] - 0.5), "max_abs_residual": float(np.max(np.abs(resid))),
                                                    "max_abs_residual_with_top_index": float(np.max(np.abs(fixed))), "points": int(np.sum(sel))}
                # polynomial fit of degree k-1, k, k+1 on the ring points with x <= min(0.6, x_follow)
                x_fit = min(0.6, x_follow)
                jf = [j for j in range(j0, jn) if xf[j] <= x_fit]
                fits = {}
                for name in ("same G (n = 4)", "same G, stretched variable"):
                    st_var = name == "same G, stretched variable"
                    us = [tf[j] ** 2 * (stretch(xf[j]) if st_var else 1.0) for j in jf]
                    mp.mp.dps = 80
                    Rs = [sgF[j] * sgxi[j] * mp.exp(mp.mpf(lnF[j] - lnxi[j] - model_lnG(c, xf[j], par, k, name)
                                                              - (math.log(tf[j]) if par == "odd" else 0.0))) for j in jf]
                    fd = {}
                    for deg in (k - 1, k, k + 1):
                        if deg < 0 or len(jf) < deg + 4:
                            continue
                        roots, res = poly_fit(us, Rs, deg)
                        if res is None:
                            continue
                        entry = {"max_rel_residual": float(np.max(np.abs(res))), "points": len(jf)}
                        if deg == k and k >= 1 and len(fz) == k and len(roots) == k:
                            rt = sorted(roots, key=lambda r: r.real)
                            Uz = sorted(fz ** 2 * (np.array([stretch(z / (4 * math.pi * c)) for z in fz]) if st_var else 1.0))
                            entry["largest_imaginary_part_of_fitted_roots"] = float(max(abs(r.imag) for r in rt))
                            entry["max_rel_difference_root_vs_false_zero_in_u"] = float(max(abs(r.real - u) / u for r, u in zip(rt, Uz)))
                        fd[str(deg - k)] = entry
                    fits[name] = fd
                row["fit"] = fits
                row["x_fit"] = x_fit
                res_c.append(row)
                ft = fits["same G, stretched variable"]
                print("  %-4s %2d     %2d        %-5s     %.3f     " % (par, k, len(fz), row["sign_constant"], x_top)
                      + "   ".join("%12.4f" % row["models"][m]["max_dev_whole_range"] for m in MODELS)
                      + "     " + " / ".join("%.2e" % ft[d]["max_rel_residual"] if d in ft else "   -   " for d in ("-1", "0", "1"))
                      + "     free index (x <= 0.5): " + ("n = %.2f (top index %d), residual %.3f (top index: %.3f)" % (
                          row["free_index_fit"]["x_le_0.5"]["n_fitted"], n_top, row["free_index_fit"]["x_le_0.5"]["max_abs_residual"],
                          row["free_index_fit"]["x_le_0.5"]["max_abs_residual_with_top_index"]) if "x_le_0.5" in row["free_index_fit"] else "-"), flush=True)
        out[str(c)] = res_c
    path_out.write_text(json.dumps(out, indent=1))


# ------------------------------------------------------------------------------------------------
# stage "ortho" (H3)
# ------------------------------------------------------------------------------------------------
def gauss_nodes(T, width=1.0, order=16):
    """Composite Gauss-Legendre rule on [0, T]: lists of nodes and weights (arb)."""
    mp.mp.dps = 60
    nodes = np.polynomial.legendre.leggauss(order)
    # refine the double-precision Gauss nodes by Newton on the Legendre polynomial (mpmath)
    gx, gw = [], []
    for x0 in nodes[0]:
        x = mp.mpf(float(x0))
        for _ in range(6):
            p0, p1 = mp.mpf(1), x
            for n in range(2, order + 1):
                p0, p1 = p1, ((2 * n - 1) * x * p1 - (n - 1) * p0) / n
            dp = order * (x * p1 - p0) / (x * x - 1)
            x = x - p1 / dp
        p0, p1 = mp.mpf(1), x
        for n in range(2, order + 1):
            p0, p1 = p1, ((2 * n - 1) * x * p1 - (n - 1) * p0) / n
        dp = order * (x * p1 - p0) / (x * x - 1)
        gx.append(x)
        gw.append(2 / ((1 - x * x) * dp * dp))
    npan = int(math.ceil(T / width))
    h = mp.mpf(T) / npan
    ts, wts = [], []
    for i in range(npan):
        for x, w in zip(gx, gw):
            ts.append(arb(mp.nstr(h * (i + (x + 1) / 2), 50)))
            wts.append(arb(mp.nstr(w * h / 2, 50)))
    return ts, wts


def stieltjes(us, ws, K):
    """Recurrence coefficients of the monic orthogonal polynomials for the discrete measure (us, ws)."""
    n = len(us)
    pm = [arb(0)] * n
    p = [arb(1)] * n
    alpha, beta = [], []
    prev = None
    for k in range(K):
        nk = arb(0)
        ak = arb(0)
        for i in range(n):
            q = ws[i] * p[i] * p[i]
            nk += q
            ak += q * us[i]
        nk, ak = nk.mid(), (ak / nk).mid()
        bk = arb(0) if prev is None else (nk / prev).mid()
        alpha.append(ak)
        beta.append(bk)
        new = [((us[i] - ak) * p[i] - bk * pm[i]).mid() for i in range(n)]
        pm, p, prev = p, new, nk
    return alpha, beta


def jacobi_zeros(alpha, beta, k):
    """Zeros of the k-th orthogonal polynomial: eigenvalues of the k x k Jacobi matrix (mpmath, 40 digits)."""
    mp.mp.dps = 40
    Jm = mp.zeros(k, k)
    for i in range(k):
        Jm[i, i] = mp.mpf(alpha[i].str(45, radius=False))
        if i + 1 < k:
            off = mp.sqrt(mp.mpf(beta[i + 1].str(45, radius=False)))
            Jm[i, i + 1] = off
            Jm[i + 1, i] = off
    ev = mp.eigsy(Jm, eigvals_only=True)
    return sorted(float(e) for e in ev)


def unstretch(U, c):
    """Solve t^2 * y(t / 4 pi c) = U for t."""
    lo, hi = 0.0, 4 * math.pi * c * 0.999999
    if U >= hi * hi * stretch(hi / (4 * math.pi * c)):
        return float("nan")
    for _ in range(200):
        m = 0.5 * (lo + hi)
        if m * m * stretch(m / (4 * math.pi * c)) < U:
            lo = m
        else:
            hi = m
    return 0.5 * (lo + hi)


WEIGHTS = ["Xi^2 only (c -> infinity)", "Xi^2 G^2, variable t^2", "Xi^2 G^2, stretched variable", "measured lowest state squared"]


def stage_ortho():
    path_out = OUT / "h3_ortho.json"
    out = json.loads(path_out.read_text()) if path_out.exists() else {}
    for c in cutoffs_from_args(sorted(MAIN)):
        stem = "c%d_N%d" % (c, MAIN[c])
        zpath = OUT / ("zeros_%s.json" % stem)
        if not zpath.exists():
            continue
        zer = json.loads(zpath.read_text())
        run = Run(stem)
        ctx.prec = run.bits
        res_c = {"x_cut": 0.9, "states": []}
        for x_cut in (0.9, 0.75):
            T = x_cut * 4 * math.pi * c
            ts, wq = gauss_nodes(T)
            tfl = [fl(t) for t in ts]
            xi2 = [xi_riemann(t) ** 2 for t in ts]
            for par in ("even", "odd"):
                nlow = run.n_low(par)
                K = nlow + 1
                n0 = 4 if par == "even" else 6
                xi0 = run.xi(par, 0)
                B, co = h_parts(run, par, xi0)
                F0sq = [transform_at(run, par, B, co, t) ** 2 for t in ts]
                G2 = [arb(2 * (c * g_closed(t / (4 * math.pi * c)) + f1(t / (4 * math.pi * c), n0))).exp() for t in tfl]
                tpow = [t * t if par == "odd" else arb(1) for t in ts]
                u_plain = [t * t for t in ts]
                u_str = [t * t * arb(stretch(tf_ / (4 * math.pi * c))) for t, tf_ in zip(ts, tfl)]
                variants = {"Xi^2 only (c -> infinity)": (u_plain, [w * a * b for w, a, b in zip(wq, xi2, tpow)], False),
                            "Xi^2 G^2, variable t^2": (u_plain, [w * a * b * g for w, a, b, g in zip(wq, xi2, tpow, G2)], False),
                            "Xi^2 G^2, stretched variable": (u_str, [w * a * b * g for w, a, b, g in zip(wq, xi2, tpow, G2)], True),
                            "measured lowest state squared": (u_plain, [w * f for w, f in zip(wq, F0sq)], False)}
                if x_cut != 0.9:
                    variants = {"Xi^2 G^2, stretched variable": variants["Xi^2 G^2, stretched variable"]}
                pred = {}
                for name, (us, ws, st_var) in variants.items():
                    al, be = stieltjes(us, ws, K)
                    pred[name] = {}
                    for k in range(1, K):
                        zu = jacobi_zeros(al, be, k)
                        pred[name][k] = [unstretch(u, c) if st_var else math.sqrt(u) for u in zu]
                for st in zer["states"][par]:
                    k = st["k"]
                    if k < 1 or k >= nlow:
                        continue
                    fz = sorted(float(z) for z in st["false_zeros"])
                    if x_cut == 0.9:
                        row = {"parity": par, "k": k, "false_zeros_measured": fz, "count_ok": len(fz) == k,
                               "complex_zeros": len(st["complex_w"]), "x_follow_half": st["follow_height_half"] / (4 * math.pi * c),
                               "pred": {}}
                        res_c["states"].append(row)
                    else:
                        row = next(r for r in res_c["states"] if r["parity"] == par and r["k"] == k)
                    for name in pred:
                        pz = pred[name][k]
                        key = name if x_cut == 0.9 else name + ", weight cut at x = 0.75"
                        entry = {"zeros": pz}
                        if len(fz) == k and not any(math.isnan(v) for v in pz):
                            d = [a - b for a, b in zip(pz, fz)]
                            entry["max_abs_diff"] = max(abs(v) for v in d)
                            entry["max_rel_diff"] = max(abs(v) / b for v, b in zip(d, fz))
                            entry["rel_diff_of_largest_zero"] = d[-1] / fz[-1]
                        row["pred"][key] = entry
        out[str(c)] = res_c
        print("\nH3, c = %d (N = %d): false zeros of state k against the zeros of the orthogonal polynomial of degree k" % (c, run.N))
        print("  largest relative difference |predicted - measured| / measured over the k zeros, for four weights")
        print("  parity k  zeros  largest false zero   " + "   ".join("%-14s" % w[:14] for w in WEIGHTS) + "   stretched, cut 0.75")
        for row in res_c["states"]:
            def cell(name):
                e = row["pred"].get(name, {})
                return "%14.2e" % e["max_rel_diff"] if "max_rel_diff" in e else "       -      "
            print("  %-4s %2d   %2d%s     %9.3f        " % (row["parity"], row["k"], len(row["false_zeros_measured"]), " " if row["count_ok"] else "!",
                                                            row["false_zeros_measured"][-1] if row["false_zeros_measured"] else float("nan"))
                  + "   ".join(cell(w) for w in WEIGHTS) + "   " + cell("Xi^2 G^2, stretched variable, weight cut at x = 0.75"), flush=True)
    path_out.write_text(json.dumps(out, indent=1))


# ------------------------------------------------------------------------------------------------
# stage "mix" (H5)
# ------------------------------------------------------------------------------------------------
def mix_one_cutoff(c):
    stem = "c%d_N%d" % (c, MAIN[c])
    run = Run(stem)
    ctx.prec = run.bits
    four = 4 * math.pi * c
    T = 1.1 * four
    gam = zeta_zeros_upto(T, run.bits)
    gf = np.array([fl(g) for g in gam])
    n_states = min(16, run.nstates("even"))
    parts = [h_parts(run, "even", run.xi("even", k)) for k in range(n_states)]
    eps = [run.eigs["even"][k] for k in range(n_states)]
    pp = run.p[1:]
    sqL = run.L.sqrt()
    # values and derivatives of every state at every zeta zero (full precision), as mpmath numbers
    mp.mp.dps = 40
    Fg = [[None] * len(gam) for _ in range(n_states)]
    dFg = [[None] * len(gam) for _ in range(n_states)]
    for k, (B, co) in enumerate(parts):
        for j, g in enumerate(gam):
            hv, dv = h_eval(B, co, pp, g * g, arb(0))
            S = hv / g
            dS = 2 * dv - hv / (g * g)
            a = g * run.L / 2
            F = 2 / sqL * a.sin() * S
            dF = 2 / sqL * (run.L / 2 * a.cos() * S + a.sin() * dS)
            Fg[k][j] = mp.mpf(F.mid().str(45, radius=False))
            dFg[k][j] = mp.mpf(dF.mid().str(45, radius=False))
    # values on a grid (512 bits), scaled at each point by the largest state
    ctx.prec = 512
    h = 0.02
    grid = np.arange(1, int(T / h)) * h + 0.003
    Phi = np.zeros((n_states, len(grid)))
    lnscale = np.zeros(len(grid))
    for i, t in enumerate(grid):
        ta = arb(float(t))
        vals = [transform_at(run, "even", B, co, ta) for (B, co) in parts]
        big = max(vals, key=lambda v: float(abs(v).mid().log()) if not v.contains(0) else -1e300)
        lnscale[i] = float(abs(big).mid().log())
        Phi[:, i] = [float((v / abs(big)).mid()) for v in vals]
    ctx.prec = run.bits
    rng = np.random.default_rng(27000 + c)
    draws = 200
    res = {"cutoff": c, "N": run.N, "grid_step": h, "draws": draws, "two_pi_c": four / 2, "states_available": n_states,
           "low_even_states": run.n_low("even"), "zeta_zeros_below_2pic": int(np.sum(gf < four / 2)),
           "zeta_zeros_between_2pic_and_4pic": int(np.sum((gf >= four / 2) & (gf < four))), "K": {}}
    below = gf < four / 2
    mid_band = (gf >= four / 2) & (gf < four)
    for K in (2, 4, 8, 16):
        if K > n_states:
            continue
        stats = {"false_below_2pic": [], "found_below_2pic": [], "found_2pic_4pic": [], "first_missed_over_2pic": [],
                 "kept_below_2pic": [], "kept_2pic_4pic": [], "first_lost_over_2pic": [], "false_below_first_lost": [],
                 "false_heights_over_2pic": [], "log10_err_median": [], "log10_err_worst": [], "log10_F2_over_epsK_median": [],
                 "log10_F2_over_epsK_max": [], "complex_or_missing": [], "false_below_4pic_total": []}
        lneK = ln_abs(eps[K - 1])
        for _ in range(draws):
            a = rng.standard_normal(K)
            a /= np.linalg.norm(a)
            m = a @ Phi[:K]
            sc = np.exp(np.diff(lnscale))
            cross = np.where(m[:-1] * (m[1:] * sc) < 0)[0]
            zr = grid[cross] + h * m[cross] / (m[cross] - m[cross + 1] * sc[cross])
            dist = np.array([np.min(np.abs(zr - g)) if len(zr) else 1e9 for g in gf])
            found = dist < 0.01
            is_false = np.array([np.min(np.abs(gf - z)) >= 0.01 for z in zr]) if len(zr) else np.array([], dtype=bool)
            fz = zr[is_false]
            stats["false_below_2pic"].append(int(np.sum(fz < four / 2)))
            stats["false_below_4pic_total"].append(int(np.sum(fz < four)))
            stats["found_below_2pic"].append(int(np.sum(found & below)))
            stats["found_2pic_4pic"].append(int(np.sum(found & mid_band)))
            miss = np.where(~found)[0]
            stats["first_missed_over_2pic"].append(float(gf[miss[0]] / (four / 2)) if len(miss) else float(T / (four / 2)))
            stats["false_heights_over_2pic"] += [float(z / (four / 2)) for z in fz if z < four / 2]
            # accuracy of every true zero (first-order Newton estimate -F/F' of the mix, high precision).
            # A zero is "kept" when this estimate is below 0.01. (The grid test above can miss a true zero
            # when a false zero falls into the same grid cell; this test cannot.)
            am = [mp.mpf(float(v)) for v in a]
            all_err = np.empty(len(gf))
            all_f2 = np.empty(len(gf))
            for j in range(len(gf)):
                Fm = mp.fsum(am[k] * Fg[k][j] for k in range(K))
                dFm = mp.fsum(am[k] * dFg[k][j] for k in range(K))
                all_err[j] = float(mp.log10(abs(Fm / dFm)))
                all_f2[j] = float(2 * mp.log10(abs(Fm))) - lneK / math.log(10)
            kept = all_err < -2.0
            stats["kept_below_2pic"].append(int(np.sum(kept & below)))
            stats["kept_2pic_4pic"].append(int(np.sum(kept & mid_band)))
            lost = np.where(~kept)[0]
            first_lost = float(gf[lost[0]]) if len(lost) else float(T)
            stats["first_lost_over_2pic"].append(first_lost / (four / 2))
            stats["false_below_first_lost"].append(int(np.sum(fz < first_lost)))
            errs, f2 = list(all_err[below]), list(all_f2[below])
            stats["log10_err_median"].append(float(np.median(errs)))
            stats["log10_err_worst"].append(float(np.max(errs)))
            stats["log10_F2_over_epsK_median"].append(float(np.median(f2)))
            stats["log10_F2_over_epsK_max"].append(float(np.max(f2)))
        fh = np.array(stats["false_heights_over_2pic"])
        res["K"][str(K)] = {
            "log10_eps_of_highest_state": lneK / math.log(10), "log10_sqrt_eps_of_highest_state": 0.5 * lneK / math.log(10),
            "false_zeros_below_2pic_mean": float(np.mean(stats["false_below_2pic"])), "false_zeros_below_2pic_min_max": [int(np.min(stats["false_below_2pic"])), int(np.max(stats["false_below_2pic"]))],
            "false_zeros_below_4pic_mean": float(np.mean(stats["false_below_4pic_total"])),
            "K_minus_1": K - 1, "K_minus_1_over_sqrt3": (K - 1) / math.sqrt(3.0),
            "true_zeros_kept_below_2pic_mean": float(np.mean(stats["kept_below_2pic"])), "true_zeros_kept_below_2pic_min": int(np.min(stats["kept_below_2pic"])),
            "true_zeros_kept_2pic_to_4pic_mean": float(np.mean(stats["kept_2pic_4pic"])),
            "first_lost_zero_over_2pic_quantiles_0_10_50_90_100": [float(np.quantile(stats["first_lost_over_2pic"], q)) for q in (0.0, 0.1, 0.5, 0.9, 1.0)],
            "false_zeros_below_first_lost_zero_mean": float(np.mean(stats["false_below_first_lost"])),
            "false_zeros_below_first_lost_zero_min_max": [int(np.min(stats["false_below_first_lost"])), int(np.max(stats["false_below_first_lost"]))],
            "true_zeros_found_below_2pic_mean": float(np.mean(stats["found_below_2pic"])), "true_zeros_found_below_2pic_min": int(np.min(stats["found_below_2pic"])),
            "true_zeros_found_2pic_to_4pic_mean": float(np.mean(stats["found_2pic_4pic"])),
            "first_missed_zero_over_2pic_median": float(np.median(stats["first_missed_over_2pic"])),
            "first_missed_zero_over_2pic_min": float(np.min(stats["first_missed_over_2pic"])),
            "false_zero_height_over_2pic_quantiles_10_50_90_max": [float(np.quantile(fh, q)) for q in (0.1, 0.5, 0.9, 1.0)] if len(fh) else None,
            "log10_error_of_true_zeros_below_2pic_median_over_draws": float(np.median(stats["log10_err_median"])),
            "log10_error_worst_zero_median_over_draws": float(np.median(stats["log10_err_worst"])),
            "log10_error_worst_zero_worst_draw": float(np.max(stats["log10_err_worst"])),
            "log10_F2_over_eps_highest_median": float(np.median(stats["log10_F2_over_epsK_median"])),
            "log10_F2_over_eps_highest_max": float(np.max(stats["log10_F2_over_epsK_max"]))}
    return res


def stage_mix():
    cs = [c for c in cutoffs_from_args(sorted(MAIN)) if have_run(c, MAIN[c])]
    with Pool(processes=min(4, len(cs))) as pool:
        results = pool.map(mix_one_cutoff, cs, chunksize=1)
    path = OUT / "h5_mix.json"
    out = json.loads(path.read_text()) if path.exists() else {}
    for res in results:
        c = res["cutoff"]
        out[str(c)] = res
        print("\nH5, c = %d (N = %d): random mixes of the lowest K even states, %d draws; 2 pi c = %.1f; zeta zeros below 2 pi c: %d, from 2 pi c to 4 pi c: %d; low even states: %d" % (
            c, res["N"], res["draws"], res["two_pi_c"], res["zeta_zeros_below_2pic"], res["zeta_zeros_between_2pic_and_4pic"], res["low_even_states"]))
        print("   'kept' = first-order error estimate of the true zero below 0.01; 'false zeros' = zeros of the mix (grid step %.2f) not within 0.01 of a true zero" % res["grid_step"])
        print("    K  log10 eps_(K-1) | false zeros below 2pic: mean (min-max), (K-1)/sqrt3 | height/2pic of these: 10%% 50%% 90%% max | "
              "true zeros kept below 2pic: mean (min) of %d | kept from 2pic to 4pic (of %d) | first lost zero / 2pic: min 10%% 50%% 90%% max | "
              "false zeros below the first lost zero: mean (min-max) | log10 error below 2pic: median, worst zero (median draw), worst draw | "
              "log10(|F(gamma)|^2/eps_(K-1)): median, max" % (res["zeta_zeros_below_2pic"], res["zeta_zeros_between_2pic_and_4pic"]))
        for K, v in res["K"].items():
            q = v["false_zero_height_over_2pic_quantiles_10_50_90_max"] or [float("nan")] * 4
            fl_ = v["first_lost_zero_over_2pic_quantiles_0_10_50_90_100"]
            print("   %2s    %8.2f     |   %5.2f (%d-%d), %.2f   |  %.3f %.3f %.3f %.3f  |  %6.2f (%d)  |  %6.2f  |  %.3f %.3f %.3f %.3f %.3f  |  %5.2f (%d-%d)  |  %7.2f  %7.2f  %7.2f  |  %6.2f  %6.2f" % (
                K, v["log10_eps_of_highest_state"], v["false_zeros_below_2pic_mean"], v["false_zeros_below_2pic_min_max"][0], v["false_zeros_below_2pic_min_max"][1],
                v["K_minus_1_over_sqrt3"], q[0], q[1], q[2], q[3], v["true_zeros_kept_below_2pic_mean"], v["true_zeros_kept_below_2pic_min"],
                v["true_zeros_kept_2pic_to_4pic_mean"], fl_[0], fl_[1], fl_[2], fl_[3], fl_[4],
                v["false_zeros_below_first_lost_zero_mean"], v["false_zeros_below_first_lost_zero_min_max"][0], v["false_zeros_below_first_lost_zero_min_max"][1],
                v["log10_error_of_true_zeros_below_2pic_median_over_draws"], v["log10_error_worst_zero_median_over_draws"],
                v["log10_error_worst_zero_worst_draw"], v["log10_F2_over_eps_highest_median"], v["log10_F2_over_eps_highest_max"]), flush=True)
    path.write_text(json.dumps(out, indent=1))


# ------------------------------------------------------------------------------------------------
# stage "check2x" (H4 stability)
# ------------------------------------------------------------------------------------------------
def stage_check2x():
    a, b = "c8_N120", "c8_N120_b2048"
    stage_zeros(stems=[a, b])
    za = json.loads((OUT / ("zeros_%s.json" % a)).read_text())
    zb = json.loads((OUT / ("zeros_%s.json" % b)).read_text())
    mp.mp.dps = 30
    worst, n, bad = 0.0, 0, 0
    worst_eps = 0.0
    rows = []
    for par in ("even", "odd"):
        for sa, sb in zip(za["states"][par], zb["states"][par]):
            worst_eps = max(worst_eps, abs(float(mp.mpf(sa["eps"]) / mp.mpf(sb["eps"]) - 1)))
            w_state = 0.0
            for ma, mb in zip(sa["match"], sb["match"]):
                if ma["err_over_gap"] >= 0.5:
                    continue
                rel = abs(float(mp.mpf(ma["err"]) / mp.mpf(mb["err"]) - 1))
                n += 1
                bad += rel > 1e-6
                worst = max(worst, rel)
                w_state = max(w_state, rel)
            rows.append({"parity": par, "k": sa["k"], "largest_relative_change_of_error": w_state})
    out = {"runs": [a, b], "bits": [za["bits"], zb["bits"]], "errors_compared": n, "errors_changed_by_more_than_1e-6": int(bad),
           "largest_relative_change_of_an_error": worst, "largest_relative_change_of_an_eigenvalue": worst_eps, "per_state": rows}
    (OUT / "h4_check2x.json").write_text(json.dumps(out, indent=1))
    print("\nH4 stability check, c = 8, N = 120, %d bits against %d bits: %d zero errors compared (all states), "
          "%d changed by more than 1e-6 (relative); largest relative change %.2e; largest relative change of an eigenvalue %.2e" % (
              za["bits"], zb["bits"], n, bad, worst, worst_eps))


# ------------------------------------------------------------------------------------------------
# stage "summary"
# ------------------------------------------------------------------------------------------------
def load(name):
    path = OUT / name
    return json.loads(path.read_text()) if path.exists() else None


def stage_summary():
    S = {"experiment": 27, "date": "2026-12-24", "note": "numbers are numerical (stability-checked), not certified, "
         "except the eigenvalues, which are midpoints of certified balls", "main_runs": {}, "H1": {}, "H2": {}, "H3": {}, "H4": {}, "H5": {}}
    lad = load("h1_ladder.json")
    cs = [c for c in sorted(MAIN) if "c%d_N%d" % (c, MAIN[c]) in lad["runs"]]
    for c in cs:
        r = lad["runs"]["c%d_N%d" % (c, MAIN[c])]
        S["main_runs"][str(c)] = {"N": r["N"], "bits": r["bits"], "seconds": r["seconds"], "peak_memory_MB": r["peak_memory_MB"],
                                  "four_c_ln_c": 4 * c * math.log(c), "largest_relative_radius_low_states": r["largest_relative_radius_low_states"],
                                  "negative_eigenvalues": r["negative_eigenvalues"]}
        low = [x for x in r["ladder"] if x["low"]]
        S["H1"][str(c)] = {
            "low_even": r["low_states_below_1e-2"]["even"], "low_odd": r["low_states_below_1e-2"]["odd"],
            "rho_by_m": [round(x["rho"], 4) for x in low], "log10_eps_by_m": [round(x["log10_eps"], 3) for x in low],
            "rho_even_first": low[0]["rho"], "rho_odd_first": low[1]["rho"],
            "rho_min": min(x["rho"] for x in low), "rho_max": max(x["rho"] for x in low),
            "pairings": r["pairings"], "counts": {k: r["counts"][k] for k in ("1e-12", "0.001", "0.01", "0.1")},
            "counts_all_levels": r["counts"], "interlacing": r["interlacing_holds_on_low_states"],
            "gap_even_shortfall": r["gap_even"]["ln_delta8_over_delta4"] - r["gap_even"]["ln_eps1_over_eps0"],
            "gap_odd_shortfall": r["gap_odd"]["ln_delta6_over_delta4"] - r["gap_odd"]["ln_epsodd0_over_eps0"],
            "first_eigenvalue_above_the_ladder": r["first_eigenvalue_above_the_ladder"]}
    S["H1"]["dependence_on_N"] = {c: {"N_small": v["N_small"], "N_main": v["N_main"],
                                      "eps_ratio_min": min(x["eps_small_over_eps_main"] for x in v["rows"]),
                                      "eps_ratio_max": max(x["eps_small_over_eps_main"] for x in v["rows"]),
                                      "eps_ratio_m0": v["rows"][0]["eps_small_over_eps_main"],
                                      "rho0_small_N": v["rows"][0]["rho_small_N"], "rho0_main_N": v["rows"][0]["rho_main_N"]}
                                  for c, v in lad["dependence_on_N"].items()}
    S["H1"]["dependence_on_N_third_size"] = {
        c: {"N_main": v["N_main"], "N_larger": v["N_larger"],
            "eps_ratio_min": min(x["eps_main_over_eps_larger"] for x in v["rows"]),
            "eps_ratio_max": max(x["eps_main_over_eps_larger"] for x in v["rows"]),
            "eps_ratio_by_m": [round(x["eps_main_over_eps_larger"], 5) for x in v["rows"]],
            "rho0_main_N": v["rows"][0]["rho_main_N"], "rho0_larger_N": v["rows"][0]["rho_larger_N"]}
        for c, v in lad.get("dependence_on_N_third_size", {}).items()}
    S["H1"]["comparison_with_ACL_c5"] = lad.get("comparison_with_ACL_c5")
    S["H1"]["ACL_published"] = ACL
    # rho as a function of the place on the ladder
    S["H1"]["rho_at_place"] = {}
    for c in cs:
        low = [x for x in lad["runs"]["c%d_N%d" % (c, MAIN[c])]["ladder"] if x["low"]]
        pos = [x["m"] / (2.0 * c) for x in low]
        S["H1"]["rho_at_place"][str(c)] = {"%.2f" % q: float(np.interp(q, pos, [x["rho"] for x in low])) for q in (0.0, 0.25, 0.5, 0.75)}

    # H4 and the false zeros
    for c in cs:
        z = load("zeros_c%d_N%d.json" % (c, MAIN[c]))
        if z is None:
            continue
        rows = []
        tot = {"followed": 0, "negative": 0, "negative_below_top_false_zero": 0, "failures": 0, "complex_low_states": 0,
               "wrong_count_low_states": 0, "low_states": 0}
        nlow = {"even": S["H1"][str(c)]["low_even"], "odd": S["H1"][str(c)]["low_odd"]}
        worst_identity = 0.0
        by_size = {"tiny": [], "middle": [], "large": []}   # identity misfit, sorted by the size of the error
        for par in ("even", "odd"):
            for st in z["states"][par]:
                fol = st["match"][:st["followed_1pct"]]
                fz = [float(v) for v in st["false_zeros"]]
                topf = max(fz) if fz else 0.0
                negs = [m for m in fol if m["sign"] < 0]
                low = st["k"] < nlow[par]
                ident = [abs(m["C"] - m["J"] - m["A_sum"]) / max(1.0, abs(m["C"])) for m in fol]
                row = {"parity": par, "k": st["k"], "low": low, "log10_eps": st["ln_eps"] / math.log(10),
                       "false_zeros": len(fz), "largest_false_zero": topf, "complex_zeros_in_range": len(st["complex_w"]),
                       "zeros_on_imaginary_axis": len(st["negative_w"]),
                       "followed_1pct": st["followed_1pct"], "x_follow_1pct": st["follow_height_1pct"] / z["four_pi_c"],
                       "followed_half": st["followed_half"], "x_follow_half": st["follow_height_half"] / z["four_pi_c"],
                       "errors_positive": len(fol) - len(negs), "errors_negative": len(negs),
                       "negative_errors_below_largest_false_zero": sum(1 for m in negs if m["gamma"] < topf),
                       "highest_negative_error_at": max((m["gamma"] for m in negs), default=None),
                       "C_min": min((m["C"] for m in fol), default=None), "C_max": max((m["C"] for m in fol), default=None),
                       "C_first_zero": fol[0]["C"] if fol else None, "J_first_zero": fol[0]["J"] if fol else None,
                       "C_above_false_zeros_min": min((m["C"] for m in fol if m["gamma"] > topf), default=None),
                       "C_above_false_zeros_max": max((m["C"] for m in fol if m["gamma"] > topf), default=None),
                       "log10_error_first_zero": fol[0]["ln_abs_err"] / math.log(10) if fol else None,
                       "log10_error_last_followed": fol[-1]["ln_abs_err"] / math.log(10) if fol else None,
                       "identity_worst_misfit": max(ident, default=None), "weil_sum_fraction": st["weil_fraction_3000_zeros"],
                       "real_zeros_below_4pic": st["real_zeros_below_4pic"], "zeta_zeros_below_4pic": st["zeta_zeros_below_4pic"],
                       "newton_failures": st["newton_failures"]}
                rows.append(row)
                tot["failures"] += st["newton_failures"]
                if low:
                    tot["low_states"] += 1
                    tot["followed"] += len(fol)
                    tot["negative"] += len(negs)
                    tot["negative_below_top_false_zero"] += row["negative_errors_below_largest_false_zero"]
                    tot["complex_low_states"] += len(st["complex_w"]) + len(st["negative_w"])
                    tot["wrong_count_low_states"] += len(fz) != st["k"]
                    worst_identity = max(worst_identity, max(ident, default=0.0))
                    for m, v in zip(fol, ident):
                        q = m["err_over_gap"]
                        by_size["tiny" if q < 1e-6 else ("middle" if q < 1e-3 else "large")].append(v)
        S["H4"][str(c)] = {"states": rows, "totals_low_states": tot, "identity_worst_misfit_low_states": worst_identity,
                           "identity_misfit_by_error_size": {
                               name: {"error_over_gap": {"tiny": "below 1e-6", "middle": "1e-6 to 1e-3", "large": "1e-3 to 1e-2"}[name],
                                      "zeros": len(v), "largest": max(v, default=None),
                                      "median": float(np.median(v)) if v else None} for name, v in by_size.items()},
                           "x_follow_1pct_even": [r["x_follow_1pct"] for r in rows if r["parity"] == "even" and r["low"]],
                           "x_follow_1pct_odd": [r["x_follow_1pct"] for r in rows if r["parity"] == "odd" and r["low"]]}
    # the false zeros of the states near the top of the ladder: how high they reach, and their spacing at low heights
    for c in cs:
        z = load("zeros_c%d_N%d.json" % (c, MAIN[c]))
        if z is None or str(c) not in S["H4"]:
            continue
        two_pi_c = z["four_pi_c"] / 2
        low_rows = [r for r in S["H4"][str(c)]["states"] if r["low"]]
        S["H4"][str(c)]["largest_false_zero_of_any_low_state"] = max(r["largest_false_zero"] for r in low_rows)
        S["H4"][str(c)]["largest_false_zero_of_any_low_state_over_2pic"] = max(r["largest_false_zero"] for r in low_rows) / two_pi_c
        ring = 2 * math.pi / math.log(c)
        S["H4"][str(c)]["ring_spacing_2pi_over_ln_c"] = ring
        nlow_e = S["H1"][str(c)]["low_even"]
        top = [st for st in z["states"]["even"] if st["k"] == nlow_e - 1][0]
        fz = sorted(float(v) for v in top["false_zeros"])
        first_gamma = 14.134725141734695
        lowz = [v for v in fz if v < first_gamma]
        if len(lowz) >= 3:
            S["H4"][str(c)]["top_even_state_false_zeros_below_first_zeta_zero"] = len(lowz)
            S["H4"][str(c)]["top_even_state_mean_spacing_below_first_zeta_zero"] = (lowz[-1] - lowz[0]) / (len(lowz) - 1)
            S["H4"][str(c)]["top_even_state_first_false_zero"] = lowz[0]
        # slots: ring points below 2 pi c minus zeta zeros below 2 pi c
        S["H4"][str(c)]["ring_points_below_2pic_positive"] = int(two_pi_c / ring)
        S["H4"][str(c)]["zeta_zeros_below_2pic"] = sum(1 for m in z["states"]["even"][0]["match"] if m["gamma"] < two_pi_c)
    for c in cs:
        if str(c) in S["H4"]:
            ys = S["H4"][str(c)]["x_follow_1pct_even"]
            if len(ys) >= 4:
                # from the lowest state to the last state but one (the top state of the ladder falls out of line)
                S["H4"][str(c)]["x_follow_drop_per_unit_of_k_over_c"] = (ys[0] - ys[-2]) / ((len(ys) - 2) / float(c))
                S["H4"][str(c)]["x_follow_last_state_but_one"] = ys[-2]
                S["H4"][str(c)]["x_follow_top_state"] = ys[-1]
    S["H4"]["stability_check"] = load("h4_check2x.json")
    # the first odd state at c = 13 against the public numbers of M. Osman (GitHub report, 14 August 2026):
    # "twenty-nine sign-changing roots, each matching one of the twenty-nine zeta ordinates below 100 ...
    #  no additional sign-changing root ... errors from 10^-52 at gamma_1 to 10^-15 at gamma_29"
    z = load("zeros_c13_N%d.json" % MAIN[13])
    if z:
        st = [x for x in z["states"]["odd"] if x["k"] == 0][0]
        ms = [m for m in st["match"] if m["gamma"] < 100]
        S["H4"]["first_odd_state_c13_against_Osman"] = {
            "zeta_zeros_below_100": len(ms), "real_zeros_of_the_state_below_100": sum(1 for r in st["real_zeros"] if float(r) < 100),
            "false_zeros": len(st["false_zeros"]), "log10_error_first_zero": ms[0]["ln_abs_err"] / math.log(10),
            "log10_error_29th_zero": ms[-1]["ln_abs_err"] / math.log(10),
            "Osman": "29 roots, 29 ordinates below 100, no extra root, errors from 10^-52 to 10^-15"}
    # error of the first zero divided by the eigenvalue, lowest even and lowest odd state, every stored size.
    # Osman prints this ratio at c = 13, N = 100: "432.425" (odd) and "7005.193" (even), ratio "16.200".
    fz = {}
    for c in sorted(MAIN):
        for n in sorted({CHECK.get(c), MAIN.get(c), EXTRA.get(c)} - {None}):
            z = load("zeros_c%d_N%d.json" % (c, n))
            if not z:
                continue
            e = {}
            for par in ("even", "odd"):
                st = [x for x in z["states"][par] if x["k"] == 0][0]
                e[par] = math.exp(st["match"][0]["ln_abs_err"] - st["ln_eps"])
            e["even_over_odd"] = e["even"] / e["odd"]
            fz["c%d_N%d" % (c, n)] = e
    S["H4"]["first_zero_error_over_eigenvalue"] = fz
    S["H4"]["first_zero_error_over_eigenvalue_Osman_c13_N100"] = {"odd": 432.425, "even": 7005.193, "even_over_odd": 16.200}
    for k, e in fz.items():
        print("H4, %s: error of the first zero / eigenvalue: lowest even state %.1f, lowest odd state %.1f, quotient %.3f" % (
            k, e["even"], e["odd"], e["even_over_odd"]))
    print("   (Osman, c = 13, N = 100: 7005.193, 432.425, 16.200)")

    sh = load("h2_shape.json")
    if sh:
        for c, rows in sh.items():
            S["H2"][c] = [{"parity": r["parity"], "k": r["k"], "x_range": r["x_range"], "sign_constant": r.get("sign_constant"),
                           "false_zeros_found": r["false_zeros_found"],
                           "dev_at_x_0.25": {m: r["models"][m]["dev_at_x_0.25"] for m in MODELS},
                           "dev_at_x_0.5": {m: r["models"][m]["dev_at_x_0.5"] for m in MODELS},
                           "fit_stretched": {d: v["max_rel_residual"] for d, v in r["fit"]["same G, stretched variable"].items()},
                           "fit_same_G": {d: v["max_rel_residual"] for d, v in r["fit"]["same G (n = 4)"].items()},
                           "fit_root_vs_false_zero": r["fit"]["same G, stretched variable"].get("0", {}).get("max_rel_difference_root_vs_false_zero_in_u"),
                           "free_index_fit": r.get("free_index_fit")}
                          for r in rows]
    orr = load("h3_ortho.json")
    if orr:
        for c, v in orr.items():
            rows = []
            for r in v["states"]:
                e = {"parity": r["parity"], "k": r["k"], "count_ok": r["count_ok"], "largest_false_zero": r["false_zeros_measured"][-1] if r["false_zeros_measured"] else None}
                for name, pr in r["pred"].items():
                    e[name] = {"max_rel_diff": pr.get("max_rel_diff"), "max_abs_diff": pr.get("max_abs_diff")}
                rows.append(e)
            S["H3"][c] = rows
    ab = load("h6_above.json")
    if ab:
        S["zeros_above_4pic"] = {}
        for c, v in ab.items():
            rr = [r for r in v["rows"] if "levels_used" in r]
            if not rr:
                continue
            S["zeros_above_4pic"][c] = {
                "x_range": v["x_range"], "states": len(rr),
                "index_fitted_minus_published_r0_one_eighth_min_max": [min(r["index_fitted_r0_one_eighth"] - r["index_published"] for r in rr),
                                                                       max(r["index_fitted_r0_one_eighth"] - r["index_published"] for r in rr)],
                "index_fitted_minus_published_free_r0_min_max": [min(r["index_fitted_free_r0"] - r["index_published"] for r in rr),
                                                                 max(r["index_fitted_free_r0"] - r["index_published"] for r in rr)],
                "rms_misfit_published_index_min_max": [min(r["rms_misfit_published_index_r0_one_eighth"] for r in rr),
                                                       max(r["rms_misfit_published_index_r0_one_eighth"] for r in rr)],
                "rms_misfit_index_4_min_max": [min(r["rms_misfit_index_4_r0_one_eighth"] for r in rr),
                                               max(r["rms_misfit_index_4_r0_one_eighth"] for r in rr)],
                "states_where_the_fitted_index_is_within_2_of_the_published_one_r0_parity": {
                    par: [r["k"] for r in rr if r["parity"] == par and abs(r["index_fitted_r0_parity"] - r["index_published"]) < 2]
                    for par in ("even", "odd")},
                "low_states_per_parity": {par: sum(1 for r in rr if r["parity"] == par) for par in ("even", "odd")},
                "rows": [{k: r[k] for k in ("parity", "k", "index_published", "index_fitted_free_r0", "index_fitted_r0_one_eighth", "levels_used",
                                            "index_fitted_r0_parity", "r0_fitted_with_published_index", "rms_misfit_published_index_r0_parity",
                                            "rms_misfit_same_index_for_all_states_r0_parity", "rms_misfit_brief_index_r0_parity",
                                            "rms_misfit_published_index_r0_one_eighth", "rms_misfit_index_4_r0_one_eighth",
                                            "extra_zeros_below_4pic_against_lowest_state", "extra_zeros_below_1.3_x_4pic_against_lowest_state",
                                            "predicted_extra_zeros_at_1.3")} for r in rr]}
    nd = load("h4_ndep.json")
    if nd:
        S["dependence_on_N_of_zeros"] = {k: {kk: vv for kk, vv in v.items() if kk != "rows"} for k, v in nd.items()}
    S["H5"] = load("h5_mix.json") or {}
    # the highest state of each mix, taken alone: its errors at the zeta zeros below 2 pi c, and how far it follows
    for c in cs:
        z = load("zeros_c%d_N%d.json" % (c, MAIN[c]))
        if z is None or str(c) not in S["H5"]:
            continue
        ev = {st["k"]: st for st in z["states"]["even"]}
        for K, v in S["H5"][str(c)]["K"].items():
            st = ev.get(int(K) - 1)
            if st is None:
                continue
            le = [m["ln_abs_err"] / math.log(10) for m in st["match"] if m["gamma"] < z["four_pi_c"] / 2 and m["ln_abs_err"] is not None]
            v["highest_state_alone"] = {
                "k": int(K) - 1, "zeros_matched_below_2pic": len(le),
                "log10_error_median_below_2pic": float(np.median(le)) if le else None,
                "log10_error_worst_below_2pic": float(np.max(le)) if le else None,
                "follow_height_1pct_over_2pic": st["follow_height_1pct"] / (z["four_pi_c"] / 2),
                "false_zeros": len(st["false_zeros"])}
    # H4: how far above the largest false zero negative errors are still seen
    for c in cs:
        if str(c) not in S["H4"]:
            continue
        ratios = [r["highest_negative_error_at"] / r["largest_false_zero"] for r in S["H4"][str(c)]["states"]
                  if r["low"] and r["highest_negative_error_at"] and r["largest_false_zero"] > 0]
        S["H4"][str(c)]["highest_negative_error_over_largest_false_zero_max"] = max(ratios) if ratios else None
        S["H4"][str(c)]["states_with_a_negative_error"] = sorted(
            {(r["parity"], r["k"]) for r in S["H4"][str(c)]["states"] if r["low"] and r["errors_negative"] > 0})
        S["H4"][str(c)]["lowest_k_with_a_negative_error"] = min(
            (r["k"] for r in S["H4"][str(c)]["states"] if r["low"] and r["errors_negative"] > 0), default=None)
        allC = [(r["C_min"], r["C_max"]) for r in S["H4"][str(c)]["states"] if r["low"] and r["C_min"] is not None]
        S["H4"][str(c)]["C_min_all_low_states"] = min(a for a, _ in allC)
        S["H4"][str(c)]["C_max_all_low_states"] = max(b for _, b in allC)
        k02 = [(r["C_min"], r["C_max"]) for r in S["H4"][str(c)]["states"] if r["low"] and r["k"] <= 2 and r["C_min"] is not None]
        S["H4"][str(c)]["C_min_states_k_0_to_2"] = min(a for a, _ in k02)
        S["H4"][str(c)]["C_max_states_k_0_to_2"] = max(b for _, b in k02)
    (OUT / "summary.json").write_text(json.dumps(S, indent=1))

    # short tables for the report
    print("\n=== SUMMARY ===")
    for c in cs:
        h = S["H1"][str(c)]
        print("c = %d: low states %d even + %d odd; rho from %.2f to %.2f; first even %.2f, first odd %.2f; counts below 1e-12/1e-3/1e-2/0.1: %s; "
              "gap shortfall even %.3f, odd %.3f" % (c, h["low_even"], h["low_odd"], h["rho_min"], h["rho_max"], h["rho_even_first"], h["rho_odd_first"],
                                                    "/".join(str(h["counts"][k]["total"]) for k in ("1e-12", "0.001", "0.01", "0.1")),
                                                    h["gap_even_shortfall"], h["gap_odd_shortfall"]))
        print("   rho at places 0, 1/4, 1/2, 3/4 of the ladder: " + ", ".join("%.2f" % v for v in S["H1"]["rho_at_place"][str(c)].values()))
    for c in cs:
        if str(c) not in S["H4"]:
            continue
        h = S["H4"][str(c)]
        t = h["totals_low_states"]
        print("H4, c = %d: %d low states; followed zeros (1%% of a gap) in all: %d; negative errors: %d, of which below the largest false zero: %d; "
              "complex or imaginary zeros in low states: %d; states whose number of false zeros is not k: %d; identity misfit (worst): %.3f; Newton failures: %d" % (
                  c, t["low_states"], t["followed"], t["negative"], t["negative_below_top_false_zero"], t["complex_low_states"],
                  t["wrong_count_low_states"], h["identity_worst_misfit_low_states"], t["failures"]))
        b = h["identity_misfit_by_error_size"]
        print("   identity misfit by the size of the error (error / gap: zeros, largest misfit, median): " + "; ".join(
            "%s: %d, %.1e, %.1e" % (b[n]["error_over_gap"], b[n]["zeros"], b[n]["largest"], b[n]["median"])
            for n in ("tiny", "middle", "large") if b[n]["zeros"]))
        print("   x_follow (1%) even k = 0, 1, ...: " + " ".join("%.3f" % v for v in h["x_follow_1pct_even"]))
        print("   x_follow (1%) odd  k = 0, 1, ...: " + " ".join("%.3f" % v for v in h["x_follow_1pct_odd"]))
    for c in cs:
        if str(c) in S["H2"]:
            print("H2, c = %d: remainder at x = 0.5, even states k = 0, 1, ...  (same G | n = 4+2k | top index | stretched):" % c)
            for m in ("same G (n = 4)", "n = 4 + 2k (H2 as written)", "n = top index 4 + 4k", "same G, stretched variable"):
                print("   %-28s " % m + " ".join("%7.3f" % r["dev_at_x_0.5"][m] if r["dev_at_x_0.5"][m] is not None else "    -  "
                                                 for r in S["H2"][str(c)] if r["parity"] == "even"))
    for c in cs:
        if str(c) in S["H3"]:
            for w in ("Xi^2 only (c -> infinity)", "Xi^2 G^2, variable t^2", "Xi^2 G^2, stretched variable", "measured lowest state squared"):
                print("H3, c = %d, %-30s even k = 1, 2, ...: " % (c, w) + " ".join(
                    "%.1e" % r[w]["max_rel_diff"] if r[w]["max_rel_diff"] is not None else "  -  " for r in S["H3"][str(c)] if r["parity"] == "even"))
    for c in cs:
        if str(c) in S["H4"]:
            h = S["H4"][str(c)]
            print("H4, c = %d: C over all followed zeros of all low states: %.2f to %.2f; states k = 0, 1, 2 only: %.2f to %.2f; lowest k with a negative error: %s; "
                  "highest negative error / largest false zero of the state, at most: %s" % (
                      c, h["C_min_all_low_states"], h["C_max_all_low_states"], h["C_min_states_k_0_to_2"], h["C_max_states_k_0_to_2"],
                      h["lowest_k_with_a_negative_error"],
                      "%.2f" % h["highest_negative_error_over_largest_false_zero_max"] if h["highest_negative_error_over_largest_false_zero_max"] else "-"))
    for c in cs:
        if str(c) in S["H5"]:
            for K, v in S["H5"][str(c)]["K"].items():
                t = v.get("highest_state_alone")
                if not t or t["log10_error_median_below_2pic"] is None:
                    continue
                print("H5, c = %d, K = %2s: mix: log10 error median %.2f, worst %.2f, first lost zero at %.3f x 2 pi c | highest state alone (k = %d): median %.2f, worst %.2f, "
                      "follows to %.3f x 2 pi c | log10 sqrt(eps_(K-1)) = %.2f" % (
                          c, K, v["log10_error_of_true_zeros_below_2pic_median_over_draws"], v["log10_error_worst_zero_median_over_draws"],
                          v["first_lost_zero_over_2pic_quantiles_0_10_50_90_100"][2], t["k"], t["log10_error_median_below_2pic"],
                          t["log10_error_worst_below_2pic"], t["follow_height_1pct_over_2pic"], v["log10_sqrt_eps_of_highest_state"]))


# ------------------------------------------------------------------------------------------------
# stage "figure"
# ------------------------------------------------------------------------------------------------
def stage_figure():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    SURFACE, TEXT, TEXT_2, GRID = "#ffffff", "#191919", "#666666", "#e6e6e6"
    # categorical slots 1 to 4 of the project's chart palette, in fixed order (checked with the palette
    # validator: colour-blind separation passes; marker shapes and direct labels are the second cue)
    COL = {5: "#257de0", 8: "#f47230", 13: "#00b894", 20: "#f2a600", 30: "#ee7fac"}
    MARK = {5: "o", 8: "s", 13: "^", 20: "D", 30: "v"}
    plt.rcParams.update({
        "figure.facecolor": SURFACE, "axes.facecolor": SURFACE, "savefig.facecolor": SURFACE,
        "font.family": "sans-serif", "font.size": 10.5, "text.color": TEXT, "axes.labelcolor": TEXT_2,
        "axes.edgecolor": GRID, "xtick.color": TEXT_2, "ytick.color": TEXT_2, "xtick.major.size": 0,
        "ytick.major.size": 0, "axes.spines.top": False, "axes.spines.right": False})
    lad, deltas = load("h1_ladder.json"), load_deltas()
    S = load("summary.json")
    cs = [c for c in (5, 8, 13, 20, 30) if "c%d_N%d" % (c, MAIN[c]) in lad["runs"]]
    fig, ax = plt.subplots(2, 2, figsize=(14.5, 10.5))

    # (a) the ladder
    a = ax[0, 0]
    for c in cs:
        low = [x for x in lad["runs"]["c%d_N%d" % (c, MAIN[c])]["ladder"] if x["low"]]
        m = [x["m"] for x in low]
        lnd = deltas[str(c)]["ln_delta"]
        a.plot(m, [lnd[4 + 2 * i] / math.log(10) for i in m], color=COL[c], lw=1.0)
        a.plot(m, [x["log10_eps"] for x in low], ls="none", marker=MARK[c], ms=4.5, color=COL[c], mec=SURFACE, mew=0.4,
               label="cut-off %d" % c)
        a.annotate("c = %d" % c, (m[-1], low[-1]["log10_eps"]), xytext=(0, 7), textcoords="offset points",
                   ha="center", va="bottom", fontsize=9.5, color=TEXT)
    a.set_xlim(-2, None)
    a.set_ylim(None, 12)
    a.set_xlabel("place m on the ladder (even, odd, even, ...)")
    a.set_ylabel("eigenvalue (power of ten)")
    a.set_title("H1. Low eigenvalues (marks) and prolate deficits delta_(4+2m) (lines)", loc="left", fontsize=11.5)
    a.legend(frameon=False, fontsize=9, loc="lower right")
    a.grid(True, color=GRID, lw=0.6)

    # (b) rho
    b = ax[0, 1]
    for c in cs:
        low = [x for x in lad["runs"]["c%d_N%d" % (c, MAIN[c])]["ladder"] if x["low"]]
        xs = [x["m"] / (2.0 * c) for x in low]
        b.plot(xs, [x["rho"] for x in low], color=COL[c], lw=1.0, marker=MARK[c], ms=4.5, mec=SURFACE, mew=0.4, label="cut-off %d" % c)
        if len(cs) <= 4:        # direct labels only while they do not collide; with five series the legend and the marks tell them apart
            b.annotate("c = %d" % c, (xs[0], low[0]["rho"]), xytext=(-8, 0), textcoords="offset points", ha="right", va="center",
                       fontsize=9.5, color=TEXT)
    b.set_xlim(-0.12, 1.0)
    b.set_ylim(0, None)
    b.set_xlabel("place on the ladder, m / (2c)")
    b.set_ylabel("rho = eigenvalue / delta_(4+2m)")
    b.set_title("H1. The ratio rho along the ladder", loc="left", fontsize=11.5)
    b.legend(frameon=False, fontsize=9, loc="upper right")
    b.grid(True, color=GRID, lw=0.6)

    # (c) false zeros against orthogonal polynomials, largest cut-off with data
    cpan = ax[1, 0]
    orr = load("h3_ortho.json")
    cc = max(int(k) for k in orr) if orr else None
    if cc:
        rows = [r for r in orr[str(cc)]["states"] if r["parity"] == "even"]
        first = True
        zz = [fl(g) for g in zeta_zeros_upto(max(r["false_zeros_measured"][-1] for r in rows) * 1.05, 128)]
        for g in zz:
            cpan.axhline(g, color=GRID, lw=0.7, zorder=0)
        for r in rows:
            k = r["k"]
            pz = r["pred"]["Xi^2 G^2, stretched variable"]["zeros"]
            cpan.plot([k] * len(pz), pz, ls="none", marker="_", ms=13, mew=1.2, color="#f47230",
                      label="zeros of the orthogonal polynomial of degree k" if first else None)
            cpan.plot([k] * len(r["false_zeros_measured"]), r["false_zeros_measured"], ls="none", marker="o", ms=4.2,
                      color="#257de0", mec=SURFACE, mew=0.4, label="false zeros of the k-th even state (measured)" if first else None)
            first = False
        cpan.set_xlabel("even state number k")
        cpan.set_ylabel("height t")
        cpan.set_title("H3. False zeros, cut-off %d (grey lines: zeta zeros)" % cc, loc="left", fontsize=11.5)
        cpan.legend(frameon=False, fontsize=9, loc="upper left")
        cpan.set_xticks([r["k"] for r in rows])

    # (d) how far each state follows the zeta zeros
    d = ax[1, 1]
    for c in cs:
        if str(c) not in S["H4"]:
            continue
        ys = S["H4"][str(c)]["x_follow_1pct_even"]
        xs = [k / float(c) for k in range(len(ys))]
        d.plot(xs, ys, color=COL[c], lw=1.0, marker=MARK[c], ms=4.5, mec=SURFACE, mew=0.4, label="cut-off %d" % c)
        if len(cs) <= 4:
            d.annotate("c = %d" % c, (xs[-1], ys[-1]), xytext=(7, 0), textcoords="offset points", ha="left", va="center",
                       fontsize=9.5, color=TEXT)
    d.axhline(0.5, color=TEXT_2, lw=0.8, ls=":")
    d.annotate("height 2 pi c", (0.0, 0.5), xytext=(2, 4), textcoords="offset points", fontsize=9, color=TEXT_2)
    d.set_ylim(0, 1.0)
    d.set_xlim(-0.03, 1.12)
    d.set_xlabel("even state number k, divided by c")
    d.set_ylabel("last zeta zero followed, height / (4 pi c)")
    d.set_title("H4. How far up each even state follows the zeta zeros (to 1% of a gap)", loc="left", fontsize=11.5)
    d.legend(frameon=False, fontsize=9, loc="lower left")
    d.grid(True, color=GRID, lw=0.6)
    fig.tight_layout()
    fig.savefig(OUT / "fig1_ladder.png", dpi=150)
    print("figure written: %s" % (OUT / "fig1_ladder.png"))



# ------------------------------------------------------------------------------------------------
# stage "tables": the tables of the report, printed from summary.json (so that every number of the
# report can be found in results/exp27/run.log and summary.json)
# ------------------------------------------------------------------------------------------------
def stage_tables():
    S = load("summary.json")
    cs = sorted(int(c) for c in S["main_runs"])
    f = lambda v, fmt="%.3f": "-" if v is None else fmt % v                                 # noqa: E731

    print("\n=== TABLES FOR THE REPORT (from summary.json) ===")
    print("\nT1. Main runs")
    print("| c | N | 4 c ln c | bits | seconds | peak memory (MB) | negative eigenvalues | largest relative radius, low states |")
    print("|---|---|---|---|---|---|---|---|")
    for c in cs:
        r = S["main_runs"][str(c)]
        rad = r["largest_relative_radius_low_states"]
        print("| %d | %d | %.0f | %d | %.0f | %.0f | %d | %s |" % (c, r["N"], r["four_c_ln_c"], r["bits"], r["seconds"], r["peak_memory_MB"],
                                                             r["negative_eigenvalues"]["even"] + r["negative_eigenvalues"]["odd"],
                                                             "%.1e" % rad if rad > 0 else "below 1e-300 (stored as 0)"))

    print("\nT2. H1: the ladder with the published pairing (even k with delta_(4+4k), odd k with delta_(6+4k))")
    print("| c | low even | low odd | rho, first even | rho, first odd | rho, second even | rho even: min to max | rho odd: min to max | interlacing |")
    print("|---|---|---|---|---|---|---|---|---|")
    for c in cs:
        h = S["H1"][str(c)]
        pe, po = h["pairings"]["even: 4+4k (ACL)"], h["pairings"]["odd: 6+4k (ACL)"]
        print("| %d | %d | %d | %.2f | %.2f | %.2f | %.2f to %.2f | %.2f to %.2f | %s |" % (
            c, h["low_even"], h["low_odd"], h["rho_even_first"], h["rho_odd_first"], h["rho_by_m"][2], pe["rho_min"], pe["rho_max"],
            po["rho_min"], po["rho_max"], "holds" if h["interlacing"] else "FAILS"))
    print("\nT3. H1: spread of the ratio eigenvalue / deficit over the low states, in powers of ten, for each pairing tried")
    names = list(S["H1"][str(cs[0])]["pairings"])
    print("| pairing | " + " | ".join("c = %d" % c for c in cs) + " |")
    print("|---|" + "---|" * len(cs))
    for nm in names:
        print("| %s | " % nm + " | ".join("%.1f" % S["H1"][str(c)]["pairings"][nm]["spread_in_powers_of_ten"] for c in cs) + " |")
    print("\nT4. H1: rho at four places of the ladder (place = m / 2c; m counts even and odd states in turn)")
    print("| c | place 0 | place 0.25 | place 0.5 | place 0.75 |")
    print("|---|---|---|---|---|")
    for c in cs:
        v = S["H1"]["rho_at_place"][str(c)]
        print("| %d | " % c + " | ".join("%.2f" % v[q] for q in ("0.00", "0.25", "0.50", "0.75")) + " |")
    print("\nT5. H1: number of eigenvalues (even + odd) below a level")
    levels = ["1e-12", "0.001", "0.01", "0.1"]
    print("| c | 2c | " + " | ".join("below %s" % lv for lv in levels) + " | first even / odd eigenvalue above the ladder |")
    print("|---|---|" + "---|" * (len(levels) + 1))
    for c in cs:
        h = S["H1"][str(c)]
        print("| %d | %d | " % (c, 2 * c) + " | ".join("%d (%d + %d)" % (h["counts"][lv]["total"], h["counts"][lv]["even"], h["counts"][lv]["odd"]) for lv in levels)
              + " | %.3f / %.3f |" % (h["first_eigenvalue_above_the_ladder"]["even"], h["first_eigenvalue_above_the_ladder"]["odd"]))
    print("\nT6. H1: the two gaps. ln(eps_even(1)/eps_even(0)) against ln(delta_8/delta_4), and ln(eps_odd(0)/eps_even(0)) against ln(delta_6/delta_4)")
    print("| c | even gap | ln(delta_8/delta_4) | shortfall | odd gap | ln(delta_6/delta_4) | shortfall |")
    print("|---|---|---|---|---|---|---|")
    lad = load("h1_ladder.json")
    for c in cs:
        r = lad["runs"]["c%d_N%d" % (c, MAIN[c])]
        ge, go = r["gap_even"], r["gap_odd"]
        print("| %d | %.3f | %.3f | %.3f | %.3f | %.3f | %.3f |" % (
            c, ge["ln_eps1_over_eps0"], ge["ln_delta8_over_delta4"], ge["ln_delta8_over_delta4"] - ge["ln_eps1_over_eps0"],
            go["ln_epsodd0_over_eps0"], go["ln_delta6_over_delta4"], go["ln_delta6_over_delta4"] - go["ln_epsodd0_over_eps0"]))
    print("\nT7. H1: dependence on the matrix size N: eigenvalue at the smaller N divided by eigenvalue at the main N")
    print("| c | smaller N | main N | lowest state | all low states: min to max | rho of the lowest state: smaller N, main N |")
    print("|---|---|---|---|---|---|")
    for c, v in S["H1"]["dependence_on_N"].items():
        print("| %s | %d | %d | %.3f | %.3f to %.3f | %.2f, %.2f |" % (c, v["N_small"], v["N_main"], v["eps_ratio_m0"], v["eps_ratio_min"],
                                                                v["eps_ratio_max"], v["rho0_small_N"], v["rho0_main_N"]))
    for c, v in S["H1"].get("dependence_on_N_third_size", {}).items():
        print("   third size, c = %s: eps(N = %d) / eps(N = %d): lowest state %.4f, all low states %.4f to %.4f; rho of the lowest state %.3f -> %.3f" % (
            c, v["N_main"], v["N_larger"], v["eps_ratio_by_m"][0], v["eps_ratio_min"], v["eps_ratio_max"], v["rho0_main_N"], v["rho0_larger_N"]))
        print("   by m: " + " ".join("%.4f" % x for x in v["eps_ratio_by_m"]))
    print("\nT8. H1: rho for every low state, m = 0, 1, 2, ... (even, odd, even, ...)")
    for c in cs:
        print("   c = %d: " % c + " ".join("%.2f" % x for x in S["H1"][str(c)]["rho_by_m"]))
    print("   log10 of the eigenvalues:")
    for c in cs:
        print("   c = %d: " % c + " ".join("%.2f" % x for x in S["H1"][str(c)]["log10_eps_by_m"]))

    print("\nT9. H2: what is left of ln|F| after dividing by Xi, by the product over the false zeros and by G, at x = 0.25 and x = 0.5 (even states)")
    for c in cs:
        if str(c) not in S["H2"]:
            continue
        rows = [r for r in S["H2"][str(c)] if r["parity"] == "even"]
        print("   c = %d" % c)
        print("   | k | " + " | ".join(str(r["k"]) for r in rows) + " |")
        print("   |---|" + "---|" * len(rows))
        for m in ("same G (n = 4)", "n = 4 + 2k (H2 as written)", "n = top index 4 + 4k"):
            for xx in ("0.25", "0.5"):
                print("   | %s, x = %s | " % (m, xx) + " | ".join(f(r["dev_at_x_" + xx][m]) for r in rows) + " |")
        print("   | index n fitted freely (x <= 0.5) | " + " | ".join(
            f((r.get("free_index_fit") or {}).get("x_le_0.5", {}).get("n_fitted"), "%.1f") for r in rows) + " |")
        print("   | top index 4 + 4k | " + " | ".join(str(4 + 4 * r["k"]) for r in rows) + " |")
        print("   | largest rest with the fitted n (x <= 0.5) | " + " | ".join(
            f((r.get("free_index_fit") or {}).get("x_le_0.5", {}).get("max_abs_residual")) for r in rows) + " |")
        print("   | polynomial fit, degree k - 1: largest relative rest | " + " | ".join(f(r["fit_stretched"].get("-1"), "%.2g") for r in rows) + " |")
        print("   | polynomial fit, degree k | " + " | ".join(f(r["fit_stretched"].get("0"), "%.2g") for r in rows) + " |")
        print("   | polynomial fit, degree k + 1 | " + " | ".join(f(r["fit_stretched"].get("1"), "%.2g") for r in rows) + " |")
        rows = [r for r in S["H2"][str(c)] if r["parity"] == "odd"]
        print("   odd states, c = %d: index fitted freely: " % c + " ".join(
            f((r.get("free_index_fit") or {}).get("x_le_0.5", {}).get("n_fitted"), "%.1f") for r in rows)
            + "   (top index 6 + 4k: " + " ".join(str(6 + 4 * r["k"]) for r in rows) + ")")
        print("   odd states, c = %d: rest at x = 0.5 with the top index: " % c + " ".join(f(r["dev_at_x_0.5"]["n = top index 4 + 4k"]) for r in rows))
        print("   all low states of c = %d have a constant sign of F / (Xi G product): %s; number of false zeros = k for all: %s" % (
            c, all(r["sign_constant"] for r in S["H2"][str(c)]), all(r["false_zeros_found"] == r["k"] for r in S["H2"][str(c)])))

    print("\nT10. H3: largest relative difference between the zeros of the orthogonal polynomial of degree k and the false zeros of state k")
    W = ["Xi^2 only (c -> infinity)", "Xi^2 G^2, variable t^2", "Xi^2 G^2, stretched variable", "measured lowest state squared"]
    for c in cs:
        if str(c) not in S["H3"]:
            continue
        for par in ("even", "odd"):
            rows = [r for r in S["H3"][str(c)] if r["parity"] == par and r["k"] >= 1]
            print("   c = %d, %s states" % (c, par))
            print("   | k | " + " | ".join(str(r["k"]) for r in rows) + " |")
            print("   |---|" + "---|" * len(rows))
            for w in W:
                print("   | %s | " % w + " | ".join(f(r[w]["max_rel_diff"], "%.1e") if r["count_ok"] else "-" for r in rows) + " |")
            print("   | the same in height (absolute), stretched variable | " + " | ".join(
                f(r["Xi^2 G^2, stretched variable"]["max_abs_diff"], "%.2g") if r["count_ok"] else "-" for r in rows) + " |")
            print("   | largest false zero | " + " | ".join(f(r["largest_false_zero"], "%.2f") for r in rows) + " |")

    print("\nT11. H4: totals over the low states")
    print("| c | low states | zeta zeros followed (all states) | negative errors | share | negative errors below the largest false zero | "
          "lowest k with a negative error | highest negative error / largest false zero (at most) | C, all: min to max | C, k = 0 to 2: min to max | "
          "identity C = J + A: worst misfit | Newton failures | complex zeros in low states | states with a number of false zeros other than k |")
    print("|---|---|---|---|---|---|---|---|---|---|---|---|---|---|")
    for c in cs:
        if str(c) not in S["H4"]:
            continue
        h = S["H4"][str(c)]
        t = h["totals_low_states"]
        print("| %d | %d | %d | %d | %.1f%% | %d | %s | %s | %.2f to %.2f | %.2f to %.2f | %.3f | %d | %d | %d |" % (
            c, t["low_states"], t["followed"], t["negative"], 100.0 * t["negative"] / max(1, t["followed"]), t["negative_below_top_false_zero"],
            h["lowest_k_with_a_negative_error"], f(h["highest_negative_error_over_largest_false_zero_max"], "%.2f"),
            h["C_min_all_low_states"], h["C_max_all_low_states"], h["C_min_states_k_0_to_2"], h["C_max_states_k_0_to_2"],
            h["identity_worst_misfit_low_states"], t["failures"], t["complex_low_states"], t["wrong_count_low_states"]))
    print("\nT12. H4: how far up each state follows the zeta zeros (error below 1% of the gap to the next zero), as height / (4 pi c)")
    for c in cs:
        if str(c) not in S["H4"]:
            continue
        h = S["H4"][str(c)]
        print("   c = %d, even k = 0, 1, ...: " % c + " ".join("%.3f" % v for v in h["x_follow_1pct_even"]))
        print("   c = %d, odd  k = 0, 1, ...: " % c + " ".join("%.3f" % v for v in h["x_follow_1pct_odd"]))
    for c in cs:
        h = S["H4"].get(str(c), {})
        if "x_follow_drop_per_unit_of_k_over_c" in h:
            print("   c = %d: lowest even state follows to %.3f; last state but one to %.3f (= %.2f x 2 pi c); top state to %.3f; drop per unit of k/c: %.2f" % (
                c, h["x_follow_1pct_even"][0], h["x_follow_last_state_but_one"], 2 * h["x_follow_last_state_but_one"], h["x_follow_top_state"],
                h["x_follow_drop_per_unit_of_k_over_c"]))
    for c in cs:
        h = S["H4"].get(str(c), {})
        if "largest_false_zero_of_any_low_state" in h:
            print("   c = %d: largest false zero of any low state: %.2f = %.3f x 2 pi c; ring points below 2 pi c: %d, zeta zeros below 2 pi c: %d, difference %d (low even states: %d)%s" % (
                c, h["largest_false_zero_of_any_low_state"], h["largest_false_zero_of_any_low_state_over_2pic"], h["ring_points_below_2pic_positive"],
                h["zeta_zeros_below_2pic"], h["ring_points_below_2pic_positive"] - h["zeta_zeros_below_2pic"], S["H1"][str(c)]["low_even"],
                "; top even state: %d false zeros below the first zeta zero, first one at %.3f, mean spacing %.3f (ring spacing 2 pi / ln c = %.3f)" % (
                    h["top_even_state_false_zeros_below_first_zeta_zero"], h["top_even_state_first_false_zero"],
                    h["top_even_state_mean_spacing_below_first_zeta_zero"], h["ring_spacing_2pi_over_ln_c"])
                if "top_even_state_mean_spacing_below_first_zeta_zero" in h else ""))
    print("\nT13. H4: state by state (largest cut-off): false zeros, followed zeros, signs, C, error of the first and of the last followed zero (powers of ten), Weil sum")
    c = max(c for c in cs if str(c) in S["H4"])
    print("   c = %d" % c)
    print("| parity | k | log10 eps | false zeros | largest false zero | followed | + | - | C min | C max | error, first zero | error, last followed | Weil sum / eps (3000 zeros) |")
    print("|---|---|---|---|---|---|---|---|---|---|---|---|---|")
    for r in S["H4"][str(c)]["states"]:
        if r["low"]:
            print("| %s | %d | %.2f | %d | %.2f | %d | %d | %d | %s | %s | %s | %s | %.3f |" % (
                r["parity"], r["k"], r["log10_eps"], r["false_zeros"], r["largest_false_zero"], r["followed_1pct"], r["errors_positive"],
                r["errors_negative"], f(r["C_min"], "%.2f"), f(r["C_max"], "%.2f"), f(r["log10_error_first_zero"], "%.1f"),
                f(r["log10_error_last_followed"], "%.1f"), r["weil_sum_fraction"]))
    wf = [r["weil_sum_fraction"] for c in cs if str(c) in S["H4"] for r in S["H4"][str(c)]["states"] if r["low"]]
    print("   Weil sum over 3000 zeta zeros divided by the eigenvalue, all low states of all cut-offs: %.3f to %.3f" % (min(wf), max(wf)))
    o = S["H4"].get("first_odd_state_c13_against_Osman")
    if o:
        print("   first odd state at c = 13: %d real zeros below 100 for %d zeta zeros, %d false zeros; error of the first zero 10^%.2f, of the 29th 10^%.2f  (Osman: %s)" % (
            o["real_zeros_of_the_state_below_100"], o["zeta_zeros_below_100"], o["false_zeros"], o["log10_error_first_zero"], o["log10_error_29th_zero"], o["Osman"]))
    sc = S["H4"].get("stability_check")
    if sc:
        print("   stability check (%s, %s bits): %d errors compared, %d changed by more than 1e-6 (relative); largest relative change %.1e" % (
            " and ".join(sc["runs"]), " and ".join(str(b) for b in sc["bits"]), sc["errors_compared"], sc["errors_changed_by_more_than_1e-6"],
            sc["largest_relative_change_of_an_error"]))
    fz1 = S["H4"].get("first_zero_error_over_eigenvalue")
    if fz1:
        print("   error of the first zero / eigenvalue (lowest even state, lowest odd state, quotient): " + "; ".join(
            "%s: %.1f, %.1f, %.3f" % (k, e["even"], e["odd"], e["even_over_odd"]) for k, e in fz1.items()))
        o = S["H4"]["first_zero_error_over_eigenvalue_Osman_c13_N100"]
        print("   (Osman, c = 13, N = 100: %.3f, %.3f, %.3f)" % (o["even"], o["odd"], o["even_over_odd"]))
    # one state in full, as an example: c = 20, even k = 10 (the numbers of the example table of the report)
    z = load("zeros_c20_N%d.json" % MAIN[20]) if 20 in MAIN else None
    if z:
        st = z["states"]["even"][10]
        pick = [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 13, 20, 30, 50, st["followed_1pct"]]
        ms = [m for m in st["match"] if m["j"] in pick]
        print("\nT13b. One state in full: c = 20, even k = %d, eps = %.3e; false zeros at %s; it follows %d zeta zeros (1%% of a gap)" % (
            st["k"], float(st["eps"]), " ".join("%.3f" % float(v) for v in st["false_zeros"]), st["followed_1pct"]))
        print("| zeta zero | " + " | ".join("%.2f" % m["gamma"] for m in ms) + " |")
        print("|---|" + "---|" * len(ms))
        print("| error | " + " | ".join("%.1e" % float(m["err"]) for m in ms) + " |")
        print("| C | " + " | ".join("%.3f" % m["C"] for m in ms) + " |")
        print("| J | " + " | ".join("%.3f" % m["J"] for m in ms) + " |")
        print("| A | " + " | ".join("%.3f" % m["A_sum"] for m in ms) + " |")

    print("\nT14. H5: random mixes of the K lowest even states (200 draws each)")
    print("| c | K | log10 eps of the highest state | false zeros below 2 pi c: mean (min to max) | (K-1)/sqrt 3 | their height / 2 pi c: 10%, 50%, 90% | "
          "zeta zeros below 2 pi c kept: mean (min) of all | first lost zero / 2 pi c (median) | highest state alone follows to (x 2 pi c) | "
          "log10 error below 2 pi c, mix: median, worst | highest state alone: median, worst | log10 sqrt(eps) |")
    print("|---|---|---|---|---|---|---|---|---|---|---|---|")
    for c in cs:
        if str(c) not in S["H5"]:
            continue
        m = S["H5"][str(c)]
        for K, v in m["K"].items():
            q = v["false_zero_height_over_2pic_quantiles_10_50_90_max"] or [float("nan")] * 4
            t = v.get("highest_state_alone") or {}
            print("| %d | %s | %.2f | %.2f (%d to %d) | %.2f | %.3f, %.3f, %.3f | %.2f (%d) of %d | %.3f | %s | %.2f, %.2f | %s, %s | %.2f |" % (
                c, K, v["log10_eps_of_highest_state"], v["false_zeros_below_2pic_mean"], v["false_zeros_below_2pic_min_max"][0],
                v["false_zeros_below_2pic_min_max"][1], v["K_minus_1_over_sqrt3"], q[0], q[1], q[2],
                v["true_zeros_kept_below_2pic_mean"], v["true_zeros_kept_below_2pic_min"], m["zeta_zeros_below_2pic"],
                v["first_lost_zero_over_2pic_quantiles_0_10_50_90_100"][2], f(t.get("follow_height_1pct_over_2pic")),
                v["log10_error_of_true_zeros_below_2pic_median_over_draws"], v["log10_error_worst_zero_median_over_draws"],
                f(t.get("log10_error_median_below_2pic"), "%.2f"), f(t.get("log10_error_worst_below_2pic"), "%.2f"),
                v["log10_sqrt_eps_of_highest_state"]))

    nd = S.get("dependence_on_N_of_zeros") or {}
    if nd:
        print("\nT15. Dependence of the zeros on the matrix size N (low states)")
        print("| c | N, N | low states compared | relative change of the false zeros: min to max | the same, even state k = 1 | "
              "states with another number of false zeros | states with another number of followed zeros | largest change of that number |")
        print("|---|---|---|---|---|---|---|---|")
        for key, v in nd.items():
            print("| %d | %d, %d | %d | %.1e to %.1e | %.1e | %d | %d | %d |" % (
                v["cutoff"], v["N"][0], v["N"][1], v["low_states_compared"], v["false_zeros_max_rel_change_min_max"][0],
                v["false_zeros_max_rel_change_min_max"][1], v["false_zeros_max_rel_change_k1_even"],
                v["states_with_other_number_of_false_zeros"], v["states_with_other_number_of_followed_zeros"],
                v["largest_change_of_followed_zeros"]))
    ab = S.get("zeros_above_4pic") or {}
    if ab:
        print("\nT16. Zeros of the low states above 4 pi c (x from 1.05 to 1.30) against the formula of F29.7 "
              "(r0 = 1/8 for even states, 1/8 + 1/2 for odd states; misfits in ring spacings)")
        for c, v in ab.items():
            good = v["states_where_the_fitted_index_is_within_2_of_the_published_one_r0_parity"]
            print("   c = %s: fitted index within 2 of the published one for even k = %s (of %d states) and odd k = %s (of %d states)" % (
                c, good["even"], v["low_states_per_parity"]["even"], good["odd"], v["low_states_per_parity"]["odd"]))
            print("| parity | k | published index | fitted index (r0 by parity) | fitted index (r0 free) | fitted index (r0 = 1/8) | r0 fitted with the published index | levels | "
                  "rms misfit: published index | brief index 4+2k | same index for all states | extra zeros below 4 pi c | extra zeros below 1.3 x 4 pi c | predicted there |")
            print("|---|---|---|---|---|---|---|---|---|---|---|---|---|---|")
            for r in v["rows"]:
                print("| %s | %d | %d | %.2f | %.2f | %.2f | %.3f | %d | %.3f | %s | %.3f | %d | %d | %.1f |" % (
                    r["parity"], r["k"], r["index_published"], r["index_fitted_r0_parity"], r["index_fitted_free_r0"], r["index_fitted_r0_one_eighth"],
                    r["r0_fitted_with_published_index"], r["levels_used"], r["rms_misfit_published_index_r0_parity"],
                    "%.3f" % r["rms_misfit_brief_index_r0_parity"] if r["rms_misfit_brief_index_r0_parity"] is not None else "-",
                    r["rms_misfit_same_index_for_all_states_r0_parity"], r["extra_zeros_below_4pic_against_lowest_state"],
                    r["extra_zeros_below_1.3_x_4pic_against_lowest_state"], r["predicted_extra_zeros_at_1.3"]))



# ------------------------------------------------------------------------------------------------
# stage "ndep": do the false zeros, the follow limits and the errors depend on the matrix size N?
# ------------------------------------------------------------------------------------------------
def stage_ndep():
    path = OUT / "h4_ndep.json"
    out = json.loads(path.read_text()) if path.exists() else {}
    for c in cutoffs_from_args(sorted(MAIN)):
        sizes = sorted({n for n in (CHECK.get(c), MAIN.get(c), EXTRA.get(c)) if n and have_run(c, n)})
        for a, b in zip(sizes[:-1], sizes[1:]):
            sa, sb = "c%d_N%d" % (c, a), "c%d_N%d" % (c, b)
            stage_zeros(stems=[sa, sb])
            za, zb = load("zeros_%s.json" % sa), load("zeros_%s.json" % sb)
            rows = []
            for par in ("even", "odd"):
                for x, y in zip(za["states"][par], zb["states"][par]):
                    if y["ln_eps"] > math.log(MINUSCULE) or x["k"] != y["k"]:
                        continue
                    fa, fb = [float(v) for v in x["false_zeros"]], [float(v) for v in y["false_zeros"]]
                    n = min(x["followed_1pct"], y["followed_1pct"])
                    de = [abs(p["ln_abs_err"] - q["ln_abs_err"]) for p, q in zip(x["match"][:n], y["match"][:n])]
                    rows.append({"parity": par, "k": x["k"], "false_zeros": [len(fa), len(fb)],
                                 "max_rel_change_of_false_zeros": max(abs(u - v) / v for u, v in zip(fa, fb)) if fa and len(fa) == len(fb) else None,
                                 "followed_1pct": [x["followed_1pct"], y["followed_1pct"]],
                                 "ln_eps_change": x["ln_eps"] - y["ln_eps"],
                                 "max_change_of_ln_error": max(de) if de else None,
                                 "max_change_of_ln_error_minus_ln_eps_change": max(abs(d - abs(x["ln_eps"] - y["ln_eps"])) for d in de) if de else None})
            fzc = [r["max_rel_change_of_false_zeros"] for r in rows if r["max_rel_change_of_false_zeros"] is not None]
            out["%s vs %s" % (sa, sb)] = {
                "cutoff": c, "N": [a, b], "rows": rows,
                "false_zeros_max_rel_change_min_max": [min(fzc), max(fzc)] if fzc else None,
                "false_zeros_max_rel_change_k1_even": next((r["max_rel_change_of_false_zeros"] for r in rows if r["parity"] == "even" and r["k"] == 1), None),
                "states_with_other_number_of_false_zeros": sum(1 for r in rows if r["false_zeros"][0] != r["false_zeros"][1]),
                "states_with_other_number_of_followed_zeros": sum(1 for r in rows if r["followed_1pct"][0] != r["followed_1pct"][1]),
                "largest_change_of_followed_zeros": max(abs(r["followed_1pct"][0] - r["followed_1pct"][1]) for r in rows),
                "low_states_compared": len(rows)}
            v = out["%s vs %s" % (sa, sb)]
            print("\nN dependence, c = %d, N = %d against %d (%d low states): relative change of the false zeros: %.1e to %.1e (state even k = 1: %.1e); "
                  "states with another number of false zeros: %d; states with another number of followed zeros: %d (largest change %d)" % (
                      c, a, b, len(rows), v["false_zeros_max_rel_change_min_max"][0], v["false_zeros_max_rel_change_min_max"][1],
                      v["false_zeros_max_rel_change_k1_even"], v["states_with_other_number_of_false_zeros"],
                      v["states_with_other_number_of_followed_zeros"], v["largest_change_of_followed_zeros"]), flush=True)
            print("   even k, relative change of the false zeros: " + " ".join(
                "%.1e" % r["max_rel_change_of_false_zeros"] if r["max_rel_change_of_false_zeros"] is not None else "-" for r in rows if r["parity"] == "even"))
            print("   even k, change of ln(eps) | largest change of ln(error): " + " ".join(
                "%.3f|%s" % (r["ln_eps_change"], "%.3f" % r["max_change_of_ln_error"] if r["max_change_of_ln_error"] is not None else "-")
                for r in rows if r["parity"] == "even"))
    path.write_text(json.dumps(out, indent=1))



# ------------------------------------------------------------------------------------------------
# stage "above": the zeros of the low states ABOVE 4 pi c against the formula of F29.7
#   zero number j (positive zeros numbered 1, 2, 3, ...) sits at ring position j + m, ring position = t L / (2 pi),
#   m(x) = 2c [e^-w - cosh(w) ln(1 + e^-2w)] - ((2n + 1)/(4 pi)) arcsin(1/x) + r0,   x = t/(4 pi c) = cosh w > 1,
#   with n the prolate index of the state (published pairing: 4 + 4k even, 6 + 4k odd).
# Only a post-processing of the stored zeros (they reach x = 1.3). No fit in the main term.
# ------------------------------------------------------------------------------------------------
def stage_above():
    path = OUT / "h6_above.json"
    out = json.loads(path.read_text()) if path.exists() else {}
    x_lo, x_hi = 1.05, 1.30
    for c in cutoffs_from_args(sorted(MAIN)):
        z = load("zeros_c%d_N%d.json" % (c, MAIN[c]))
        if z is None:
            continue
        L, four = math.log(c), z["four_pi_c"]
        rows = []
        base = {}
        for par in ("even", "odd"):
            for st in z["states"][par]:
                if st["ln_eps"] >= math.log(MINUSCULE):
                    continue
                rz = np.array(sorted(float(v) for v in st["real_zeros"] if float(v) > 0))
                j = np.arange(1, len(rz) + 1)
                x = rz / four
                n_pub = (4 if par == "even" else 6) + 4 * st["k"]
                row = {"parity": par, "k": st["k"], "index_published": n_pub, "zeros_below_4pic": int(np.sum(x < 1.0)),
                       "zeros_below_1.3_x_4pic": int(np.sum(x < x_hi)), "complex_zeros_in_range": len(st["complex_w"])}
                if st["k"] == 0:
                    base[par] = row
                row["extra_zeros_below_4pic_against_lowest_state"] = row["zeros_below_4pic"] - base[par]["zeros_below_4pic"]
                row["extra_zeros_below_1.3_x_4pic_against_lowest_state"] = row["zeros_below_1.3_x_4pic"] - base[par]["zeros_below_1.3_x_4pic"]
                row["predicted_extra_zeros_at_1.3"] = (2 * st["k"] / math.pi) * math.asin(1 / x_hi)
                sel = (x > x_lo) & (x < x_hi)
                if sel.sum() >= 6:
                    w = np.arccosh(x[sel])
                    main = 2 * c * (np.exp(-w) - np.cosh(w) * np.log1p(np.exp(-2 * w)))
                    rem = rz[sel] * L / (2 * math.pi) - j[sel] - main
                    asn = np.arcsin(1 / x[sel])
                    A = np.vstack([np.ones(sel.sum()), -asn]).T
                    co = np.linalg.lstsq(A, rem, rcond=None)[0]
                    # the constant for the numbering: r0 = 1/8 as in F29.7 for the even states. An odd state has one more
                    # zero, at t = 0, which is not in the count j; counting it as one half gives r0 = 1/8 + 1/2.
                    r0p = 0.125 if par == "even" else 0.625
                    n_same = 4 if par == "even" else 6
                    n_brief = 4 + 2 * st["k"] if par == "even" else None
                    rms = lambda n, r0: float(np.sqrt(np.mean((rem - (r0 - (2 * n + 1) / (4 * math.pi) * asn)) ** 2)))
                    row.update({"r0_for_this_parity": r0p,
                                "index_fitted_r0_parity": float((4 * math.pi * np.mean((r0p - rem) / asn) - 1) / 2),
                                "r0_fitted_with_published_index": float(np.mean(rem + (2 * n_pub + 1) / (4 * math.pi) * asn)),
                                "rms_misfit_published_index_r0_parity": rms(n_pub, r0p),
                                "rms_misfit_same_index_for_all_states_r0_parity": rms(n_same, r0p),
                                "rms_misfit_brief_index_r0_parity": rms(n_brief, r0p) if n_brief is not None else None})
                    row.update({"levels_used": int(sel.sum()), "fitted_coefficient": float(co[1]), "fitted_r0": float(co[0]),
                                "index_fitted_free_r0": float((4 * math.pi * co[1] - 1) / 2),
                                "index_fitted_r0_one_eighth": float((4 * math.pi * np.mean((0.125 - rem) / asn) - 1) / 2),
                                "rms_left_after_fit": float(np.sqrt(np.mean((rem - A @ co) ** 2))),
                                "rms_misfit_published_index_r0_one_eighth": float(np.sqrt(np.mean(
                                    (rem - (0.125 - (2 * n_pub + 1) / (4 * math.pi) * asn)) ** 2))),
                                "rms_misfit_index_4_r0_one_eighth": float(np.sqrt(np.mean(
                                    (rem - (0.125 - 9 / (4 * math.pi) * asn)) ** 2)))})
                rows.append(row)
        out[str(c)] = {"x_range": [x_lo, x_hi], "rows": rows}
        print("\nzeros above 4 pi c (x from %.2f to %.2f) against the formula of F29.7, c = %d" % (x_lo, x_hi, c))
        print("  (r0 = 1/8 for even states, 1/8 + 1/2 for odd states; misfits in ring spacings)")
        print("  parity k  published index | fitted: r0 free, r0 = 1/8, r0 by parity | r0 fitted with the published index | levels | "
              "rms misfit: published index, brief index 4+2k, same index for all | extra zeros against the lowest state: below 4 pi c, below 1.3 x 4 pi c (predicted there)")
        for r in rows:
            if "levels_used" not in r:
                continue
            print("  %-4s %2d   %3d | %7.2f %7.2f %7.2f | %6.3f | %3d | %6.3f %7s %7.3f | %3d, %3d (%.1f)" % (
                r["parity"], r["k"], r["index_published"], r["index_fitted_free_r0"], r["index_fitted_r0_one_eighth"], r["index_fitted_r0_parity"],
                r["r0_fitted_with_published_index"], r["levels_used"],
                r["rms_misfit_published_index_r0_parity"],
                "%.3f" % r["rms_misfit_brief_index_r0_parity"] if r["rms_misfit_brief_index_r0_parity"] is not None else "-",
                r["rms_misfit_same_index_for_all_states_r0_parity"],
                r["extra_zeros_below_4pic_against_lowest_state"], r["extra_zeros_below_1.3_x_4pic_against_lowest_state"],
                r["predicted_extra_zeros_at_1.3"]), flush=True)
    path.write_text(json.dumps(out, indent=1))


STAGES = {"deltas": stage_deltas, "ladder": stage_ladder, "zeros": stage_zeros, "shape": stage_shape,
          "ortho": stage_ortho, "mix": stage_mix, "check2x": stage_check2x, "summary": stage_summary,
          "figure": stage_figure, "tables": stage_tables, "ndep": stage_ndep, "above": stage_above}

if __name__ == "__main__":
    if len(sys.argv) < 2 or sys.argv[1] not in STAGES:
        print(__doc__)
        sys.exit(1)
    STAGES[sys.argv[1]]()
