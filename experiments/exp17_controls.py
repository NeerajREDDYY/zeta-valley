"""Experiment 17, part 4: is the sensitivity of positivity special to the primes?

The Weil-form matrix of zeta, tau = W02 - WR - sum_p W_p, has a tiny positive
lowest eigenvalue lambda_min (4.48e-59 at cut-off 13, N = 80).  Experiment 11
multiplied the weight of one prime by (1 + e) and found the smallest |e| that
gives a negative eigenvalue.  Here the same search (bisection on certified
signs: numbers of negative pivots of LDL^T in ball arithmetic) is run for

  p<p>      weight of the prime p        tau - e W_p            (as in exp. 11)
  arch      archimedean term             tau - e W_R
  pole      pole term                    tau + e W02
  ident     the identity                 tau + e I              (threshold must be lambda_min)
  rnd<k>    a random symmetric matrix    tau + e R_k,  ||R_k|| = 1
  comp<k>   a weight at a composite k    tau - e (ln k) k^-1/2 q(.)(ln k)
  pos2      position of the prime 2      ln 2^m -> m ln(2(1+e)), weights unchanged
  cc2       the prime 2 replaced by the real number 2(1+e) everywhere
            (weight, amplitude and position), as in Connes-Consani 2023, Sect. 2.3

together with the first-order prediction lambda_min / |<xi, D xi>|, where xi is
the normalised ground state and D the derivative of the matrix in e.

    PYTHONPATH=src ./.venv/bin/python experiments/exp17_controls.py [--workers 2]

Output: results/exp17/controls.json  (cached job by job in results/exp17/controls_jobs/).
"""
from __future__ import annotations

import argparse
import json
import math
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from fractions import Fraction
from pathlib import Path

import numpy as np
from flint import arb, arb_mat

from zv import ccm
from zv import ccm_general as cg
from zv import ccm_checks as ck

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "exp17"
JOBS = OUT / "controls_jobs"
PREC = 1024
LOG_TOL = 4e-4          # bisection stops when the bracket in log10|e| is this narrow (0.1 %)
K_MAX = 140

_CACHE = {}


def parts_for(cutoff: int, N: int):
    key = (cutoff, N)
    if key not in _CACHE:
        parts = ck.zeta_parts(Fraction(cutoff), N)
        _CACHE[key] = parts
    return _CACHE[key]


def combine(tabs_and_coefs):
    """Linear combination of table sets (they share L, N, u, v)."""
    t0 = tabs_and_coefs[0][0]
    N = t0["N"]
    out = {"L": t0["L"], "N": N, "u": t0["u"], "v": t0["v"]}
    for key in ("alpha", "gamma", "beta", "psin", "pdiag"):
        vals = [arb(0)] * (N + 1)
        for tab, cf in tabs_and_coefs:
            vals = [a + cf * b for a, b in zip(vals, tab[key])]
        out[key] = vals
    out["pref"] = sum((cf * tab["pref"] for tab, cf in tabs_and_coefs), arb(0))
    return out


def prime2_tables(L, N, e: arb, mode: str, cutoff):
    """Tables of -W_2 with the prime 2 displaced: p' = 2 (1 + e).
    mode "pos": positions m ln p', weights ln 2 * 2^(-m/2) unchanged;
    mode "cc" : positions m ln p', weights ln p' * p'^(-m/2)."""
    pp = 2 * (1 + e)
    lp = pp.log()
    terms = []
    m = 1
    while 2 ** m <= cutoff:              # the powers present at e = 0
        y = m * lp
        if mode == "pos":
            coef = arb(2).log() / arb(2 ** m).sqrt()
        else:
            coef = lp * (-(arb(m) / 2) * lp).exp()
        terms.append((y, coef))
        m += 1
    psin, pdiag = ck.prime_term_tables(L, N, terms)
    z = [arb(0)] * (N + 1)
    return {"alpha": list(z), "gamma": list(z), "beta": list(z), "psin": psin, "pdiag": pdiag,
            "pref": arb(0)}


def composite_tables(parts, k: int):
    tab = parts["total"]
    L, N = tab["L"], tab["N"]
    terms = [(arb(k).log(), arb(k).log() / arb(k).sqrt())]
    psin, pdiag = ck.prime_term_tables(L, N, terms)
    z = [arb(0)] * (N + 1)
    return {"L": L, "N": N, "u": tab["u"], "v": tab["v"], "alpha": list(z), "gamma": list(z),
            "beta": list(z), "psin": psin, "pdiag": pdiag, "pref": arb(0)}


def random_matrix(n: int, seed: int):
    rng = np.random.default_rng(seed)
    G = rng.standard_normal((n, n))
    R = (G + G.T) / 2
    R = R / np.linalg.norm(R, 2)
    return R


def full_vector(x_even):
    """Even-block unit vector -> full vector (index n + N)."""
    N = len(x_even) - 1
    s2 = arb(2).sqrt()
    half = [x_even[n] / s2 for n in range(1, N + 1)]
    return list(reversed(half)) + [x_even[0]] + half


def ground(cutoff, N):
    key = ("gs", cutoff, N)
    if key not in _CACHE:
        parts = parts_for(cutoff, N)
        E, Om = ccm.parity_blocks(None, N, parts["total"])
        res = ck.lowest_certified(E)
        n = E.nrows()
        nrm = sum((res["x"][i, 0] ** 2 for i in range(n)), arb(0)).sqrt()
        x = [res["x"][i, 0] / nrm for i in range(n)]
        ro = ck.lowest_certified(Om)
        _CACHE[key] = (x, res["mu"], res["lowest"], ro["mu"], ro["lowest"])
    return _CACHE[key]


def direction_tables(parts, direction: str):
    """Table set of the derivative D of the matrix in e, for the linear,
    parity-respecting directions."""
    if direction.startswith("p") and direction[1:].isdigit():
        return parts[direction]                 # -W_p
    if direction == "arch":
        return parts["arch"]                    # -W_R
    if direction == "pole":
        return parts["pole"]                    # +W02
    if direction.startswith("comp"):
        t = composite_tables(parts, int(direction[4:]))
        # tau - e * W_k : derivative is -W_k; the tables hold +psin/+pdiag, which
        # _entry_tables subtracts, so the assembled matrix is already -W_k
        return t
    raise ValueError(direction)


def negatives(cutoff, N, direction, e: Fraction):
    """Certified (negative even, negative odd) of the perturbed matrix, or
    (total, None) for a full-matrix direction."""
    prec = PREC
    while True:
        with ccm.working_precision(prec):
            parts = parts_for(cutoff, N) if prec == PREC else ck.zeta_parts(Fraction(cutoff), N)
            tot = parts["total"]
            ea = arb(e.numerator) / e.denominator
            if direction.startswith("rnd") or direction == "ident":
                T = ck.full_from_tables(tot)
                n = T.nrows()
                if direction == "ident":
                    M = arb_mat([[T[i, j] + (ea if i == j else 0) for j in range(n)] for i in range(n)])
                else:
                    R = random_matrix(n, int(direction[3:]))
                    M = arb_mat([[T[i, j] + ea * arb(float(R[i, j])) for j in range(n)] for i in range(n)])
                k = ck.inertia(M, 0)
                res = (k, None)
            else:
                if direction in ("pos2", "cc2"):
                    new = prime2_tables(tot["L"], N, ea, direction[:-1] if direction == "pos2" else "cc", cutoff)
                    new.update({"L": tot["L"], "N": N, "u": tot["u"], "v": tot["v"]})
                    tab = combine([(tot, arb(1)), (parts["p2"], arb(-1)), (new, arb(1))])
                else:
                    tab = combine([(tot, arb(1)), (direction_tables(parts, direction), ea)])
                E, Om = ccm.parity_blocks(None, N, tab)
                res = (ck.inertia(E, 0), ck.inertia(Om, 0))
        if res[0] is not None and (res[1] is not None or direction.startswith("rnd") or direction == "ident"):
            return res
        if prec >= 8192:
            raise ValueError("inertia undecided")
        prec *= 2


def is_negative(cutoff, N, direction, e):
    a, b = negatives(cutoff, N, direction, e)
    return (a + (b or 0)) > 0, (a, b)


def frac10(x: float) -> Fraction:
    return Fraction(10 ** (-x)).limit_denominator(10 ** 170)


def threshold_job(job):
    cutoff, N, direction, sign = job
    path = JOBS / ("thr_c%d_N%d_%s_%s.json" % (cutoff, N, direction, "plus" if sign > 0 else "minus"))
    if path.exists():
        return json.loads(path.read_text())
    t0 = time.time()
    lo, hi = 1.0, float(K_MAX)       # negative at 10^-lo, positive at 10^-hi
    neg_lo, cnt_lo = is_negative(cutoff, N, direction, sign * frac10(lo))
    neg_hi, _ = is_negative(cutoff, N, direction, sign * frac10(hi))
    out = {"cutoff": cutoff, "N": N, "direction": direction, "sign": sign}
    if not neg_lo or neg_hi:
        out["problem"] = "no bracket: negative at 1e-1: %s, at 1e-%d: %s" % (neg_lo, K_MAX, neg_hi)
        out["threshold"] = None
    else:
        counts = cnt_lo
        evals = 2
        while hi - lo > LOG_TOL:
            mid = (lo + hi) / 2 if hi - lo < 2 else float(round((lo + hi) / 2))
            neg, cnt = is_negative(cutoff, N, direction, sign * frac10(mid))
            evals += 1
            if neg:
                lo, counts = mid, cnt
            else:
                hi = mid
        x = (lo + hi) / 2
        out.update({"threshold": 10 ** (-x), "log10_bracket": [-lo, -hi],
                    "negative_counts_just_above": list(counts), "evaluations": evals})
    out["seconds"] = round(time.time() - t0, 1)
    path.write_text(json.dumps(out, indent=1))
    return out


def slope_job(job):
    """First-order data for one direction: s = <xi, D xi>, ||D||."""
    cutoff, N, direction = job
    path = JOBS / ("slope_c%d_N%d_%s.json" % (cutoff, N, direction))
    if path.exists():
        return json.loads(path.read_text())
    with ccm.working_precision(PREC):
        parts = parts_for(cutoff, N)
        tot = parts["total"]
        x, lam, proved, lam_odd, proved_odd = ground(cutoff, N)
        xf = full_vector(x)
        if direction == "ident":
            s, norm = arb(1), 1.0
        elif direction.startswith("rnd"):
            R = random_matrix(2 * N + 1, int(direction[3:]))
            n = 2 * N + 1
            Rx = [sum((arb(float(R[i, j])) * xf[j] for j in range(n)), arb(0)) for i in range(n)]
            s = sum((xf[i] * Rx[i] for i in range(n)), arb(0))
            norm = 1.0
        elif direction in ("pos2", "cc2"):
            h = arb(10) ** (-100)
            mode = "pos" if direction == "pos2" else "cc"
            vals = []
            for hh in (h, -h):
                new = prime2_tables(tot["L"], N, hh, mode, cutoff)
                new.update({"L": tot["L"], "N": N, "u": tot["u"], "v": tot["v"]})
                E = ck.block_from_tables(new, "even")
                vals.append(ck.rayleigh_form(E, x))
            s = (vals[0] - vals[1]) / (2 * h)
            # norm of the derivative matrix (float, finite difference at 1e-7)
            mats = []
            for hh in (1e-7, -1e-7):
                new = prime2_tables(tot["L"], N, arb(hh), mode, cutoff)
                new.update({"L": tot["L"], "N": N, "u": tot["u"], "v": tot["v"]})
                F = ck.full_from_tables(new)
                mats.append(np.array([[float(F[i, j].mid()) for j in range(2 * N + 1)] for i in range(2 * N + 1)]))
            norm = float(np.linalg.norm((mats[0] - mats[1]) / 2e-7, 2))
        else:
            tab = direction_tables(parts, direction)
            E = ck.block_from_tables(tab, "even")
            s = ck.rayleigh_form(E, x)
            F = ck.full_from_tables(tab)
            A = np.array([[float(F[i, j].mid()) for j in range(2 * N + 1)] for i in range(2 * N + 1)])
            norm = float(np.linalg.norm(A, 2))
        sf = float(s.mid())
        lamf = float(lam.mid())
        out = {"cutoff": cutoff, "N": N, "direction": direction,
               "lambda_min": lam.mid().str(12, radius=False), "lambda_min_proved_lowest": proved,
               "lowest_odd": lam_odd.mid().str(8, radius=False),
               "s": s.mid().str(10, radius=False), "s_float": sf, "operator_norm": norm,
               "alignment_s_over_norm": sf / norm if norm else None,
               "predicted_threshold": lamf / abs(sf) if sf != 0 else None,
               "predicted_sign_of_e": (-1 if sf > 0 else 1)}
    path.write_text(json.dumps(out, indent=1))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=2)
    a = ap.parse_args()
    JOBS.mkdir(parents=True, exist_ok=True)
    cases = {(8, 60): ["p2", "p3", "p5", "p7"],
             (13, 80): ["p2", "p3", "p5", "p7", "p11", "arch", "pole", "ident",
                        "rnd1", "rnd2", "rnd3", "rnd4", "rnd5", "comp6", "comp10", "comp12",
                        "pos2", "cc2"],
             (13, 160): ["p2", "arch", "pole", "rnd1"],
             (20, 120): ["p2", "p3", "p5", "p7", "p11", "p13", "p17", "p19"],
             (3, 80): ["p2", "cc2", "pos2", "arch", "pole"],
             (3, 240): ["cc2"]}
    sjobs = [(c, N, d) for (c, N), ds in cases.items() for d in ds]
    tjobs = [(c, N, d, sg) for (c, N), ds in cases.items() for d in ds for sg in (1, -1)]
    result = {"slopes": [], "thresholds": []}
    with ProcessPoolExecutor(max_workers=min(a.workers, 5)) as ex:
        futs = [ex.submit(slope_job, j) for j in sjobs]
        for f in as_completed(futs):
            r = f.result()
            result["slopes"].append(r)
            print("slope", r["cutoff"], r["N"], r["direction"], "s=%.4g" % r["s_float"],
                  "norm=%.3g" % r["operator_norm"], "predicted threshold %.4g" % (r["predicted_threshold"] or 0),
                  flush=True)
        futs = [ex.submit(threshold_job, j) for j in tjobs]
        for f in as_completed(futs):
            try:
                r = f.result()
            except Exception as exc:
                print("FAILED", repr(exc), flush=True)
                continue
            result["thresholds"].append(r)
            print("threshold", r["cutoff"], r["N"], r["direction"], "+" if r["sign"] > 0 else "-",
                  r.get("threshold"), r.get("negative_counts_just_above"), r.get("problem", ""),
                  "%ss" % r["seconds"], flush=True)
            (OUT / "controls.json").write_text(json.dumps(result, indent=1))
    result["slopes"].sort(key=lambda r: (r["cutoff"], r["N"], r["direction"]))
    result["thresholds"].sort(key=lambda r: (r["cutoff"], r["N"], r["direction"], -r["sign"]))
    (OUT / "controls.json").write_text(json.dumps(result, indent=1))


if __name__ == "__main__":
    main()
