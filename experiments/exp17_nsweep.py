"""Experiment 17, part 1: dependence of the Weil-form matrix on its size N.

Three modes, all cached one JSON per run in results/exp17/runs/:

  sweep    lowest eigenvalue of the even and of the odd parity block at given
           (input, cut-off, N): approximate inverse iteration, rigorous
           Rayleigh quotient and residual, and (unless --nocert) an LDL^T
           inertia certificate in ball arithmetic that the value is the
           smallest eigenvalue of the block.
  cstar    for each N: the cut-off c*(N) at which the lowest even eigenvalue
           changes sign (regula falsi on certified signs of the eigenvalue
           closest to zero; exact rational cut-offs with denominator 2^16).
  inertia  certified numbers of negative eigenvalues of both blocks.

    PYTHONPATH=src ./.venv/bin/python experiments/exp17_nsweep.py sweep --spec dh \
        --cutoffs 30 61/2 --Ns 60 120 240 480 960 --workers 3
    ... cstar --spec dh --Ns 60 120 240 --lo 61/2 --hi 123/4
    ... inertia --spec dh --cutoffs 100 200 --Ns 120 240 480

Inputs: zeta, chi3, chi4, chi5 (real primitive characters), dh
(Davenport-Heilbronn).  Nothing in src/zv/ccm.py or ccm_general.py is changed.
"""
from __future__ import annotations

import argparse
import json
import math
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from fractions import Fraction
from pathlib import Path

from flint import arb

from zv import ccm
from zv import ccm_general as cg
from zv import ccm_checks as ck

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "exp17"
RUNS = OUT / "runs"
MAX_WORKERS = 5
MAX_PREC = 16384


def make_spec(name: str) -> cg.LSpec:
    if name == "zeta":
        return cg.zeta_spec()
    if name == "chi3":
        return cg.character_spec("chi3", [1, -1, 0], 1, 3)
    if name == "chi4":
        return cg.character_spec("chi4", [1, 0, -1, 0], 1, 4)
    if name == "chi5":
        return cg.character_spec("chi5", [1, -1, -1, 1, 0], 0, 5)
    if name == "dh":
        return cg.davenport_heilbronn_spec()
    raise ValueError(name)


CONDUCTOR = {"zeta": 1, "chi3": 3, "chi4": 4, "chi5": 5, "dh": 5}


def start_prec(name: str, cutoff: Fraction) -> int:
    """Digits of the small eigenvalue are at most about 5.4 c/q; the Rayleigh
    quotient needs that many digits plus a margin, the LDL^T more."""
    digits = 5.4 * float(cutoff) / CONDUCTOR[name]
    bits = 3.33 * (1.5 * digits + 30)
    return max(256, 64 * math.ceil(bits / 64))


def ckey(c: Fraction) -> str:
    return str(c).replace("/", "_")


def _s(x, digits=15):
    return arb(x).mid().str(digits, radius=False)


def _block_result(M, certify: bool):
    res = ck.lowest_certified(M, certify=certify)
    return {"eigenvalue": _s(res["mu"]), "residual": res["r"].str(3, radius=False),
            "sign": res["sign"], "proved_lowest": res["lowest"],
            "eigenvalues_below_sigma": res["below_sigma"], "solves": res["solves"]}


def sweep_job(job):
    name, cs, N, certify, even_only = job
    cutoff = Fraction(cs)
    path = RUNS / ("sweep_%s_c%s_N%d.json" % (name, ckey(cutoff), N))
    if path.exists():
        old = json.loads(path.read_text())
        if (old.get("certified") or not certify) and (even_only or old.get("odd") is not None):
            return old
    spec = make_spec(name)
    prec = start_prec(name, cutoff)
    t0 = time.time()
    attempts = []
    while True:
        with ccm.working_precision(prec):
            tab, E, Om = ck.blocks(spec, cutoff, N)
            ev = _block_result(E, certify)
            od = None if even_only else _block_result(Om, certify)
        ok = ev["sign"] != 0 and (od is None or od["sign"] != 0)
        if certify:
            ok = ok and ev["proved_lowest"] is not None and (od is None or od["proved_lowest"] is not None)
        attempts.append([prec, "ok" if ok else "undecided"])
        if ok or prec >= MAX_PREC:
            break
        prec *= 2
    out = {"mode": "sweep", "spec": name, "cutoff": str(cutoff), "cutoff_float": float(cutoff),
           "N": N, "matrix_size": 2 * N + 1, "prec_bits": prec, "attempts": attempts,
           "even": ev, "odd": od, "certified": bool(certify and ok),
           "seconds": round(time.time() - t0, 1)}
    path.write_text(json.dumps(out, indent=1))
    return out


def even_sign(name: str, cutoff: Fraction, N: int):
    """Sign and value of the even eigenvalue closest to zero (Rayleigh
    quotient with rigorous residual; no inertia certificate)."""
    spec = make_spec(name)
    prec = start_prec(name, cutoff)
    while True:
        with ccm.working_precision(prec):
            tab, E, Om = ck.blocks(spec, cutoff, N)
            mu, r, x, solves = ck.closest_eigen(E)
            sign = 1 if (mu - r > 0) else (-1 if (mu + r < 0) else 0)
            val = float(mu.mid())
        if sign != 0 or prec >= MAX_PREC:
            return sign, val, prec
        prec *= 2


def cstar_job(job):
    name, N, lo_s, hi_s, tol = job
    path = RUNS / ("cstar_%s_N%d.json" % (name, N))
    if path.exists():
        return json.loads(path.read_text())
    t0 = time.time()
    lo, hi = Fraction(lo_s), Fraction(hi_s)
    evals = []

    def f(c):
        s, v, p = even_sign(name, c, N)
        evals.append({"cutoff": str(c), "cutoff_float": float(c), "sign": s, "eigenvalue": v, "prec_bits": p})
        return s, v

    slo, vlo = f(lo)
    shi, vhi = f(hi)
    # widen the bracket if needed (positive at lo, negative at hi)
    while slo <= 0 and lo > 20:
        hi, shi, vhi = lo, slo, vlo
        lo = lo - Fraction(1, 2)
        slo, vlo = f(lo)
    while shi >= 0 and hi < 40:
        lo, slo, vlo = hi, shi, vhi
        hi = hi + Fraction(1, 2)
        shi, vhi = f(hi)
    if not (slo > 0 and shi < 0):
        out = {"mode": "cstar", "spec": name, "N": N, "problem": "no bracket", "evaluations": evals}
        path.write_text(json.dumps(out, indent=1))
        return out
    side = 0
    flo, fhi = vlo, vhi
    while float(hi - lo) > tol:
        # regula falsi with the Illinois modification
        cf = (float(lo) * fhi - float(hi) * flo) / (fhi - flo)
        c = Fraction(round(cf * 65536), 65536)
        if not (lo < c < hi):
            c = (lo + hi) / 2
        s, v = f(c)
        if s > 0:
            lo, vlo, flo = c, v, v
            if side == 1:
                fhi = fhi / 2
            side = 1
        elif s < 0:
            hi, vhi, fhi = c, v, v
            if side == -1:
                flo = flo / 2
            side = -1
        else:
            break
    out = {"mode": "cstar", "spec": name, "N": N, "c_pos": str(lo), "c_neg": str(hi),
           "c_pos_float": float(lo), "c_neg_float": float(hi),
           "eigenvalue_at_c_pos": vlo, "eigenvalue_at_c_neg": vhi,
           "cstar_estimate": (float(lo) * vhi - float(hi) * vlo) / (vhi - vlo),
           "evaluations": evals, "seconds": round(time.time() - t0, 1),
           "note": "signs are certified for an eigenvalue of the even block (Rayleigh quotient "
                   "and residual); negative at c_neg is rigorous for this N and all larger N; "
                   "positive definiteness at c_pos is certified separately by a sweep run"}
    path.write_text(json.dumps(out, indent=1))
    return out


def inertia_job(job):
    name, cs, N = job
    cutoff = Fraction(cs)
    path = RUNS / ("inertia_%s_c%s_N%d.json" % (name, ckey(cutoff), N))
    if path.exists():
        return json.loads(path.read_text())
    spec = make_spec(name)
    prec = start_prec(name, cutoff)
    t0 = time.time()
    attempts = []
    while True:
        with ccm.working_precision(prec):
            tab, E, Om = ck.blocks(spec, cutoff, N)
            ne = ck.inertia(E, 0)
            no = ck.inertia(Om, 0)
        attempts.append([prec, ne, no])
        if (ne is not None and no is not None) or prec >= MAX_PREC:
            break
        prec *= 2
    out = {"mode": "inertia", "spec": name, "cutoff": str(cutoff), "cutoff_float": float(cutoff),
           "N": N, "negative_even": ne, "negative_odd": no, "prec_bits": prec,
           "attempts": attempts, "seconds": round(time.time() - t0, 1)}
    path.write_text(json.dumps(out, indent=1))
    return out


def run(fn, jobs, workers):
    workers = max(1, min(workers, MAX_WORKERS))
    # big jobs first
    with ProcessPoolExecutor(max_workers=workers) as ex:
        futs = {ex.submit(fn, j): j for j in jobs}
        for fut in as_completed(futs):
            j = futs[fut]
            try:
                r = fut.result()
            except Exception as exc:          # keep going, report
                print("FAILED", j, repr(exc), flush=True)
                continue
            if r.get("mode") == "sweep":
                od = r.get("odd") or {"eigenvalue": "nan", "proved_lowest": None}
                print("sweep %s c=%s N=%d: even %s (%s, lowest=%s) odd %s (lowest=%s) %d bits %ss"
                      % (r["spec"], r["cutoff"], r["N"], r["even"]["eigenvalue"][:9] + "e" + r["even"]["eigenvalue"].split("e")[-1],
                         "+-"[r["even"]["sign"] < 0] if r["even"]["sign"] else "?",
                         r["even"]["proved_lowest"], od["eigenvalue"][:6] + "e" + od["eigenvalue"].split("e")[-1],
                         od["proved_lowest"], r["prec_bits"], r["seconds"]), flush=True)
            elif r.get("mode") == "cstar":
                print("cstar %s N=%d: (%s, %s] estimate %s  %ss"
                      % (r["spec"], r["N"], r.get("c_pos_float"), r.get("c_neg_float"),
                         r.get("cstar_estimate"), r.get("seconds")), flush=True)
            else:
                print("inertia %s c=%s N=%d: %s + %s  %d bits %ss"
                      % (r["spec"], r["cutoff"], r["N"], r["negative_even"], r["negative_odd"],
                         r["prec_bits"], r["seconds"]), flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("mode", choices=["sweep", "cstar", "inertia"])
    ap.add_argument("--spec", default="dh")
    ap.add_argument("--cutoffs", nargs="*", default=[])
    ap.add_argument("--Ns", nargs="*", type=int, default=[])
    ap.add_argument("--workers", type=int, default=3)
    ap.add_argument("--nocert", action="store_true")
    ap.add_argument("--evenonly", action="store_true")
    ap.add_argument("--ascending", action="store_true")
    ap.add_argument("--lo", default="61/2")
    ap.add_argument("--hi", default="123/4")
    ap.add_argument("--tol", type=float, default=2e-4)
    a = ap.parse_args()
    RUNS.mkdir(parents=True, exist_ok=True)
    Ns = sorted(a.Ns, reverse=not a.ascending)
    if a.mode == "sweep":
        jobs = [(a.spec, c, N, not a.nocert, a.evenonly) for N in Ns for c in a.cutoffs]
        run(sweep_job, jobs, a.workers)
    elif a.mode == "cstar":
        jobs = [(a.spec, N, a.lo, a.hi, a.tol) for N in Ns]
        run(cstar_job, jobs, a.workers)
    else:
        jobs = [(a.spec, c, N) for N in Ns for c in a.cutoffs]
        run(inertia_job, jobs, a.workers)


if __name__ == "__main__":
    main()
