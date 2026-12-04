"""Experiment 14, step 3: the critical cut-off c*(t, N).

c*(t, N) = the smallest cut-off c at which the (2N+1) x (2N+1) Weil-form matrix of f_t has a
negative eigenvalue.  Every sign is certified: the numbers of negative eigenvalues of the even
and of the odd block are the numbers of negative pivots of LDL^T in ball arithmetic
(zv.ccm_family.sign_test; precision doubled until no pivot ball contains 0).

Search for one (t, N):
  1. upward scan on a geometric grid of cut-offs (ratio RATIO) from C_START until the first
     certified negative eigenvalue, at most up to c_max;
  2. bisection between the last positive and the first negative grid point down to a
     relative width REL (cut-offs are exact dyadic rationals).
The result is a bracket (c_pos, c_neg]: positive definite at c_pos, a negative eigenvalue at
c_neg.  Remarks:
  * "negative at (c, N)" implies "negative at (c, N') for all N' >= N" (nested bases);
  * for N = infinity negativity at c implies negativity at every larger c (a function supported
    in a shorter interval is also a test function for the longer one, and the form does not
    change); at finite N the bases for different c are not nested, so this is not automatic:
    the scan records every sign so that a positive value above a negative one would be seen;
  * "positive at (c, N)" says nothing about larger N.

    PYTHONPATH=src ./.venv/bin/python experiments/exp14_cstar.py --q 7 --k 1 --N 120 240 \
        [--only REGEX] [--cmax 200] [--ts t1 t2 ...]

Cache: results/exp14/cstar/{spec}_N{N}.json (all evaluations).  Summary:
results/exp14/cstar_q{q}_k{k}.json / .csv.
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import os
import re
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from fractions import Fraction
from pathlib import Path

from zv import ccm_general as cg
from zv import ccm_family as cf

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "exp14"
CST = OUT / "cstar"
WORKERS = 7
RATIO = 1.06
C_START = Fraction(5, 2)
REL = float(os.environ.get("EXP14_REL", "2e-4"))          # relative width of the final bracket
# first precision tried: PRECFACTOR * c/q + 64 bits, rounded up (to a power of two for the
# default factor 40, to a multiple of 64 otherwise); doubled until the inertia is decided
PRECFACTOR = float(os.environ.get("EXP14_PRECFACTOR", "40"))
MAX_PREC = 32768


def make_spec(name: str):
    """'fam{q}_{k}_t{key}' handled by (q, k, t) below; 'dh' = Davenport-Heilbronn."""
    if name == "dh":
        return cg.davenport_heilbronn_spec()
    raise ValueError(name)


def start_prec(c: Fraction, q: int) -> int:
    need = PRECFACTOR * float(c) / q + 64
    if PRECFACTOR != 40:
        return max(256, 64 * int(math.ceil(need / 64)))
    p = 256
    while p < need:
        p *= 2
    return p


def dyadic(x: float, bits: int = 10) -> Fraction:
    return Fraction(int(round(x * 2 ** bits)), 2 ** bits)


def find_cstar(q, k, t, N, cmax, cstart=None, special=None):
    spec = make_spec(special) if special else cf.family_spec(q, k, t)
    key = "%s_N%d" % (spec.name, N)
    path = CST / (key + ".json")
    evals = {}
    if path.exists():
        old = json.loads(path.read_text())
        evals = {Fraction(e["c"]): e for e in old["evaluations"]}
        if old.get("done") and old.get("cmax", 0) >= cmax:
            return old
    t0 = time.time()

    def sign(c: Fraction):
        if c not in evals:
            s0 = time.time()
            r = cf.sign_test(spec, c, N, prec=start_prec(c, q), max_prec=MAX_PREC)
            evals[c] = {"c": str(c), "c_float": float(c), "neg_even": r["neg_even"],
                        "neg_odd": r["neg_odd"], "prec_bits": r["prec_bits"],
                        "seconds": round(time.time() - s0, 1)}
        e = evals[c]
        return e["neg_even"] + e["neg_odd"] > 0

    def save(done, bracket=None, note=""):
        ev = sorted(evals.values(), key=lambda e: e["c_float"])
        neg_seen = False
        nonmono = []
        for e in ev:
            neg = e["neg_even"] + e["neg_odd"] > 0
            if neg:
                neg_seen = True
            elif neg_seen:
                nonmono.append(e["c"])
        out = {"key": key, "spec": spec.name, "q": q, "k": k, "t": t, "N": N, "cmax": cmax,
               "done": done, "note": note,
               "c_pos": str(bracket[0]) if bracket else None,
               "c_neg": str(bracket[1]) if bracket else None,
               "c_pos_float": float(bracket[0]) if bracket else None,
               "c_neg_float": float(bracket[1]) if bracket else None,
               "first_negative_block": None, "positive_above_a_negative": nonmono,
               "evaluations": ev, "seconds": round(time.time() - t0, 1)}
        if bracket:
            e = evals[bracket[1]]
            out["first_negative_block"] = ("even" if e["neg_even"] and not e["neg_odd"] else
                                           "odd" if e["neg_odd"] and not e["neg_even"] else "both")
            out["neg_counts_at_c_neg"] = [e["neg_even"], e["neg_odd"]]
        path.write_text(json.dumps(out, indent=1))
        return out

    # 1. upward scan
    c = Fraction(cstart) if cstart else C_START
    known = sorted(evals)
    lo = hi = None
    try:
        while True:
            if sign(c):
                hi = c
                break
            lo = c
            nxt = dyadic(float(c) * RATIO, 2)
            if nxt <= c:
                nxt = c + Fraction(1, 4)
            if nxt > cmax:
                break
            c = nxt
        if hi is None:
            return save(True, None, "no negative eigenvalue up to c = %s" % lo)
        if lo is None:
            return save(True, None, "negative already at the first cut-off %s" % hi)
        # 2. bisection
        bits = 4
        while float(hi - lo) > REL * float(hi):
            mid = (lo + hi) / 2
            mid = dyadic(float(mid), bits)
            while not (lo < mid < hi):
                bits += 2
                mid = dyadic(float((lo + hi) / 2), bits)
            if sign(mid):
                hi = mid
            else:
                lo = mid
            save(False, (lo, hi))
        return save(True, (lo, hi))
    except ValueError as exc:
        return save(True, (lo, hi) if lo is not None and hi is not None else None,
                    "stopped: " + str(exc)[:200])


def job(args):
    return find_cstar(*args)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--q", type=int, default=7)
    ap.add_argument("--k", type=int, default=1)
    ap.add_argument("--N", type=int, nargs="+", default=[120])
    ap.add_argument("--ts", nargs="+", default=None)
    ap.add_argument("--only", default=None)
    ap.add_argument("--cmax", type=float, default=150.0)
    ap.add_argument("--cstart", default=None)
    ap.add_argument("--dh", action="store_true", help="Davenport-Heilbronn (q = 5) instead")
    ap.add_argument("--workers", type=int, default=WORKERS)
    args = ap.parse_args()
    CST.mkdir(parents=True, exist_ok=True)
    q, k = args.q, args.k
    if args.dh:
        jobs = [(5, 0, "dh", N, args.cmax, args.cstart, "dh") for N in args.N]
    else:
        if args.ts:
            ts = [t.replace("m", "-") for t in args.ts]   # "m1/50" = -1/50
        else:
            zs = json.loads((OUT / ("zeros_summary_q%d_k%d.json" % (q, k))).read_text())
            ts = [r["t"] for r in zs]
        if args.only:
            ts = [t for t in ts if re.fullmatch(args.only, t)]
        jobs = [(q, k, t, N, args.cmax, args.cstart, None) for N in args.N for t in ts]
    t0 = time.time()
    with ProcessPoolExecutor(max_workers=min(args.workers, WORKERS)) as ex:
        futs = {ex.submit(job, j): j for j in jobs}
        for fut in as_completed(futs):
            j = futs[fut]
            try:
                r = fut.result()
            except Exception as exc:
                print("FAILED", j, repr(exc)[:300], flush=True)
                continue
            print("%-22s N=%4d  c* in (%s, %s]  first block %s  evals %d  %s  %.0f s"
                  % (r["spec"], r["N"], r["c_pos_float"], r["c_neg_float"],
                     r["first_negative_block"], len(r["evaluations"]), r["note"],
                     r["seconds"]), flush=True)
    summarise()
    print("total %.0f s" % (time.time() - t0))


def summarise():
    rows = []
    for path in sorted(CST.glob("*.json")):
        r = json.loads(path.read_text())
        rows.append({kk: r.get(kk) for kk in ("spec", "q", "k", "t", "N", "cmax", "done", "note",
                                               "c_pos", "c_neg", "c_pos_float", "c_neg_float",
                                               "first_negative_block", "neg_counts_at_c_neg",
                                               "positive_above_a_negative")}
                    | {"n_evaluations": len(r["evaluations"]),
                       "max_prec_bits": max(e["prec_bits"] for e in r["evaluations"]),
                       "largest_c_tested": max(e["c_float"] for e in r["evaluations"])})
    (OUT / "cstar_all.json").write_text(json.dumps(rows, indent=1))
    with open(OUT / "cstar_all.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["spec", "q", "k", "t", "N", "c_pos", "c_neg", "first_negative_block",
                    "largest_c_tested", "max_prec_bits", "note"])
        for r in rows:
            w.writerow([r["spec"], r["q"], r["k"], r["t"], r["N"], r["c_pos_float"],
                        r["c_neg_float"], r["first_negative_block"], r["largest_c_tested"],
                        r["max_prec_bits"], r["note"]])


if __name__ == "__main__":
    main()
