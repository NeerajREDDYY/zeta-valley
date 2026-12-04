"""Experiment 14, step 5: "designed fakes" on the zero side.

The Weil-form matrix is a sum over the zeros (results/exp4/NOTES.md section 2.3).  Take the
matrix of the GENUINE L-function L(s, chi_R) (all zeros on the line) and move ONE pair of
neighbouring zeros 1/2 + i ga, 1/2 + i gb off the line by hand: replace them (and their mirror
images) by the quadruple 1/2 +- delta +- i gamma, gamma = (ga + gb)/2:

    E' = E - 2 e(ga) e(ga)^T - 2 e(gb) e(gb)^T + 4 Re( e(g) e(g)^T ),   g = gamma - i delta

(same for the odd block; zv.ccm_family.moved_pair_blocks).  This is not the form of a Dirichlet
series, but it is the form of a zero set with exactly one off-line quadruple at a height gamma
and a distance delta from the line that we choose.  It isolates the question: how does the
critical cut-off c* depend on gamma and on delta?

Every sign is certified (LDL^T inertia in ball arithmetic); the zeros ga, gb are certified
enclosures (sign change of the Hardy function in ball arithmetic) at the working precision.

    PYTHONPATH=src ./.venv/bin/python experiments/exp14_synth.py --q 7 --N 120 \
        --heights 20 31.6 50 85 113 150 200 --deltas 1 0.3 0.1 0.01 0.001 1e-6

Cache: results/exp14/synth/q{q}_j{j}_d{delta}_N{N}.json; summary synth_all.json / .csv
"""
from __future__ import annotations

import argparse
import csv
import json
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from fractions import Fraction
from pathlib import Path

from flint import acb, arb

from zv import ccm
from zv import ccm_general as cg
from zv import ccm_family as cf

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "exp14"
SYN = OUT / "synth"
ZEROS = OUT / "zeros"
WORKERS = min(7, int(__import__("os").environ.get("EXP14_WORKERS", "7")))   # never more than 7
MAX_PREC = 16384
K_OF_Q = {7: 1, 11: 1, 13: 2}
# other genuine L-functions as base (zeros located in Experiment 4, read only)
EXP4 = {"chi3": ([1, -1, 0], 1, 3), "chi4": ([1, 0, -1, 0], 1, 4), "chi5": ([1, -1, -1, 1, 0], 0, 5)}


def base_of(q, base):
    """(spec, list of zeros on the line as floats, tag) of the genuine L-function used as base."""
    if base:
        vals, a, qq = EXP4[base]
        spec = cg.character_spec(base, vals, a, qq)
        zs = json.loads((ROOT / "results" / "exp4" / "zeros" / (base + ".json")).read_text())["online"]
        return spec, zs, base
    k = K_OF_Q[q]
    spec = cf.family_spec(q, k, "0")
    zs = json.loads((ZEROS / ("fam%d_%d_t0.json" % (q, k))).read_text())["online"]
    return spec, zs, "q%d" % q


def start_prec(c, q):
    p = 256
    while p < 40 * float(c) / q + 64:
        p *= 2
    return p


def job(args):
    q, j, delta_s, N, cmax, base = args
    spec, zs, tag = base_of(q, base)
    q = spec.conductor
    key = "%s_j%d_d%s_N%d" % (tag, j, delta_s.replace("/", "_"), N)
    path = SYN / (key + ".json")
    if path.exists():
        old = json.loads(path.read_text())
        if old.get("done") and old.get("cmax", 0) >= cmax:
            return old
    ua, ub = zs[j], zs[j + 1]
    delta = Fraction(delta_s)
    zcache = {}
    evals = {}
    t0 = time.time()

    def zeros_at(prec):
        if prec not in zcache:
            zcache[prec] = (cg.refine_online_zero(spec, ua, prec),
                            cg.refine_online_zero(spec, ub, prec))
        return zcache[prec]

    def sign(c):
        if c not in evals:
            prec = start_prec(c, q)
            while True:
                ga, gb = zeros_at(prec)
                with ccm.working_precision(prec):
                    tab = cg.general_tables(spec, c, N)
                    g = acb((ga + gb) / 2, -arb(delta.numerator) / delta.denominator)
                    E, Om = cf.moved_pair_blocks(tab, N, ga, gb, g)
                    ne = cg.inertia_below(E, arb(0))
                    no = cg.inertia_below(Om, arb(0))
                if ne is not None and no is not None:
                    break
                if prec >= MAX_PREC:
                    raise ValueError("inertia undecided at c = %s up to %d bits" % (c, prec))
                prec *= 2
            evals[c] = {"c": str(c), "c_float": float(c), "neg_even": ne, "neg_odd": no,
                        "prec_bits": prec}
        e = evals[c]
        return e["neg_even"] + e["neg_odd"] > 0

    note = ""
    try:
        lo, hi, note = cf.bisect_threshold(sign, Fraction(5, 2), cmax)
    except ValueError as exc:
        lo = hi = None
        note = "stopped: " + str(exc)[:200]
    out = {"key": key, "base": tag, "q": q, "j": j, "ga": ua, "gb": ub, "gamma": 0.5 * (ua + ub),
           "gap": ub - ua, "delta": float(delta), "delta_str": delta_s, "N": N, "cmax": cmax,
           "done": True, "note": note,
           "c_pos": str(lo) if lo is not None else None,
           "c_neg": str(hi) if hi is not None else None,
           "c_pos_float": float(lo) if lo is not None else None,
           "c_neg_float": float(hi) if hi is not None else None,
           "first_negative_block": None,
           "evaluations": sorted(evals.values(), key=lambda e: e["c_float"]),
           "seconds": round(time.time() - t0, 1)}
    if hi is not None:
        e = evals[hi]
        out["first_negative_block"] = ("even" if e["neg_even"] and not e["neg_odd"] else
                                       "odd" if e["neg_odd"] and not e["neg_even"] else "both")
    path.write_text(json.dumps(out, indent=1))
    return out


def summarise():
    rows = []
    for path in sorted(SYN.glob("*.json")):
        r = json.loads(path.read_text())
        r["n_evaluations"] = len(r.pop("evaluations"))
        rows.append(r)
    (OUT / "synth_all.json").write_text(json.dumps(rows, indent=1))
    with open(OUT / "synth_all.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["base", "q", "j", "ga", "gb", "gamma", "gap", "delta", "N", "c_pos", "c_neg",
                    "first_negative_block", "note"])
        for r in rows:
            w.writerow([r.get("base", "q%d" % r["q"]), r["q"], r["j"], r["ga"], r["gb"], r["gamma"], r["gap"], r["delta_str"],
                        r["N"], r["c_pos_float"], r["c_neg_float"], r["first_negative_block"],
                        r["note"]])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--q", type=int, default=7)
    ap.add_argument("--N", type=int, nargs="+", default=[120])
    ap.add_argument("--heights", type=float, nargs="+", default=[])
    ap.add_argument("--js", type=int, nargs="*", default=[])
    ap.add_argument("--deltas", nargs="+", default=["1/2"])
    ap.add_argument("--cmax", type=float, default=150.0)
    ap.add_argument("--base", default=None, choices=sorted(EXP4),
                    help="a character of Experiment 4 as base instead of the q of --q")
    args = ap.parse_args()
    SYN.mkdir(parents=True, exist_ok=True)
    q = args.q
    _, zs, _ = base_of(q, args.base)
    js = list(args.js)
    for h in args.heights:
        js.append(min(range(len(zs) - 1), key=lambda i: abs(0.5 * (zs[i] + zs[i + 1]) - h)))
    jobs = [(q, j, d, N, args.cmax, args.base) for N in args.N for j in js for d in args.deltas]
    t0 = time.time()
    with ProcessPoolExecutor(max_workers=WORKERS) as ex:
        futs = [ex.submit(job, a) for a in jobs]
        for fut in as_completed(futs):
            try:
                r = fut.result()
            except Exception as exc:
                print("FAILED", repr(exc)[:300], flush=True)
                continue
            print("%s gamma=%8.3f gap=%.3f delta=%-8s N=%d  c* in (%s, %s]  %s %s %.0fs"
                  % (r["base"], r["gamma"], r["gap"], r["delta_str"], r["N"], r["c_pos_float"],
                     r["c_neg_float"], r["first_negative_block"], r["note"], r["seconds"]),
                  flush=True)
    summarise()
    print("total %.0f s" % (time.time() - t0))


if __name__ == "__main__":
    main()
