"""Experiment 14, step 7: which zero carries the negative eigenvalue?

The Weil-form matrix is a sum over the zeros.  For a vector x of the even (odd) block with
transform xhat(g) = x . e(g)   (e = evaluation vector, zv.ccm_family.parity_vectors):

    x^T M x = sum over zeros on the line  2 xhat(gamma)^2                     (>= 0)
            + sum over off-line quadruples 4 Re( xhat(gamma - i delta)^2 )    (either sign)

Take x = the eigenvector of the negative eigenvalue lambda at a cut-off slightly above c*
(factor --factor, default 1.02).  Then

    lambda |x|^2 = P + sum_j N_j ,   P >= 0 ,   N_j = 4 Re( xhat(g_j)^2 )

so the quadruples with N_j < 0 are the ones that produce the negative eigenvalue, and
sum_j N_j <= lambda |x|^2 must hold when ALL off-line zeros are in the list.  If the located
off-line zeros give a sum that is NOT below lambda |x|^2, some zero that was not located (above
the height T of the zero search) must be responsible.

Certified: the eigenvalue enclosure [mu - r, mu + r] (Rayleigh quotient and residual in ball
arithmetic).  Numerical: the off-line zeros (double-precision Newton limits), hence the N_j.

    PYTHONPATH=src ./.venv/bin/python experiments/exp14_blame.py --q 7 --k 1 --ts inf 1 m1/50

Output: results/exp14/blame/{spec}_N{N}.json, results/exp14/blame_all.json
"""
from __future__ import annotations

import argparse
import json
import time
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
from pathlib import Path

from flint import acb, arb

from zv import ccm
from zv import ccm_general as cg
from zv import ccm_family as cf

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "exp14"
WORKERS = min(7, int(__import__("os").environ.get("EXP14_WORKERS", "7")))   # never more than 7


def lg(x):
    x = abs(arb(x).mid())
    return float((x.log() / arb(10).log()).mid()) if x > 0 else float("-inf")


def most_negative(M):
    """(mu, r, x) for the most negative eigenvalue of M, or None when M has no negative
    eigenvalue (or nothing could be decided at this precision).  The eigenvalue is bracketed
    with certified inertia counts on a logarithmic scale (the eigenvalue of M closest to 0 is
    often a POSITIVE one, much smaller in size than the negative one), then inverse iteration
    with that shift and a certified Rayleigh enclosure."""
    n0 = cg.inertia_below(M, arb(0))
    if not n0:
        return None

    def count(e10):                       # eigenvalues below -10^e10
        for wig in (0.0, 0.013, -0.017):
            c = cg.inertia_below(M, -(arb(10) ** arb(e10 + wig)))
            if c is not None:
                return c
        return None
    hi = 2.0
    while True:
        c = count(hi)
        if c is None:
            return None
        if c == 0:
            break
        hi += 4
        if hi > 40:
            return None
    lo = hi - 8
    while True:
        c = count(lo)
        if c is None:
            return None
        if c >= 1:
            break
        hi, lo = lo, lo - 8
        if lo < -5000:
            return None
    while hi - lo > 0.02:
        mid = 0.5 * (lo + hi)
        c = count(mid)
        if c is None:
            return None
        if c >= 1:
            lo = mid
        else:
            hi = mid
    mu, r, x = cf.near_zero_eigen(M, steps=5, shift=-(arb(10) ** arb(0.5 * (lo + hi))))
    if not (mu + r) < 0:
        return None
    return mu, r, x


def one(args):
    q, k, t, N, factor = args
    if t == "dh":                      # Davenport-Heilbronn (zeros of Experiment 4, read only)
        spec = cg.davenport_heilbronn_spec()
        q = 5
        zfile = ROOT / "results" / "exp4" / "zeros" / "dh.json"
    else:
        spec = cf.family_spec(q, k, t)
        zfile = OUT / "zeros" / ("fam%d_%d_t%s.json" % (q, k, cf.tkey(t)))
    cst = json.loads((OUT / "cstar" / ("%s_N%d.json" % (spec.name, N))).read_text())
    if cst["c_neg"] is None:
        return None
    zs = json.loads(zfile.read_text())
    off = zs["offline"]
    t0 = time.time()
    cneg = Fraction(cst["c_neg"])
    c = Fraction(int(round(float(cneg) * factor * 64)), 64)
    if c <= cneg:
        c = cneg
    prec = 256
    while prec < 60 * float(c) / q + 128:
        prec *= 2
    res = None
    while prec <= 16384:
        with ccm.working_precision(prec):
            tab = cg.general_tables(spec, c, N)
            E, Om = ccm.parity_blocks(None, N, tab)
            L = tab["L"]
            found = []
            for name, M in (("even", E), ("odd", Om)):
                got = most_negative(M)
                if got is not None:
                    found.append((name,) + got)
            if not found:
                ok = False
            else:
                ok = True
                rows_blocks = []
                for name, mu, r, x in found:
                    n = x.nrows()
                    xx = sum((x[a, 0] * x[a, 0] for a in range(n)), arb(0))
                    rows = []
                    tot = arb(0)
                    for b, g in off:
                        ev, od = cf.parity_vectors(L, N, acb(g, -(b - 0.5)))
                        v = ev if name == "even" else od
                        xh = sum((v[a] * x[a, 0] for a in range(n)), acb(0))
                        Nj = 4 * (xh * xh).real / xx
                        tot += Nj
                        rows.append({"beta": b, "gamma": g, "delta": b - 0.5,
                                     "N_j_over_abs_lambda": float((Nj / abs(mu)).mid()),
                                     "log10_abs_N_j": lg(Nj), "sign": "-" if Nj < 0 else "+"})
                    rows_blocks.append({"block": name, "lambda": mu.str(8),
                                        "lambda_radius_log10": lg(r) if r > 0 else None,
                                        "log10_abs_lambda": lg(mu),
                                        "sum_N_j_over_abs_lambda": float((tot / abs(mu)).mid()),
                                        "P_over_abs_lambda": float(((mu - tot) / abs(mu)).mid()),
                                        "consistent_sum_below_lambda": bool(tot < mu),
                                        "zeros": rows})
                res = {"spec": spec.name, "q": q, "k": k, "t": t, "N": N, "c_star": cst["c_neg_float"],
                       "cutoff": str(c), "cutoff_float": float(c), "prec_bits": prec,
                       "T_zeros": zs["T"], "n_offline": len(off), "blocks": rows_blocks,
                       "seconds": round(time.time() - t0, 1)}
        if ok:
            break
        prec *= 2
    if res is None:
        res = {"spec": spec.name, "q": q, "k": k, "t": t, "N": N, "failed": True}
    (OUT / "blame").mkdir(exist_ok=True)
    res["factor"] = factor
    suffix = "" if abs(factor - 1.02) < 1e-12 else "_f%g" % factor
    (OUT / "blame" / ("%s_N%d%s.json" % (spec.name, N, suffix))).write_text(json.dumps(res, indent=1))
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--q", type=int, default=7)
    ap.add_argument("--k", type=int, default=1)
    ap.add_argument("--ts", nargs="+", required=True)
    ap.add_argument("--N", type=int, default=240)
    ap.add_argument("--factor", type=float, default=1.02)
    args = ap.parse_args()
    ts = [t if t == "dh" else t.replace("m", "-") for t in args.ts]
    jobs = [(args.q, args.k, t, args.N, args.factor) for t in ts]
    with ProcessPoolExecutor(max_workers=WORKERS) as ex:
        for r in ex.map(one, jobs):
            if r is None:
                continue
            if r.get("failed"):
                print("%s: no negative eigenvalue isolated" % r["spec"], flush=True)
                continue
            for b in r["blocks"]:
                zr = sorted(b["zeros"], key=lambda z: z["N_j_over_abs_lambda"])[:3]
                print("%-18s N=%d c=%.3f (c*=%.3f) %-4s lambda=%s  sum N_j/|lambda| = %.4g  P/|lambda| = %.4g  %s"
                      % (r["spec"], r["N"], r["cutoff_float"], r["c_star"], b["block"], b["lambda"],
                         b["sum_N_j_over_abs_lambda"], b["P_over_abs_lambda"],
                         "; ".join("%.3f+%.2fi: %.3g" % (z["beta"], z["gamma"], z["N_j_over_abs_lambda"])
                                   for z in zr)), flush=True)
    allr = [json.loads(p.read_text()) for p in sorted((OUT / "blame").glob("*.json"))]
    (OUT / "blame_all.json").write_text(json.dumps(allr, indent=1))


if __name__ == "__main__":
    main()
