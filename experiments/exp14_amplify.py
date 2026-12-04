"""Experiment 14, step 6: why c* depends on delta: a first-order law and its test.

Designed fake of exp14_synth.py: two neighbouring zeros ga, gb of the genuine L-function are
replaced by the quadruple at g = gamma - i delta, gamma = (ga + gb)/2.  Expanding in delta,

    E'(delta) = P0 - 4 delta^2 [ e' e'^T + (e e''^T + e'' e^T)/2 ] + O(delta^4),
    P0 = E - 2 e(ga) e(ga)^T - 2 e(gb) e(gb)^T + 4 e(gamma) e(gamma)^T   (positive: double zero)

(e = evaluation vector at gamma, ' = d/d gamma).  Keeping the leading term, E'(delta) has a
negative eigenvalue iff 4 delta^2 A > 1, A(c) = e'^T P0^{-1} e'   (same for the odd block).  So

    delta*(c) = 1 / (2 sqrt(max(A_even, A_odd)))                               (first-order law)

is the smallest distance from the line that the cut-off c can feel at height gamma.  If the
ground state psi of P0 (eigenvalue eps0) dominates A:

    delta*(c) ~ sqrt(eps0) / (2 |psihat'(gamma)|)                               (ground-state form)

This script computes A, eps0, psihat'(gamma) on a grid of cut-offs for the pairs used in
exp14_synth.py and compares delta*(c*) with the delta for which c* was measured there.
Numerical (approximate solves at 2 x the working precision of the sign tests), not certified.

    PYTHONPATH=src ./.venv/bin/python experiments/exp14_amplify.py --q 7 --N 120

Output: results/exp14/amplify_q{q}_N{N}.json
"""
from __future__ import annotations

import argparse
import json
import time
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
from pathlib import Path

from flint import acb, arb, arb_mat

from zv import ccm
from zv import ccm_general as cg
from zv import ccm_family as cf

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "exp14"
ZEROS = OUT / "zeros"
WORKERS = min(7, int(__import__("os").environ.get("EXP14_WORKERS", "7")))   # never more than 7


def lg(x):
    return float((abs(arb(x).mid()).log() / arb(10).log()).mid())


def one(args):
    q, k, j, cs, N = args
    c = Fraction(cs)
    spec = cf.family_spec(q, k, "0")
    zs = json.loads((ZEROS / ("fam%d_%d_t0.json" % (q, k))).read_text())["online"]
    prec = 512
    while prec < 100 * float(c) / q + 256:
        prec *= 2
    t0 = time.time()
    ga = cg.refine_online_zero(spec, zs[j], prec)
    gb = cg.refine_online_zero(spec, zs[j + 1], prec)
    with ccm.working_precision(prec):
        tab = cg.general_tables(spec, c, N)
        E, Om = ccm.parity_blocks(None, N, tab)
        L = tab["L"]
        gm = (ga + gb) / 2
        h = arb(2) ** (-(prec // 3))
        ea, oa = cf.parity_vectors(L, N, ga)
        eb, ob = cf.parity_vectors(L, N, gb)
        em, om = cf.parity_vectors(L, N, gm)
        eh, oh = cf.parity_vectors(L, N, acb(gm, h))
        out = {"q": q, "j": j, "gamma": float(gm.mid()), "cutoff": cs, "cutoff_float": float(c),
               "N": N, "prec_bits": prec}
        for name, M, va, vb, vm, vh in (("even", E, ea, eb, em, eh), ("odd", Om, oa, ob, om, oh)):
            n = M.nrows()
            va = [x.real for x in va]
            vb = [x.real for x in vb]
            vm = [x.real for x in vm]
            dv = [x.imag / h for x in vh]             # e'(gamma) by a complex step
            P0 = arb_mat([[(M[a, b] - 2 * va[a] * va[b] - 2 * vb[a] * vb[b]
                            + 4 * vm[a] * vm[b]).mid() for b in range(n)] for a in range(n)])
            rhs = arb_mat(n, 1, [x.mid() for x in dv])
            sol = P0.solve(rhs, algorithm="approx")
            A = sum((dv[a] * sol[a, 0] for a in range(n)), arb(0))
            mu, r, x = cf.near_zero_eigen(P0)
            xx = sum((x[a, 0] * x[a, 0] for a in range(n)), arb(0))
            dpsi = sum((x[a, 0] * dv[a] for a in range(n)), arb(0)) / xx.sqrt()
            psi = sum((x[a, 0] * vm[a] for a in range(n)), arb(0)) / xx.sqrt()
            # eigenvalue of the genuine block for comparison
            mu0, r0, x0 = cf.near_zero_eigen(arb_mat([[M[a, b].mid() for b in range(n)]
                                                      for a in range(n)]))
            out[name] = {"log10_A": lg(A), "log10_eps0_P0": lg(mu),
                         "log10_eps0_genuine": lg(mu0),
                         "log10_abs_dpsi": lg(dpsi), "log10_abs_psi_at_gamma": lg(psi),
                         "log10_delta_star_first_order": -0.5 * lg(4 * A),
                         "log10_delta_star_ground_state": 0.5 * lg(mu) - lg(2 * dpsi)}
        out["log10_delta_star"] = min(out["even"]["log10_delta_star_first_order"],
                                      out["odd"]["log10_delta_star_first_order"])
        out["seconds"] = round(time.time() - t0, 1)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--q", type=int, default=7)
    ap.add_argument("--N", type=int, default=120)
    args = ap.parse_args()
    q, N = args.q, args.N
    k = {7: 1, 11: 1, 13: 2}[q]
    syn = json.loads((OUT / "synth_all.json").read_text())
    jobs = []
    for r in syn:
        if r.get("base", "q%d" % r["q"]) != "q%d" % q or r["N"] != N or r["c_neg"] is None:
            continue
        jobs.append((q, k, r["j"], r["c_neg"], N))
    # plus a regular grid of cut-offs for each pair (the landscape A(c))
    for j in sorted({r["j"] for r in syn if r.get("base", "q%d" % r["q"]) == "q%d" % q
                     and r["N"] == N}):
        for cc in range(6, 91, 6):
            jobs.append((q, k, j, str(cc), N))
    t0 = time.time()
    with ProcessPoolExecutor(max_workers=WORKERS) as ex:
        res = list(ex.map(one, jobs, chunksize=2))
    by = {(r["j"], r["cutoff"]): r for r in res}
    rows = []
    for r in syn:
        if r.get("base", "q%d" % r["q"]) != "q%d" % q or r["N"] != N or r["c_neg"] is None:
            continue
        a = by[(r["j"], r["c_neg"])]
        import math
        rows.append({"gamma": r["gamma"], "delta": r["delta"], "c_star": r["c_neg_float"],
                     "log10_delta": math.log10(r["delta"]),
                     "log10_delta_star_first_order_at_c_star": a["log10_delta_star"],
                     "log10_delta_star_ground_state_even": a["even"]["log10_delta_star_ground_state"],
                     "log10_A_even": a["even"]["log10_A"], "log10_A_odd": a["odd"]["log10_A"],
                     "log10_eps0_P0_even": a["even"]["log10_eps0_P0"],
                     "log10_eps0_genuine_even": a["even"]["log10_eps0_genuine"]})
    rows.sort(key=lambda r: (r["gamma"], -r["delta"]))
    (OUT / ("amplify_q%d_N%d.json" % (q, N))).write_text(
        json.dumps({"thresholds": rows, "grid": [r for r in res if "/" not in r["cutoff"]
                                                 and float(r["cutoff_float"]).is_integer()
                                                 and int(r["cutoff_float"]) % 6 == 0],
                    "seconds": round(time.time() - t0, 1)}, indent=1))
    print("gamma    delta     c*      lg delta  lg delta*(1st order)  lg delta*(ground state)")
    for r in rows:
        print("%7.3f  %-8g %7.3f  %7.3f   %7.3f               %7.3f"
              % (r["gamma"], r["delta"], r["c_star"], r["log10_delta"],
                 r["log10_delta_star_first_order_at_c_star"],
                 r["log10_delta_star_ground_state_even"]))


if __name__ == "__main__":
    main()
