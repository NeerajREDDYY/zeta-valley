"""Experiment 14: independent checks.

  1. The construction code applied to q = 5 (odd complex pair of order 4, no real odd
     character) must reproduce the Davenport-Heilbronn coefficients (1, kappa, -kappa, -1, 0)
     of zv.ccm_general.dh_kappa (closed form).
  2. Zero side.  For t in a list: the parity blocks E, O of the Weil-form matrix (N = 6,
     cut-offs 13 and 40) against the sums over the true zeros located by exp14_zeros.py,
         E = sum_{zeros, Re g > 0} 2 e(g) e(g)^T  (+ mean-density tail),   O likewise,
     (e, o = evaluation vectors zv.ccm_family.parity_vectors; an off-line quadruple enters with
     g and conj g).  The same sums with the off-line zeros left out show the sensitivity.
     This validates each assembled matrix as a whole (coefficients, conductor, archimedean
     term, off-line zeros) to about 1e-5 (limited by the truncation of the zero sum).
  3. Sign test against the full certified eigenvalue: for a few (t, c) the inertia counts of
     zv.ccm_family.sign_test and the certified lowest eigenvalue of
     zv.ccm_general.run_general_adaptive must agree in sign.

    PYTHONPATH=src ./.venv/bin/python experiments/exp14_checks.py

Output: results/exp14/checks.json
"""
from __future__ import annotations

import json
import math
from fractions import Fraction
from pathlib import Path

from flint import acb, arb

from zv import ccm
from zv import ccm_general as cg
from zv import ccm_family as cf

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "exp14"
ZEROS = OUT / "zeros"


def check_dh():
    with ccm.working_precision(256):
        # mod 5 has no real odd character, so family_base refuses; the same formulas inline:
        chi = cf.character_values(5, 1)
        tanphi = (-cf.root_number(5, 1).arg() / 2).tan()
        b = [chi[n].real - tanphi * chi[n].imag for n in range(5)]
        b[0], b[4] = arb(1), arb(0)
        kap = cg.dh_kappa()
        want = [arb(1), kap, -kap, arb(-1), arb(0)]
        return {"b_q5": [x.str(30, radius=False) for x in b],
                "kappa_closed_form": kap.str(30, radius=False),
                "max_abs_diff_upper": max(float(abs(x - y).abs_upper()) for x, y in zip(b, want))}


def zero_side(q, k, t, cutoffs=("13", "40"), N=6):
    d = json.loads((ZEROS / ("fam%d_%d_t%s.json" % (q, k, cf.tkey(t)))).read_text())
    spec = cf.family_spec(q, k, t)
    T = d["T"]
    on = d["online"]
    off = d["offline"]
    res = {"t": t, "T": T, "n_online": len(on), "n_offline_pairs": len(off), "by_cutoff": []}
    for cs in cutoffs:
        with ccm.working_precision(200):
            tab = cg.general_tables(spec, Fraction(cs), N)
            E, Om = ccm.parity_blocks(None, N, tab)
            L = tab["L"]
            Lf = float(L.mid())
            lam = 0.0
            for kk, wt in tab["weights"]:
                if kk == int(cs):
                    lam = float(wt.mid())
            Ef = [[float(E[n, m].mid()) for m in range(N + 1)] for n in range(N + 1)]
            Of = [[float(Om[n, m].mid()) for m in range(N)] for n in range(N)]
        SE = [[0.0] * (N + 1) for _ in range(N + 1)]
        SO = [[0.0] * N for _ in range(N)]
        SE_on = [[0.0] * (N + 1) for _ in range(N + 1)]
        with ccm.working_precision(64):
            for g in on:
                ev, od = cf.parity_vectors(L, N, arb(g))
                ev = [float(x.real.mid()) for x in ev]
                od = [float(x.real.mid()) for x in od]
                for n in range(N + 1):
                    for m in range(N + 1):
                        SE[n][m] += 2 * ev[n] * ev[m]
                for n in range(N):
                    for m in range(N):
                        SO[n][m] += 2 * od[n] * od[m]
            for n in range(N + 1):
                SE_on[n] = list(SE[n])
            for re_, im_ in off:
                ev, od = cf.parity_vectors(L, N, acb(im_, -(re_ - 0.5)))
                for n in range(N + 1):
                    for m in range(N + 1):
                        SE[n][m] += 4 * float((ev[n] * ev[m]).real.mid())
                for n in range(N):
                    for m in range(N):
                        SO[n][m] += 4 * float((od[n] * od[m]).real.mid())
        tail = (4 / Lf) * (math.log(q * T / (2 * math.pi)) + 1
                           + lam / math.sqrt(float(cs))) / (2 * math.pi * T)

        def fac(n, m):
            return 1.0 if (n == 0 and m == 0) else (math.sqrt(2) if (n == 0 or m == 0) else 2.0)
        wE = max(abs(Ef[n][m] - SE[n][m] - fac(n, m) * tail)
                 for n in range(N + 1) for m in range(N + 1))
        wE_on = max(abs(Ef[n][m] - SE_on[n][m] - fac(n, m) * tail)
                    for n in range(N + 1) for m in range(N + 1))
        wO = max(abs(Of[n][m] - SO[n][m]) for n in range(N) for m in range(N))
        res["by_cutoff"].append({"cutoff": cs, "tail_estimate": tail,
                                 "max_abs_diff_even_block": wE,
                                 "max_abs_diff_odd_block": wO,
                                 "max_abs_diff_even_block_offline_zeros_omitted": wE_on})
    return res


def sign_vs_eigen(q, k, t, cs, N=60):
    spec = cf.family_spec(q, k, t)
    c = Fraction(cs)
    st = cf.sign_test(spec, c, N, 256)
    res, _ = cg.run_general_adaptive(spec, c, N, 256)
    with ccm.working_precision(res["prec_bits"]):
        eps = res["eps"]
        sgn = 1 if eps > 0 else (-1 if eps < 0 else 0)
        return {"t": t, "cutoff": cs, "N": N, "inertia_neg_even": st["neg_even"],
                "inertia_neg_odd": st["neg_odd"], "lowest_eigenvalue": eps.str(8),
                "agree": (sgn < 0) == (st["neg_even"] + st["neg_odd"] > 0)}


def main():
    out = {"dh_from_construction": check_dh()}
    print("1.", out["dh_from_construction"], flush=True)
    out["zero_side"] = []
    for t in ("0", "1", "inf", "1/10", "-1/10", "-3/10"):
        r = zero_side(7, 1, t)
        out["zero_side"].append(r)
        for b in r["by_cutoff"]:
            print("2. t=%-6s cutoff %s: even %.2e odd %.2e | off-line omitted: %.2e (pairs %d)"
                  % (t, b["cutoff"], b["max_abs_diff_even_block"], b["max_abs_diff_odd_block"],
                     b["max_abs_diff_even_block_offline_zeros_omitted"], r["n_offline_pairs"]),
                  flush=True)
    out["sign_vs_eigen"] = []
    for t, cs in (("inf", "12"), ("inf", "14"), ("1", "50"), ("1", "56"), ("-1/10", "24"),
                  ("-1/10", "26"), ("0", "40"), ("-3/5", "5/2"), ("-3/5", "3")):
        r = sign_vs_eigen(7, 1, t, cs)
        out["sign_vs_eigen"].append(r)
        print("3.", r, flush=True)
    (OUT / "checks.json").write_text(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
