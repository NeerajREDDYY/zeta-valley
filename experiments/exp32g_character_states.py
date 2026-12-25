"""Experiment 32, part 7: lowest states of a few relatives of zeta with ALL coefficients kept.

    PYTHONPATH=src:experiments ./.venv/bin/python experiments/exp32g_character_states.py

The stored states of experiment 30 keep the ring values only up to x = 1.6, too short to see the places
with no weight (exp32f).  This script recomputes the lowest state for five small cases with matrix 320 and
keeps ln|xi_j / xi_0| for every j.  Small jobs (below 1 GB, one at a time).
Output: results/exp32/char_states/<id>.json  (same field names as experiment 30, so exp32f can read them)
"""
import json
import math
import time
from fractions import Fraction

from flint import acb_mat, arb, arb_mat

import exp30_runs as e30
from zv import RESULTS
from zv import ccm
from zv import ccm_general as cg

OUT = RESULTS / "exp32" / "char_states"
OUT.mkdir(parents=True, exist_ok=True)
N = 320
CASES = [e30.case("F", "chi3", "chi3", 18, N, q=3), e30.case("F", "chi4", "chi4", 24, N, q=4),
         e30.case("F", "chi5", "chi5", 30, N, q=5), e30.case("F", "chi4", "chi4", 32, N, q=4),
         e30.case("F", "dh", "dh", 20, N, q=5)]

for case_ in CASES:
    path = OUT / (case_["id"] + ".json")
    if path.exists() and "ring_sign_xi" in json.loads(path.read_text())["states"][0]:
        print(case_["id"], "kept", flush=True)
        continue
    t0 = time.time()
    spec = e30.build_spec(case_)
    c = Fraction(case_["cutoff"])
    out = dict(case_)
    out.update({"parity": spec.parity, "pole": spec.pole, "description": spec.description})
    with ccm.working_precision(case_["prec"]):
        tab = cg.general_tables(spec, c, N)
        out["L"] = e30.sstr(tab["L"], 40)
        E, Om = ccm.parity_blocks(None, N, tab)
        Emid, Omid = cg._mid_mat(E), cg._mid_mat(Om)
        vals, R = acb_mat(Emid).eig(right=True, algorithm="approx")
        order = sorted(range(N + 1), key=lambda i: cg._SortKey(vals[i].real.mid()))
        ev_e = [arb(vals[i].real.mid()) for i in order]
        ev_o, _ = cg._approx_spectrum(Omid)
        out["n_negative_even"] = sum(1 for v in ev_e if v < 0)
        out["lowest_is_even"] = bool(ev_e[0] < ev_o[0])
        x0 = arb_mat(N + 1, 1, [R[r, order[0]].real.mid() for r in range(N + 1)])
        x, xx, mu, r, steps = cg._polish(E, Emid, x0)
        nrm = xx.sqrt()
        sqrt2 = arb(2).sqrt()
        xi0 = x[0, 0] / nrm
        xi = [xi0] + [x[k, 0] / (nrm * sqrt2) for k in range(1, N + 1)]
        lnr, sgn = [], []
        for j in range(N + 1):
            rj = xi[j] / xi0
            lnr.append(None if rj == 0 else float(abs(rj).log().mid()))
            sgn.append(0 if rj == 0 else (1 if rj > 0 else -1))      # sign of xi_j / xi_0 itself (second pass, for the sharper locator)
        out["states"] = [{"labels": ["lowest"], "mu": e30.sstr(mu, 30), "residual_log10": e30.log10abs(r) if not (r == 0) else None,
                          "ring_ln_abs_F_over_F0": lnr, "ring_sign_xi": sgn}]
    out["seconds"] = time.time() - t0
    path.write_text(json.dumps(out, indent=1))
    print("%s: lowest eigenvalue %s, negative even eigenvalues %d, %.0f s" % (case_["id"], out["states"][0]["mu"][:12],
                                                                         out["n_negative_even"], out["seconds"]), flush=True)
