"""Experiment 17, part 5: numerical checks of the formulas printed in the appendix of the paper.

  1. the general matrix (zv.ccm_general) with the zeta input against the
     zeta-specific code (zv.ccm), entry by entry, at N = 120 (the earlier
     regression used N = 40 and 25);
  2. the identity psi(1/4) + 2 sum_k e^(-c_k L)/c_k + 2 cw(L) = log pi, which
     makes the two closed forms of the archimedean diagonal equal;
  3. the constants of the three displays of CCM between eq. (4.11) and
     Proposition 4.3 (printed form against required form), L = log 13;
  4. closed forms against tanh-sinh quadrature of the defining integral for
     a few entries (zeta, character mod 3, Davenport-Heilbronn).

    PYTHONPATH=src ./.venv/bin/python experiments/exp17_checks.py

Output: results/exp17/checks.json
"""
from __future__ import annotations

import json
from fractions import Fraction
from pathlib import Path

import mpmath as mp
from flint import arb

from zv import ccm
from zv import ccm_general as cg

OUT = Path(__file__).resolve().parents[1] / "results" / "exp17"


def f(x):
    return float(arb(x).abs_upper())


def regression(cutoffs=("13", "27/2", "30"), N=120, prec=600):
    rows = []
    with ccm.working_precision(prec):
        spec = cg.zeta_spec()
        for cs in cutoffs:
            c = Fraction(cs)
            A = ccm.weil_matrix(c, N)
            B = cg.general_matrix(spec, c, N)
            worst = arb(0)
            overlap = True
            for i in range(2 * N + 1):
                for j in range(2 * N + 1):
                    d = abs(A[i, j] - B[i, j])
                    overlap = overlap and bool(A[i, j].overlaps(B[i, j]))
                    if d.abs_upper() > worst.abs_upper():
                        worst = arb(d.abs_upper())
            rows.append({"cutoff": cs, "N": N, "prec_bits": prec, "entries": (2 * N + 1) ** 2,
                         "all_entries_overlap": overlap, "max_abs_difference_upper": f(worst)})
            print("regression c=%s N=%d: overlap %s, max diff <= %.2e" % (cs, N, overlap, f(worst)), flush=True)
    return rows


def identity(cutoffs=("13", "30", "123/4"), prec=600):
    rows = []
    with ccm.working_precision(prec):
        for cs in cutoffs:
            c = Fraction(cs)
            L = ccm._arb_from_fraction(c).log()
            eL2 = (L / 2).exp()
            pi = arb.pi()
            cw = (((eL2 - 1) / (eL2 + 1)).log() / 2 + eL2.atan() - pi / 4
                  + arb.const_euler() / 2 + (8 * pi).log() / 2)
            T = (-L / 2).exp()
            series = T.atan() + T.atanh()          # sum_k e^(-c_k L)/c_k, c_k = 2k + 1/2
            lhs = (arb(1) / 4).digamma() + 2 * series + 2 * cw
            rows.append({"cutoff": cs, "abs_difference_upper": f(lhs - pi.log())})
            print("identity c=%s: |lhs - log pi| <= %.2e" % (cs, f(lhs - pi.log())), flush=True)
    return rows


def ccm_constants(cutoff=13, dps=50):
    mp.mp.dps = dps
    L = mp.log(cutoff)
    rho = lambda x: mp.exp(x / 2) / (mp.exp(x) - mp.exp(-x))
    printed_c = mp.quad(lambda x: (1 - mp.exp(-x / 2)) / (mp.exp(x) - mp.exp(-x)), [0, L])
    required_c = mp.quad(lambda x: (1 - mp.exp(-x / 2)) * rho(x), [0, L])
    w = (mp.euler + mp.log(4 * mp.pi)) / 2 - mp.log((mp.exp(L) + 1) / (mp.exp(L) - 1)) / 2
    eL2 = mp.exp(L / 2)
    closed = (mp.log((eL2 - 1) / (eL2 + 1)) / 2 + mp.atan(eL2) - mp.pi / 4 + mp.euler / 2
              + mp.log(8 * mp.pi) / 2)
    out = {"L": "log %d" % cutoff,
           "c_L_as_printed_integral": mp.nstr(printed_c, 12),
           "c_L_required_by_eq_4_11": mp.nstr(required_c, 12),
           "w_L": mp.nstr(w, 12),
           "printed_closed_form_of_c_plus_w": mp.nstr(closed, 12),
           "required_c_plus_w": mp.nstr(required_c + w, 12),
           "printed_c_plus_w": mp.nstr(printed_c + w, 12),
           "closed_form_minus_required": mp.nstr(closed - required_c - w, 5),
           "closed_form_minus_printed": mp.nstr(closed - printed_c - w, 12)}
    print("CCM constants:", out, flush=True)
    return out


def quadrature(dps=40):
    specs = {"zeta": cg.zeta_spec(),
             "chi3": cg.character_spec("chi3", [1, -1, 0], 1, 3),
             "dh": cg.davenport_heilbronn_spec()}
    entries = [(0, 0), (3, 3), (40, 40), (1, 5), (-17, 30)]
    rows = []
    worst = 0.0
    for name, spec in specs.items():
        for cs in ("13", "123/4"):
            c = Fraction(cs)
            with ccm.working_precision(400):
                tab = cg.general_tables(spec, c, 40)
                for n, m in entries:
                    if n == m:
                        closed = tab["wr_diag"][abs(n)]
                    else:
                        sg = lambda k: -1 if k < 0 else 1
                        closed = (sg(m) * tab["alpha"][abs(m)] - sg(n) * tab["alpha"][abs(n)]) / (n - m)
                    quad = cg.arch_quad_general(spec, c, n, m, dps=dps)
                    with mp.workdps(dps + 30):
                        d = abs(mp.mpf(closed.mid().str(dps + 25, radius=False)) - quad)
                    worst = max(worst, float(d))
                    rows.append({"input": name, "cutoff": cs, "n": n, "m": m, "abs_difference": float(d)})
    print("quadrature: %d entries, max difference %.2e" % (len(rows), worst), flush=True)
    return {"entries": rows, "max_abs_difference": worst, "dps": dps}


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    out = {"regression_general_vs_zeta_code": regression(),
           "identity_between_the_two_diagonal_forms": identity(),
           "ccm_printed_constants": ccm_constants(),
           "closed_form_vs_quadrature": quadrature()}
    (OUT / "checks.json").write_text(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
