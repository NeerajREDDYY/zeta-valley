"""Experiment 17, small side check: the window of Durmagambetov's preprint
(Preprints.org 202611.2692, abstract only read): support a = 1.3, which is
cut-off c = exp(2a) = exp(2.6) = 13.4637... in our convention if his window
is [-a, a] for the test function's autocorrelation half-length (NOT verified:
the full text was not available).  His abstract: lowest eigenvalue between
4.9999e-62 and 8.2191e-62; the n = 2 weight pinned from above to 6.6e-61; the
n = 13 weight only to 9.4e-12.

We compute at c = exp(2.6): lambda_min, the slopes s_p = <xi, W_p xi>, the
first-order thresholds lambda_min/s_p (relative change of ln p) and the
same in units of the weight w_n = Lambda(n) n^(-1/2), and check the sign of
the perturbed matrix just below and just above the predicted threshold
(certified inertia).

    PYTHONPATH=src ./.venv/bin/python experiments/exp17_durm.py
"""
from __future__ import annotations

import json
from fractions import Fraction
from pathlib import Path

import mpmath as mp
from flint import arb

from zv import ccm
from zv import ccm_checks as ck

OUT = Path(__file__).resolve().parents[1] / "results" / "exp17"


def combine(tot, part, e):
    """Tables of tau + e * (term of `part` with its sign in tau)."""
    new = dict(tot)
    for key in ("alpha", "gamma", "beta", "psin", "pdiag"):
        new[key] = [a + e * b for a, b in zip(tot[key], part[key])]
    return new


def main():
    mp.mp.dps = 60
    c = Fraction(mp.nstr(mp.exp(mp.mpf("2.6")), 45))
    out = {"cutoff": float(c), "cutoff_definition": "exp(2.6), rounded to 45 digits", "rows": []}
    for N in (120, 240):
        with ccm.working_precision(1024):
            parts = ck.zeta_parts(c, N)
            tot = parts["total"]
            E = ck.block_from_tables(tot, "even")
            Om = ck.block_from_tables(tot, "odd")
            res = ck.lowest_certified(E)
            odd = ck.lowest_certified(Om)
            x = res["x"]
            if not isinstance(x, list):
                x = [x[i, 0] for i in range(x.nrows())]
            lam = res["mu"]
            row = {"N": N, "lambda_min": lam.mid().str(12, radius=False), "proved_lowest_even": res["lowest"],
                   "lowest_odd": odd["mu"].mid().str(8, radius=False), "primes": {}}
            for p in (2, 3, 13):
                Ep = ck.block_from_tables(parts["p%d" % p], "even")       # matrix of -W_p
                s = -ck.rayleigh_form(Ep, x)                               # s_p = <xi, W_p xi>
                thr = lam / s
                w1 = arb(p).log() / arb(p).sqrt()                          # weight of n = p
                info = {"s_p": s.mid().str(8, radius=False),
                        "threshold_relative": thr.mid().str(6, radius=False),
                        "threshold_in_units_of_the_weight_of_n=p": (thr * w1).mid().str(6, radius=False),
                        "signs": {}}
                # tau - e W_p = tau + e * part  (part = -W_p)
                for name, fac in (("0.98 x predicted", "0.98"), ("1.02 x predicted", "1.02"),
                                  ("0.5 x predicted", "0.5"), ("2 x predicted", "2")):
                    e = arb(thr.mid()) * arb(fac)
                    tab = combine(tot, parts["p%d" % p], e)
                    Ee = ck.block_from_tables(tab, "even")
                    Oe = ck.block_from_tables(tab, "odd")
                    info["signs"][name] = [ck.inertia(Ee, 0), ck.inertia(Oe, 0)]
                row["primes"][str(p)] = info
            out["rows"].append(row)
            print(json.dumps(row, indent=1), flush=True)
    (OUT / "durmagambetov_window.json").write_text(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
