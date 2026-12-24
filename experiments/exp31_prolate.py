"""Experiment 31, helper step: the prolate guess ("model B") and the exact delta_4 at new cut-offs.

    PYTHONPATH=src:experiments ./.venv/bin/python experiments/exp31_prolate.py 64 80
    PYTHONPATH=src:experiments ./.venv/bin/python experiments/exp31_prolate.py delta4 9 16 49

The theory helper of experiment 24 (writeup/phase2_theory_factor.md) compared the measured ground
state with the "prolate guess" of Connes, Consani and Moscovici: the function
h = a4 ps_4 + a0 ps_0 (two prolate functions, combined so that the integral of h is zero), summed
over the integers and cut to the window. Its transform on the ring points is called B(t_j) here.
The helper stored B for c = 5 ... 50, 100, 200 in results/exp24/theory_helper/t3_c*.json. This
script computes the same thing for other cut-offs with the helper's own module prolate.py (it is
imported from that folder, read only), and stores only what experiment 31 needs:

    results/exp31/runs/modelB_c<c>.json   ln |B(t_j) / B(0)| and the sign, ring points up to s = t/c = 13
    results/exp31/runs/delta4_exact.json  delta_4 = 1 - |chi_4| (the exact "leakage" of ps_4) per cut-off

The formulas are copied from results/exp24/theory_helper/t3_compute.py.
"""
from __future__ import annotations

import json
import math
import sys
import time

from flint import acb, arb

import exp31_common as ec

sys.path.insert(0, str(ec.HELPER))
import prolate as P  # noqa: E402  (the helper's module)

SMAX = 13.0


def exact_delta4(S, c):
    lam = arb(c).sqrt()
    E4 = S["4"]
    return 1 - lam * arb(2).sqrt() * E4["d"][0] / E4["p"][0]


def store_delta4(c, d4, seconds):
    path = ec.RUNS / "delta4_exact.json"
    tab = json.load(open(path)) if path.exists() else {}
    tab[str(c)] = {"delta4": d4.str(40, radius=False), "ln_delta4": ec.lnf(d4),
                   "ratio_to_large_c_form": math.exp(ec.lnf(d4) - ec.ln_delta4_large_c(c)), "seconds": seconds}
    path.write_text(json.dumps(tab, indent=1, sort_keys=True))


def model_b(c: int):
    t0 = time.time()
    S = P.setup(c, verbose=False)
    lam = arb(c).sqrt()
    L = arb(c).log()
    E0, E4 = S["0"], S["4"]
    a4, a0 = E0["d"][0], -E4["d"][0]
    dn = [P.mid(a4 * x + a0 * y) for x, y in zip(E4["dn"], E0["dn"])]
    p = [P.mid(a4 * x + a0 * y) for x, y in zip(E4["p"], E0["p"])]
    J = len(p)
    r2 = [(arb(n) / c) ** 2 for n in range(1, c)]
    pw = [arb(1)] * (c - 1)
    q = []
    for m in range(J):
        q.append(P.mid(p[m] * sum(pw, arb(0))))
        pw = [P.mid(x * y) for x, y in zip(pw, r2)]
    d4 = exact_delta4(S, c)
    store_delta4(c, d4, time.time() - t0)
    jmax = int(SMAX * c * float(L) / (2 * math.pi))
    half = arb(1) / 2
    lnB, sgn, imag = [], [], []
    B0 = None
    for j in range(0, jmax + 1):
        t = 2 * arb.pi() * j / L
        w = acb(half, t)
        m = P.mellin_legendre(dn, w)
        lw = (w * lam.log()).exp()
        H = acb(0)
        for n in range(1, c):
            H += (-w * arb(n).log()).exp()
        refl = acb(0)
        for mm in range(J):
            refl += q[mm] / (w + 2 * mm)
        B = lw * H * m - refl / lw
        if j == 0:
            B0 = B.real
        ratio = B.real / B0
        lnB.append(ec.lnf(ratio))
        sgn.append(1 if ratio > 0 else -1)
        imag.append(float(abs(B.imag / B.real).mid()))
    out = {"c": c, "dps": S["dps"], "residuals": [S["0"]["res"], S["4"]["res"]],
           "delta4": d4.str(40, radius=False), "ln_abs_B_over_B0": lnB, "sign": sgn,
           "max_abs_imag_over_real_s_below_8": max(v for j, v in enumerate(imag) if 2 * math.pi * j / math.log(c) / c < 8),
           "seconds": time.time() - t0, "peak_memory_gb": ec.peak_gb()}
    (ec.RUNS / ("modelB_c%d.json" % c)).write_text(json.dumps(out))
    print("model B, c = %d: %d ring points, delta_4 = %s, %.0f s, peak %.2f GB" % (
        c, len(lnB), d4.str(12, radius=False), out["seconds"], out["peak_memory_gb"]), flush=True)


def main():
    ec.RUNS.mkdir(parents=True, exist_ok=True)
    args = sys.argv[1:]
    if args and args[0] == "delta4":
        for a in args[1:]:
            c = int(a)
            t0 = time.time()
            S = P.setup(c, verbose=False)
            d4 = exact_delta4(S, c)
            store_delta4(c, d4, time.time() - t0)
            print("delta_4 exact, c = %d: %s (large-c form times %.6f), %.0f s" % (
                c, d4.str(15, radius=False), math.exp(ec.lnf(d4) - ec.ln_delta4_large_c(c)), time.time() - t0), flush=True)
        return
    for a in args:
        model_b(int(a))


if __name__ == "__main__":
    main()
