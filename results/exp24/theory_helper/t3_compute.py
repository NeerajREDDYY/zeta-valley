"""T3: the prolate guess of Connes-Consani-Moscovici, computed independently of the Weil matrix.

For cut-off c (lambda = sqrt c, gamma = 2 pi c):
  y_0, y_4 = ps_0, ps_4 (z = x/lambda in [0, 1]);  h = a4 y_4 + a0 y_0 with zero integral on [-1, 1].
  m(w)  = int_0^1 h z^(w-1) dz                      (Mellin transform of the truncated function)
  A(t)  = zeta(w) lambda^w m(w), w = 1/2 + i t      (Mellin transform of E(h) over all u > 0)
  B(t)  = int_{1/lambda}^{lambda} E(h)(u) u^(i t) du/u      (the CCM guess k_lambda: window only)
        = lambda^w H_c(w) m(w) - lambda^(-w) sum_m q_m / (2m + w),
          H_c(w) = sum_{n<c} n^(-w),  q_m = p_m sum_{n<c} (n/c)^(2m),  h = sum_m p_m z^(2m).
Also the single-function ratios m_n(w) / (Hermite value), n = 0, 4.
Output: t3_c{c}.json (numbers as strings with 50 digits; logs of magnitudes as floats).

    python t3_compute.py 5 8 13 20          (T3_SUB=1 python t3_compute.py 100 200  for ring modes only)
"""
import json
import math
import sys
from concurrent.futures import ProcessPoolExecutor

sys.path.insert(0, "results/exp24/theory_helper")
from flint import acb, arb, ctx

import prolate as P

HERE = "results/exp24/theory_helper"
import os

SUB = int(os.environ.get("T3_SUB", "4"))   # t-grid: t = 2 pi j / (SUB L); ring modes are j = 0, SUB, 2 SUB, ...
SMAX = 16.0      # up to t = SMAX * c


def s50(x):
    return x.str(50, radius=False)


def one(c):
    S = P.setup(c, verbose=False)
    gamma = S["gamma"]
    lam = arb(c).sqrt()
    L = arb(c).log()
    E0, E4 = S["0"], S["4"]
    # zero integral over [-1, 1]: integral of y_n is sqrt(2) d_0
    a4, a0 = E0["d"][0], -E4["d"][0]
    dn = [P.mid(a4 * x + a0 * y) for x, y in zip(E4["dn"], E0["dn"])]
    p = [P.mid(a4 * x + a0 * y) for x, y in zip(E4["p"], E0["p"])]
    J = len(p)
    # q_m = p_m sum_{n<c} (n/c)^(2m)
    r2 = [(arb(n) / c) ** 2 for n in range(1, c)]
    pw = [arb(1)] * (c - 1)
    q = []
    for m in range(J):
        q.append(P.mid(p[m] * sum(pw, arb(0))))
        pw = [P.mid(x * y) for x, y in zip(pw, r2)]
    # finite-Fourier eigenvalues (leakage)
    out = {"c": c, "L": s50(L), "dps": S["dps"], "sub": SUB,
           "chi0": s50(E0["chi"]), "chi4": s50(E4["chi"]),
           "res": [E0["res"], E4["res"]],
           "delta0": s50(1 - lam * arb(2).sqrt() * E0["d"][0] / E0["p"][0]),
           "delta4": s50(1 - lam * arb(2).sqrt() * E4["d"][0] / E4["p"][0]),
           "y0_at_1": s50(P.eval_series(E0["p"], arb(1)) / E0["p"][0]),
           "y4_at_1": s50(P.eval_series(E4["p"], arb(1)) / E4["p"][0]),
           "h_at_0": s50(p[0]), "h_at_1": s50(P.eval_series(p, arb(1))),
           "rows": []}
    jmax = int(SMAX * c * float(L) / (2 * math.pi) * SUB)
    half = arb(1) / 2
    for j in range(0, jmax + 1):
        t = 2 * arb.pi() * j / (SUB * L)
        w = acb(half, t)
        m0 = P.mellin_legendre(E0["dn"], w)
        m4 = P.mellin_legendre(E4["dn"], w)
        m = a4 * m4 + a0 * m0
        lw = (w * lam.log()).exp()
        A = w.zeta() * lw * m
        H = acb(0)
        for n in range(1, c):
            H += (-w * arb(n).log()).exp()
        refl = acb(0)
        for mm in range(J):
            refl += q[mm] / (w + 2 * mm)
        B1 = lw * H * m
        B2 = refl / lw
        B = B1 - B2
        # Hermite reference values for the single functions, up to constants:
        #   n = 0: (2/gamma)^(w/2) Gamma(w/2);  n = 4: the same times (4 w (w-1) + 3)
        g0 = ((w / 2) * (2 / gamma).log()).exp() * (w / 2).gamma()
        R0 = m0 / g0
        R4 = m4 / (g0 * (4 * w * (w - 1) + 3))
        out["rows"].append({
            "j": j, "t": float(t),
            "A_re": s50(A.real), "A_im": s50(A.imag),
            "B_re": s50(B.real), "B_im": s50(B.imag),
            "B1_re": s50(B1.real), "B2_re": s50(B2.real),
            "R0_re": s50(R0.real), "R0_im": s50(R0.imag),
            "R4_re": s50(R4.real), "R4_im": s50(R4.imag),
            "m_re": s50(m.real), "m_im": s50(m.imag),
        })
    json.dump(out, open(HERE + "/t3_c%d.json" % c, "w"))
    return c, len(out["rows"])


if __name__ == "__main__":
    cs = [int(x) for x in sys.argv[1:]]
    with ProcessPoolExecutor(len(cs)) as pool:
        for c, n in pool.map(one, cs):
            print("c = %d done, %d heights" % (c, n), flush=True)
