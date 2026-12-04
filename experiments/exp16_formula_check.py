"""Experiment 16, step 9: independent check of the formulas of the appendix of the paper.

    PYTHONPATH=src:experiments .venv/bin/python experiments/exp16_formula_check.py

The closed form Q(u) (equation (eq:Q) of the paper, derived in experiment 13) is typed in here
again from the paper and compared with
  (1) the general-weight formula of the appendix,
         Q = int_0^inf min(f,1) (1-w)^2 / f^2 df + int_0^(1/2) DJ^2 dk - int_(1/2)^inf DJ^2 dk,
         DJ(k) = J(k+1/2) - J(|k-1/2|),   J(x) = int_0^x (1-w(f))/f df  (= ln^+(x/u) for the sharp cut),
      by numerical quadrature (mpmath, 30 digits);
  (2) for u >= 1, the real-space pair formula  Var R = int (1 - s(d)^2) h(d)^2 dd,
      h(d) = sgn(d)/2 - Si(2 pi u d)/pi,  s(d) = sin(pi d)/(pi d);
  (3) the library function zv.rmt_curve.E_lin_sharp of experiment 13;
  (4) the expansion Q = 1/(6u^2) - 1/(18u^3) + ... and the integral int (1-s^2)/d^2 dd = 2 pi^2/3;
  (5) the numbers of the close-pair correction quoted in the paper: 1 - 1/(6u) and sqrt(1 + c/u).

Output: results/exp16/formula_check.json, formula_check.log (stdout).
"""

from __future__ import annotations

import json

import mpmath as mp
import numpy as np

import exp16_common as c

mp.mp.dps = 30
C_PAIR = -0.0532  # close-pair coefficient of experiment 13 (results/exp13/NOTES.md, section 1.6)


def Q_closed(u):
    """Equation (eq:Q) of the paper."""
    u = mp.mpf(u)
    if u <= 0.5:
        return mp.log(1 / u) + 1 - mp.pi**2 / 6 + 2 * (1 - u) * mp.log(1 - u) + 2 * (1 + u) * mp.log(1 + u) - mp.polylog(2, u**2)
    if u <= 1:
        return (3 - mp.pi**2 / 3 + mp.log(u) - 4 * u - 2 * u * mp.log(u) + mp.log(u) ** 2
                + 2 * (1 + u) * mp.log(1 + u) - 2 * mp.polylog(2, -u))
    ell = mp.log(1 + 1 / u)
    return 1 / u - 2 + 2 * (1 + u) * ell - ell**2 - 2 * mp.polylog(2, 1 / (1 + u))


def m_slope(u):
    return 1 + u**2 if u <= 1 else 2 * u


def Q_general(u):
    """General-weight formula of the appendix, for the sharp cut, by quadrature."""
    u = mp.mpf(u)
    first = (mp.log(1 / u) + 1) if u <= 1 else 1 / u  # int_u^inf min(f,1)/f^2 df

    def J(x):
        return mp.log(x / u) if x > u else mp.mpf(0)

    def DJ2(k):
        return (J(k + mp.mpf(1) / 2) - J(abs(k - mp.mpf(1) / 2))) ** 2

    half = mp.mpf(1) / 2
    brk = sorted({half, abs(u - half), u + half})  # kinks of DJ
    inner_pts = [mp.mpf(0)] + [b for b in brk if b < half] + [half]
    inner = mp.quad(DJ2, inner_pts) if u < 1 else mp.mpf(0)
    outer_pts = [half] + [b for b in brk if b > half] + [u + 2, 10 * (u + 2), mp.inf]
    outer = mp.quad(DJ2, outer_pts)
    return first + inner - outer


def Q_pair(u):
    """2 pi^2 int (1 - s^2) h^2 for u >= 1 (only the pair density enters)."""
    u = mp.mpf(u)

    def f(d):
        h = mp.mpf(1) / 2 - mp.si(2 * mp.pi * u * d) / mp.pi
        return (1 - mp.sinc(mp.pi * d) ** 2) * h**2

    # the integrand is even; h ~ cos(2 pi u d)/(2 pi^2 u d), so cut at D and add the tail of the mean
    D = mp.mpf(400)
    main = 2 * mp.quad(f, mp.linspace(0, 4, 33)) + 2 * mp.quad(f, mp.linspace(4, D, 199))
    tail = 2 * 1 / (8 * mp.pi**4 * u**2 * D)  # int_D^inf <cos^2>/(4 pi^4 u^2 d^2)
    return 2 * mp.pi**2 * (main + tail)


def main():
    from zv import rmt_curve

    res = {"Q": [], "limit": {}, "corrections": []}
    print("    u      Q closed form        Q general formula    difference   E_lin (paper)   E_lin (library)")
    for u in (0.05, 0.1, 0.25, 0.4, 0.5, 0.6, 0.75, 0.9, 1.0, 1.1, 1.5, 2, 3, 4, 8, 16):
        qc, qg = Q_closed(u), Q_general(u)
        e = mp.sqrt(qc / (2 * mp.pi**2)) / m_slope(mp.mpf(u))
        lib = float(np.ravel(rmt_curve.E_lin_sharp(np.array([float(u)])))[0])
        res["Q"].append({"u": u, "Q_closed": float(qc), "Q_general": float(qg), "difference": float(qc - qg),
                         "E_lin": float(e), "E_lin_library": lib})
        print(f"  {u:5.2f}  {mp.nstr(qc, 15):>19s}  {mp.nstr(qg, 15):>19s}  {float(qc - qg):10.1e}  {float(e):.7f}      {lib:.7f}")
    print("\nreal-space pair formula for u >= 1 (quadrature cut at d = 400, accuracy about 1e-6 relative):")
    res["pair"] = []
    for u in (1.0, 1.5, 3.0):
        qp = Q_pair(u)
        res["pair"].append({"u": u, "Q_pair": float(qp), "Q_closed": float(Q_closed(u))})
        print(f"  u = {u}: Q from the pair density {mp.nstr(qp, 10)}, closed form {mp.nstr(Q_closed(u), 10)}, ratio {float(qp / Q_closed(u)):.7f}")
    I = 2 * mp.quad(lambda d: (1 - mp.sinc(mp.pi * d) ** 2) / d**2, mp.linspace(0, 50, 101)) + 2 * (1 / mp.mpf(50))
    # tail: int_50^inf (1 - s^2)/d^2 = 1/50 - O(1e-7)
    lim = 1 / (4 * mp.sqrt(3) * mp.pi)
    res["limit"] = {"int_(1-s^2)/d^2": float(I), "2pi^2/3": float(2 * mp.pi**2 / 3), "1/(4 sqrt3 pi)": float(lim)}
    print(f"\nint (1 - s^2)/d^2 dd = {mp.nstr(I, 9)}   2 pi^2/3 = {mp.nstr(2 * mp.pi**2 / 3, 9)}")
    print(f"1/(4 sqrt 3 pi) = {mp.nstr(lim, 8)}")
    print("\nexpansion of Q for large u:  Q u^2 = 1/6 - 1/(18 u) + 1/(40 u^2) ...")
    for u in (10, 100, 1000):
        q = Q_closed(u)
        print(f"  u = {u:5d}:  Q u^2 = {mp.nstr(q * u**2, 12)}   (Q u^2 - 1/6) u = {mp.nstr((q * u**2 - mp.mpf(1) / 6) * u, 8)}   -1/18 = {mp.nstr(-mp.mpf(1) / 18, 8)}")
    print("\nE u^2 / (1/(4 sqrt3 pi)):  simulation A, linear formula, formula with close pairs, two-term law 1 - (1/6 + 0.0266)/u")
    rmt = json.loads((c.OUT / "rmt.json").read_text())["cuts"]
    for u in (2, 4, 8, 16):
        r = rmt[f"1|{u:.5f}"]
        e_lin = mp.sqrt(Q_closed(u) / (2 * mp.pi**2)) / (2 * u)
        row = {"u": u, "simulation": r["rms"] * u * u / float(lim), "simulation_se": r["rms_se"] * u * u / float(lim),
               "linear": float(e_lin * u * u / lim), "with_pairs": float(e_lin * mp.sqrt(1 + C_PAIR / u) * u * u / lim),
               "two_terms": 1 - (1 / 6 - C_PAIR / 2) / u}
        res["corrections"].append(row)
        print(f"  u = {u:2d}:  {row['simulation']:.4f} +- {row['simulation_se']:.4f}   {row['linear']:.4f}   {row['with_pairs']:.4f}   {row['two_terms']:.4f}")
    (c.OUT / "formula_check.json").write_text(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
