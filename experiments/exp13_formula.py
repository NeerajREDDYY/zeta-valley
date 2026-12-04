"""Experiment 13, part 1: a formula for the random-matrix error curve E(u) (no Monte Carlo here).

What is computed (derivation in results/exp13/NOTES.md, code in src/zv/rmt_curve.py):
  1. the closed form of Var R and of the mean slope for the sharp cut, and E_lin = sqrt(Var R)/slope;
     its pieces (Poisson part, two-point part, Palm parts), to show the cancellation
  2. checks of the closed form: (a) against Gauss-Legendre quadrature of the Fourier formula,
     (b) against the exact finite-N circular-ensemble value, computed twice: discrete Fourier sums and
     brute-force real-space quadrature of the defining two- and three-point integrals
  3. the large-u and small-u laws
  4. the close-pair correction: the number I = int z^2 [zeta_pair^2 - pi^2 H^2] dz, c = I/pi
  5. the single-neighbour ("cluster") corrected value for the sharp cut and for the tapers of experiment 6d

    PYTHONPATH=src .venv/bin/python experiments/exp13_formula.py

Outputs: results/exp13/formula.json (log: formula.log)
"""

from __future__ import annotations

import json

import mpmath as mp
import numpy as np

from zv import RESULTS
from zv import rmt_curve as rc

OUT = RESULTS / "exp13"
U_GRID = [0.1, 0.15, 0.2, 0.25, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0, 1.1, 1.25, 1.5, 1.75, 2.0, 2.5, 3.0, 4.0, 5.0, 6.0, 8.0, 10.0]
MC_6C = {0.25: 0.192, 0.5: 0.0916, 0.8: 0.0542, 1.0: 0.0392, 1.5: 0.0183, 2.0: 0.0104, 2.5: 0.0069, 3.0: 0.0049, 4.0: 0.0028, 5.0: 0.0018}


def pieces(u):
    """The four pieces of 2 pi^2 Var R for the sharp cut, by quadrature:
    A = Poisson part int h^2;  B = two-point part;  C_out, D_in = Palm parts.  Var R = A - B - C_out + D_in."""
    A = 1.0 / u
    B = 0.0 if u >= 1 else (1.0 / u - (1.0 - np.log(u)))  # int_u^1 (1-f)/f^2 df
    J = lambda x: np.log(np.maximum(x, u) / u)
    bp = sorted({0.0, 0.5, u + 0.5} | {v for v in (u - 0.5, 0.5 - u) if 0 < v < u + 0.5})
    C_out = D_in = 0.0
    for a, b in zip(bp[:-1], bp[1:]):
        k, w = rc._gl(a, b, 64)
        val = np.sum(w * (J(k + 0.5) - J(np.abs(k - 0.5))) ** 2)
        if b <= 0.5:
            D_in += val
        else:
            C_out += val
    C_out += -u * np.log1p(1 / u) ** 2 + 2 * float(rc.li2(1 / (u + 1)))
    return A, B, C_out, D_in


def main():
    res = {"u": U_GRID}

    # ---- 1. closed form and pieces
    V = rc.var_R_sharp(U_GRID)
    m = rc.mean_slope_sharp(U_GRID)
    E = np.sqrt(V) / m
    res["sharp"] = {"var_R": V.tolist(), "mean_slope": m.tolist(), "E_lin": E.tolist(), "var_slope": rc.var_slope_sharp(U_GRID).tolist(), "pieces": []}
    print("Sharp cut: closed form")
    print("    u    2pi^2 VarR   slope    E_lin     Poisson   2-point   (A, B, C_out, D_in)/(2 pi^2 Var R)")
    worst = 0.0
    for i, u in enumerate(U_GRID):
        A, B, C, D = pieces(u)
        Q = rc.Q_sharp(u)[0]
        worst = max(worst, abs(A - B - C + D - Q))
        res["sharp"]["pieces"].append({"u": u, "A": A, "B": B, "C_out": C, "D_in": D,
                                       "E_poisson": float(np.sqrt(A / rc.TWO_PI2) / m[i]), "E_two_point_only": float(np.sqrt((A - B) / rc.TWO_PI2) / m[i])})
        print(f"  {u:5.2f}  {Q:10.6f}  {m[i]:7.4f}  {E[i]:.6f}  {np.sqrt(A / rc.TWO_PI2) / m[i]:.5f}   {np.sqrt((A - B) / rc.TWO_PI2) / m[i]:.5f}   {A / Q:9.3f} {B / Q:9.3f} {C / Q:9.3f} {D / Q:8.3f}")
    print(f"closed form against the pieces by quadrature: largest difference {worst:.2e}")
    res["checks"] = {"closed_form_vs_piecewise_quadrature": worst}

    # ---- 2. checks
    us = np.concatenate([np.linspace(0.02, 0.5, 13), np.linspace(0.5, 1.0, 11), np.linspace(1.0, 12.0, 23)])
    diff = max(abs(rc.QuadForm([0, u]).Q([1.0]) - rc.Q_sharp(u)[0]) for u in us)
    dslope = max(abs(rc.QuadForm([0, u]).slope([1.0]) - rc.mean_slope_sharp(u)[0]) for u in us)
    print(f"closed form against the general-weight quadrature (47 values of u): largest difference {diff:.2e} (2 pi^2 Var R), {dslope:.2e} (slope)")
    res["checks"]["closed_form_vs_general_quadrature"] = {"Q": diff, "slope": dslope}
    rows = []
    print("Finite-N circular ensemble, sharp cut keeping M modes: Var R by Fourier sums, by real-space quadrature (30 and 60 points per gap), N = infinity closed form at u = (M + 1/2)/N")
    for N, M in [(40, 6), (40, 20), (41, 20), (40, 40), (40, 60), (80, 40), (80, 120)]:
        a = rc.var_R_cue_fourier(N, M)
        b30 = rc.var_R_cue_realspace(N, M, per_gap=30)
        b60 = rc.var_R_cue_realspace(N, M, per_gap=60)
        inf = rc.var_R_sharp((M + 0.5) / N)[0]
        rows.append({"N": N, "M": M, "fourier": a, "realspace_30": b30, "realspace_60": b60, "richardson": (4 * b60 - b30) / 3, "infinite_N_closed_form": inf})
        print(f"  N={N:3d} M={M:3d}  {a:.10f}  {b30:.10f} {b60:.10f}  extrapolated {(4 * b60 - b30) / 3:.10f}   infinite N {inf:.10f}  ratio {a / inf:.6f}")
    res["checks"]["finite_N"] = rows
    conv = []
    for N in (50, 100, 200, 400, 1000, 2000):
        for u in (0.25, 1.0, 3.0):
            M = int(round(u * N))
            # the band rule of the Monte Carlo: modes below u N full weight, the mode at u N half weight
            wts = np.ones(M)
            wts[-1] = 0.5
            conv.append({"N": N, "u": u, "var_R_finite_N": rc.var_R_cue_fourier(N, M, wts), "var_R_infinite": rc.var_R_sharp(u)[0]})
    for c in conv:
        c["ratio"] = c["var_R_finite_N"] / c["var_R_infinite"]
    print("finite N / infinite N (Var R, cut at u with the half-weight boundary mode):")
    for u in (0.25, 1.0, 3.0):
        print(f"  u={u}: " + "  ".join(f"N={c['N']}: {c['ratio']:.5f}" for c in conv if c["u"] == u))
    res["checks"]["finite_N_convergence"] = conv

    # ---- 3. asymptotic laws
    mp.mp.dps = 40

    def Qx(x):  # 2 pi^2 Var R as a function of x = 1/u (u >= 1)
        L = mp.log(1 + x)
        return x - 2 + 2 * (1 + 1 / x) * L - L**2 - 2 * mp.polylog(2, x / (1 + x))

    def Qx0(x):
        return mp.mpf(0) if x == 0 else Qx(x)

    q = [float(c) for c in mp.taylor(Qx0, 0, 5)[2:6]]  # Q = q2 x^2 + q3 x^3 + q4 x^4 + q5 x^5, x = 1/u
    print(f"large u: 2 pi^2 Var R = {q[0]:.6f}/u^2 + {q[1]:.6f}/u^3 + {q[2]:.6f}/u^4 + {q[3]:.5f}/u^5   (exact: 1/6, -1/18, ...)")
    lead = 1 / (4 * np.sqrt(3) * np.pi)
    # E_lin = sqrt(Q / (2 pi^2)) / (2u) = lead/u^2 * sqrt(6 u^2 Q) = lead/u^2 * sqrt(1 + 6 q3 x + 6 q4 x^2 + ...)
    e1 = 3 * q[1]
    e2 = 3 * q[2] - (6 * q[1]) ** 2 / 8
    print(f"   E_lin = {lead:.6f}/u^2 * (1 {e1:+.5f}/u {e2:+.5f}/u^2 ...)   (exact: lead = 1/(4 sqrt3 pi), first correction -1/6)")
    res["large_u"] = {"Q_series_in_1_over_u": q, "E_leading_coefficient": lead, "E_relative_1_over_u": e1, "E_relative_1_over_u2": e2}
    print("   check:  u, E_lin * 4 sqrt3 pi u^2, 1 - 1/(6u), with the 1/u^2 term")
    for u in (1, 2, 5, 10, 30, 100):
        e = rc.E_lin_sharp(u)[0] / lead * u * u
        print(f"     {u:4d}  {e:.6f}  {1 - 1 / (6 * u):.6f}  {1 - 1 / (6 * u) + res['large_u']['E_relative_1_over_u2'] / u**2:.6f}")
    print("small u: 2 pi^2 Var R = ln(1/u) + 1 - pi^2/6 + u^2 + u^4/12 + ...;  E_lin ~ sqrt(Var R)/(1+u^2)")
    res["small_u"] = {"constant": float(1 - np.pi**2 / 6), "table": []}
    for u in (0.001, 0.01, 0.05, 0.1, 0.2, 0.3, 0.5):
        ex = rc.E_lin_sharp(u)[0]
        ap = float(rc.E_asymptotic_small_u(u))
        res["small_u"]["table"].append({"u": u, "E_lin": ex, "small_u_law": ap})
        print(f"     u={u:6.3f}  E_lin {ex:.6f}   law {ap:.6f}")

    # ---- 4. close-pair correction
    vals = [(Z, *rc.pair_integral(Z, 100)) for Z in (200.5, 400.5, 800.5, 1600.5)]
    for Z, I, num, tail in vals:
        print(f"pair integral to Z={Z}: {I:.6f} (numerical {num:.6f}, tail {tail:.6f})")
    I_best = vals[-1][1] + (vals[-1][1] - vals[-2][1])  # remaining error ~ 1/Z
    spread = abs(vals[-1][1] - vals[-2][1])
    c_pair = I_best / np.pi
    print(f"I = {I_best:.5f} +- {spread:.5f},  c = I/pi = {c_pair:.5f};  E^2 = E_lin^2 (1 + c/u + O(1/u^2)),  E = E_lin (1 {c_pair / 2:+.4f}/u)")
    print(f"zeta_pair(0) = {rc.pair_root(1e-9):.6f}: two coincident levels are estimated {abs(rc.pair_root(1e-9)) / np.pi:.4f}/u gaps apart")
    res["pair"] = {"I": float(I_best), "I_uncertainty": float(spread), "c": float(c_pair), "zeta_pair_at_0": rc.pair_root(1e-9),
                   "E_large_u": f"E = {lead:.5f}/u^2 * (1 - (1/6 - c/2)/u + O(1/u^2)),  1/6 - c/2 = {1 / 6 - c_pair / 2:.4f}"}
    res["sharp"]["E_pair_asymptotic"] = [float(e * np.sqrt(1 + c_pair / u)) if u >= 1 else None for e, u in zip(E, U_GRID)]

    # ---- 5. cluster correction, sharp cut and tapers
    print("Sharp cut:  u, E_lin, E_lin*sqrt(1+c/u) (u>=1), E_pair, E_cluster, (6c Monte Carlo)")
    res["sharp"]["E_pair"], res["sharp"]["E_cluster"] = [], []
    for i, u in enumerate(U_GRID):
        r = rc.cluster_E(rc.linear_family(1.0, u), X=30.0)
        res["sharp"]["E_pair"].append(r["E_pair"])
        res["sharp"]["E_cluster"].append(r["E_cluster"])
        asym = res["sharp"]["E_pair_asymptotic"][i]
        print(f"  {u:5.2f}  {E[i]:.5f}  {'   --  ' if asym is None else f'{asym:.5f}'}  {r['E_pair']:.5f}  {r['E_cluster']:.5f}   {MC_6C.get(u, float('nan')):.4f}")
    old = json.loads((RESULTS / "exp6" / "best_cutoff.json").read_text())
    res["tapers_vs_exp6d"] = []
    print("Tapers of experiment 6d (flat to a*u_max, then linear):  E_lin / E_cluster / Monte Carlo of 6d (12 x 2000 levels)")
    for a in (1.0, 0.75, 0.5, 0.375, 0.25, 0.125, 0.0):
        line = []
        for j, um in enumerate(old["u_max"]):
            r = rc.cluster_E(rc.linear_family(a, um))
            mc = old["random_matrix"][f"a = {a:g}"][j]
            res["tapers_vs_exp6d"].append({"a": a, "u_max": um, "E_lin": r["E_lin"], "E_pair": r["E_pair"], "E_cluster": r["E_cluster"], "mc_6d": mc,
                                           "mc_6d_standard_error": old["random_matrix_standard_error"][f"a = {a:g}"][j]})
            line.append(f"{r['E_lin']:.4f}/{r['E_cluster']:.4f}/{mc:.4f}")
        print(f"  a={a:5.3f}  " + "  ".join(line))
    (OUT / "formula.json").write_text(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
