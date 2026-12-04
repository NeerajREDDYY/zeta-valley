"""Experiment 14, step 0: the family f_t and its verification in ball arithmetic.

Family (src/zv/ccm_family.py): prime modulus q, real primitive character chi_R (Legendre
symbol), a complex character chi_k of the same parity, W = tau(chi_k)/(i^a sqrt q),
e^(2 i phi) = conj W,

    g(s)   = [e^(i phi) L(s, chi_k) + e^(-i phi) L(s, conj chi_k)]/(2 cos phi)
    f_t(s) = [L(s, chi_R) + t g(s)]/(1 + t),      t = tan(theta).

Checks (all in Arb at 256 bits; every "upper bound" is a certified upper bound of the stated
quantity):
  A  chi_R equals the Kronecker/Legendre symbol; chi_k is a character of the stated order and
     parity; |tau|^2 = q; |W| = 1; W(chi_R) = 1
  B  the Hurwitz-zeta evaluation of L(s, chi) agrees with Arb's own Dirichlet L-function
     (flint.dirichlet_char), which uses a different character table
  C  functional equation of each L(s, chi) with its root number
  D  functional equation Lambda(s) = Lambda(1-s) of g and of f_t for every t of the grid
  E  phi is forced: the same combination with phi + 0.01 violates D
  F  the Hurwitz form equals the Dirichlet series (partial sums far to the right)
  G  coefficients of -f'/f by the recursion: no Euler product for t != 0 (c(6) != 0, c(10) != 0);
     for t = 0 they are chi(n) Lambda(n); series check against a difference quotient
  H  zero-free half-plane used by the zero counts: max|a_t(n)| (zeta(sigma) - 1) < 1

    PYTHONPATH=src ./.venv/bin/python experiments/exp14_construct.py [--q 7 --k 1]

Output: results/exp14/construction_q{q}_k{k}.json and a log on stdout.
"""
from __future__ import annotations

import argparse
import json
import math
from fractions import Fraction
from pathlib import Path

from flint import acb, arb, dirichlet_char

from zv import ccm
from zv import ccm_general as cg
from zv import ccm_family as cf

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "exp14"

T_GRID = ["inf", "10", "3", "1", "1/2", "3/10", "1/5", "1/10", "1/20", "3/100", "1/50", "1/100",
          "1/300", "-1/100", "-1/10", "-3/10", "-3", "-10"]


def up(x) -> float:
    return float(abs(x).abs_upper())


def kronecker_legendre(n: int, q: int) -> int:
    n %= q
    if n == 0:
        return 0
    return 1 if pow(n, (q - 1) // 2, q) == 1 else -1


def conrey_number(q: int, k: int) -> int:
    """m with dirichlet_char(q, m)(n) = chi_k(n) for all n (found by comparison)."""
    chi = cf.character_values(q, k)
    for m in range(1, q):
        ch = dirichlet_char(q, m)
        if all(up(ch(n) - chi[n - 1]) < 1e-12 for n in range(1, q)):
            return m
    raise ValueError("character not found")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--q", type=int, default=7)
    ap.add_argument("--k", type=int, default=1)
    args = ap.parse_args()
    q, k = args.q, args.k
    kr = (q - 1) // 2
    out = {"q": q, "k": k, "prec_bits": 256}
    with ccm.working_precision(256):
        base = cf.family_base(q, k)
        a = base["parity"]
        chi = base["chi"]
        chibar = cf.character_values(q, q - 1 - k)
        # ---- A
        A = {"primitive_root": cf.primitive_root(q), "parity_a": a,
             "chi_R": base["chi_real"],
             "chi_R_equals_legendre_symbol": all(
                 base["chi_real"][n - 1] == kronecker_legendre(n, q) for n in range(1, q + 1)),
             "chi_R_from_exponent_formula_max_diff": max(
                 up(cf.character_values(q, kr)[n] - base["chi_real"][n]) for n in range(q)),
             "chi_k": [[chi[n].real.str(25, radius=False), chi[n].imag.str(25, radius=False)]
                       for n in range(q)]}
        mult = 0.0
        for m in range(1, q):
            for n in range(1, q):
                mult = max(mult, up(chi[m - 1] * chi[n - 1] - chi[(m * n - 1) % q]))
        A["chi_k_multiplicative_max_defect"] = mult
        order = next(d for d in range(1, q) if all(up(chi[n] ** d - 1) < 1e-60 for n in range(q - 1)))
        A["chi_k_order"] = order
        A["chi_k(-1)"] = chi[q - 2].real.str(10, radius=False)
        A["conj_pair_max_defect"] = max(up(chibar[n] - chi[n].conjugate()) for n in range(q))
        tau = cf.gauss_sum(chi)
        A["gauss_sum"] = [tau.real.str(40, radius=False), tau.imag.str(40, radius=False)]
        A["abs_tau_sq_minus_q_upper"] = up(tau.real ** 2 + tau.imag ** 2 - q)
        W = base["W"]
        A["W"] = [W.real.str(40, radius=False), W.imag.str(40, radius=False)]
        A["abs_W_minus_1_upper"] = up(abs(W) - 1)
        WR = cf.root_number(q, kr)
        A["W_real_character_minus_1_upper"] = up(WR - 1)
        A["phi"] = base["phi"].str(40, radius=False)
        A["tan_phi"] = base["tan_phi"].str(40, radius=False)
        A["b"] = [x.str(40, radius=False) for x in base["b"]]
        A["b_antisymmetry_max_defect"] = max(
            up(base["b"][n - 1] - (1 - 2 * a) * base["b"][q - n - 1]) for n in range(1, q))
        out["A_characters"] = A
        print("A", json.dumps({kk: v for kk, v in A.items() if kk != "chi_k"}, indent=1), flush=True)

        # ---- B: against Arb's Dirichlet L
        m_k = conrey_number(q, k)
        m_r = conrey_number(q, kr)
        B = {"conrey_number_chi_k": m_k, "conrey_number_chi_R": m_r, "points": []}
        pts = [acb(0.3, 7.7), acb(1.4, 31.25), acb(0.5, 100.0), acb(-0.6, 3.1), acb(0.8, 400.0)]
        for s0 in pts:
            l_me = cg.periodic_L(chi, s0)
            l_arb = dirichlet_char(q, m_k).l(s0)
            r_me = cg.periodic_L([arb(v) for v in base["chi_real"]], s0)
            r_arb = dirichlet_char(q, m_r).l(s0)
            B["points"].append({"s": str(complex(float(s0.real.mid()), float(s0.imag.mid()))),
                                "abs_diff_chi_k_upper": up(l_me - l_arb),
                                "abs_diff_chi_R_upper": up(r_me - r_arb)})
        out["B_against_arb_dirichlet_l"] = B
        print("B", json.dumps(B, indent=1), flush=True)

        # ---- C: functional equation of L(s, chi_k)
        def completed(vals, s):
            s = acb(s)
            return (acb(q) / acb.pi()) ** (s / 2) * ((s + a) / 2).gamma() * cg.periodic_L(vals, s)
        C = []
        for s0 in pts:
            lhs = completed(chi, s0)
            rhs = W * completed(chibar, 1 - s0)
            C.append({"s": str(complex(float(s0.real.mid()), float(s0.imag.mid()))),
                      "relative_difference_upper": up((lhs - rhs) / lhs)})
        out["C_functional_equation_chi_k"] = C
        print("C", json.dumps(C, indent=1), flush=True)

        # ---- D: functional equation of f_t
        D = []
        ptsD = pts + [acb(1.7, 140.2), acb(0.5, 1000.0)]
        worst = 0.0
        for t in T_GRID:
            spec = cf.family_spec(q, k, t)
            vals = spec.values()
            row = {"t": t, "theta": cf.theta_of(t),
                   "a": [v.str(30, radius=False) for v in vals], "rel_diff_upper": []}
            for s0 in ptsD:
                l1 = cg.completed_L(spec, s0)
                l2 = cg.completed_L(spec, 1 - s0)
                rd = up((l1 - l2) / l1)
                row["rel_diff_upper"].append(rd)
                worst = max(worst, rd)
            D.append(row)
        out["D_functional_equation_family"] = {
            "points": [str(complex(float(s0.real.mid()), float(s0.imag.mid()))) for s0 in ptsD],
            "rows": D, "worst_relative_difference_upper": worst,
            "statement": "(q/pi)^(s/2) Gamma((s+a)/2) f_t(s) is invariant under s -> 1-s"}
        print("D worst relative difference (upper bound) over %d t and %d points: %.3g"
              % (len(T_GRID), len(ptsD), worst), flush=True)

        # ---- E: wrong phase violates it
        E = []
        for dphi in (0.01, 1e-6):
            ph = base["phi"] + arb(dphi)
            bw = [chi[n].real - ph.tan() * chi[n].imag for n in range(q)]
            s0 = pts[0]
            l1 = completed(bw, s0)
            l2 = completed(bw, 1 - s0)
            E.append({"phi_shift": dphi, "relative_difference_lower_bound":
                      float((abs(l1 - l2) / abs(l1)).abs_lower())})
        out["E_wrong_phase"] = E
        print("E", E, flush=True)

        # ---- F: Dirichlet series
        F = []
        for t in ("inf", "1", "1/10"):
            vals = cf.family_values(q, k, t)
            for s0, M in ((acb(20, 3), 3000), (acb(12, -5), 20000)):
                direct = acb(0)
                for n in range(1, M + 1):
                    v = vals[(n - 1) % q]
                    if not (v == 0):
                        direct = direct + v * acb(n) ** (-s0)
                hz = cg.periodic_L(vals, s0)
                sig = float(s0.real.mid())
                amax = max(float(abs(v).mid()) for v in vals)
                F.append({"t": t, "s": str(complex(sig, float(s0.imag.mid()))), "terms": M,
                          "abs_diff_upper": up(direct - hz),
                          "tail_bound": amax * M ** (1 - sig) / (sig - 1)})
        out["F_dirichlet_series_vs_hurwitz"] = F
        print("F", json.dumps(F, indent=1), flush=True)

        # ---- G: coefficients of -f'/f
        G = {}
        nmax = 400
        for t in ("0", "1/100", "1/10", "1", "inf"):
            spec = cf.family_spec(q, k, t)
            vals = spec.values()
            c = cg.log_derivative_coeffs(lambda n: vals[(n - 1) % q], nmax)
            row = {"c_2_to_30": [c[n].str(18, radius=False) for n in range(2, 31)],
                   "c6_abs_lower": float(abs(c[6]).abs_lower()), "c6_abs_upper": up(c[6]),
                   "c10_abs_lower": float(abs(c[10]).abs_lower()), "c10_abs_upper": up(c[10]),
                   "max_abs_c_over_log_n_up_to_400": max(
                       float((abs(c[n]) / arb(n).log()).mid()) for n in range(2, nmax + 1))}
            s0 = acb(9, 2)
            h = arb(2) ** (-80)
            f = lambda s: cg.periodic_L(vals, s)
            lhs = -(f(s0 + h) - f(s0 - h)) / (2 * h) / f(s0)
            rhs = acb(0)
            for n in range(2, nmax + 1):
                rhs = rhs + c[n] * acb(n) ** (-s0)
            row["log_derivative_series_abs_diff_upper"] = up(lhs - rhs)
            if t == "0":
                defect = 0.0
                pp = dict(ccm.prime_powers(nmax))
                for n in range(2, nmax + 1):
                    want = arb(base["chi_real"][(n - 1) % q]) * arb(pp[n]).log() if n in pp else arb(0)
                    defect = max(defect, up(c[n] - want))
                row["max_abs_c_minus_chi_Lambda_upper"] = defect
            G[t] = row
            print("G t=%s c6 in [%.3g, %.3g], c10 in [%.3g, %.3g], series diff %.2g, max|c|/log n %.3f"
                  % (t, row["c6_abs_lower"], row["c6_abs_upper"], row["c10_abs_lower"],
                     row["c10_abs_upper"], row["log_derivative_series_abs_diff_upper"],
                     row["max_abs_c_over_log_n_up_to_400"]), flush=True)
        out["G_log_derivative_coefficients"] = G

        # ---- H: zero-free half-plane
        H = []
        for t in T_GRID:
            vals = cf.family_values(q, k, t)
            amax = max(float(abs(v).abs_upper()) for v in vals)
            sig = 1.2
            while True:
                bound = amax * float((acb(arb(sig)).zeta().real - 1).upper())
                if bound < 0.999:
                    break
                sig += 0.01
            H.append({"t": t, "max_abs_a": amax, "sigma0": round(sig, 2),
                      "amax_times_(zeta(sigma0)-1)_upper": bound})
        out["H_zero_free_half_plane"] = H
        print("H", json.dumps(H), flush=True)
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / ("construction_q%d_k%d.json" % (q, k))).write_text(json.dumps(out, indent=1))
    print("written", OUT / ("construction_q%d_k%d.json" % (q, k)))


if __name__ == "__main__":
    main()
