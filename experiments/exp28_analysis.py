"""Experiment 28, analysis: the sum rule (part A), the constant C_k (part B), truncated matrices
(part C) and self-correction (part D).

    PYTHONPATH=src:experiments ./.venv/bin/python experiments/exp28_analysis.py > results/exp28/run.log

Input: the files written by exp28_ground.py, exp28_zeros.py, exp28_grid.py, exp28_second_order.py
in results/exp28/runs/. Output: results/exp28/summary.json, the printed tables (run.log) and
results/exp28/fig1_sum_rule.png.

Notation (see exp28_common.py): F = transform of the unit-norm ground state, eps = its eigenvalue,
z_k = k-th zero of F, gamma_k = k-th zeta zero, x = height / (4 pi c), and

    weight of a zeta zero in the sum rule:   w = 2 F(gamma)^2 / eps     (the 2 counts +gamma and -gamma)
    E1 (sum rule):                           sum of all weights = 1
    C_exact = 2 z^2 F(gamma_k)^2 / (eps (z^2 - gamma_k^2)),   C_meas = (z - gamma_k) z F'(z)^2 / eps
    I_k = sum_j xi_j^2 z^2 / (z^2 - t_j^2),   T_k = z^2 * sum over the other zeros of w / (gamma^2 - z^2)
    E2:                                      C_exact = I_k + T_k   (residual R_k = C_exact - I_k - T_k)

The tail of every sum above the 100,000th zero is estimated from the smooth density of the zeros,
(1/2pi) ln(t/2pi), and one prime term (kappa = Lambda(c)/sqrt(c), not zero when c is a prime power).
All numbers are numerical (double precision sums of high-precision terms), not certified.
"""
from __future__ import annotations

import json
import math

import numpy as np
from flint import arb, ctx
from scipy.interpolate import CubicSpline

import exp28_common as cm
from exp28_checks import J, cut_height, von_mangoldt_over_sqrt
from zv.zeros import load_zeros_float

NZ = 100000
CONVERGED = {5: 240, 8: 240, 13: 240, 20: 240, 30: 280, 40: 400, 50: 520}
SIZES = {13: [40, 60, 90, 120, 240, 480], 30: [100, 150, 204, 280], 40: [150, 220, 295, 400], 50: [200, 300, 391, 520]}
SELF = [(13, 240), (30, 280), (50, 520)]
NEIGHBOUR = {13: 20, 30: 40, 50: 40}
# Published digits of Andrews, Connes, La Gatta at c = 256, N = 1500, and the converged-shape law of
# experiment 24 with their truncated eigenvalue; both rows are copied from FINDINGS.md, finding F24.5.
ACL_256 = {"c": 256, "N": 1500, "zero_index": [1, 2, 10, 50, 100, 150, 200],
           "gamma": [14.134725, 21.022040, 49.773832, 143.111846, 236.524230, 318.853104, 396.381854],
           "digits_published": [1190.12, 1186.54, 1168.90, 1108.98, 1047.95, 994.49, 944.15],
           "digits_converged_shape_law": [1190.12, 1186.52, 1168.92, 1109.37, 1049.08, 996.59, 947.45]}
ACL_SIZES = {20: (63, 240), 30: (108, 280), 40: (156, 400), 50: (207, 520)}
ZF = np.asarray(load_zeros_float(NZ))
ctx.prec = 256


def lnabs(s: str) -> float:
    return float(abs(arb(s)).log().mid())


class Run:
    def __init__(self, c: int, N: int, tag: str | None = None):
        name = "c%d_N%d%s" % (c, N, "_" + tag if tag else "")
        d = json.load(open(cm.RUNS / ("zeros_%s.json" % name)))
        self.name, self.c, self.N, self.d = name, c, N, d
        self.L = math.log(c)
        self.edge = 4 * math.pi * c
        self.ln_eps = lnabs(d["eps"])
        self.eps_str = d["eps"][:12] + d["eps"][d["eps"].find("e"):]
        self.lnw = np.load(cm.RUNS / ("weights_%s.npy" % name))
        self.w = np.exp(self.lnw)
        self.cum = np.cumsum(self.w)
        self.x = ZF / self.edge
        self.kappa = von_mangoldt_over_sqrt(c)
        a0 = arb(d["sum_xi"])
        self.r0 = math.exp(2 * lnabs(d["sum_xi"]) - self.ln_eps)       # (sum of xi_j)^2 / eps
        self.m0 = float((arb(d["M0"]) / a0).mid())
        self.m1 = float((arb(d["M1"]) / a0).mid())
        self.co = self.r0 * np.array([1.0, 2 * self.m0, self.m0 ** 2 + 2 * self.m1])
        self.mean_t2 = float(d["mean_t2"])
        rows = d["rows"]
        self.k = np.array([r["k"] for r in rows])
        self.gam = np.array([float(r["gamma"][:25]) for r in rows])
        self.z = np.array([float(r["z"][:25]) for r in rows])
        self.ln_delta = np.array([lnabs(r["delta"]) for r in rows])
        self.sign = np.array([1 if r["delta"][0] != "-" else -1 for r in rows])
        self.C_meas = np.array([float(r["C_meas"]) for r in rows])
        self.C_exact = np.array([float(r["C_exact"]) for r in rows])
        self.I = np.array([float(r["I"]) for r in rows])
        self.ln_F1sq = np.array([2 * lnabs(r["F1"]) for r in rows])
        self.below = self.gam < self.edge
        self._T = None
        self._anti = None

    # ---- tails above the M-th zero, from the smooth density and the prime term
    def _prepare_far(self):
        """Antiderivatives (cubic splines in u = ln t) of  q(t) t^(-2-2p) (ln(t/2pi) + kappa) dt,
        q = [t S(t)]^2 / eps on the stored grid; p = 0..4."""
        far = np.load(cm.RUNS / ("far_%s.npz" % self.name))
        u, q = far["u"], np.exp(far["lnq"])
        self._u = u
        self._anti = {}
        for kap in (self.kappa, 0.0):
            self._anti[kap] = [CubicSpline(u, q * np.exp(-(1 + 2 * p) * u) * (u - math.log(2 * math.pi) + kap)).antiderivative()
                               for p in range(5)]

    def moment(self, M, p: int, kappa=None, height=None) -> float:
        """Estimate of the sum over zeros j > M of w_j / gamma_j^(2p)  (or over all zeros above `height`)."""
        if self._anti is None:
            self._prepare_far()
        kap = self.kappa if kappa is None else kappa
        u0 = math.log(cut_height(M) if height is None else height)
        if u0 < self._u[0]:
            raise ValueError("cut below the far grid")
        anti = self._anti[kap][p]
        val = float(anti(self._u[-1]) - anti(u0)) + self.r0 * J(math.exp(self._u[-1]), 2 + 2 * p, kap)
        return 4 / (self.L * 2 * math.pi) * val

    def tail(self, M, power: int = 0, z: float = 0.0, kappa=None):
        """Estimate of the sum over zeros j > M of w_j / (gamma_j^2 - z^2)^power (power 0 or 1).
        For power 1:  1/(t^2 - z^2) = t^-2 (1 + z^2/t^2 + z^4/t^4 + z^6/t^6 + ...)."""
        if power == 0:
            return self.moment(M, 0, kappa)
        return sum(z ** (2 * (p - 1)) * self.moment(M, p, kappa) for p in range(1, 5))

    def T_all(self):
        """T_k for every compared zero (direct sum over 100,000 zeros plus the tail)."""
        if self._T is None:
            out = np.empty(len(self.z))
            g2 = ZF * ZF
            mom = [self.moment(NZ, p) for p in range(1, 5)]
            for i, z in enumerate(self.z):
                den = g2 - z * z
                den[self.k[i] - 1] = 1.0
                terms = self.w / den
                terms[self.k[i] - 1] = 0.0
                out[i] = z * z * (terms.sum() + sum(z ** (2 * p) * mom[p] for p in range(4)))
            self._T = out
        return self._T


def part_a(runs, res):
    print("=" * 110)
    print("PART A. The sum rule E1: sum over all zeta zeros of 2 F(gamma)^2 / eps = 1")
    print("=" * 110)
    print("A1. Direct sum over the first 100,000 zeros (height 74,920.8), tail estimate, total")
    print("    c     N    eps            direct sum       tail estimate   total - 1    mean of (total - 1) over 5001 cuts, M = 50,000..100,000 step 10 (std of one cut)")
    A = {}
    Ms = np.arange(50000, NZ + 1, 10)
    for c, r in runs.items():
        direct = float(r.cum[-1])
        tail = r.tail(NZ)
        tails = np.array([r.tail(int(M)) for M in Ms])
        tot = r.cum[Ms - 1] + tails - 1
        blocks = {}
        for M1 in (10000, 20000, 50000):
            pred = r.tail(M1) - tail
            actual = float(r.cum[-1] - r.cum[M1 - 1])
            blocks[str(M1)] = {"predicted": pred, "direct": actual, "relative_error": pred / actual - 1}
        A[c] = {"N": r.N, "eps": r.eps_str, "direct_sum_100000": direct, "tail_estimate": tail, "total_minus_1": direct + tail - 1,
                "total_minus_1_without_prime_term": direct + r.tail(NZ, kappa=0.0) - 1,
                "kappa": r.kappa, "mean_total_minus_1_cuts_50000_100000": float(tot.mean()), "std_cuts": float(tot.std()), "number_of_cuts": int(len(Ms)),
                "tail_block_test": blocks}
        print("   %3d  %4d   %-13s  %.12f   %.6e    %+.2e    %+.2e (%.1e)" % (
            c, r.N, r.eps_str, direct, tail, direct + tail - 1, tot.mean(), tot.std()))
    print("    Without the prime term in the tail (kappa = 0), total - 1: " + ", ".join(
        "c=%d: %+.2e" % (c, a["total_minus_1_without_prime_term"]) for c, a in A.items()))
    print("    kappa = Lambda(c)/sqrt(c): " + ", ".join("c=%d: %.4f" % (c, a["kappa"]) for c, a in A.items()))
    print("A2. Test of the tail formula on a block that was also summed directly (zeros M1+1 .. 100,000): predicted / direct - 1")
    for c, a in A.items():
        print("   c=%3d: " % c + "; ".join("M1=%s: %+.1e" % (m, b["relative_error"]) for m, b in a["tail_block_test"].items()))

    print("A3. Where eps comes from: share of the sum rule by height (x = height / 4 pi c)")
    bins = [0.0, 0.5, 0.8, 0.9, 1.0, 1.1, 1.25, 1.5, 2.0, 4.0, 8.0, 16.0]
    print("    c    " + "".join("%-11s" % ("x<%.2f" % b) for b in bins[1:]) + "16<x<top    above 100,000th zero   (x at the top)")
    for c, r in runs.items():
        sh = []
        for lo, hi in zip(bins[:-1], bins[1:]):
            sh.append(float(r.w[(r.x >= lo) & (r.x < hi)].sum()))
        rest = float(r.w[r.x >= 16.0].sum())
        A[c]["share_by_x_bins"] = {"edges": bins, "shares": sh, "from_16_to_top": rest, "above_100000th": A[c]["tail_estimate"],
                                   "x_top": float(r.x[-1])}
        A[c]["share_below_2pic"] = sh[0]
        A[c]["share_below_4pic"] = float(sum(sh[:4]))
        A[c]["share_4pic_to_8pic"] = float(sum(sh[4:8]))
        A[c]["share_above_8pic"] = 1 - float(sum(sh[:8]))
        print("   %3d  " % c + "".join("%-11.3e" % v for v in sh) + "%-11.3e %.3e              %.0f" % (rest, A[c]["tail_estimate"], r.x[-1]))
    print("    In short: share below 2 pi c | below 4 pi c | from 4 pi c to 8 pi c | above 8 pi c")
    for c in runs:
        print("   %3d   %.3e | %.5f | %.5f | %.5f" % (c, A[c]["share_below_2pic"], A[c]["share_below_4pic"], A[c]["share_4pic_to_8pic"], A[c]["share_above_8pic"]))

    print("A4. The curve: share of eps from zeros below height x * 4 pi c (same for all c?)")
    xs = [0.7, 0.8, 0.9, 0.95, 1.0, 1.05, 1.1, 1.2, 1.5, 2.0, 3.0, 5.0, 10.0, 20.0, 50.0]
    print("    x      " + "".join("c=%-9d" % c for c in runs))
    curve = {}
    for xv in xs:
        vals = []
        for c, r in runs.items():
            n = int((r.x < xv).sum())
            vals.append(float(r.cum[n - 1]) if 0 < n < NZ else (0.0 if n == 0 else float("nan")))
        curve[str(xv)] = vals
        print("   %5.2f   " % xv + "".join("%-11.5f" % v for v in vals))
    res["A_curve_x"] = xs
    res["A_curve_share_below_x"] = {str(c): [curve[str(xv)][i] for xv in xs] for i, c in enumerate(runs)}
    print("    Heights (in units of 4 pi c) below which 1%, 10%, 25%, 50%, 75%, 90% of eps is found:")
    for c, r in runs.items():
        qs = [float(r.x[int(np.searchsorted(r.cum, q))]) for q in (0.01, 0.1, 0.25, 0.5, 0.75, 0.9)]
        A[c]["quantiles_x"] = qs
        print("   %3d   " % c + "  ".join("%.3f" % q for q in qs))

    print("A5. The far tail. Law: share above height T = Jc * (ln(T/2pi) + 1 + kappa) / T, with Jc = 2 (sum of xi_j)^2 / (pi L eps)")
    print("    (the law is the limit of large T; it holds only well above the last zero of F, which lies far above the ring points)")
    print("    c     N    (sum xi_j)^2/eps   Jc         Jc/(4 pi c)   ring top t_N/(4 pi c)   law / true tail at the 20,000th and at the 100,000th zero   last zero of F / (4 pi c)   same / c")
    for c, r in runs.items():
        Jc = 2 * r.r0 / (math.pi * r.L)
        T = cut_height(20000)
        law = Jc * (math.log(T / (2 * math.pi)) + 1 + r.kappa) / T
        actual = 1 - float(r.cum[19999])
        T1 = cut_height(NZ)
        law_top = Jc * (math.log(T1 / (2 * math.pi)) + 1 + r.kappa) / T1 / r.tail(NZ)
        A[c].update({"r0": r.r0, "Jc": Jc, "Jc_over_4pic": Jc / r.edge, "ring_top_over_4pic": r.d["ring_top"] / r.edge,
                     "law_over_direct_at_20000": law / actual, "law_over_tail_estimate_at_100000": law_top,
                     "sqrt_abs_M0_over_A0": math.sqrt(abs(r.m0)),
                     "last_zero_of_F": float(r.d["zeros_of_F_all"][-1]), "last_zero_of_F_over_4pic": float(r.d["zeros_of_F_all"][-1]) / r.edge,
                     "last_zero_of_F_over_4pic_c": float(r.d["zeros_of_F_all"][-1]) / (r.edge * c)})
        print("   %3d  %4d   %-10.4f         %-9.3f  %-9.5f     %-8.3f                %.5f      %.5f                                      %6.2f                      %.3f" % (
            c, r.N, r.r0, Jc, Jc / r.edge, r.d["ring_top"] / r.edge, law / actual, law_top, float(r.d["zeros_of_F_all"][-1]) / r.edge,
            float(r.d["zeros_of_F_all"][-1]) / (r.edge * c)))
    print("A6. Harmonic-mean place of the sum rule: Gamma2 = (sum of w / gamma^2)^(-1/2); S = Gamma2 / c")
    for c, r in runs.items():
        g2 = float((r.w / ZF ** 2).sum()) + r.tail(NZ, 1, 0.0)
        A[c]["Gamma2"] = g2 ** -0.5
        A[c]["S_low"] = g2 ** -0.5 / c
        A[c]["Gamma2_over_4pic"] = g2 ** -0.5 / r.edge
        parts = [float((r.w / ZF ** 2)[(r.x >= lo) & (r.x < hi)].sum()) / g2 for lo, hi in ((0, 1), (1, 2), (2, 1e9))]
        parts[2] += r.tail(NZ, 1, 0.0) / g2
        A[c]["Gamma2_shares_below_4pic_4to8pic_above"] = parts
        print("   c=%3d: Gamma2 = %.3f = %.4f * 4 pi c;  S = Gamma2 / c = %.3f;  the sum of w/gamma^2 comes %.1f%% from zeros below 4 pi c,"
              " %.1f%% from 4 pi c to 8 pi c, %.1f%% from above" % (c, g2 ** -0.5, g2 ** -0.5 / r.edge, g2 ** -0.5 / c,
                                                                 100 * parts[0], 100 * parts[1], 100 * parts[2]))
    res["A"] = {str(c): a for c, a in A.items()}


def part_b(runs, res):
    print()
    print("=" * 110)
    print("PART B. The constant C_k:  C_exact = I_k + T_k + R_k   (zeros below 4 pi c)")
    print("=" * 110)
    B = {}
    for c, r in runs.items():
        T = r.T_all()
        R = r.C_exact - r.I - T
        ok = r.below
        s = r.z / c
        with np.errstate(divide="ignore", invalid="ignore"):
            S_k = s * np.sqrt(1 + 1 / T)
        first_order = r.C_meas / r.C_exact - 1
        B[c] = {"N": r.N, "zeros_below_4pic": int(ok.sum()),
                "max_abs_R": float(np.abs(R[ok]).max()), "max_abs_R_over_C": float(np.abs(R[ok] / r.C_exact[ok]).max()),
                "all_delta_positive_below_0.9": bool((r.sign[r.gam < 0.9 * r.edge] > 0).all()),
                "mean_t2": r.mean_t2,
                "rows": [{"k": int(r.k[i]), "gamma": float(r.gam[i]), "x": float(r.gam[i] / r.edge), "log10_delta": float(r.ln_delta[i] / math.log(10)),
                          "sign": int(r.sign[i]), "C_meas": float(r.C_meas[i]), "C_exact": float(r.C_exact[i]), "I": float(r.I[i]),
                          "T": float(T[i]), "R": float(R[i]), "S_k": float(S_k[i])} for i in np.where(ok)[0]]}
        print("B1. c = %d, N = %d: %d zeros below 4 pi c;  largest |R_k| = %.1e (relative to C: %.1e);  <t^2> = %.4f" % (
            c, r.N, ok.sum(), B[c]["max_abs_R"], B[c]["max_abs_R_over_C"], r.mean_t2))
        print("      k    gamma      x      log10(z-gamma)  C_meas          C_exact         I_k             T_k             R_k        S_k    1+<t2>/z^2")
        idx = np.where(ok)[0]
        show = sorted(set([0, 1, 2] + list(idx[:: max(1, len(idx) // 12)]) + list(idx[-4:])))
        for i in show:
            print("   %4d  %8.3f  %.3f   %9.3f      %.10f    %.10f    %.10f    %.10f    %+.1e   %6.2f   %.6f" % (
                r.k[i], r.gam[i], r.gam[i] / r.edge, r.ln_delta[i] / math.log(10), r.C_meas[i], r.C_exact[i], r.I[i], T[i], R[i], S_k[i],
                1 + r.mean_t2 / r.z[i] ** 2))
    print("B2. T_k as a function of x alone? T at fixed x (interpolated in the zeros), for each cut-off")
    xs = [0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.85, 0.9]
    print("    x      " + "".join("c=%-9d" % c for c in runs) + "  form x^2/(X^2 - x^2) with X = 16/(4 pi) = 1.273")
    tx = {}
    for xv in xs:
        vals = []
        for c, r in runs.items():
            ok = r.below
            xx = r.z[ok] / r.edge
            vals.append(float(np.interp(xv, xx, r.T_all()[ok])) if xx[0] <= xv <= xx[-1] else float("nan"))
        tx[str(xv)] = vals
        X = 16 / (4 * math.pi)
        print("   %.2f    " % xv + "".join("%-11.5f" % v for v in vals) + "  %.5f" % (xv ** 2 / (X ** 2 - xv ** 2)))
    res["B_T_at_fixed_x"] = {"x": xs, "T": {str(c): [tx[str(xv)][i] for xv in xs] for i, c in enumerate(runs)}}
    print("B3. The S of the fitted form 1 + s^2/(S^2 - s^2), read from each T_k (S_k = s sqrt(1 + 1/T_k), s = z/c), at fixed x")
    print("    x      " + "".join("c=%-9d" % c for c in runs))
    sx = {}
    for xv in xs:
        vals = []
        for c, r in runs.items():
            ok = r.below
            xx = r.z[ok] / r.edge
            T = r.T_all()[ok]
            Sk = (r.z[ok] / c) * np.sqrt(1 + 1 / T)
            vals.append(float(np.interp(xv, xx, Sk)) if xx[0] <= xv <= xx[-1] else float("nan"))
        sx[str(xv)] = vals
        print("   %.2f    " % xv + "".join("%-11.3f" % v for v in vals))
    res["B_S_at_fixed_x"] = {"x": xs, "S": {str(c): [sx[str(xv)][i] for xv in xs] for i, c in enumerate(runs)}}
    res["B"] = {str(c): b for c, b in B.items()}


def part_c(res):
    print()
    print("=" * 110)
    print("PART C. Truncated matrices: is (z - gamma) z F_N'(z)^2 / eps_N the same for every N?")
    print("=" * 110)
    Cres = {}
    all_runs = {}
    for c, sizes in SIZES.items():
        runs = {}
        for N in sizes:
            try:
                runs[N] = Run(c, N)
            except FileNotFoundError:
                print("(no files yet for c = %d, N = %d)" % (c, N))
        if len(runs) < 2:
            continue
        all_runs[c] = runs
        ref = runs[max(runs)]
        nstar = 2 * c * math.log(c)
        print("C1. c = %d  (size rule N* = 2 c ln c = %.0f; reference size N = %d)" % (c, nstar, ref.N))
        print("      N   N/N*    eps_N          log10(eps_N/eps_ref)  ring top/4 pi c   largest |R_k| below the ring top and 4 pi c   share of eps below 4 pi c   S = Gamma2/c")
        rows = {}
        for N, r in runs.items():
            T = r.T_all()
            R = r.C_exact - r.I - T
            lim = min(r.d["ring_top"], r.edge)
            ok = r.gam < lim
            g2 = float((r.w / ZF ** 2).sum()) + r.tail(NZ, 1, 0.0)
            rows[N] = {"N_over_Nstar": N / nstar, "eps": r.eps_str, "log10_eps_ratio": (r.ln_eps - ref.ln_eps) / math.log(10),
                       "ring_top_over_4pic": r.d["ring_top"] / r.edge, "max_abs_R": float(np.abs(R[ok]).max()),
                       "share_below_4pic": float(r.w[r.x < 1].sum()), "S_low": g2 ** -0.5 / c,
                       "total_minus_1": float(r.cum[-1]) + r.tail(NZ) - 1,
                       "r0": r.r0, "last_zero_of_F_over_4pic": float(r.d["zeros_of_F_all"][-1]) / r.edge}
            print("   %4d   %.2f   %-13s  %8.3f              %.2f              %.1e                                       %.4f                      %.2f" % (
                N, N / nstar, r.eps_str, rows[N]["log10_eps_ratio"], rows[N]["ring_top_over_4pic"], rows[N]["max_abs_R"],
                rows[N]["share_below_4pic"], rows[N]["S_low"]))
        print("    Sum rule for every size (total - 1): " + ", ".join("N=%d: %+.1e" % (N, rows[N]["total_minus_1"]) for N in runs))
        # the zeros: loss of digits against the reference size, split into three parts
        xs = [0.05, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9]
        ks = sorted(set(int(np.argmin(np.abs(ref.gam / ref.edge - xv))) for xv in xs if xv * ref.edge > ref.gam[0] * 0.9))
        print("    Digits lost against N = %d: total = log10(delta_N / delta_ref); it is the sum of three parts," % ref.N)
        print("      [eps] = log10(eps_N/eps_ref),  [C] = log10(C_N/C_ref),  [shape] = -log10( z F_N'(z)^2 / (z F_ref'(z)^2) )")
        print("      zero k (gamma, x)     " + "".join("N=%-27d" % N for N in runs if N != ref.N))
        table = []
        for k in ks:
            line = "   %4d (%7.2f, %.3f)   " % (ref.k[k], ref.gam[k], ref.gam[k] / ref.edge)
            entry = {"k": int(ref.k[k]), "gamma": float(ref.gam[k]), "x": float(ref.gam[k] / ref.edge), "per_N": {}}
            for N, r in runs.items():
                if N == ref.N:
                    continue
                if k >= len(r.z) or r.gam[k] > 0.97 * min(r.d["ring_top"], r.edge):
                    line += "%-29s" % "(above the ring top)"
                    continue
                ln10 = math.log(10)
                total = (r.ln_delta[k] - ref.ln_delta[k]) / ln10
                e_part = (r.ln_eps - ref.ln_eps) / ln10
                c_part = math.log10(r.C_meas[k] / ref.C_meas[k])
                s_part = -((r.ln_F1sq[k] + math.log(r.z[k])) - (ref.ln_F1sq[k] + math.log(ref.z[k]))) / ln10
                entry["per_N"][str(N)] = {"total": total, "eps_part": e_part, "C_part": c_part, "shape_part": s_part,
                                           "C_N": float(r.C_meas[k]), "T_N": float(r.T_all()[k]), "C_ref": float(ref.C_meas[k])}
                line += "%7.3f=%7.3f%+.3f%+.3f   " % (total, e_part, c_part, s_part)
            table.append(entry)
            print(line)
        print("    C_k itself (measured form) for each size:")
        print("      zero k (gamma, x)     " + "".join("N=%-11d" % N for N in runs))
        for k in ks:
            line = "   %4d (%7.2f, %.3f)   " % (ref.k[k], ref.gam[k], ref.gam[k] / ref.edge)
            for N, r in runs.items():
                if k >= len(r.z) or r.gam[k] > 0.97 * min(r.d["ring_top"], r.edge):
                    line += "%-13s" % "-"
                else:
                    line += "%-13.6f" % r.C_meas[k]
            print(line)
        Cres[str(c)] = {"N_star": nstar, "reference_N": ref.N, "sizes": {str(N): v for N, v in rows.items()}, "zeros": table}
    res["C"] = Cres
    return all_runs


def part_c2(res):
    """Scaling test against the published table of ACL at c = 256, N = 1500 = 0.528 N*."""
    print("C2. A matrix of size 0.53 N*: digits lost beyond the change of eps, against x, for four cut-offs,")
    print("    and the same loss in the published table of ACL (c = 256, N = 1500 = 0.528 N*; their numbers and the")
    print("    converged-shape law are copied from FINDINGS.md, F24.5).")
    a = ACL_256
    xa = np.array(a["gamma"]) / (4 * math.pi * a["c"])
    drift = np.array(a["digits_converged_shape_law"]) - np.array(a["digits_published"])
    fits = {}
    for c, (Ns, Nr) in ACL_SIZES.items():
        try:
            r, ref = Run(c, Ns), Run(c, Nr)
        except FileNotFoundError:
            print("    (no files yet for c = %d, N = %d)" % (c, Ns))
            continue
        n = min(len(r.z), len(ref.z))
        ok = r.gam[:n] < 0.5 * r.d["ring_top"]
        extra = ((r.ln_delta[:n] - ref.ln_delta[:n]) - (r.ln_eps - ref.ln_eps)) / math.log(10)
        xx = r.gam[:n][ok] / r.edge
        y = extra[ok] / c
        A = np.vstack([xx ** 2, xx ** 4]).T
        coef, *_ = np.linalg.lstsq(A, y, rcond=None)
        worst = float(np.abs(A @ coef - y).max() * c)
        fits[c] = {"N": Ns, "N_over_Nstar": Ns / (2 * c * math.log(c)), "reference_N": Nr, "a2": float(coef[0]), "a4": float(coef[1]),
                   "zeros_in_fit": int(ok.sum()), "x_range": [float(xx[0]), float(xx[-1])], "worst_misfit_digits": worst,
                   "loss_at_x": {("%.2f" % v): float(np.interp(v, xx, extra[ok])) for v in (0.05, 0.10, 0.15, 0.20, 0.25) if xx[0] <= v <= xx[-1]}}
        print("    c = %2d, N = %3d (%.3f N*): extra loss / c = %.4f x^2 + %.3f x^4 (fit on %d zeros, x from %.3f to %.3f, worst misfit %.3f digit);"
              " loss at x = 0.10, 0.20: %s" % (c, Ns, fits[c]["N_over_Nstar"], coef[0], coef[1], ok.sum(), xx[0], xx[-1], worst,
                                               ", ".join("%.3f" % fits[c]["loss_at_x"][k] for k in ("0.10", "0.20") if k in fits[c]["loss_at_x"])))
    out = {"acl": a, "x_acl": xa.tolist(), "drift_published": drift.tolist(), "fits": {str(c): f for c, f in fits.items()}}
    if len(fits) >= 2:
        cs = np.array(sorted(fits))
        a2 = np.array([fits[c]["a2"] for c in cs])
        a4 = np.array([fits[c]["a4"] for c in cs])
        # two readings: (i) the coefficients of the largest cut-off; (ii) coefficients extrapolated linearly in 1/c
        p2 = np.polyfit(1.0 / cs, a2, 1)
        p4 = np.polyfit(1.0 / cs, a4, 1)
        lim2, lim4 = np.polyval(p2, 1.0 / a["c"]), np.polyval(p4, 1.0 / a["c"])
        big = cs[-1]
        pred_big = a["c"] * (fits[big]["a2"] * xa ** 2 + fits[big]["a4"] * xa ** 4)
        pred_lim = a["c"] * (lim2 * xa ** 2 + lim4 * xa ** 4)
        pred_big -= pred_big[0]
        pred_lim -= pred_lim[0]
        out.update({"a2_at_c256_extrapolated": float(lim2), "a4_at_c256_extrapolated": float(lim4),
                    "predicted_with_largest_cutoff": pred_big.tolist(), "predicted_extrapolated_in_1_over_c": pred_lim.tolist()})
        print("    Loss at c = 256 predicted as 256 * (a2 x^2 + a4 x^4), counted from the first zero (as the published comparison was):")
        print("      zero    gamma     x        seen in ACL's table   from c = %d coefficients   coefficients extrapolated in 1/c (a2 = %.4f, a4 = %.3f)" % (big, lim2, lim4))
        for j in range(len(xa)):
            print("      %4d  %8.2f  %.4f      %5.2f                 %5.2f                      %5.2f" % (
                a["zero_index"][j], a["gamma"][j], xa[j], drift[j], pred_big[j], pred_lim[j]))
    res["C2_scaling_to_ACL"] = out


class Grid:
    """F(t)^2 / eps on the fine grid of exp28_grid.py, and the integrals against the smooth density."""

    def __init__(self, r: Run):
        g = np.load(cm.RUNS / ("grid_c%d_N%d.npz" % (r.c, r.N)))
        self.r = r
        self.h = float(g["h"])
        self.t = float(g["t0"]) + self.h * np.arange(len(g["ln_f2"]))
        self.f2 = np.exp(g["ln_f2"])
        self.T2 = float(self.t[-1])
        self.rho = np.log(self.t / (2 * math.pi)) / (2 * math.pi)
        # Simpson weights on the whole grid (even number of steps)
        n = len(self.t) - 1
        w = np.ones(n + 1)
        w[1:-1:2] = 4
        w[2:-1:2] = 2
        self.simpson = w * self.h / 3

    def _from(self, H):
        """Index of the grid point at or just above H with an even number of steps left."""
        i = int(np.searchsorted(self.t, H))
        n = len(self.t) - 1
        if (n - i) % 2:
            i += 1
        return i

    def integral(self, H, z=None):
        """2 * integral from H to infinity of (F^2/eps) rho(t) [1/(t^2 - z^2)] dt  (density (1/2pi) ln(t/2pi);
        above the grid: sin^2 -> 1/2 and the prime term kappa)."""
        i = self._from(H)
        n = len(self.t) - 1
        w = np.ones(n - i + 1)
        w[1:-1:2] = 4
        w[2:-1:2] = 2
        y = 2 * self.f2[i:] * self.rho[i:]
        if z is None:
            far = self.r.moment(None, 0, height=self.T2)
        else:
            y = y / (self.t[i:] ** 2 - z * z)
            far = sum(z ** (2 * (p - 1)) * self.r.moment(None, p, height=self.T2) for p in range(1, 5))
        return float((w * y).sum() * self.h / 3) + far

    def height_for(self, target):
        """Height H at which integral(H) = target (bisection on the grid)."""
        lo, hi = 0, len(self.t) - 1
        while hi - lo > 2:
            mid = (lo + hi) // 2
            if self.integral(self.t[mid]) > target:
                lo = mid
            else:
                hi = mid
        return float(self.t[hi])


def part_d(res, conv):
    print()
    print("=" * 110)
    print("PART D. Self-correction: corrected zero = z_k - eps (I_k + T~_k) / (z_k F'(z_k)^2)")
    print("=" * 110)
    print("   Versions of T~ (only V0, V1, V2, V3 use nothing but the method's own output):")
    print("     V0  T~ = 0")
    print("     V1  T~ = s^2 / (S^2 - s^2), s = z/c, S = 16 (the fit of experiment 24; a fit made once with true zeros)")
    print("     VU  T~ = the true T(x) of ANOTHER cut-off at the same x (13 <- 20, 30 <- 40, 50 <- 40): what one fixed,")
    print("         calibrated curve T(x) could give at best")
    print("     V2  T~ = z^2 * 2 * integral from H to infinity of (F^2/eps) (1/2pi) ln(t/2pi) / (t^2 - z^2) dt,")
    print("         H chosen so that the same integral without the last factor is 1 (the sum rule)")
    print("     V3  as V2, but the zeros below H are counted with their own predicted weights")
    print("         w_j = 2 eps C_j^2 / (z_j^2 F'(z_j)^2), C_j = I_j + T~_j (solved by iteration); H from the sum rule")
    print("     TT  the true T_k (sum over the true zeros; not self-contained)")
    print("     EX  the exact C_k in the first-order formula (limit of the method; what is left is second order)")
    Dres = {}
    for c, N in SELF:
        try:
            r = Run(c, N)
            g = Grid(r)
            sec = json.load(open(cm.RUNS / ("second_c%d_N%d.json" % (c, N))))
        except FileNotFoundError:
            print("(no files yet for c = %d, N = %d)" % (c, N))
            continue
        ok = r.below
        z, I, Cm = r.z[ok], r.I[ok], r.C_meas[ok]
        T_true = r.T_all()[ok]
        s = z / c
        ln_ratio = r.ln_F1sq[ok] - r.ln_eps                      # ln( F'(z)^2 / eps )
        # V2
        H2 = g.height_for(1.0)
        T2v = np.array([zz * zz * g.integral(H2, zz) if zz < H2 - 0.2 else np.nan for zz in z])
        # V3: iterate
        C = I + np.where(np.isnan(T2v), 0.0, T2v)
        H3 = H2
        for _ in range(40):
            lnw = math.log(2) + 2 * np.log(np.abs(C)) - 2 * np.log(z) - ln_ratio
            wj = np.exp(np.minimum(lnw, 0.0))
            # H from the sum rule: (weights of the zeros of F below H) + (density integral above H) = 1
            order = np.argsort(z)
            cumw = np.concatenate([[0.0], np.cumsum(wj[order])])
            lo, hi = 0, len(g.t) - 1
            while hi - lo > 2:
                mid = (lo + hi) // 2
                below = cumw[int(np.searchsorted(z[order], g.t[mid]))]
                if below + g.integral(g.t[mid]) > 1.0:
                    lo = mid
                else:
                    hi = mid
            H3 = float(g.t[hi])
            inside = z < H3 - 0.2
            T3 = np.full(len(z), np.nan)
            for i in np.where(inside)[0]:
                den = z[inside] ** 2 - z[i] ** 2
                den[np.where(inside)[0] == i] = 1.0
                terms = wj[inside] / den
                terms[np.where(inside)[0] == i] = 0.0
                T3[i] = z[i] ** 2 * (terms.sum() + g.integral(H3, z[i]))
            C_new = I + np.where(np.isnan(T3), 0.0, T3)
            last_change = float(np.nanmax(np.abs(C_new - C)))
            if last_change < 1e-12:
                C = C_new
                break
            C = 0.5 * (C + C_new)
        T1 = s * s / (16.0 ** 2 - s * s)
        other = conv.get(NEIGHBOUR[c])
        if other is not None:
            oo = other.below
            xo = other.z[oo] / other.edge                      # T / x^2 is flat at low x: interpolate that
            TU = (z / r.edge) ** 2 * np.interp(z / r.edge, xo, other.T_all()[oo] / xo ** 2)
        else:
            TU = np.full(len(z), np.nan)
        versions = {"V0": np.zeros(len(z)), "V1": T1, "VU": TU, "V2": T2v, "V3": T3, "TT": T_true}
        before = -r.ln_delta[ok] / math.log(10)
        gains = {}
        for name, Tt in versions.items():
            with np.errstate(divide="ignore", invalid="ignore"):
                gains[name] = -np.log10(np.abs(1 - (I + Tt) / Cm))
        ex_after = np.array([row["digits_after"] for row in sec["rows"]])
        ex_ratio = np.array([row["e2_over_predicted"] for row in sec["rows"]])
        print("D1. c = %d, N = %d:  H of V2 = %.2f = %.4f * 4 pi c;  H of V3 = %.2f = %.4f * 4 pi c  (V3 iteration: last change of C %.1e)" % (
            c, N, H2, H2 / r.edge, H3, H3 / r.edge, last_change))
        print("      k    gamma     x     digits   digits AFTER the correction                                            T_k: true      V1         VU         V2         V3       second-order check")
        print("                           before    V0       V1       VU       V2       V3       TT (summed)   EX                                                                  (left / predicted)")
        idx = np.arange(len(z))
        show = sorted(set([0, 1, 2] + list(idx[:: max(1, len(idx) // 14)]) + list(idx[-3:])))
        for i in show:
            print("   %4d  %8.3f  %.3f  %7.2f   %7.2f  %7.2f  %7.2f  %7.2f  %7.2f  %7.2f       %7.2f      %.6f   %.6f   %.6f   %.6f   %.6f    %.6f" % (
                r.k[ok][i], r.gam[ok][i], r.gam[ok][i] / r.edge, before[i], before[i] + gains["V0"][i], before[i] + gains["V1"][i],
                before[i] + gains["VU"][i], before[i] + gains["V2"][i], before[i] + gains["V3"][i], before[i] + gains["TT"][i], ex_after[i],
                T_true[i], T1[i], TU[i], T2v[i], T3[i], ex_ratio[i]))
        xk = r.gam[ok] / r.edge
        print("    Digits gained (mean over the zeros in each range of x):")
        print("      range of x     zeros   V0      V1      VU      V2      V3      relative error of T~:  V1       VU       V2       V3")
        summ = []
        for lo, hi in ((0.0, 0.2), (0.2, 0.4), (0.4, 0.6), (0.6, 0.8), (0.8, 0.9), (0.9, 1.0)):
            sel = (xk >= lo) & (xk < hi)
            if not sel.any():
                continue
            row = {"x_from": lo, "x_to": hi, "zeros": int(sel.sum())}
            for name in ("V0", "V1", "VU", "V2", "V3"):
                row["gain_" + name] = float(np.nanmean(gains[name][sel]))
            for name in ("V1", "VU", "V2", "V3"):
                row["rel_error_T_" + name] = float(np.nanmean(np.abs(versions[name][sel] / T_true[sel] - 1)))
            summ.append(row)
            print("      %.1f to %.1f      %3d    %5.2f   %5.2f   %5.2f   %5.2f   %5.2f                          %.3f    %.3f    %.3f    %.3f" % (
                lo, hi, row["zeros"], row["gain_V0"], row["gain_V1"], row["gain_VU"], row["gain_V2"], row["gain_V3"],
                row["rel_error_T_V1"], row["rel_error_T_VU"], row["rel_error_T_V2"], row["rel_error_T_V3"]))
        # D2: how dark is F at the true zeros?  true share in a range of x against the smooth-density integral there
        print("D2. c = %d: share of eps from the true zeros in a range of x, against the integral of 2 (F^2/eps) (1/2pi) ln(t/2pi) over the same range" % c)
        print("      range of x       true share   density integral   ratio")
        dark = []
        for lo, hi in ((0.8, 0.9), (0.9, 1.0), (1.0, 1.1), (1.1, 1.25), (1.25, 1.5), (1.5, 2.0), (2.0, 3.0), (3.0, 5.0), (5.0, 8.0)):
            true_share = float(r.w[(r.x >= lo) & (r.x < hi)].sum())
            sel = (g.t >= lo * r.edge) & (g.t < hi * r.edge)
            dens = float(np.trapezoid(2 * g.f2[sel] * g.rho[sel], g.t[sel]))
            dark.append({"x_from": lo, "x_to": hi, "true_share": true_share, "density_integral": dens, "ratio": true_share / dens})
            print("      %.2f to %.2f      %.5f      %.5f            %.4f" % (lo, hi, true_share, dens, true_share / dens))
        Dres[str(c)] = {"N": N, "H_V2": H2, "H_V2_over_4pic": H2 / r.edge, "H_V3": H3, "H_V3_over_4pic": H3 / r.edge, "V3_last_change_of_C": last_change,
                        "summary_by_x": summ, "darkness_by_x": dark,
                        "rows": [{"k": int(r.k[ok][i]), "gamma": float(r.gam[ok][i]), "x": float(xk[i]), "digits_before": float(before[i]),
                                  "after_V0": float(before[i] + gains["V0"][i]), "after_V1": float(before[i] + gains["V1"][i]),
                                  "after_V2": float(before[i] + gains["V2"][i]), "after_V3": float(before[i] + gains["V3"][i]),
                                  "after_VU": float(before[i] + gains["VU"][i]), "T_VU": float(TU[i]),
                                  "after_true_T_summed": float(before[i] + gains["TT"][i]), "after_exact_C": float(ex_after[i]),
                                  "second_order_left_over_predicted": float(ex_ratio[i]),
                                  "T_true": float(T_true[i]), "T_V1": float(T1[i]), "T_V2": float(T2v[i]), "T_V3": float(T3[i])}
                                 for i in idx]}
    res["D"] = Dres


def figure(runs, sized, res):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    SURFACE, TEXT, TEXT_2, GRID = "#ffffff", "#191919", "#666666", "#e6e6e6"
    # categorical slots in fixed order (checked with the colour-blindness validator of the chart guide);
    # a cut-off keeps its colour in panels (a) and (b): 13, 30, 50 take the first three slots
    SLOTS = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2"]
    COL = dict(zip([13, 30, 50, 5, 8, 20, 40], SLOTS))
    plt.rcParams.update({
        "figure.facecolor": SURFACE, "axes.facecolor": SURFACE, "savefig.facecolor": SURFACE,
        "font.family": "sans-serif", "font.size": 10.5, "text.color": TEXT, "axes.labelcolor": TEXT_2,
        "axes.edgecolor": GRID, "xtick.color": TEXT_2, "ytick.color": TEXT_2, "xtick.major.size": 0,
        "ytick.major.size": 0, "axes.spines.top": False, "axes.spines.right": False,
    })
    fig, ax = plt.subplots(2, 2, figsize=(14, 9.6))

    # (a) the sum rule: share of eps below height x
    a = ax[0, 0]
    for c, r in runs.items():
        sel = (r.x > 0.7) & (r.x < 100)
        a.step(r.x[sel], r.cum[sel], where="post", color=COL[c], lw=1.1, label="cut-off %d" % c)
    a.axvline(1.0, color=TEXT_2, lw=0.8, ls=":")
    a.text(1.03, 0.015, "4 pi c", color=TEXT_2, fontsize=9)
    a.set_xscale("log")
    a.set_xlim(0.7, 100)
    a.set_ylim(0, 1.02)
    a.set_xlabel("x = height / (4 pi c)")
    a.set_ylabel("share of eps from zeta zeros below x")
    a.set_title("(a) Sum rule: where the lowest eigenvalue comes from", loc="left", fontsize=11.5)
    a.legend(frameon=False, fontsize=9, loc="lower right")
    a.grid(True, color=GRID, lw=0.6)

    # (b) the constant C_k = I_k + T_k
    b = ax[0, 1]
    pick = [c for c in (13, 30, 50) if c in runs] or list(runs)[:3]
    for c, every in zip(pick, (1, 3, 5)):
        r = runs[c]
        ok = r.gam < 0.9 * r.edge
        xx = r.gam[ok] / r.edge
        b.plot(xx, r.I[ok] + r.T_all()[ok], color=COL[c], lw=1.0)
        b.plot(xx[::every], r.C_meas[ok][::every], ls="none", marker="o", ms=3.4, mfc=SURFACE, mec=COL[c], mew=1.0,
               label="measured, cut-off %d" % c)
    xg = np.linspace(0.02, 0.9, 300)
    X = 16 / (4 * math.pi)
    b.plot(xg, 1 + xg ** 2 / (X ** 2 - xg ** 2), color=TEXT, lw=1.0, ls="--", label="fit of experiment 24, S = 16")
    b.annotate("fit, S = 16", (0.88, 1 + 0.88 ** 2 / (X ** 2 - 0.88 ** 2)), xytext=(8, -16), textcoords="offset points",
               color=TEXT, fontsize=9, ha="left")
    b.annotate("measured = I_k + T_k\n(all three cut-offs)", (0.835, 1.93), xytext=(-125, 30), textcoords="offset points",
               color=TEXT, fontsize=9, ha="left", arrowprops={"arrowstyle": "-", "color": TEXT_2, "lw": 0.6})
    b.set_ylim(0.95, 2.6)
    b.set_xlim(0, 1.0)
    b.set_xlabel("x = height of the zero / (4 pi c)")
    b.set_ylabel("C_k")
    b.set_title("(b) C_k: measured (circles) and I_k + T_k from the sum rule (lines)", loc="left", fontsize=11.5)
    b.legend(frameon=False, fontsize=9, loc="upper left")
    b.grid(True, color=GRID, lw=0.6)

    # (c) truncated matrices: digits lost beyond the change of eps
    cax = ax[1, 0]
    cc = 30 if 30 in sized else (list(sized)[0] if sized else None)
    if cc is not None:
        rr = sized[cc]
        ref = rr[max(rr)]
        nstar = 2 * cc * math.log(cc)
        for i, (N, r) in enumerate(rr.items()):
            if N == ref.N:
                continue
            n = min(len(r.z), len(ref.z))
            ok = (r.gam[:n] < 0.9 * min(r.d["ring_top"], r.edge))
            extra = ((r.ln_delta[:n] - ref.ln_delta[:n]) - (r.ln_eps - ref.ln_eps)) / math.log(10)
            xx = r.gam[:n][ok] / r.edge
            cax.plot(xx, extra[ok], color=SLOTS[i], lw=1.3, label="N = %d (%.2f N*)" % (N, N / nstar))
            cax.annotate("N = %d" % N, (xx[-1], extra[ok][-1]), xytext=(5, 0), textcoords="offset points", color=TEXT, fontsize=9, va="center")
        cax.set_yscale("log")
        cax.set_ylim(1e-4, 60)
        cax.set_xlim(0, 1.0)
        cax.set_xlabel("x = height of the zero / (4 pi c)")
        cax.set_ylabel("digits lost beyond log10(eps_N / eps_%d)" % ref.N)
        cax.set_title("(c) Truncated matrix, cut-off %d: loss of digits not explained by eps_N" % cc, loc="left", fontsize=11.5)
        cax.legend(frameon=False, fontsize=9, loc="upper left")
        cax.grid(True, color=GRID, lw=0.6)

    # (d) self-correction: digits gained
    d = ax[1, 1]
    key = "30" if "30" in res.get("D", {}) else (list(res.get("D", {}))[0] if res.get("D") else None)
    if key is not None:
        rows = res["D"][key]["rows"]
        xx = np.array([q["x"] for q in rows])
        names = [("after_V0", "V0: nothing added (T~ = 0)", 0.30), ("after_V3", "V3: own weights + smooth density", 0.42),
                 ("after_V1", "V1: fitted form, S = 16 (calibrated)", 0.56), ("after_VU", "VU: curve T(x) of cut-off 40 (calibrated)", 0.22)]
        for i, (kk, lab, xl) in enumerate(names):
            gain = np.array([q[kk] - q["digits_before"] for q in rows])
            sel = (xx < 0.95) & np.isfinite(gain)
            # running mean over 7 zeros, so that single lucky zeros do not dominate the picture
            sm = np.convolve(gain[sel], np.ones(7) / 7, mode="valid")
            xs_ = np.convolve(xx[sel], np.ones(7) / 7, mode="valid")
            d.plot(xs_, sm, color=SLOTS[i], lw=1.3, label=lab)
            jj = int(np.argmin(np.abs(xs_ - xl)))
            d.annotate(lab.split(":")[0], (xs_[jj], sm[jj]), xytext=(3, 5), textcoords="offset points", color=TEXT, fontsize=9, ha="left")
        d.set_ylim(0, None)
        d.set_xlim(0, 1.0)
        d.set_xlabel("x = height of the zero / (4 pi c)")
        d.set_ylabel("correct digits added (mean of 7 neighbours)")
        d.set_title("(d) Self-correction, cut-off %s: digits added to each zero" % key, loc="left", fontsize=11.5)
        d.legend(frameon=False, fontsize=9, loc="upper right")
        d.grid(True, color=GRID, lw=0.6)
    fig.tight_layout()
    fig.savefig(cm.OUT / "fig1_sum_rule.png", dpi=150)


def main():
    res = {}
    runs = {}
    for c, N in CONVERGED.items():
        try:
            runs[c] = Run(c, N)
        except FileNotFoundError:
            print("(no files yet for c = %d, N = %d)" % (c, N))
    part_a(runs, res)
    part_b(runs, res)
    sized = part_c(res)
    part_c2(res)
    part_d(res, runs)
    try:
        res["checks"] = json.load(open(cm.OUT / "checks.json"))
    except FileNotFoundError:
        pass
    (cm.OUT / "summary.json").write_text(json.dumps(res, indent=1))
    figure(runs, sized, res)
    print()
    print("done")


if __name__ == "__main__":
    np.seterr(divide="ignore", invalid="ignore")
    main()
