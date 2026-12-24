"""Experiment 28, step 3: independent checks of the formulas that the other steps rely on.

    PYTHONPATH=src:experiments ./.venv/bin/python experiments/exp28_checks.py

(a) The sum rule E1 on test vectors for which the sum over the zeros converges fast.
    A vector whose coefficients add up to zero has a transform that falls like 1/t^3, so the
    first 100,000 zeros give the whole sum to about 20 digits. Compared with the matrix value
    f^T (Weil matrix) f. Also the constant vector V_0 (transform falls like 1/t; the tail above
    the 100,000th zero is added from the smooth density of zeros and the prime term).
(b) The test function of E2 is in the truncated space: F(t) / (t^2 - z_k^2) is again of the form
    2 L^(-1/2) sin(tL/2) sum_j eta_j / (t - t_j) with eta_j = xi_j / (t_j^2 - z_k^2).
(c) The closed form of I_k against direct numerical integration of -z^2 (1/2pi) int F^2/(t^2-z^2).
(d) The same numbers at the working precision and at twice that precision
    (c = 13, N = 240: 1024 and 2048 bits; c = 30, N = 280: 2304 and 4608 bits).

(e) The scan for the zeros of F (exp28_common.scan_zeros, used for c = 50) against the library
    routine ccm_zeros, on three stored runs.

Needs the files of exp28_ground.py and exp28_zeros.py for c = 13, N = 240 and c = 30, N = 280
(and their double-precision copies, made with "13:240:2048:t" / "13:240:p2048" and so on).
Output: results/exp28/checks.json and printed lines.
"""
from __future__ import annotations

import json
import math
import random

import numpy as np
from flint import acb, arb, ctx

import exp28_common as cm
from zv import ccm
from zv.zeros import load_zeros_float

NZ = 100000


def von_mangoldt_over_sqrt(c: int) -> float:
    """Lambda(c) / sqrt(c): ln p if c is a power of the prime p, else 0."""
    for p in range(2, c + 1):
        if all(p % q for q in range(2, int(p ** 0.5) + 1)):
            k = p
            while k < c:
                k *= p
            if k == c:
                return math.log(p) / math.sqrt(c)
    return 0.0


def smooth_count(T: float) -> float:
    return T / (2 * math.pi) * math.log(T / (2 * math.pi * math.e)) + 7.0 / 8.0


def cut_height(M: int) -> float:
    """Height T* at which the smooth count of zeros equals M."""
    lo, hi = 10.0, 1e7
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if smooth_count(mid) < M:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def J(T: float, k: int, kappa: float) -> float:
    """integral from T to infinity of t^(-k) (ln(t / 2 pi) + kappa) dt."""
    return T ** (1 - k) / (k - 1) * (math.log(T / (2 * math.pi)) + kappa + 1.0 / (k - 1))


def check_a(c: int, Np: int = 6, prec: int = 384):
    """Sum rule on small test vectors."""
    ctx.prec = prec
    tab = ccm.weil_tables(c, Np)
    E, _ = ccm.parity_blocks(c, Np, tab)        # even block, basis e_0 = V_0, e_n = (V_n + V_-n)/sqrt2
    L = tab["L"]
    d = 2 * arb.pi() / L
    p = [(d * n) ** 2 for n in range(Np + 1)]
    sqrt2 = arb(2).sqrt()
    rnd = random.Random(28)
    vecs = {}
    # coefficients a_j in the V basis (a_-j = a_j)
    v = [arb(0)] * (Np + 1)
    v[0], v[1] = arb(1), arb(-1) / 2
    vecs["V0 - (V1 + V-1)/2  (sum of coefficients 0)"] = v
    v = [arb(rnd.uniform(-1, 1)) for _ in range(Np + 1)]
    v[0] = -2 * sum(v[1:], arb(0))
    vecs["random even vector, sum of coefficients 0"] = v
    v = [arb(0)] * (Np + 1)
    v[0] = arb(1)
    vecs["V0 (constant; its transform falls only like 1/t)"] = v
    zf = np.asarray(load_zeros_float(NZ))
    ctx.prec = 128
    mid = [z.imag.mid() for z in acb.zeta_zeros(1, 6000)]
    ctx.prec = prec
    gam = [arb(g) for g in mid] + [arb(float(g)) for g in zf[6000:]]
    kappa = von_mangoldt_over_sqrt(c)
    Tstar = cut_height(NZ)
    pref2 = 4 / L
    out = []
    for name, a in vecs.items():
        # matrix value: even-basis coefficients b_0 = a_0, b_n = sqrt2 a_n
        b = [a[0]] + [sqrt2 * x for x in a[1:]]
        qw = arb(0)
        for i in range(Np + 1):
            for j in range(Np + 1):
                qw = qw + b[i] * E[i, j] * b[j]
        A0 = a[0] + 2 * sum(a[1:], arb(0))
        cn = [2 * a[n] * p[n] for n in range(Np + 1)]
        M0 = sum(cn[1:], arb(0))
        tot = arb(0)
        partial = {}
        for j, g in enumerate(gam):
            w = g * g
            zs = A0
            for n in range(1, Np + 1):
                zs = zs + cn[n] / (w - p[n])
            f = (g * L / 2).sin() * zs / g
            tot = tot + 2 * pref2 * f * f
            if j + 1 in (1000, 10000, NZ):
                partial[j + 1] = tot
        # tail above the 100,000th zero: (4/L) (1/2pi) int [zS]^2 / t^2 (ln(t/2pi) + kappa) dt
        a0, m0 = float(A0), float(M0)
        coef = [a0 * a0, 2 * a0 * m0, m0 * m0]
        tail = float(pref2) / (2 * math.pi) * sum(coef[i] * J(Tstar, 2 + 2 * i, kappa) for i in range(3))
        total = tot + arb(tail)
        row = {
            "cutoff": c, "vector": name, "matrix_value": qw.mid().str(30, radius=False),
            "sum_first_1000_zeros": partial[1000].mid().str(30, radius=False),
            "sum_first_10000_zeros": partial[10000].mid().str(30, radius=False),
            "sum_first_100000_zeros": tot.mid().str(30, radius=False),
            "tail_estimate": tail,
            "sum_plus_tail": total.mid().str(30, radius=False),
            "relative_difference": float(((total - qw) / qw).mid()),
            "relative_difference_without_tail": float(((tot - qw) / qw).mid()),
        }
        out.append(row)
        print("(a) c=%d  %s\n      matrix value %s\n      sum + tail   %s   relative difference %.2e (without the tail estimate %.2e)" % (
            c, name, row["matrix_value"], row["sum_plus_tail"], row["relative_difference"],
            row["relative_difference_without_tail"]), flush=True)
    return out


def check_b_c(c: int = 13, N: int = 240):
    G = cm.Ground(c, N)
    d = json.load(open(cm.RUNS / ("zeros_c%d_N%d.json" % (c, N))))
    out_b, out_c = [], []
    for k in (1, 10, 30, 50):
        r = d["rows"][k - 1]
        z = arb(r["z"])
        eta = [G.xi[n] / (G.p[n] - z * z) for n in range(N + 1)]
        worst = 0.0
        for t in (arb("3.7"), arb("41.3"), arb("140.1"), arb("977.7")):
            lhs = G.F(t) / (t * t - z * z)
            tot = eta[0] / t
            for n in range(1, N + 1):
                tot = tot + eta[n] * 2 * t / (t * t - G.p[n])
            rhs = G.pref * (t * G.L / 2).sin() * tot
            worst = max(worst, abs(float(((lhs - rhs) / lhs).mid())))
        out_b.append({"k": k, "worst_relative_difference_at_4_points": worst})
        print("(b) c=%d N=%d zero %d: F(t)/(t^2-z^2) against the transform of eta, worst relative difference %.1e" % (c, N, k, worst), flush=True)
    # (c) Gauss-Legendre, panels of width 0.25, 24 nodes each, t from 0 to 1.3 * 4 pi c
    xg, wg = np.polynomial.legendre.leggauss(24)
    top = 1.3 * 4 * math.pi * c
    width = 0.25
    nodes, weights = [], []
    a = 0.0
    while a < top:
        nodes.extend(a + width * (xg + 1) / 2)
        weights.extend(width * wg / 2)
        a += width
    nodes, weights = np.array(nodes), np.array(weights)
    F2 = np.array([float((G.F(arb(float(t))) ** 2).mid()) for t in nodes])
    norm = 2 * (weights * F2).sum() / (2 * math.pi)
    print("(c) c=%d N=%d: (1/2pi) integral of F^2 = %.15f (should be 1)" % (c, N, norm), flush=True)
    for k in (1, 10, 30):
        r = d["rows"][k - 1]
        z = float(r["z"][:25])
        integral = 2 * (weights * F2 / (nodes * nodes - z * z)).sum() / (2 * math.pi)
        I_num = -z * z * integral
        I_closed = float(r["I"])
        out_c.append({"k": k, "I_closed_form": I_closed, "I_by_integration": I_num, "difference": I_num - I_closed})
        print("    zero %d: I closed form %.15f, by integration %.15f, difference %.1e" % (k, I_closed, I_num, I_num - I_closed), flush=True)
    return out_b, {"norm": norm, "rows": out_c}


def check_d(c: int = 13, N: int = 240, tag: str = "p2048"):
    a = json.load(open(cm.RUNS / ("zeros_c%d_N%d.json" % (c, N))))
    b = json.load(open(cm.RUNS / ("zeros_c%d_N%d_%s.json" % (c, N, tag))))
    wa = np.load(cm.RUNS / ("weights_c%d_N%d.npy" % (c, N)))
    wb = np.load(cm.RUNS / ("weights_c%d_N%d_%s.npy" % (c, N, tag)))
    edge = 4 * math.pi * c
    worst = {"delta": 0.0, "C_meas": 0.0, "C_exact": 0.0, "I": 0.0, "F1": 0.0, "F2": 0.0}
    n = 0
    ctx.prec = 256
    for ra, rb in zip(a["rows"], b["rows"]):
        if float(ra["gamma"][:20]) > edge:
            break
        n += 1
        for key in worst:
            x, y = arb(ra[key]), arb(rb[key])
            worst[key] = max(worst[key], abs(float(((x - y) / y).mid())))
    out = {"cutoff": c, "N": N, "bits": [a["prec_bits"], b["prec_bits"]], "zeros_compared": n,
           "worst_relative_difference": worst,
           "eps_relative_difference": abs(float(((arb(a["eps"]) - arb(b["eps"])) / arb(b["eps"])).mid())),
           "weights_worst_abs_difference_of_ln": float(np.abs(wa - wb).max())}
    print("(d) c=%d N=%d, %d against %d bits, %d zeros below 4 pi c: worst relative differences %s; eps %.1e; ln(weight) of the 100,000 zeros %.1e" % (
        c, N, a["prec_bits"], b["prec_bits"], n, {k: "%.1e" % v for k, v in worst.items()},
        out["eps_relative_difference"], out["weights_worst_abs_difference_of_ln"]), flush=True)
    return out


def check_e():
    """The scan for the zeros of F (used for c = 50) against the library routine ccm_zeros."""
    out = []
    for c, N in ((13, 240), (40, 150), (50, 200)):
        d = json.load(open(cm.RUNS / ("zeros_c%d_N%d.json" % (c, N))))
        if d.get("zero_finder", "library ccm_zeros") != "library ccm_zeros":
            continue
        top = 1.16 * 4 * math.pi * c
        zs, total = cm.scan_zeros(c, N, top)
        zs = [z for z in zs if float(z.mid()) < top]        # the scan also returns the largest zero of S
        worst, n = 0.0, 0
        for z, r in zip(zs, d["rows"]):
            ref = arb(r["z"])
            worst = max(worst, float(abs((z - ref) / ref).abs_upper()))
            n += 1
        out.append({"cutoff": c, "N": N, "zeros_found_by_scan": total, "zeros_compared": n, "worst_relative_difference": worst})
        print("(e) c=%d N=%d: the scan finds %d zeros of S (N = %d); %d compared with the library zeros, worst relative difference %.1e" % (
            c, N, total, N, n, worst), flush=True)
    return out


def main():
    res = {"a_sum_rule_test_vectors": []}
    for c in (13, 20):
        res["a_sum_rule_test_vectors"] += check_a(c)
    b, cc = check_b_c()
    res["b_test_function_in_span"] = b
    res["c_I_closed_form"] = cc
    res["d_double_precision"] = [check_d(13, 240, "p2048")]
    if (cm.RUNS / "zeros_c30_N280_p4608.json").exists():
        res["d_double_precision"].append(check_d(30, 280, "p4608"))
    res["e_scan_against_library"] = check_e()
    (cm.OUT / "checks.json").write_text(json.dumps(res, indent=1))
    print("done")


if __name__ == "__main__":
    main()
