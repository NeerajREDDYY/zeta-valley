"""Experiment 17, part 3: which zero makes the Davenport-Heilbronn form negative?

For the Davenport-Heilbronn function the Weil-form matrix tau has a negative
eigenvalue from a cut-off between 30.5 and 30.75.  Zero side of the form:

    <x, tau x> = sum over all zeros rho = 1/2 + i g of  xhat(g)^2 ,

a zero on the line (g real) gives xhat(g)^2 >= 0, a quadruple off the line
gives 4 Re(xhat(g)^2), which has no sign.  This script

  A. splits the Rayleigh quotient of the negative eigenvector into the
     contributions of the single zeros below height 790.3 (643 on the line,
     21 quadruples off it) and a remainder (all zeros above 790.3);
  B. removes the first quadruple from the matrix exactly (a rank-two change of
     each parity block), or moves it onto the line, and certifies the sign of
     the lowest eigenvalue of the modified matrix; then the same with the
     first k quadruples removed, for a list of cut-offs (certified inertia);
  C. tabulates |xhat(t)| on the critical line for the figure.

    PYTHONPATH=src ./.venv/bin/python experiments/exp17_decomp.py [A] [B] [C] [--N 240]

Output: results/exp17/decomp_A_N{N}.json, decomp_B_N{N}.json, decomp_C_N{N}.json
True zeros are read from results/exp4/zeros/ (not modified).
"""
from __future__ import annotations

import json
import math
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
from pathlib import Path

from flint import acb, arb, arb_mat

from zv import ccm
from zv import ccm_general as cg
from zv import ccm_checks as ck

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "exp17"
Z4 = ROOT / "results" / "exp4" / "zeros"
import os
WORKERS = int(os.environ.get("EXP17_WORKERS", "2"))


def load_zeros():
    """(online, offline): online = list of arb heights (first 110 to 2048
    bits, the rest floats good to about 1e-14); offline = list of (beta, gamma)
    arb (first 8 to 1024 bits, the rest floats good to about 1e-9)."""
    t = json.loads((Z4 / "dh.json").read_text())
    hp = json.loads((Z4 / "dh_offline_hp.json").read_text())
    online = [arb(h["mid"]) for h in t["online_hp"]]
    online += [arb(g) for g in t["online"][len(online):]]
    offline = [(arb(z["re"]), arb(z["im"])) for z in hp["zeros"]]
    offline += [(arb(b), arb(g)) for b, g in t["offline"][len(offline):]]
    return online, offline, t["T"]


def g_of(beta: arb, gamma: arb) -> acb:
    """rho = beta + i gamma = 1/2 + i g  ->  g = gamma - i (beta - 1/2)."""
    return acb(gamma, -(beta - arb(1) / 2))


def lowest_even_vector(E):
    """Approximate spectrum of the even block; polished eigenvector of the
    lowest eigenvalue.  Returns (x list, mu, r, approx eigenvalues)."""
    Emid = cg._mid_mat(E)
    ev, vec = cg._approx_spectrum(Emid, vectors=True)
    x, xx, mu, r, steps = cg._polish(E, Emid, vec)
    n = E.nrows()
    nrm = xx.sqrt()
    xs = [x[i, 0] / nrm for i in range(n)]
    return xs, mu, r, ev


def sci(x, d=6):
    return arb(x).mid().str(d, radius=False)


def prec_for(c: Fraction) -> int:
    return 512 if c <= 40 else (1024 if c <= 110 else 2048)


# --------------------------------------------------------------------------
# A: decomposition of the Rayleigh quotient of the lowest even eigenvector
# --------------------------------------------------------------------------
def part_A_one(job):
    cs, N = job
    c = Fraction(cs)
    spec = cg.davenport_heilbronn_spec()
    with ccm.working_precision(prec_for(c)):
        online, offline, T = load_zeros()
        tab, E, Om = ck.blocks(spec, c, N)
        L = tab["L"]
        x, mu, r, ev = lowest_even_vector(E)
        rows_on = []
        for k, g in enumerate(online, 1):
            v = ck.xhat(x, L, N, acb(g), "even")
            rows_on.append((k, g, 2 * v.real * v.real, v.real))   # zeros +g and -g
        rows_off = []
        for k, (b, gm) in enumerate(offline, 1):
            v = ck.xhat(x, L, N, g_of(b, gm), "even")
            v2 = v * v
            rows_off.append((k, b, gm, 4 * v2.real, v.real, v.imag))
        s_on = sum((t[2] for t in rows_on), arb(0))
        s_off = sum((t[3] for t in rows_off), arb(0))
        remainder = mu - s_on - s_off
        # where does the on-line part sit?
        def band(lo, hi):
            return sum((t[2] for t in rows_on if lo <= float(t[1].mid()) < hi), arb(0))
        # the same quadruples moved onto the line (double zeros at +-gamma)
        moved = []
        for k, (b, gm) in enumerate(offline, 1):
            v = ck.xhat(x, L, N, acb(gm), "even")
            moved.append(4 * v.real * v.real)
        out = {
            "cutoff": str(c), "cutoff_float": float(c), "N": N, "prec_bits": prec_for(c),
            "L": sci(L, 15),
            "lowest_even_eigenvalue": sci(mu, 12), "residual": r.str(3, radius=False),
            "certified_negative": bool(mu + r < 0),
            "approx_even_eigenvalues": [sci(t) for t in ev[:5]],
            "sum_online_below_T": sci(s_on, 10),
            "sum_offline_below_T": sci(s_off, 10),
            "remainder_zeros_above_T": sci(remainder, 10),
            "T": T,
            "online_by_band": {"0-62": sci(band(0, 62), 8), "62-85.7": sci(band(62, 85.7), 8),
                               "85.7-114.2": sci(band(85.7, 114.2), 8),
                               "114.2-200": sci(band(114.2, 200), 8),
                               "200-790.3": sci(band(200, 1000), 8)},
            "offline": [{"k": k, "beta": float(b.mid()), "gamma": float(gm.mid()),
                         "contribution": sci(con, 10), "re_xhat": sci(vr, 8), "im_xhat": sci(vi, 8),
                         "if_moved_onto_the_line": sci(moved[k - 1], 10)}
                        for (k, b, gm, con, vr, vi) in rows_off],
            "online": [{"k": k, "gamma": float(g.mid()), "contribution": sci(con, 8),
                        "xhat": sci(vr, 8)} for (k, g, con, vr) in rows_on],
            "largest_online_terms": [
                {"k": k, "gamma": float(g.mid()), "contribution": sci(con, 8)}
                for (k, g, con, vr) in sorted(rows_on, key=lambda t: -float(t[2].mid()) if abs(float(t[2].mid())) > 0 else 0)[:8]],
            # Rayleigh quotient of the same vector with quadruple 1 removed / moved
            "rayleigh_without_quadruple_1": sci(mu - rows_off[0][3], 10),
            "rayleigh_with_quadruple_1_on_the_line": sci(mu - rows_off[0][3] + moved[0], 10),
        }
    return out


def part_A(N, cutoffs):
    with ProcessPoolExecutor(WORKERS) as ex:
        res = list(ex.map(part_A_one, [(c, N) for c in cutoffs]))
    for o in res:
        print("c=%s N=%d: lambda %s | on-line %s | off-line %s (first: %s) | remainder %s"
              % (o["cutoff"], N, o["lowest_even_eigenvalue"], o["sum_online_below_T"],
                 o["sum_offline_below_T"], o["offline"][0]["contribution"],
                 o["remainder_zeros_above_T"]), flush=True)
    (OUT / ("decomp_A_N%d.json" % N)).write_text(json.dumps(res, indent=1))


# --------------------------------------------------------------------------
# B: the matrix with quadruples removed (or moved onto the line)
# --------------------------------------------------------------------------
def _minus(M, Q, sign=-1):
    n = M.nrows()
    return arb_mat([[M[i, j] + sign * Q[i, j] for j in range(n)] for i in range(n)])


def _inertia_adaptive(build, prec, max_prec=8192):
    """build() -> (E, O) at the current precision; returns (ne, no, prec)."""
    while True:
        with ccm.working_precision(prec):
            E, Om = build()
            ne = ck.inertia(E, 0)
            no = ck.inertia(Om, 0)
        if (ne is not None and no is not None) or prec >= max_prec:
            return ne, no, prec
        prec *= 2


def part_B_one(job):
    cs, N, kmax = job
    c = Fraction(cs)
    spec = cg.davenport_heilbronn_spec()
    t0 = time.time()
    out = {"cutoff": str(c), "cutoff_float": float(c), "N": N, "removed": []}
    for k in range(0, kmax + 1):
        def build(k=k):
            online, offline, T = load_zeros()
            tab, E, Om = ck.blocks(spec, c, N)
            L = tab["L"]
            for b, gm in offline[:k]:
                QE, _, _ = ck.quadruple_matrix(L, N, g_of(b, gm), "even")
                QO, _, _ = ck.quadruple_matrix(L, N, g_of(b, gm), "odd")
                E = _minus(E, QE)
                Om = _minus(Om, QO)
            return E, Om
        ne, no, prec = _inertia_adaptive(build, prec_for(c))
        row = {"quadruples_removed": k, "negative_even": ne, "negative_odd": no, "prec_bits": prec}
        # lowest eigenvalue of the modified blocks when they are positive definite
        if ne == 0 and no == 0:
            with ccm.working_precision(prec):
                E, Om = build()
                re_ = ck.lowest_certified(E)
                ro_ = ck.lowest_certified(Om)
                row["lowest_even"] = sci(re_["mu"], 8)
                row["lowest_even_proved"] = re_["lowest"]
                row["lowest_odd"] = sci(ro_["mu"], 8)
                row["lowest_odd_proved"] = ro_["lowest"]
        out["removed"].append(row)
        if ne == 0 and no == 0:
            break
    # first quadruple moved onto the line (a double zero at +-gamma_1)
    def build_moved():
        online, offline, T = load_zeros()
        tab, E, Om = ck.blocks(spec, c, N)
        L = tab["L"]
        b, gm = offline[0]
        for par in ("even", "odd"):
            Q, _, _ = ck.quadruple_matrix(L, N, g_of(b, gm), par)
            eh = ck.ehat_vector(L, N, acb(gm), par)
            a = [e.real for e in eh]
            n = len(a)
            P = arb_mat([[4 * a[i] * a[j] for j in range(n)] for i in range(n)])
            if par == "even":
                E = _minus(_minus(E, Q), P, +1)
            else:
                Om = _minus(_minus(Om, Q), P, +1)
        return E, Om
    ne, no, prec = _inertia_adaptive(build_moved, prec_for(c))
    out["first_quadruple_moved_onto_the_line"] = {"negative_even": ne, "negative_odd": no, "prec_bits": prec}
    out["seconds"] = round(time.time() - t0, 1)
    return out


def part_B(N, cutoffs, kmax=8):
    path = OUT / ("decomp_B_N%d.json" % N)
    done = {}
    if path.exists():
        done = {o["cutoff"]: o for o in json.loads(path.read_text())}
    todo = [(c, N, kmax) for c in cutoffs if str(Fraction(c)) not in done]
    with ProcessPoolExecutor(WORKERS) as ex:
        for o in ex.map(part_B_one, todo):
            done[o["cutoff"]] = o
            print("c=%s N=%d: " % (o["cutoff"], N)
                  + "; ".join("-%d quad.: %s+%s" % (r["quadruples_removed"], r["negative_even"], r["negative_odd"])
                              for r in o["removed"])
                  + " | moved: %s+%s  (%ss)" % (o["first_quadruple_moved_onto_the_line"]["negative_even"],
                                              o["first_quadruple_moved_onto_the_line"]["negative_odd"], o["seconds"]),
                  flush=True)
            res = sorted(done.values(), key=lambda o: o["cutoff_float"])
            path.write_text(json.dumps(res, indent=1))


# --------------------------------------------------------------------------
# C: |xhat(t)| on the line
# --------------------------------------------------------------------------
def part_C_one(job):
    cs, N, tmax, step = job
    c = Fraction(cs)
    spec = cg.davenport_heilbronn_spec()
    with ccm.working_precision(prec_for(c)):
        tab, E, Om = ck.blocks(spec, c, N)
        L = tab["L"]
        x, mu, r, ev = lowest_even_vector(E)
        ts, vals = [], []
        n = int(round(tmax / step))
        for i in range(1, n + 1):
            t = arb(i) * arb(Fraction(step).limit_denominator(10000).numerator) / Fraction(step).limit_denominator(10000).denominator
            v = ck.xhat(x, L, N, acb(t), "even").real
            ts.append(float(t.mid()))
            a = abs(v)
            vals.append(float(a.mid().log().mid() / arb(10).log().mid()) if a > 0 else -400.0)
        return {"cutoff": str(c), "cutoff_float": float(c), "N": N,
                "lowest_even_eigenvalue": sci(mu, 10), "t": ts, "log10_abs_xhat": vals}


def part_C(N, cutoffs, tmax=200.0, step=0.02):
    with ProcessPoolExecutor(WORKERS) as ex:
        res = list(ex.map(part_C_one, [(c, N, tmax, step) for c in cutoffs]))
    (OUT / ("decomp_C_N%d.json" % N)).write_text(json.dumps(res))
    for o in res:
        print("C: c=%s lambda %s, %d points" % (o["cutoff"], o["lowest_even_eigenvalue"], len(o["t"])), flush=True)


# --------------------------------------------------------------------------
# D: is the remainder of part A the contribution of the zeros above T?
# --------------------------------------------------------------------------
def part_D_one(job):
    """Predicted contribution of the zeros above T = 790.3 to the Rayleigh
    quotient, from the mean density of zeros (1/2pi) log(q t/2pi), q = 5:

        sum_{|gamma| > T} xhat(gamma)^2  ~  (4/L) (1/2pi) int_T^inf R(t)^2 [log(5t/2pi) + c_L(c)/sqrt(c)] dt,

    where xhat(t) = 2 L^-1/2 sin(tL/2) R(t), sin^2 is replaced by its mean
    1/2, and the last term (Landau's formula) is present only when the
    cut-off c is an integer.  With u = 1/t the integrand is smooth on
    [0, 1/T] apart from a logarithm at u = 0 (T is above the largest basis
    frequency 2 pi N / L).  Not rigorous; compared with the remainder of part A."""
    import mpmath as mp
    cs, N = job
    c = Fraction(cs)
    spec = cg.davenport_heilbronn_spec()
    with ccm.working_precision(prec_for(c)):
        online, offline, T = load_zeros()
        tab, E, Om = ck.blocks(spec, c, N)
        L = tab["L"]
        x, mu, r, ev = lowest_even_vector(E)
        lam_c = 0.0
        if c.denominator == 1:
            for k, wt in tab["weights"]:
                if k == c:
                    lam_c = float(wt.mid())
        dps = 120
        xs = [x_.mid().str(dps, radius=False) for x_ in x]
        Ls = L.mid().str(dps, radius=False)
    mp.mp.dps = dps
    xm = [mp.mpf(t) for t in xs]
    Lm = mp.mpf(Ls)
    w = [2 * mp.pi * n / Lm for n in range(N + 1)]
    basis_max = float(w[N])
    s2 = mp.sqrt(2)

    def P(u):
        tot = xm[0]
        for n in range(1, N + 1):
            tot += s2 * xm[n] / (1 - (w[n] * u) ** 2)
        return tot

    land = lam_c / mp.sqrt(mp.mpf(c.numerator) / c.denominator)

    def integrand(u):
        if u == 0:
            return mp.mpf(0)
        return P(u) ** 2 * (mp.log(5 / (2 * mp.pi * u)) + land)

    val = mp.quad(integrand, mp.linspace(0, 1 / mp.mpf(T), 9))
    pred = (4 / Lm) * val / (2 * mp.pi)
    return {"cutoff": str(c), "N": N, "T": T, "basis_max_frequency": basis_max,
            "predicted_contribution_of_zeros_above_T": mp.nstr(pred, 8),
            "sum_of_coefficients_P0": mp.nstr(P(mp.mpf(0)), 8),
            "landau_term_c_L(c)/sqrt(c)": float(land)}


def part_D(N, cutoffs):
    A = {o["cutoff"]: o for o in json.loads((OUT / ("decomp_A_N%d.json" % N)).read_text())}
    with ProcessPoolExecutor(WORKERS) as ex:
        res = list(ex.map(part_D_one, [(c, N) for c in cutoffs]))
    for o in res:
        rem = A[o["cutoff"]]["remainder_zeros_above_T"]
        o["remainder_from_part_A"] = rem
        o["ratio_remainder_over_prediction"] = float(rem) / float(o["predicted_contribution_of_zeros_above_T"])
        print("D: c=%s remainder %s predicted %s ratio %.4f" % (o["cutoff"], rem,
              o["predicted_contribution_of_zeros_above_T"], o["ratio_remainder_over_prediction"]), flush=True)
    (OUT / ("decomp_D_N%d.json" % N)).write_text(json.dumps(res, indent=1))


def main():
    args = sys.argv[1:]
    N = 240
    if "--N" in args:
        N = int(args[args.index("--N") + 1])
    parts = [a for a in args if a in ("A", "B", "C", "D")] or ["A", "B", "C", "D"]
    OUT.mkdir(parents=True, exist_ok=True)
    if "A" in parts:
        part_A(N, ["30", "61/2", "123/4", "31", "32", "65/2", "67/2", "34"])
    if "B" in parts:
        part_B(N, ["61/2", "123/4", "31", "63/2", "32", "33", "34", "35", "36", "38", "40", "42",
                   "44", "46", "48", "50", "55", "60", "70", "80", "100"])
    if "C" in parts:
        part_C(N, ["30", "123/4", "32", "34"])
    if "D" in parts:
        part_D(N, ["30", "61/2", "123/4", "31", "32", "65/2", "67/2", "34"])


if __name__ == "__main__":
    main()
