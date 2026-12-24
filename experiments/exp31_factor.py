"""Experiment 31, task A: the factor G of the lowest state at the ring points.

    PYTHONPATH=src:experiments ./.venv/bin/python experiments/exp31_factor.py            (every stored ground state)
    PYTHONPATH=src:experiments ./.venv/bin/python experiments/exp31_factor.py 80:704     (one of them)
    PYTHONPATH=src:experiments ./.venv/bin/python experiments/exp31_factor.py constants  (the limit constants)

For one stored ground state (c, N), with unit norm:

    G_j   = [ (-1)^j xi_j / xi_0 ] / [ Xi(t_j) / Xi(0) ]          the factor at the ring point t_j
    rest  = ln G_j - c g(x_j) - f1(x_j),   x_j = t_j / (4 pi c) = j / N*
    Kn    = Xi(0)^2 / F(0)^2 = Xi(0)^2 / (L xi_0^2)               (its limit for large c is 0.31975)
    <t^2> = 2 sum_j xi_j^2 t_j^2

and, where the prolate guess B is known (theory helper of experiment 24 for c = 5 ... 50, 100, 200;
exp31_prolate.py for the others):

    D_j   = ln G_j - ln G_B,j = ln[ (-1)^j xi_j / xi_0 ] - ln[ B_j / B_0 ]
    kappa = mean of D_j / s_j^2 over the ring points with s = t/c below 3 (the helper's definition),
            and D / s^2 at the ring point nearest to s = 8.

Output: results/exp31/runs/factor_c<c>_N<N>.json and results/exp31/runs/constants.json.
Everything is plain high-precision arithmetic (python-flint used as a calculator); not certified.
"""
from __future__ import annotations

import json
import math
import sys
import time

import mpmath as mp
from flint import arb, ctx

import exp31_common as ec


def constants():
    """Limit constants: K_limit = (1/2pi) int Xi(t)^2 dt  and  <t^2> = int t^2 Xi^2 / int Xi^2.
    (If F = a Xi has unit norm, (1/2pi) int F^2 = 1, then Xi(0)^2 / F(0)^2 = (1/2pi) int Xi^2.)"""
    mp.mp.dps = 40

    def Xi(t):
        s = mp.mpc(0.5, t)
        return mp.re(s * (s - 1) / 2 * mp.pi ** (-s / 2) * mp.gamma(s / 2) * mp.zeta(s))

    x0 = Xi(0)
    edges = list(range(0, 201, 5))
    i0 = 2 * mp.quad(lambda t: Xi(t) ** 2, edges)
    i2 = 2 * mp.quad(lambda t: t * t * Xi(t) ** 2, edges)
    # limit of the integral part I_k of experiment 28 (I_k = sum_j xi_j^2 z^2 / (z^2 - t_j^2)) for the first zeros:
    # I_k(limit) = int Xi(t)^2 gamma^2 / (gamma^2 - t^2) dt / int Xi(t)^2 dt   (the integrand is regular at t = gamma, Xi(gamma) = 0)
    i_lim = []
    for k in range(1, 6):
        gam = mp.im(mp.zetazero(k))
        ed = sorted(set(edges + [gam]))
        ik = 2 * mp.quad(lambda t: Xi(t) ** 2 * gam ** 2 / (gam ** 2 - t * t), ed)
        i_lim.append({"k": k, "gamma": mp.nstr(gam, 20), "I_limit": mp.nstr(ik / i0, 15),
                      "first_term_only": mp.nstr(1 + (i2 / i0) / gam ** 2, 15)})
    out = {"Xi_at_0": mp.nstr(x0, 25), "K_limit": mp.nstr(i0 / (2 * mp.pi), 20),
           "mean_t2_limit": mp.nstr(i2 / i0, 20), "K_limit_quoted_in_exp24": ec.K_LIMIT_QUOTED,
           "I_limit_first_zeros": i_lim,
           "note": "K_limit = (1/2pi) * integral of Xi(t)^2 over the real line; integration range |t| < 200. "
                   "I_limit = limit for large c of the integral part I_k of experiment 28; first_term_only = 1 + <t^2>/gamma^2"}
    (ec.RUNS / "constants.json").write_text(json.dumps(out, indent=1))
    print("constants: K_limit = %s, <t^2> limit = %s" % (out["K_limit"], out["mean_t2_limit"]), flush=True)


def model_b(c: int):
    """ln |B_j / B_0| and sign of B_j / B_0 on the ring points, or None."""
    p = ec.RUNS / ("modelB_c%d.json" % c)
    if p.exists():
        d = json.load(open(p))
        return d["ln_abs_B_over_B0"], d["sign"], str(p.relative_to(ec.RESULTS.parent))
    p = ec.HELPER / ("t3_c%d.json" % c)
    if p.exists():
        d = json.load(open(p))
        sub = d["sub"]
        ctx.prec = 256
        rows = [r for r in d["rows"] if r["j"] % sub == 0]
        b0 = arb(rows[0]["B_re"])
        ln, sg = [], []
        for r in rows:
            q = arb(r["B_re"]) / b0
            ln.append(ec.lnf(q))
            sg.append(1 if q > 0 else -1)
        return ln, sg, str(p.relative_to(ec.RESULTS.parent))
    return None


def one(c: int, N: int, force: bool = False):
    out_path = ec.RUNS / ("factor_c%d_N%d.json" % (c, N))
    if out_path.exists() and not force:
        return
    t0 = time.time()
    G = ec.load_ground(c, N)
    prec = ctx.prec
    xi, L, eps = G["xi"], G["L"], G["eps"]
    ns = ec.n_star(c)
    ln_xi0 = ec.ln_abs_Xi(0)
    ctx.prec = prec
    step = 2 * arb.pi() / L
    jtop = min(N, int(1.30 * ns))
    x, lnG, sign, rest = [], [], [], []
    for j in range(1, jtop + 1):
        t = step * j
        ctx.prec = max(256, int(1.2 * float(t)) + 128)
        s = ec.acb(arb("0.5"), t)
        X = ec._xi_complex(s).real
        ctx.prec = prec
        ratio = xi[j] / xi[0] * (1 if j % 2 == 0 else -1)
        lg = ec.lnf(ratio) - (ec.lnf(X) - ln_xi0)
        sg = (1 if ratio > 0 else -1) * (1 if X > 0 else -1)
        xj = j / ns
        x.append(xj)
        lnG.append(lg)
        sign.append(sg)
        rest.append(lg - c * ec.g_closed(xj) - ec.f1_closed(xj) if xj < 1 else None)
    neg = [i for i, sg in enumerate(sign) if sg < 0]
    Kn = math.exp(2 * ln_xi0 - float(L.log()) - 2 * ec.lnf(xi[0]))
    mean_t2 = float((2 * sum((xi[j] * xi[j] * (step * j) ** 2 for j in range(1, N + 1)), arb(0))).mid())
    out = {
        "c": c, "N": N, "N_over_Nstar": N / ns, "source": G["path"], "digits_in_file": G["digits"],
        "file_prec_bits": G["file_prec_bits"], "xi_max_radius": G["xi_max_radius"],
        "eps": eps.mid().str(20, radius=False), "ln_eps": ec.lnf(eps),
        "rho_large_c_form": math.exp(ec.lnf(eps) - ec.ln_delta4_large_c(c)),
        "Kn": Kn, "mean_t2": mean_t2, "ln_abs_xi0": ec.lnf(xi[0]),
        "x": x, "lnG": lnG, "sign_of_G": sign, "rest": rest,
        "first_negative_G_at_x": x[neg[0]] if neg else None,
        "first_negative_G_at_s": 4 * math.pi * x[neg[0]] if neg else None,
        "number_of_negative_G_below_x_0.98": sum(1 for i in neg if x[i] < 0.98),
    }
    # the prolate guess, where it is known
    mb = model_b(c)
    if mb is not None:
        lnB, sgB, src = mb
        ctx.prec = prec
        s_of = lambda j: 4 * math.pi * j / ns
        D = []
        for j in range(1, min(jtop, len(lnB) - 1) + 1):
            if s_of(j) > 12.4:
                break
            # ln G_meas - ln G_B = ln[(-1)^j xi_j/xi_0] - ln[B_j/B_0]; Xi drops out
            ratio = xi[j] / xi[0] * (1 if j % 2 == 0 else -1)
            D.append(ec.lnf(ratio) - lnB[j] if (ratio > 0) == (sgB[j] > 0) else None)
        low = [D[j - 1] / s_of(j) ** 2 for j in range(1, len(D) + 1) if s_of(j) < 3.0 and D[j - 1] is not None]
        j8 = int(round(8.0 * ns / (4 * math.pi)))
        out.update({
            "modelB_source": src, "D_meas_minus_B": D,
            "kappa_s_below_3": sum(low) / len(low) if low else None,
            "kappa_s_below_3_points": len(low),
            "kappa_at_s_8": D[j8 - 1] / s_of(j8) ** 2 if j8 <= len(D) and D[j8 - 1] is not None else None,
        })
    out["seconds"] = time.time() - t0
    out_path.write_text(json.dumps(out))
    print("factor c=%d N=%d (N/N* = %.2f, %s, %d digits): Kn = %.6f, rho(large-c form) = %.4f, kappa(s<3) = %s, "
          "G < 0 first at x = %s, %.0f s" % (
              c, N, N / ns, G["path"], G["digits"], Kn, out["rho_large_c_form"],
              "%.3e" % out["kappa_s_below_3"] if out.get("kappa_s_below_3") is not None else "-",
              "%.4f" % out["first_negative_G_at_x"] if neg else "none", out["seconds"]), flush=True)


def main():
    ec.RUNS.mkdir(parents=True, exist_ok=True)
    args = sys.argv[1:]
    if args and args[0] == "constants":
        constants()
        return
    force = "force" in args
    args = [a for a in args if a != "force"]
    jobs = [tuple(int(v) for v in a.split(":")) for a in args] if args else ec.all_ground_files()
    for c, N in jobs:
        if N < 0.85 * ec.n_star(c):
            continue                         # matrices far below the size rule are not part of this experiment
        one(c, N, force)


if __name__ == "__main__":
    main()
