"""Experiment 13, part 3: the best weight function for the prime sum, from the formula.

A cut is a weight w(f) on [0, u_max] (f = ln n / ln(t/2pi)), w(0) = 1. Here w is piecewise linear on
K equal intervals. The objective is the cluster-corrected error E_cluster of zv.rmt_curve (exact
variance of the linear response + exact response to one neighbour); the plain linear-response
formula E_lin is not accurate enough for tapers (it misses 20-40 %, see formula.log).

Variants optimised for each u_max:
    monotone_zero   1 >= w_1 >= ... >= w_K = 0        (what was asked: monotone, ends at zero)
    monotone_jump   1 >= w_1 >= ... >= w_K >= 0       (a jump at u_max is allowed)
    free            -1 <= w_i <= 2, no order imposed  (to see what the constraints cost)
and, for comparison, the one-parameter family of experiment 6d (flat to a*u_max, then linear).

    PYTHONPATH=src .venv/bin/python experiments/exp13_best_weight.py optimise
    PYTHONPATH=src .venv/bin/python experiments/exp13_best_weight.py mc <samples>     (Monte Carlo check)
    PYTHONPATH=src .venv/bin/python experiments/exp13_best_weight.py refine           (finer knots; a two-parameter family)

Outputs: results/exp13/best_weight.json, best_weight_mc.json
"""

from __future__ import annotations

import os

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("VECLIB_MAXIMUM_THREADS", "1")
os.environ.setdefault("NUMBA_NUM_THREADS", "1")

import json
import sys
import time
from multiprocessing import get_context

import numpy as np
from scipy.optimize import minimize

from zv import RESULTS, surrogate
from zv import rmt_curve as rc

OUT = RESULTS / "exp13"
U_MAX = [1.2, 1.6, 2.0, 3.0]
K = 10
A_GRID = [1.0, 0.75, 0.625, 0.5, 0.375, 0.3, 0.25, 0.2, 0.125, 0.0]
PROCS = int(os.environ.get("EXP13_PROCS", "4"))
HOLDOUT_U = [(1.2047311064582344, 1.2), (1.6063081419443128, 1.6)]  # primes up to 10^6 and 10^8 at zero number 10^6
MC_SEED0 = 5000  # Monte Carlo check uses GUE seeds 5001, 5002, ... (not used anywhere else)


def fast_E(knots, w_tail, u_max):
    """Objective during the optimisation: coarser grid than the final evaluation."""
    wt = rc.PLWeight(knots, np.concatenate([[1.0], w_tail]))
    return rc.cluster_E(wt, X=20.0, step=1.0 / (30.0 * u_max))["E_cluster"]


def optimise_one(u_max, variant, start, log):
    knots = np.linspace(0, u_max, K + 1)
    calls = [0]

    if variant == "free":
        def f(w):
            calls[0] += 1
            return np.log(fast_E(knots, w, u_max))
        res = minimize(f, start, method="SLSQP", bounds=[(-1, 2)] * K, options={"maxiter": 80, "ftol": 1e-9, "eps": 1e-5})
        w = res.x
    else:
        # steps p_i >= 0, w_i = 1 - sum_{j<=i} p_j
        def f(p):
            calls[0] += 1
            return np.log(fast_E(knots, 1 - np.cumsum(p), u_max))
        p0 = -np.diff(np.concatenate([[1.0], start]))
        cons = [{"type": "eq" if variant == "monotone_zero" else "ineq", "fun": lambda p: 1 - p.sum()}]
        if variant == "monotone_zero":
            p0 = p0 + (1 - p0.sum()) * np.eye(K)[-1]
        res = minimize(f, p0, method="SLSQP", bounds=[(0, 1)] * K, constraints=cons, options={"maxiter": 80, "ftol": 1e-9, "eps": 1e-5})
        w = 1 - np.cumsum(np.clip(res.x, 0, 1))
        w = np.clip(w, 0, 1)
        if variant == "monotone_zero":
            w[-1] = 0.0
    val = fast_E(knots, w, u_max)
    log(f"   u_max={u_max} {variant:14s} start E={fast_E(knots, start, u_max):.5f} -> {val:.5f}  ({calls[0]} evaluations, {res.message})")
    return w, val


def optimise():
    t0 = time.time()
    lines = []

    def log(s):
        print(s, flush=True)
        lines.append(s)

    result = {"K": K, "u_max": U_MAX, "by_u_max": {}}
    for u_max in U_MAX:
        knots = np.linspace(0, u_max, K + 1)
        entry = {"knots": knots.tolist(), "family": [], "weights": {}}
        log(f"u_max = {u_max}")
        for a in A_GRID:
            r = rc.cluster_E(rc.linear_family(a, u_max))
            entry["family"].append({"a": a, "E_lin": r["E_lin"], "E_pair": r["E_pair"], "E_cluster": r["E_cluster"]})
            log(f"   family a={a:5.3f}: E_lin {r['E_lin']:.5f}  E_cluster {r['E_cluster']:.5f}")
        starts = {f"a={a}": rc.linear_family(a, u_max)(knots[1:]) for a in (0.5, 0.25)}
        starts["a=0.25"][-1] = 0.0
        starts["a=0.5"][-1] = 0.0
        for variant in ("monotone_zero", "monotone_jump", "free"):
            best = None
            trial = dict(starts)
            if variant != "monotone_zero":
                trial["sharp"] = np.ones(K) * 0.999
            for name, st in trial.items():
                w, val = optimise_one(u_max, variant, st.copy(), log)
                if best is None or val < best[1]:
                    best = (w, val, name)
            w = best[0]
            wt = rc.PLWeight(knots, np.concatenate([[1.0], w]))
            r = rc.cluster_E(wt)
            entry["weights"][variant] = {"w_at_knots": [1.0] + [float(v) for v in w], "E_lin": r["E_lin"], "E_pair": r["E_pair"], "E_cluster": r["E_cluster"], "best_start": best[2]}
            log(f"   BEST {variant}: w = " + " ".join(f"{v:.3f}" for v in w) + f"   E_lin {r['E_lin']:.5f} E_cluster {r['E_cluster']:.5f}  ({time.time() - t0:.0f} s)")
        sharp = [e for e in entry["family"] if e["a"] == 1.0][0]["E_cluster"]
        entry["gain_over_sharp_cluster_formula"] = {k: 1 - v["E_cluster"] / sharp for k, v in entry["weights"].items()}
        entry["gain_over_sharp_cluster_formula"]["a=0.25"] = 1 - [e for e in entry["family"] if e["a"] == 0.25][0]["E_cluster"] / sharp
        log(f"   predicted gain over the sharp cut (cluster formula): " + ", ".join(f"{k} {100 * v:.1f}%" for k, v in entry["gain_over_sharp_cluster_formula"].items()))
        result["by_u_max"][str(u_max)] = entry
        (OUT / "best_weight.json").write_text(json.dumps(result, indent=1))
    (OUT / "best_weight_optimise.log").write_text("\n".join(lines) + "\n")


def power_weight(j, p, u_max, n=40):
    """Smooth two-parameter family: w(f) = 1 - (1 - j) (f/u_max)^p on [0, u_max], 0 beyond (jump j at u_max).
    Represented by a piecewise-linear weight with n pieces."""
    k = np.linspace(0, u_max, n + 1)
    return rc.PLWeight(k, 1 - (1 - j) * (k / u_max) ** p)


def refine():
    """Two more candidates, again from the formula only:
    jump_K20  the monotone weight with a free end value on 20 intervals (does a finer weight gain more?)
    power     the best member of the family 1 - (1-j) r^p (a closed form that is easy to quote)."""
    result = json.loads((OUT / "best_weight.json").read_text())
    lines = []

    def log(s):
        print(s, flush=True)
        lines.append(s)

    for u_max in U_MAX:
        e = result["by_u_max"][str(u_max)]
        sharp = [f for f in e["family"] if f["a"] == 1.0][0]["E_cluster"]
        k10 = rc.PLWeight(e["knots"], e["weights"]["monotone_jump"]["w_at_knots"])
        # ---- K = 20
        knots = np.linspace(0, u_max, 21)

        def f(pv):
            wt = rc.PLWeight(knots, np.concatenate([[1.0], 1 - np.cumsum(pv)]))
            return np.log(rc.cluster_E(wt, X=20.0, step=1.0 / (30.0 * u_max))["E_cluster"])

        p0 = -np.diff(k10(knots))
        res = minimize(f, p0, method="SLSQP", bounds=[(0, 1)] * 20, constraints=[{"type": "ineq", "fun": lambda pv: 1 - pv.sum()}],
                       options={"maxiter": 60, "ftol": 1e-9, "eps": 1e-5})
        w = np.clip(1 - np.cumsum(np.clip(res.x, 0, 1)), 0, 1)
        wt = rc.PLWeight(knots, np.concatenate([[1.0], w]))
        r = rc.cluster_E(wt)
        e["weights"]["jump_K20"] = {"knots": knots.tolist(), "w_at_knots": [float(v) for v in wt.w], "E_lin": r["E_lin"], "E_pair": r["E_pair"], "E_cluster": r["E_cluster"]}
        log(f"u_max={u_max} jump_K20: E_cluster {r['E_cluster']:.5f} (K=10: {e['weights']['monotone_jump']['E_cluster']:.5f})  w = " + " ".join(f"{v:.3f}" for v in w))
        # ---- power family
        g = lambda q: np.log(rc.cluster_E(power_weight(np.clip(q[0], 0, 1), max(q[1], 0.3), u_max), X=20.0, step=1.0 / (30.0 * u_max))["E_cluster"])
        res = minimize(g, [k10.w[-1], 1.7], method="Nelder-Mead", options={"xatol": 1e-3, "fatol": 1e-6})
        j, pw = float(np.clip(res.x[0], 0, 1)), float(res.x[1])
        wt = power_weight(j, pw, u_max)
        r = rc.cluster_E(wt)
        e["weights"]["power"] = {"knots": wt.knots.tolist(), "w_at_knots": [float(v) for v in wt.w], "j": j, "p": pw, "E_lin": r["E_lin"], "E_pair": r["E_pair"], "E_cluster": r["E_cluster"]}
        log(f"u_max={u_max} power family: j = {j:.4f}, p = {pw:.4f}, E_cluster {r['E_cluster']:.5f}")
        for name in ("jump_K20", "power"):
            e["gain_over_sharp_cluster_formula"][name] = 1 - e["weights"][name]["E_cluster"] / sharp
        log("   predicted gain over the sharp cut (cluster formula): " + ", ".join(f"{k} {100 * v:.1f}%" for k, v in e["gain_over_sharp_cluster_formula"].items()))
        (OUT / "best_weight.json").write_text(json.dumps(result, indent=1))
    (OUT / "best_weight_refine.log").write_text("\n".join(lines) + "\n")


# --------------------------------------------------------------------------- Monte Carlo check


def candidates():
    """List of (u_max, name, PLWeight) to be measured by Monte Carlo."""
    d = json.loads((OUT / "best_weight.json").read_text())
    out = []
    for u_max in d["u_max"]:
        e = d["by_u_max"][str(u_max)]
        for a in (1.0, 0.5, 0.375, 0.25, 0.125):
            out.append((u_max, f"a={a:g}", rc.linear_family(a, u_max)))
        for name, v in e["weights"].items():
            out.append((u_max, name, rc.PLWeight(v.get("knots", e["knots"]), v["w_at_knots"])))
    # the same shapes at the two values of u_max of the hold-out test on real primes (zeros near 10^6)
    for u_act, u_opt in HOLDOUT_U:
        for u_max, name, wt in [c for c in out if c[0] == u_opt]:
            out.append((u_act, name, wt.scaled(u_act)))
    return out


def mode_matrix(cands, L):
    M = int(np.floor(max(c[0] for c in cands) * L)) + 2
    f = np.arange(1, M + 1) / L
    W = np.zeros((len(cands), M))
    for i, (u_max, name, wt) in enumerate(cands):
        if name == "a=1":
            W[i] = np.clip(u_max * L - np.arange(1, M + 1) + 0.5, 0, 1)
        else:
            W[i] = wt(f)
    return W


def mc_work(seed):
    cands = candidates()
    x = surrogate.gue_unfolded(2000, seed)
    x = x - x[0] + 0.5
    L = float(x[-1] + 0.5)
    o = rc.analyse_sample(x, L, mode_matrix(cands, L), periodic=False)
    ok = np.isfinite(o["err"])
    return np.array([ok.sum(axis=1), np.where(ok, o["err"], 0.0) ** 2 @ np.ones(ok.shape[1]), (o["R"] ** 2).sum(axis=1), o["T"].sum(axis=1),
                     (o["ncross"] > 1).sum(axis=1), (~ok).sum(axis=1)]).T


def mc(n_samples):
    t0 = time.time()
    cands = candidates()
    seeds = [MC_SEED0 + k for k in range(1, n_samples + 1)]
    with get_context("spawn").Pool(PROCS) as pool:
        st = np.array(pool.map(mc_work, seeds, chunksize=2))  # (samples, cands, 6)
    tot = st.sum(axis=0)
    loo = tot[None] - st
    ns = len(seeds)
    jk = lambda fun: (fun(tot), np.sqrt((ns - 1) / ns * ((np.array([fun(t) for t in loo]) - np.array([fun(t) for t in loo]).mean(axis=0)) ** 2).sum(axis=0)))
    E, E_err = jk(lambda t: np.sqrt(t[:, 1] / t[:, 0]))
    rR, rR_err = jk(lambda t: np.sqrt(t[:, 2] / t[:, 0]))
    res = {"samples": ns, "levels_per_sample": 1400, "first_seed": seeds[0], "rows": []}
    sharp_index = {u: i for i, (u, name, _) in enumerate(cands) if name == "a=1"}
    print(f"Monte Carlo check: {ns} GUE samples of 2000 levels (seeds {seeds[0]}..{seeds[-1]}), {time.time() - t0:.0f} s")
    print("  u_max  weight           E(MC)     +-      gain over sharp +-     E_lin    E_cluster  cluster/MC  rms(R) MC/formula  mean slope MC/formula")
    for i, (u_max, name, wt) in enumerate(cands):
        j = sharp_index[u_max]
        gain, gain_err = jk(lambda t: 1 - np.sqrt((t[i, 1] / t[i, 0]) / (t[j, 1] / t[j, 0])))
        r = rc.cluster_E(wt)
        V, m = wt.var_R(), wt.slope()
        row = {"u_max": u_max, "weight": name, "E_mc": float(E[i]), "E_mc_err": float(E_err[i]), "gain_over_sharp": float(gain), "gain_err": float(gain_err),
               "E_lin": r["E_lin"], "E_pair": r["E_pair"], "E_cluster": r["E_cluster"], "rms_R_mc": float(rR[i]), "rms_R_mc_err": float(rR_err[i]),
               "rms_R_formula": float(np.sqrt(V)), "mean_slope_mc": float(tot[i, 3] / tot[i, 0]), "mean_slope_formula": float(m),
               "several_crossings": int(tot[i, 4]), "no_crossing": int(tot[i, 5])}
        res["rows"].append(row)
        print(f"  {u_max:6.4f}  {name:14s}  {E[i]:.5f} {E_err[i]:.5f}   {100 * gain:6.2f}% {100 * gain_err:.2f}%   {r['E_lin']:.5f}  {r['E_cluster']:.5f}   {r['E_cluster'] / E[i]:.4f}     "
              f"{rR[i] / np.sqrt(V):.4f}+-{rR_err[i] / np.sqrt(V):.4f}     {row['mean_slope_mc'] / m:.4f}   multi {row['several_crossings']} none {row['no_crossing']}")
    (OUT / "best_weight_mc.json").write_text(json.dumps(res, indent=1))


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True)
    if sys.argv[1] == "optimise":
        optimise()
    elif sys.argv[1] == "refine":
        refine()
    elif sys.argv[1] == "mc":
        mc(int(sys.argv[2]))
