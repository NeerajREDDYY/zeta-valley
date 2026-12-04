"""Experiment 13, part 2: the Monte Carlo error curve E(u), made robust, and the linearised quantities.

For every sample of unfolded random-matrix levels and every sharp cut u this script measures
    err      the error of the crossing of the band-limited staircase (the recipe of experiment 6c,
             with the grid crossing refined by a cubic Hermite step: no grid error)
    err_lin  the same with plain linear interpolation on the grid (what experiment 6c did)
    R, T, Q  the count deficit, slope and curvature of the band-limited staircase at the true level
and stores, per sample, the sums needed for rms values and their error bars (jackknife over samples).

Ensembles ("sets"):
    gue2000_floor   12 samples of 2000 GUE levels, cut rule of experiment 6c (regression check)
    gue2000         GUE, 2000 levels per sample (tridiagonal sampler of zv.surrogate)
    gue8000         GUE, 8000 levels per sample
    gue500          GUE, 500 levels per sample (sample-size dependence)
    cue1000         eigenangles of Haar unitary 1000 x 1000 matrices (independent generator, exact circle)
    cue300          the same with N = 300 (finite-N dependence)
    grid            GUE 2000 with 16, 32, 64, 128, 256 grid points per gap (grid dependence)

    PYTHONPATH=src .venv/bin/python experiments/exp13_montecarlo.py <set> <number of samples>
    PYTHONPATH=src .venv/bin/python experiments/exp13_montecarlo.py table      (collect -> montecarlo.json)

Outputs: results/exp13/mc_<set>.npz, results/exp13/montecarlo.json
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

from zv import RESULTS, surrogate
from zv import rmt_curve as rc

OUT = RESULTS / "exp13"
U_GRID = [0.1, 0.15, 0.2, 0.25, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0, 1.1, 1.25, 1.5, 1.75, 2.0, 2.5, 3.0, 4.0, 5.0, 6.0, 8.0, 10.0]
PROCS = int(os.environ.get("EXP13_PROCS", "4"))  # the lead allows 5 in total; one is kept for the other scripts
STATS = ["n", "nan", "multi", "e1", "e2", "e4", "el2", "R2", "R4", "RT2", "D2", "T1", "T2", "Q2", "R2T", "eRT", "abs_max"]

SETS = {
    "gue2000_floor": dict(kind="gue", n=2000, rule="floor", fine=64),
    "gue2000": dict(kind="gue", n=2000, rule="band", fine=64),
    "gue8000": dict(kind="gue", n=8000, rule="band", fine=64),
    "gue500": dict(kind="gue", n=500, rule="band", fine=64),
    "cue1000": dict(kind="cue", n=1000, rule="band", fine=64),
    "cue300": dict(kind="cue", n=300, rule="band", fine=64),
    "gue8000_small_u": dict(kind="gue", n=8000, rule="band", fine=64, u=[0.01, 0.02, 0.03, 0.05, 0.07]),
    "grid16": dict(kind="gue", n=2000, rule="band", fine=16),
    "grid32": dict(kind="gue", n=2000, rule="band", fine=32),
    "grid128": dict(kind="gue", n=2000, rule="band", fine=128),
    "grid256": dict(kind="gue", n=2000, rule="band", fine=256),
}


def sample_points(kind, n, seed):
    if kind == "gue":
        x = surrogate.gue_unfolded(n, seed)
        x = x - x[0] + 0.5
        return x, float(x[-1] + 0.5), False
    rng = np.random.default_rng([13, n, seed])
    return rc.cue_unfolded(n, rng), float(n), True


def stats_of(o, m_formula):
    """Per-cut sums from the output of rc.analyse_sample. m_formula: mean slope of the formula."""
    S = o["err"].shape[0]
    out = np.zeros((S, len(STATS)))
    for s in range(S):
        e, el, R, T, Q = o["err"][s], o["err_lin"][s], o["R"][s], o["T"][s], o["Q"][s]
        ok = np.isfinite(e)
        d2 = R / T - Q * R**2 / (2 * T**3)
        row = dict(
            n=ok.sum(), nan=(~ok).sum(), multi=(o["ncross"][s] > 1).sum(),
            e1=e[ok].sum(), e2=(e[ok] ** 2).sum(), e4=(e[ok] ** 4).sum(), el2=(el[ok] ** 2).sum(),
            R2=(R[ok] ** 2).sum(), R4=(R[ok] ** 4).sum(), RT2=((R / T)[ok] ** 2).sum(), D2=(d2[ok] ** 2).sum(),
            T1=T[ok].sum(), T2=(T[ok] ** 2).sum(), Q2=(Q[ok] ** 2).sum(), R2T=(R[ok] ** 2 * T[ok]).sum(),
            eRT=(e[ok] * (R / m_formula[s])[ok]).sum(), abs_max=np.abs(e[ok]).max(),
        )
        out[s] = [row[k] for k in STATS]
    return out


def work(args):
    name, seed = args
    cfg = SETS[name]
    x, L, periodic = sample_points(cfg["kind"], cfg["n"], seed)
    us = cfg.get("u", U_GRID)
    M = int(np.floor(max(us) * L)) + 2
    W = rc.mode_weights_sharp(us, L, M, cfg["rule"])
    o = rc.analyse_sample(x, L, W, periodic=periodic, fine=cfg["fine"])
    return seed, len(x) / L, stats_of(o, rc.mean_slope_sharp(us))


def run(name, n_samples):
    t0 = time.time()
    seeds = list(range(1, n_samples + 1))
    with get_context("spawn").Pool(PROCS) as pool:
        res = []
        for k, r in enumerate(pool.imap_unordered(work, [(name, s) for s in seeds]), 1):
            res.append(r)
            if k % 20 == 0 or k == len(seeds):
                print(f"{name}: {k}/{len(seeds)} samples, {time.time() - t0:.0f} s", flush=True)
    res.sort(key=lambda r: r[0])
    np.savez(OUT / f"mc_{name}.npz", seeds=np.array([r[0] for r in res]), density=np.array([r[1] for r in res]),
             stats=np.array([r[2] for r in res]), u=np.array(SETS[name].get("u", U_GRID)), names=np.array(STATS))
    print(f"{name}: saved, {time.time() - t0:.0f} s", flush=True)


def pooled(stats):
    """stats: (samples, cuts, len(STATS)). Returns dict of pooled values with jackknife errors."""
    ix = {k: i for i, k in enumerate(STATS)}
    tot = stats.sum(axis=0)
    loo = tot[None] - stats  # leave-one-out totals
    ns = stats.shape[0]

    def jk(fun):
        v = fun(tot)
        vv = np.array([fun(t) for t in loo])
        return v, np.sqrt((ns - 1) / ns * ((vv - vv.mean(axis=0)) ** 2).sum(axis=0))

    rms = lambda key: (lambda t: np.sqrt(t[:, ix[key]] / t[:, ix["n"]]))
    out = {}
    out["E"], out["E_err"] = jk(rms("e2"))
    out["E_grid_linear"], out["E_grid_linear_err"] = jk(rms("el2"))
    out["rms_R"], out["rms_R_err"] = jk(rms("R2"))
    out["rms_R_over_T"], out["rms_R_over_T_err"] = jk(rms("RT2"))
    out["rms_second_order"], out["rms_second_order_err"] = jk(rms("D2"))
    out["mean_T"], out["mean_T_err"] = jk(lambda t: t[:, ix["T1"]] / t[:, ix["n"]])
    out["var_T"], out["var_T_err"] = jk(lambda t: t[:, ix["T2"]] / t[:, ix["n"]] - (t[:, ix["T1"]] / t[:, ix["n"]]) ** 2)
    out["kurtosis_err"], _ = jk(lambda t: t[:, ix["e4"]] / t[:, ix["n"]] / (t[:, ix["e2"]] / t[:, ix["n"]]) ** 2)
    out["bias"], out["bias_err"] = jk(lambda t: t[:, ix["e1"]] / t[:, ix["n"]])
    out["ratio_E_over_grid_linear"], out["ratio_E_over_grid_linear_err"] = jk(lambda t: np.sqrt(t[:, ix["e2"]] / t[:, ix["el2"]]))
    out["ratio_E_over_rmsR"], out["ratio_E_over_rmsR_err"] = jk(lambda t: np.sqrt(t[:, ix["e2"]] / t[:, ix["R2"]]))
    out["levels"] = tot[:, ix["n"]]
    out["no_crossing"] = tot[:, ix["nan"]]
    out["several_crossings"] = tot[:, ix["multi"]]
    out["abs_max"] = stats[:, :, ix["abs_max"]].max(axis=0)
    return out


def table():
    res = {"u": U_GRID, "sets": {}}
    V = rc.var_R_sharp(U_GRID)
    m = rc.mean_slope_sharp(U_GRID)
    res["formula"] = {"var_R": [float(v) for v in V], "mean_slope": [float(v) for v in m],
                      "E_lin": [float(v) for v in np.sqrt(V) / m], "var_T": [float(v) for v in rc.var_slope_sharp(U_GRID)]}
    for name in SETS:
        p = OUT / f"mc_{name}.npz"
        if not p.exists():
            continue
        d = np.load(p)
        po = pooled(d["stats"])
        if "u" in SETS[name]:  # a set with its own values of u: separate small table
            us = SETS[name]["u"]
            f = rc.E_lin_sharp(us)
            res.setdefault("extra_sets", {})[name] = {"u": us, "E": po["E"].tolist(), "E_err": po["E_err"].tolist(), "E_lin": f.tolist(), "rms_R": po["rms_R"].tolist(),
                                                      "rms_R_err": po["rms_R_err"].tolist(), "samples": int(d["stats"].shape[0]), "levels": float(po["levels"][0])}
            print(f"\n=== {name}: {d['stats'].shape[0]} samples")
            for i, u in enumerate(us):
                print(f"  u={u:5.3f}  E(MC) {po['E'][i]:.5f} +- {po['E_err'][i]:.5f}   formula {f[i]:.5f}   MC/formula {po['E'][i] / f[i]:.4f} +- {po['E_err'][i] / f[i]:.4f}   "
                      f"rms(R)/sqrt(Var R formula) {po['rms_R'][i] / np.sqrt(rc.var_R_sharp(u)[0]):.4f} +- {po['rms_R_err'][i] / np.sqrt(rc.var_R_sharp(u)[0]):.4f}")
            continue
        entry = {k: [float(v) for v in vals] for k, vals in po.items()}
        entry["samples"] = int(d["stats"].shape[0])
        entry["config"] = SETS[name]
        entry["mean_density"] = float(d["density"].mean())
        if SETS[name]["kind"] == "cue":
            # exact Var R of the finite circular ensemble for the mode weights that were used
            N = SETS[name]["n"]
            Wm = rc.mode_weights_sharp(U_GRID, float(N), int(max(U_GRID) * N) + 2, SETS[name]["rule"])
            entry["var_R_exact_finite_N"] = [float(rc.var_R_cue_fourier(N, 0, Wm[i])) for i in range(len(U_GRID))]
        res["sets"][name] = entry
    (OUT / "montecarlo.json").write_text(json.dumps(res, indent=1))

    for name, e in res["sets"].items():
        print(f"\n=== {name}: {e['samples']} samples, {int(e['levels'][0])} levels, mean density {e['mean_density']:.5f}")
        if "var_R_exact_finite_N" in e:
            print("    rms(R) Monte Carlo / exact finite-N value: " + " ".join(f"{e['rms_R'][i] / np.sqrt(e['var_R_exact_finite_N'][i]):.4f}" for i in range(len(U_GRID))))
            print("    statistical error of that ratio:           " + " ".join(f"{e['rms_R_err'][i] / e['rms_R'][i]:.4f}" for i in range(len(U_GRID))))
            print("    exact finite-N / infinite-N (rms):         " + " ".join(f"{np.sqrt(e['var_R_exact_finite_N'][i] / V[i]):.4f}" for i in range(len(U_GRID))))
        print("    u     E(MC)    +-      E(6c grid) rms(R)/m  +-     formula  MC/formula  +-    R:MC/formula  rms(R/T)  E*m/rms(R) +-     meanT   varT   multi  none  kurt")
        for i, u in enumerate(U_GRID):
            f = res["formula"]["E_lin"][i]
            print(f"  {u:5.2f}  {e['E'][i]:.5f} {e['E_err'][i]:.5f}  {e['E_grid_linear'][i]:.5f}   {e['rms_R'][i] / m[i]:.5f} {e['rms_R_err'][i] / m[i]:.5f}  {f:.5f}   "
                  f"{e['E'][i] / f:.4f} {e['E_err'][i] / f:.4f}   {e['rms_R'][i] / np.sqrt(V[i]):.4f}      {e['rms_R_over_T'][i]:.5f}   {e['ratio_E_over_rmsR'][i] * m[i]:.4f} {e['ratio_E_over_rmsR_err'][i] * m[i]:.4f}  "
                  f"{e['mean_T'][i]:.4f} {e['var_T'][i]:.4f}  {int(e['several_crossings'][i]):5d} {int(e['no_crossing'][i]):4d}  {e['kurtosis_err'][i]:.2f}")


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True)
    if sys.argv[1] == "table":
        table()
    else:
        run(sys.argv[1], int(sys.argv[2]))
