"""Experiment 13, part 4: why are the errors for LOW zeros below the random-matrix curve?

Explanation tested: the pair statistics of low zeros differ from the sine-kernel ones (Bogomolny and
Keating 1996: stronger repulsion at short distance, long-range structure from the primes), and the
error formula of part 1 feels them through its "diagonal" term.

For the linear response of the sharp cut,  Var R = diag + off  with
    diag = int R2(x) h_u(x)^2 dx                   (one neighbour at a time: needs only the pair correlation R2)
    off  = int int R3(0, x, y) h_u(x) h_u(y) dx dy   (two different neighbours: needs the triple correlation)
For the sine kernel both are known in closed form (zv.rmt_curve.pieces_sharp).

For each window of true zeros (unfolded with the smooth count, mean gap 1) and each u this script measures
    E_zeros     the error of the band-limited-staircase recipe applied to the true zeros (no primes)
    Var R, diag, off   directly from the zeros (diag = mean over n of sum_j h(x_n - x_j)^2)
and compares with
    GUE         closed forms and the Monte Carlo curve
    diag_BK     int R2_BK(x) h_u(x)^2 dx with the Bogomolny-Keating pair correlation at the height of the window
Prediction of the explanation ("only the pair correlation changes"; the pair correlation also enters the
second term through its two-point part, see bk_shifts):
    E_zeros / E_GUE = sqrt(1 + (diag shift + stat shift) / VarR_GUE).
The same analysis on GUE samples is the control (it must give ratio 1).

    PYTHONPATH=src .venv/bin/python experiments/exp13_low_zeros.py
    PYTHONPATH=src .venv/bin/python experiments/exp13_low_zeros.py tapers     (after the first; tapered weights)

Outputs: results/exp13/low_zeros.json, low_zeros_tapers.json
"""

from __future__ import annotations

import json
import os

os.environ.setdefault("NUMBA_NUM_THREADS", "1")

import numpy as np
from numba import njit
from scipy.interpolate import CubicSpline
from scipy.special import sici

from zv import DATA, RESULTS, surrogate
from zv import primesum as ps
from zv import rmt_curve as rc

OUT = RESULTS / "exp13"
U_LIST = [0.25, 0.5, 0.8, 1.0, 1.5, 2.0, 3.0]
WINDOWS = [(101, 1000), (1001, 2000), (2001, 5000), (9001, 11000), (20001, 30000), (80001, 99000)]
MARGIN = 600   # zeros kept on each side of a window for the periodic recipe
NEIGH = 400    # neighbours on each side in the pair sums
X_MAX = 80.0   # range of the Bogomolny-Keating integrals (mean gaps)


def h_tail(d, u):
    return 0.5 * np.sign(d) - sici(2 * np.pi * u * d)[0] / np.pi


def pair_sums(x, idx, u):
    """For the points idx of x: R_n = sum_{j != n} h(x_n - x_j) and D_n = sum_{j != n} h(x_n - x_j)^2,
    over the NEIGH nearest neighbours on each side (infinite-line h)."""
    R = np.zeros(len(idx))
    D = np.zeros(len(idx))
    for q, n in enumerate(idx):
        lo, hi = max(0, n - NEIGH), min(len(x), n + NEIGH + 1)
        d = x[n] - np.delete(x[lo:hi], n - lo)
        hv = h_tail(d, u)
        R[q], D[q] = hv.sum(), (hv**2).sum()
    return R, D


def jack(values_by_block, fun):
    """Jackknife over blocks: values_by_block is a list of per-block arrays of sums."""
    tot = values_by_block.sum(axis=0)
    loo = tot[None] - values_by_block
    v = fun(tot)
    vv = np.array([fun(t) for t in loo])
    nb = len(values_by_block)
    return float(v), float(np.sqrt((nb - 1) / nb * ((vv - vv.mean()) ** 2).sum()))


def analyse(x_all, i0, i1, label, gue_ref, block=50):
    """x_all: unfolded points (mean gap 1); the window is x_all[i0:i1]."""
    lo, hi = max(0, i0 - MARGIN), min(len(x_all), i1 + MARGIN)
    x = x_all[lo:hi]
    x = x - x[0] + 0.5
    L = float(x[-1] + 0.5)
    idx = np.arange(i0 - lo, i1 - lo)
    M = int(np.floor(max(U_LIST) * L)) + 2
    o = rc.analyse_sample(x, L, rc.mode_weights_sharp(U_LIST, L, M, "band"), periodic=False, idx=idx)
    rows = []
    nb = len(idx) // block
    cut = lambda a: a[: nb * block].reshape(nb, block)
    for k, u in enumerate(U_LIST):
        R, D = pair_sums(x, idx, u)
        e = o["err"][k]
        e = np.where(np.isfinite(e), e, 0.0)
        sums = np.stack([cut(e**2).sum(axis=1), cut(R**2).sum(axis=1), cut(D).sum(axis=1), cut(o["R"][k] ** 2).sum(axis=1), np.full(nb, block)], axis=1)
        A, B, C_out, D_in = rc.pieces_sharp(u)
        V_g, diag_g, off_g = (A - B - C_out + D_in) / rc.TWO_PI2, (A - C_out - D_in) / rc.TWO_PI2, (2 * D_in - B) / rc.TWO_PI2
        E, E_err = jack(sums, lambda t: np.sqrt(t[0] / t[4]))
        V, V_err = jack(sums, lambda t: t[1] / t[4])
        dg, dg_err = jack(sums, lambda t: t[2] / t[4])
        of, of_err = jack(sums, lambda t: (t[1] - t[2]) / t[4])
        Vp, _ = jack(sums, lambda t: t[3] / t[4])
        rows.append({"window": label, "u": u, "levels": int(nb * block), "E": E, "E_err": E_err, "E_gue_mc": gue_ref[u],
                     "var_R": V, "var_R_err": V_err, "var_R_periodic_recipe": Vp, "diag": dg, "diag_err": dg_err, "off": of, "off_err": of_err,
                     "var_R_gue": V_g, "diag_gue": diag_g, "off_gue": off_g})
    return rows


def c_h(s, u):
    """Autocorrelation of the tail function, int h_u(x) h_u(x + s) dx = (1/(2 pi^2)) int_u^inf cos(2 pi f s)/f^2 df."""
    a = 2 * np.pi * np.abs(s)
    return (np.cos(a * u) / u - a * (np.pi / 2 - sici(a * u)[0])) / rc.TWO_PI2


def bk_shifts(rho_list, u_list):
    """What the Bogomolny-Keating pair correlation R2_BK changes in Var R, relative to the sine kernel.
    With Y2 = 1 - R2 and Y3 the two- and three-point cluster functions,
        Var R = [int h^2 - int int Y2(x-y) h(x) h(y)]  -  int Y2(x) h(x)^2 dx  +  int int Y3(0,x,y) h(x) h(y),
    so a change dR2 of the pair correlation alone changes Var R by
        diag shift = int dR2(x) h_u(x)^2 dx        (the neighbour-by-neighbour term)
        stat shift = int dR2(s) c_h(s) ds          (the two-point part of the term with two different neighbours)
    The second integrand decays slowly and feels the primes one by one; it is cut smoothly (cos^2 from
    X_MAX/2 to X_MAX), which blurs the cut u by about 1/X_MAX. R2_BK is averaged over the densities rho_list
    (heights across the window), tabulated with step 0.05 and splined."""
    xc = np.arange(0.025, X_MAX + 0.2, 0.05)
    r2 = np.mean([rc.bk_pair_correlation(xc, rho) for rho in rho_list], axis=0)
    diff = CubicSpline(np.concatenate([[0.0], xc]), np.concatenate([[0.0], r2 - (1 - np.sinc(xc) ** 2)]))
    step = 0.002
    xf = (np.arange(int(X_MAX / step)) + 0.5) * step
    taper = np.where(xf < X_MAX / 2, 1.0, np.cos(0.5 * np.pi * (xf - X_MAX / 2) / (X_MAX / 2)) ** 2)
    diag, stat = {}, {}
    for u in u_list:
        diag[u] = float(2 * np.sum(diff(xf) * h_tail(xf, u) ** 2) * step)
        stat[u] = float(2 * np.sum(diff(xf) * c_h(xf, u) * taper) * step)
    return diag, stat, xc, r2


def main():
    mc = json.loads((OUT / "montecarlo.json").read_text())
    ref_set = "gue8000" if "gue8000" in mc["sets"] else "gue2000"
    gue_ref = {u: mc["sets"][ref_set]["E"][mc["u"].index(u)] for u in U_LIST}
    res = {"u": U_LIST, "gue_reference_set": ref_set, "rows": [], "bk": {}}

    # ---- control: the same analysis on GUE samples
    print("Control: GUE samples (3 x 8000 levels). Columns as below.", flush=True)
    ctrl = []
    for seed in (9001, 9002, 9003):
        xg = surrogate.gue_unfolded(8000, seed)
        ctrl.append(analyse(xg, MARGIN, 8000 - MARGIN, f"GUE seed {seed}", gue_ref))
    for k, u in enumerate(U_LIST):
        E = np.sqrt(np.mean([c[k]["E"] ** 2 for c in ctrl]))
        V = np.mean([c[k]["var_R"] for c in ctrl])
        dg = np.mean([c[k]["diag"] for c in ctrl])
        of = np.mean([c[k]["off"] for c in ctrl])
        r = ctrl[0][k]
        res["rows"].append({"window": "GUE control", "u": u, "levels": 3 * r["levels"], "E": float(E), "E_gue_mc": gue_ref[u], "var_R": float(V), "diag": float(dg), "off": float(of),
                            "var_R_gue": r["var_R_gue"], "diag_gue": r["diag_gue"], "off_gue": r["off_gue"]})
        print(f"  GUE control u={u:4.2f}: E/E_GUE {E / gue_ref[u]:.3f}   VarR/GUE {V / r['var_R_gue']:.3f}   diag/GUE {dg / r['diag_gue']:.3f}   off: {of:+.5f} (GUE {r['off_gue']:+.5f})", flush=True)

    # ---- true zeros
    zeros = np.load(DATA / "zeros_float_100000.npy")
    x_all = ps.smooth_count(zeros)
    todo = [(f"{a}-{b}", x_all, a - 1, b, zeros[a - 1 : b]) for a, b in WINDOWS]
    d6 = np.load(RESULTS / "exp6" / "predictions_1e6.npz")
    x6 = ps.smooth_count(d6["zero"])
    todo.append(("near 10^6 (1000 zeros)", x6, 150, 850, d6["zero"][150:850]))
    for label, xs, i0, i1, heights in todo:
        rows = analyse(xs, i0, i1, label, gue_ref)
        q = np.quantile(heights, [0.1, 0.3, 0.5, 0.7, 0.9])
        rho = np.log(q / (2 * np.pi)) / (2 * np.pi)
        shift, stat, xc, r2 = bk_shifts(rho, U_LIST)
        res["bk"][label] = {"rho": rho.tolist(), "x": xc[:400].tolist(), "R2": r2[:400].tolist()}
        print(f"\nZeros {label}: heights {heights[0]:.0f} to {heights[-1]:.0f}, density {rho[0]:.3f} to {rho[-1]:.3f}", flush=True)
        print("    u    E_zeros  +-     E/E_GUE  +-    | diag-diag_GUE  +-     BK predicts | VarR-VarR_GUE  +-     BK two-point predicts | sqrt(VarR/GUE) +-   | E ratio predicted: diag only, full two-point")
        for r in rows:
            u = r["u"]
            r["diag_bk_minus_gue"] = shift[u]
            r["stat_bk_minus_gue"] = stat[u]
            r["E_ratio"] = r["E"] / r["E_gue_mc"]
            r["E_ratio_err"] = r["E_err"] / r["E_gue_mc"]
            r["E_ratio_predicted_bk_diag_only"] = float(np.sqrt(max(1 + shift[u] / r["var_R_gue"], 0.0)))
            r["E_ratio_predicted_bk"] = float(np.sqrt(max(1 + (shift[u] + stat[u]) / r["var_R_gue"], 0.0)))
            r["E_ratio_from_measured_var_R"] = float(np.sqrt(r["var_R"] / r["var_R_gue"]))
            res["rows"].append(r)
            print(f"  {u:4.2f}  {r['E']:.5f} {r['E_err']:.5f}  {r['E_ratio']:.3f} {r['E_ratio_err']:.3f}  |  {r['diag'] - r['diag_gue']:+.5f} {r['diag_err']:.5f}  {shift[u]:+.5f}  |  "
                  f"{r['var_R'] - r['var_R_gue']:+.5f} {r['var_R_err']:.5f}  {shift[u] + stat[u]:+.5f}  |  {r['E_ratio_from_measured_var_R']:.3f} {0.5 * r['var_R_err'] / r['var_R']:.3f}  |  "
                  f"{r['E_ratio_predicted_bk_diag_only']:.3f}  {r['E_ratio_predicted_bk']:.3f}", flush=True)
        (OUT / "low_zeros.json").write_text(json.dumps(res, indent=1))


def tapers():
    """The same question for tapered weights (F6.16: with tapers the low zeros are up to 33 % below the
    random-matrix prediction). Measured: the recipe with the weight applied to the true zeros, divided by the
    random-matrix Monte Carlo value for the same weight (best_weight_mc.json). Predicted: the pair term of the
    cluster formula with the Bogomolny-Keating pair correlation in place of 1 - S^2,
        E_zeros^2 = E_GUE^2 + 2 int_0^20 [R2_BK(d) - (1 - S(d)^2)] x1(d)^2 dd,
    x1(d) = exact response to one neighbour at distance d (zv.rmt_curve.single_neighbour_response)."""
    lz = json.loads((OUT / "low_zeros.json").read_text())
    bm = json.loads((OUT / "best_weight_mc.json").read_text())
    bw = json.loads((OUT / "best_weight.json").read_text())
    zeros = np.load(DATA / "zeros_float_100000.npy")
    x_all = ps.smooth_count(zeros)
    res = {"rows": []}
    cands = []
    for um in (1.6, 2.0, 3.0):
        e = bw["by_u_max"][str(um)]
        for a in (1.0, 0.5, 0.25):
            cands.append((um, f"a={a:g}", rc.linear_family(a, um)))
        cands.append((um, "monotone_jump", rc.PLWeight(e["knots"], e["weights"]["monotone_jump"]["w_at_knots"])))
    ref = {(r["u_max"], r["weight"]): r["E_mc"] for r in bm["rows"]}
    step = 0.005
    d = (np.arange(int(20.0 / step)) + 0.5) * step
    x1 = {}
    for um, name, wt in cands:
        x1[(um, name)] = rc.single_neighbour_response(rc.StepFunctions(wt), d)[0]
    print("Tapered weights on low zeros: measured E / E_GUE (+-) and the prediction from the Bogomolny-Keating pair correlation")
    for a, b in WINDOWS:
        label = f"{a}-{b}"
        tab = lz["bk"][label]
        diff = CubicSpline(np.concatenate([[0.0], tab["x"]]), np.concatenate([[0.0], np.array(tab["R2"]) - (1 - np.sinc(np.array(tab["x"])) ** 2)]))
        i0, i1 = a - 1, b
        lo, hi = max(0, i0 - MARGIN), min(len(x_all), i1 + MARGIN)
        x = x_all[lo:hi]
        x = x - x[0] + 0.5
        L = float(x[-1] + 0.5)
        idx = np.arange(i0 - lo, i1 - lo)
        M = int(np.floor(3.0 * L)) + 2
        f = np.arange(1, M + 1) / L
        W = np.array([np.clip(um * L - np.arange(1, M + 1) + 0.5, 0, 1) if name == "a=1" else wt(f) for um, name, wt in cands])
        o = rc.analyse_sample(x, L, W, periodic=False, idx=idx, want_points=False)
        nb = len(idx) // 50
        print(f"\nZeros {label}")
        for k, (um, name, wt) in enumerate(cands):
            e = np.where(np.isfinite(o["err"][k]), o["err"][k], 0.0)
            blocks = (e[: nb * 50] ** 2).reshape(nb, 50).sum(axis=1)
            E, E_err = jack(np.stack([blocks, np.full(nb, 50.0)], axis=1), lambda t: np.sqrt(t[0] / t[1]))
            g = ref[(um, name)]
            shift = float(2 * np.sum(diff(d) * x1[(um, name)] ** 2) * step)
            pred = float(np.sqrt(max(1 + shift / g**2, 0.0)))
            res["rows"].append({"window": label, "u_max": um, "weight": name, "E": E, "E_err": E_err, "E_gue_mc": g, "E_ratio": E / g, "E_ratio_err": E_err / g, "E_ratio_predicted_bk": pred})
            print(f"  u_max={um:3.1f} {name:14s} E {E:.5f} +- {E_err:.5f}   E/E_GUE {E / g:.3f} +- {E_err / g:.3f}   predicted {pred:.3f}", flush=True)
    rows = res["rows"]
    z = np.array([(r["E_ratio"] - r["E_ratio_predicted_bk"]) / r["E_ratio_err"] for r in rows])
    print(f"\nAll {len(rows)} cases: mean measured ratio {np.mean([r['E_ratio'] for r in rows]):.3f}, mean predicted {np.mean([r['E_ratio_predicted_bk'] for r in rows]):.3f}, "
          f"chi^2 = {np.sum(z**2):.1f}, correlation {np.corrcoef([r['E_ratio'] for r in rows], [r['E_ratio_predicted_bk'] for r in rows])[0, 1]:.2f}")
    (OUT / "low_zeros_tapers.json").write_text(json.dumps(res, indent=1))


if __name__ == "__main__":
    import sys

    if len(sys.argv) > 1 and sys.argv[1] == "tapers":
        tapers()
    else:
        main()
