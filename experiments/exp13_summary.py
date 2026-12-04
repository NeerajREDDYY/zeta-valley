"""Experiment 13: the final tables, from the saved numbers only (no new computation).

    PYTHONPATH=src .venv/bin/python experiments/exp13_summary.py

Reads montecarlo.json, formula.json, best_weight.json, best_weight_mc.json, holdout.json, low_zeros.json,
low_zeros_tapers.json and writes
results/exp13/summary.json (log: summary.log).
"""

from __future__ import annotations

import json

import numpy as np

from zv import RESULTS
from zv import rmt_curve as rc

OUT = RESULTS / "exp13"


def main():
    mc = json.loads((OUT / "montecarlo.json").read_text())
    fo = json.loads((OUT / "formula.json").read_text())
    u = np.array(mc["u"])
    c = fo["pair"]["c"]
    main_set = mc["sets"]["gue8000"]
    E, Eerr = np.array(main_set["E"]), np.array(main_set["E_err"])
    lin = rc.E_lin_sharp(u)
    corr = np.where(u >= 1, lin * np.sqrt(1 + c / np.maximum(u, 1e-9)), np.nan)
    clus = np.array(fo["sharp"]["E_cluster"])
    old = np.array(mc["sets"]["gue2000_floor"]["E_grid_linear"])
    res = {"u": u.tolist(), "final_table": []}

    print("FINAL TABLE. E(u): rms error in mean gaps of the band-limited-staircase estimate, sharp cut at u.")
    print("Monte Carlo: GUE, 200 samples of 8000 levels (1,120,000 levels used), jackknife error over samples.")
    print("    u     E(MC)      +-        formula E_lin  MC/E_lin   +-      corrected formula  MC/corrected   cluster formula  6c value (12 x 2000, grid)")
    for i in range(len(u)):
        row = {"u": float(u[i]), "E_mc": float(E[i]), "E_mc_err": float(Eerr[i]), "E_lin": float(lin[i]), "ratio_mc_over_lin": float(E[i] / lin[i]),
               "ratio_err": float(Eerr[i] / lin[i]), "E_pair_corrected": None if u[i] < 1 else float(corr[i]), "E_cluster": float(clus[i]), "E_exp6c_recipe_12x2000": float(old[i])}
        res["final_table"].append(row)
        ctxt = "    --            --   " if u[i] < 1 else f"{corr[i]:.6f}        {E[i] / corr[i]:.4f} "
        print(f"  {u[i]:5.2f}  {E[i]:.6f}  {Eerr[i]:.6f}   {lin[i]:.6f}     {E[i] / lin[i]:.4f}  {Eerr[i] / lin[i]:.4f}     {ctxt}        {clus[i]:.6f}      {old[i]:.5f}")

    # ---- agreement between the ensembles
    print("\nAgreement between ensembles: E / E(GUE 8000), with the combined statistical error; chi^2 over the 24 values of u")
    res["ensembles"] = {}
    for name in ("gue2000", "gue500", "cue1000", "cue300"):
        s = mc["sets"][name]
        e2, err2 = np.array(s["E"]), np.array(s["E_err"])
        if "var_R_exact_finite_N" in s:  # known finite-N effect of the circular ensemble on Var R (exact), removed
            e2 = e2 * np.sqrt(np.array(mc["formula"]["var_R"]) / np.array(s["var_R_exact_finite_N"]))
        ratio = e2 / E
        sig = np.sqrt((err2 / E) ** 2 + (Eerr / E) ** 2)
        chi2 = float(np.sum(((ratio - 1) / sig) ** 2))
        res["ensembles"][name] = {"ratio": ratio.tolist(), "sigma": sig.tolist(), "chi2": chi2, "mean_ratio": float(np.mean(ratio)), "max_abs_dev": float(np.max(np.abs(ratio - 1)))}
        print(f"  {name:8s} mean ratio {np.mean(ratio):.4f}, largest deviation {100 * np.max(np.abs(ratio - 1)):.2f} %, chi^2 = {chi2:.1f} for {len(u)} points"
              + ("   (finite-N factor of Var R divided out)" if "var_R_exact_finite_N" in s else ""))
    # ---- variance formula check
    print("\nVariance formula: rms(R) Monte Carlo / sqrt(Var R formula)")
    res["variance_check"] = {}
    for name in ("gue8000", "gue2000", "gue500", "cue1000", "cue300"):
        s = mc["sets"][name]
        ref = np.sqrt(np.array(s["var_R_exact_finite_N"])) if "var_R_exact_finite_N" in s else np.sqrt(np.array(mc["formula"]["var_R"]))
        r = np.array(s["rms_R"]) / ref
        sg = np.array(s["rms_R_err"]) / ref
        wmean = float(np.sum(r / sg**2) / np.sum(1 / sg**2))
        res["variance_check"][name] = {"ratio": r.tolist(), "sigma": sg.tolist(), "weighted_mean": wmean, "min": float(r.min()), "max": float(r.max())}
        print(f"  {name:8s} between {r.min():.4f} and {r.max():.4f}; typical statistical error {np.median(sg):.4f}; weighted mean {wmean:.4f}"
              + ("   (against the exact finite-N value)" if "var_R_exact_finite_N" in s else ""))
    # ---- slope
    s = main_set
    print(f"\nSlope: mean T / formula between {np.min(np.array(s['mean_T']) / np.array(mc['formula']['mean_slope'])):.5f} and "
          f"{np.max(np.array(s['mean_T']) / np.array(mc['formula']['mean_slope'])):.5f};  Var T for u >= 1: "
          f"{np.mean(np.array(s['var_T'])[u >= 1]):.4f} (formula 1/3)")
    res["slope_check"] = {"mean_T_over_formula": (np.array(s["mean_T"]) / np.array(mc["formula"]["mean_slope"])).tolist(), "var_T": s["var_T"], "var_T_formula": mc["formula"]["var_T"]}

    # ---- close-pair coefficient from the Monte Carlo
    print("\nClose-pair correction, measured: (E m / rms R)^2 - 1 = c/u + d/u^2, weighted fit on u >= 1")
    res["pair_fit"] = {}
    for name in ("gue8000", "cue1000", "gue2000"):
        s = mc["sets"][name]
        q = (np.array(s["ratio_E_over_rmsR"]) * np.array(mc["formula"]["mean_slope"])) ** 2 - 1
        qe = 2 * np.array(s["ratio_E_over_rmsR_err"]) * np.array(mc["formula"]["mean_slope"])
        sel = u >= 1
        A = np.stack([1 / u[sel], 1 / u[sel] ** 2], axis=1) / qe[sel, None]
        cov = np.linalg.inv(A.T @ A)
        sol = cov @ A.T @ (q[sel] / qe[sel])
        A1 = (1 / u[u >= 2]) / qe[u >= 2]
        c1 = float(np.sum(A1 * q[u >= 2] / qe[u >= 2]) / np.sum(A1**2))
        res["pair_fit"][name] = {"c": float(sol[0]), "c_err": float(np.sqrt(cov[0, 0])), "d": float(sol[1]), "d_err": float(np.sqrt(cov[1, 1])),
                                 "c_one_parameter_u_ge_2": c1, "c_one_parameter_err": float(1 / np.sqrt(np.sum(A1**2)))}
        print(f"  {name:8s} c = {sol[0]:+.4f} +- {np.sqrt(cov[0, 0]):.4f}, d = {sol[1]:+.4f} +- {np.sqrt(cov[1, 1]):.4f};   one-parameter fit on u >= 2: c = {c1:+.4f} +- {1 / np.sqrt(np.sum(A1**2)):.4f}"
              f"     (theory c = I/pi = {c:+.4f})")

    # ---- grid and cut rule
    print("\nGrid of the crossing search (GUE 2000, 40 samples): plain linear interpolation relative to the Hermite-refined crossing")
    res["grid"] = {}
    for name in ("grid16", "grid32", "gue2000", "grid128", "grid256"):
        s = mc["sets"][name]
        r = 1 / np.array(s["ratio_E_over_grid_linear"])
        res["grid"][name] = r.tolist()
        pick = [list(u).index(v) for v in (1.0, 2.0, 3.0, 5.0, 10.0)]
        print(f"  {s['config']['fine']:4d} points per gap: " + "  ".join(f"u={u[k]:g}: {r[k]:.4f}" for k in pick))
    g = {n: np.array(mc["sets"][n]["E"]) for n in ("grid16", "grid32", "grid128", "grid256")}
    print("  Hermite-refined E relative to 256 points per gap: " + "; ".join(
        f"{n[4:]}: u=3 {g[n][list(u).index(3.0)] / g['grid256'][list(u).index(3.0)]:.4f}, u=5 {g[n][list(u).index(5.0)] / g['grid256'][list(u).index(5.0)]:.4f}, "
        f"u=10 {g[n][list(u).index(10.0)] / g['grid256'][list(u).index(10.0)]:.4f}" for n in ("grid16", "grid32", "grid128")))
    if "extra_sets" in mc:
        print("\nSmall u (GUE 8000):")
        for name, s in mc["extra_sets"].items():
            for k, uv in enumerate(s["u"]):
                print(f"  u={uv:5.3f}: E(MC) {s['E'][k]:.5f} +- {s['E_err'][k]:.5f}, formula {s['E_lin'][k]:.5f}, ratio {s['E'][k] / s['E_lin'][k]:.4f} +- {s['E_err'][k] / s['E_lin'][k]:.4f}")
        res["small_u"] = mc["extra_sets"]

    # ---- weights
    bw = json.loads((OUT / "best_weight.json").read_text())
    bm = json.loads((OUT / "best_weight_mc.json").read_text())
    print("\nOptimised weights (values at f/u_max = 0.1, 0.2, ..., 1.0; zero beyond) and the two-parameter fit w = 1 - (1-j) r^p")
    res["weights"] = {}
    for um in bw["u_max"]:
        e = bw["by_u_max"][str(um)]
        print(f"  u_max={um}: free end  " + " ".join(f"{v:.3f}" for v in e["weights"]["monotone_jump"]["w_at_knots"][1:]))
        print(f"            ends at 0 " + " ".join(f"{v:.3f}" for v in e["weights"]["monotone_zero"]["w_at_knots"][1:]) + f"      power family: j = {e['weights']['power']['j']:.3f}, p = {e['weights']['power']['p']:.3f}")
        res["weights"][str(um)] = {"free_end": e["weights"]["monotone_jump"]["w_at_knots"], "ends_at_zero": e["weights"]["monotone_zero"]["w_at_knots"],
                                   "power_j": e["weights"]["power"]["j"], "power_p": e["weights"]["power"]["p"]}
    print("\nError by weight (GUE Monte Carlo, 240 x 2000 levels) and gain over the sharp cut; formulas for comparison")
    print("  u_max   weight          E(MC)     +-       gain    +-     E_cluster (ratio to MC)   E_lin (ratio to MC)")
    for r in bm["rows"]:
        if r["u_max"] in bw["u_max"] and r["weight"] in ("a=1", "a=0.5", "a=0.25", "monotone_zero", "monotone_jump", "power"):
            print(f"  {r['u_max']:4.1f}   {r['weight']:14s} {r['E_mc']:.5f}  {r['E_mc_err']:.5f}  {100 * r['gain_over_sharp']:5.1f}%  {100 * r['gain_err']:.1f}%    {r['E_cluster']:.5f} ({r['E_cluster'] / r['E_mc']:.3f})         {r['E_lin']:.5f} ({r['E_lin'] / r['E_mc']:.3f})")
    ratios = np.array([r["E_cluster"] / r["E_mc"] for r in bm["rows"]])
    lratios = np.array([r["E_lin"] / r["E_mc"] for r in bm["rows"]])
    vr = np.array([r["rms_R_mc"] / r["rms_R_formula"] for r in bm["rows"]])
    print(f"  all {len(ratios)} weight/u_max combinations: cluster formula / MC between {ratios.min():.3f} and {ratios.max():.3f}; linear formula / MC between {lratios.min():.3f} and {lratios.max():.3f}; "
          f"rms(R) MC / formula between {vr.min():.3f} and {vr.max():.3f}")
    res["weights_formula_accuracy"] = {"cluster_over_mc": [float(ratios.min()), float(ratios.max())], "linear_over_mc": [float(lratios.min()), float(lratios.max())],
                                       "rms_R_mc_over_formula": [float(vr.min()), float(vr.max())]}
    ho = json.loads((OUT / "holdout.json").read_text())
    print("\nHold-out on real primes (1000 zeros near zero number 10^6)")
    print("  X_max  weight          measured  +-       predicted (MC)   measured gain +-     predicted gain   median |error|  largest |error|")
    for r in ho["rows"]:
        if r["weight"] in ("a=1", "a=0.5", "a=0.25", "monotone_zero", "monotone_jump", "power"):
            print(f"  {r['X_max']:.0e}  {r['weight']:14s} {r['measured']:.5f}  {r['measured_boot_err']:.5f}  {r['predicted_mc']:.5f}          {100 * r['gain_over_sharp']:5.1f}%  {100 * r['gain_boot_err']:.1f}%       "
                  f"{100 * r['predicted_gain_mc']:5.1f}%          {r['median_abs']:.5f}      {r['max_abs']:.5f}")
    res["holdout"] = ho["rows"]

    # ---- low zeros (Task 4): aggregate comparison with the Bogomolny-Keating prediction
    if (OUT / "low_zeros.json").exists():
        lz = json.loads((OUT / "low_zeros.json").read_text())
        rows = [r for r in lz["rows"] if r["window"] != "GUE control"]
        ctrl = [r for r in lz["rows"] if r["window"] == "GUE control"]
        print("\nLow zeros against the Bogomolny-Keating pair correlation (7 windows of true zeros x 7 values of u)")
        x = np.array([r["diag_bk_minus_gue"] for r in rows])
        y = np.array([r["diag"] - r["diag_gue"] for r in rows])
        sg = np.array([r["diag_err"] for r in rows])
        slope = float(np.sum(x * y / sg**2) / np.sum(x**2 / sg**2))
        slope_err = float(1 / np.sqrt(np.sum(x**2 / sg**2)))
        chi2 = float(np.sum(((y - x) / sg) ** 2))
        print(f"  diagonal term int (R2 - R2_GUE) h^2: measured = slope x predicted, slope = {slope:.3f} +- {slope_err:.3f} ({len(rows)} points; chi^2 against slope 1: {chi2:.1f})")
        res["low_zeros"] = {"diag_slope": slope, "diag_slope_err": slope_err, "diag_chi2": chi2, "n": len(rows), "groups": {}}
        for label, sel in (("u >= 1.5", lambda r: r["u"] >= 1.5), ("u <= 1", lambda r: r["u"] <= 1.0)):
            g = [r for r in rows if sel(r)]
            m = np.array([r["E_ratio"] for r in g])
            me = np.array([r["E_ratio_err"] for r in g])
            p1 = np.array([r["E_ratio_predicted_bk_diag_only"] for r in g])
            p2 = np.array([r["E_ratio_predicted_bk"] for r in g])
            off = np.array([(r["off"] - r["off_gue"]) / r["off_err"] for r in g])
            out = {"n": len(g), "mean_measured": float(m.mean()), "mean_measured_err": float(np.sqrt(np.sum(me**2)) / len(g)), "mean_predicted_diag_only": float(p1.mean()),
                   "mean_predicted_two_point": float(p2.mean()), "chi2_diag_only": float(np.sum(((m - p1) / me) ** 2)), "chi2_two_point": float(np.sum(((m - p2) / me) ** 2)),
                   "chi2_no_effect": float(np.sum(((m - 1) / me) ** 2)), "chi2_off_diagonal_shift_zero": float(np.sum(off**2))}
            res["low_zeros"]["groups"][label] = out
            print(f"  {label:8s} ({len(g)} points): E_zeros/E_GUE mean {out['mean_measured']:.4f} +- {out['mean_measured_err']:.4f}; predicted {out['mean_predicted_diag_only']:.4f} (diagonal term only), "
                  f"{out['mean_predicted_two_point']:.4f} (all two-point terms)")
            print(f"            chi^2: no effect {out['chi2_no_effect']:.1f}, diagonal only {out['chi2_diag_only']:.1f}, all two-point terms {out['chi2_two_point']:.1f}; "
                  f"off-diagonal shift = 0: {out['chi2_off_diagonal_shift_zero']:.1f}")
        print("  by u (mean over the 7 windows): " + "; ".join(
            f"u={uv:g}: {np.mean([r['E_ratio'] for r in rows if r['u'] == uv]):.3f} (pred {np.mean([r['E_ratio_predicted_bk_diag_only'] for r in rows if r['u'] == uv]):.3f})" for uv in lz["u"]))
        print("  GUE control (same code on random-matrix levels): E/E_GUE " + ", ".join(f"{r['E'] / r['E_gue_mc']:.3f}" for r in ctrl))
        res["low_zeros"]["control_E_ratio"] = [r["E"] / r["E_gue_mc"] for r in ctrl]
    if (OUT / "low_zeros_tapers.json").exists():
        lt = json.loads((OUT / "low_zeros_tapers.json").read_text())["rows"]
        print("\nLow zeros with tapered weights: E_zeros/E_GUE, mean over u_max = 1.6, 2, 3 (measured +- | predicted from the Bogomolny-Keating pair correlation)")
        res["low_zeros_tapers"] = {}
        wins = list(dict.fromkeys(r["window"] for r in lt))
        for name in ("a=1", "a=0.5", "a=0.25", "monotone_jump"):
            cells = []
            for w in wins:
                g = [r for r in lt if r["window"] == w and r["weight"] == name]
                m, me, pr = np.mean([r["E_ratio"] for r in g]), np.sqrt(np.sum([r["E_ratio_err"] ** 2 for r in g])) / len(g), np.mean([r["E_ratio_predicted_bk"] for r in g])
                cells.append(f"{w}: {m:.3f} +- {me:.3f} | {pr:.3f}")
                res["low_zeros_tapers"].setdefault(name, {})[w] = {"measured": float(m), "err": float(me), "predicted": float(pr)}
            print(f"  {name:14s} " + ";  ".join(cells))
        z = np.array([(r["E_ratio"] - r["E_ratio_predicted_bk"]) / r["E_ratio_err"] for r in lt])
        z0 = np.array([(r["E_ratio"] - 1) / r["E_ratio_err"] for r in lt])
        print(f"  all {len(lt)} cases: chi^2 against the prediction {np.sum(z**2):.1f}, against no effect {np.sum(z0**2):.1f}")
        res["low_zeros_tapers"]["chi2_prediction"] = float(np.sum(z**2))
        res["low_zeros_tapers"]["chi2_no_effect"] = float(np.sum(z0**2))
        res["low_zeros_tapers"]["n"] = len(lt)
    if (OUT / "seed_check.log").exists():
        import re

        vals = np.array([[float(t) for t in re.findall(r"[-+]?\d+\.\d+", line)] for line in (OUT / "seed_check.log").read_text().splitlines() if "VarR/V" in line])
        print(f"\nSeed check (GUE 2000, {len(vals)} ranges of 400 seeds): Var R (MC) / Var R (formula)")
        res["seed_check"] = {}
        for k, uv in enumerate((1.0, 3.0)):
            r, e = vals[:, k], vals[:, 2 + k]
            chi2 = float(np.sum(((r - r.mean()) / e) ** 2))
            res["seed_check"][str(uv)] = {"ratios": r.tolist(), "quoted_err": e.tolist(), "mean": float(r.mean()), "mean_err_quoted": float(np.sqrt(np.sum(e**2)) / len(r)),
                                          "scatter": float(r.std(ddof=1)), "chi2_about_mean": chi2}
            print(f"  u={uv:g}: mean {r.mean():.4f} +- {np.sqrt(np.sum(e**2)) / len(r):.4f} (quoted) or +- {r.std(ddof=1) / np.sqrt(len(r)):.4f} (from the scatter), scatter between ranges {r.std(ddof=1):.4f} against a quoted error per range of {np.median(e):.4f}; "
                  f"chi^2 about the mean {chi2:.1f} for {len(r) - 1} degrees of freedom")
    (OUT / "summary.json").write_text(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
