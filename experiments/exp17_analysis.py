"""Experiment 17, analysis: turns the cached runs of exp17_nsweep.py (and the
older tables of experiments 3 and 4, read only) into the numbers quoted in
writeup/paperB2_weilform.tex.  Writes results/exp17/summary.json.

  1. Davenport-Heilbronn, smallest even eigenvalue against the matrix size N
     at fixed cut-off: fits lambda(N) = lambda_inf + a N^(-p) on several
     windows N >= Nmin, and a Richardson step with p = 2.  EXTRAPOLATION.
  2. c*(N) (cut-off at which the even eigenvalue closest to zero changes
     sign at fixed N) and its extrapolation c*(inf) = c*(N) - b N^(-p).
  3. zeta: N*(c), the smallest N of the sweep with
     lambda_min(N) <= 2 lambda_min(N_max); slope of log10 lambda_min in c.
  4. large cut-offs: eigenvalue against N for the characters; counts of
     negative eigenvalues of the Davenport-Heilbronn matrix against N.

Run:  PYTHONPATH=src ./.venv/bin/python experiments/exp17_analysis.py
"""
from __future__ import annotations

import csv
import glob
import json
import math
from fractions import Fraction
from pathlib import Path

import mpmath as mp
import numpy as np
from scipy.optimize import least_squares

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "exp17"
RUNS = OUT / "runs"
mp.mp.dps = 30


def log10s(s: str) -> float:
    """log10 of |x| for a decimal string (floats underflow below 1e-308)."""
    return float(mp.log10(abs(mp.mpf(s))))


def load_sweeps(spec: str):
    """{cutoff Fraction: {N: record}}"""
    out = {}
    for f in glob.glob(str(RUNS / ("sweep_%s_c*_N*.json" % spec))):
        r = json.loads(Path(f).read_text())
        c = Fraction(r["cutoff"])
        out.setdefault(c, {})[r["N"]] = r
    return {c: dict(sorted(v.items())) for c, v in sorted(out.items())}


def fit_power(N, y, p_fixed=None):
    N = np.asarray(N, float)
    y = np.asarray(y, float)
    if p_fixed is None:
        f = lambda q: q[0] + q[1] * (N / 1000.0) ** (-q[2]) - y
        r = least_squares(f, [y[-1], y[0] - y[-1], 2.0])
        return {"limit": r.x[0], "a": r.x[1], "p": r.x[2], "max_residual": float(abs(r.fun).max())}
    A = np.vstack([np.ones_like(N), (N / 1000.0) ** (-p_fixed)]).T
    sol, *_ = np.linalg.lstsq(A, y, rcond=None)
    return {"limit": sol[0], "a": sol[1], "p": p_fixed,
            "max_residual": float(abs(A @ sol - y).max())}


def dh_extrapolation(summary):
    sw = load_sweeps("dh")
    res = {}
    for c, runs in sw.items():
        if not (Fraction(30) <= c <= Fraction(31)):
            continue
        Ns = [N for N in runs if N <= 1920]      # larger sizes, if any, are kept as a test of the extrapolation
        beyond = {str(N): float(runs[N]["even"]["eigenvalue"]) for N in runs if N > 1920}
        if not Ns:
            res[str(c)] = {"cutoff": float(c), "values_beyond_1920_not_used_in_fits": beyond}
            continue
        vals = [float(runs[N]["even"]["eigenvalue"]) for N in Ns]
        scale = 1e-30
        y = [v / scale for v in vals]
        entry = {"cutoff": float(c), "unit": scale,
                 "values": {str(N): v for N, v in zip(Ns, vals)},
                 "certified_positive_definite_N": [N for N in Ns if runs[N].get("certified")
                                                   and runs[N]["even"]["sign"] > 0
                                                   and runs[N]["odd"] and runs[N]["odd"]["sign"] > 0],
                 "fits": []}
        for Nmin in (400, 560, 720, 800, 960):
            idx = [i for i, N in enumerate(Ns) if N >= Nmin]
            if len(idx) >= 4:
                ft = fit_power([Ns[i] for i in idx], [y[i] for i in idx])
                ft.update({"Nmin": Nmin, "points": len(idx)})
                entry["fits"].append(ft)
            if len(idx) >= 3:
                ft = fit_power([Ns[i] for i in idx], [y[i] for i in idx], p_fixed=2.0)
                ft.update({"Nmin": Nmin, "points": len(idx)})
                entry["fits"].append(ft)
        if len(Ns) >= 2:
            N1, N2 = Ns[-2], Ns[-1]
            y1, y2 = y[-2], y[-1]
            # Richardson with p = 2 on the two largest sizes
            entry["richardson_p2"] = {"N": [N1, N2],
                                      "limit": (y2 * N2 ** 2 - y1 * N1 ** 2) / (N2 ** 2 - N1 ** 2)}
        lims = [f["limit"] for f in entry["fits"]] + ([entry["richardson_p2"]["limit"]] if len(Ns) >= 2 else [])
        if lims:
            entry["limit_range"] = [min(lims) * scale, max(lims) * scale]
            entry["limit_central"] = float(np.median(lims)) * scale
        entry["values_beyond_1920_not_used_in_fits"] = beyond
        entry["largest_N"] = Ns[-1]
        entry["value_at_largest_N"] = vals[-1]
        res[str(c)] = entry
    summary["dh_lambda_vs_N"] = res


def cstar(summary):
    rows = []
    for f in sorted(glob.glob(str(RUNS / "cstar_dh_N*.json"))):
        r = json.loads(Path(f).read_text())
        if "c_pos_float" in r:
            rows.append({"N": r["N"], "c_pos": r["c_pos_float"], "c_neg": r["c_neg_float"],
                         "estimate": r["cstar_estimate"], "evaluations": len(r["evaluations"])})
    rows.sort(key=lambda r: r["N"])
    out = {"rows": rows}
    try:   # cross-check with the independent runs of experiment 14 (read only)
        e14 = json.loads((ROOT / "results" / "exp14" / "cstar_all.json").read_text())
        out["exp14_rows"] = [r for r in (e14 if isinstance(e14, list) else e14.get("rows", []))
                             if isinstance(r, dict) and "dh" in json.dumps(r).lower()][:6]
    except Exception as exc:      # noqa: BLE001
        out["exp14_rows"] = "not read: %r" % (exc,)
    big = [r for r in rows if r["N"] >= 240]
    if len(big) >= 3:
        N = np.array([r["N"] for r in big], float)
        y = np.array([r["estimate"] for r in big])
        fits = []
        f = lambda q: q[0] + q[1] * (N / 1000.0) ** (-q[2]) - y
        if len(big) >= 4:
            rr = least_squares(f, [y[-1], 0.01, 2.0])
            fits.append({"model": "free p", "limit": rr.x[0], "p": rr.x[2],
                         "max_residual": float(abs(rr.fun).max())})
        for p in (1.5, 2.0, 2.5):
            A = np.vstack([np.ones_like(N[-3:]), (N[-3:] / 1000.0) ** (-p)]).T
            sol, *_ = np.linalg.lstsq(A, y[-3:], rcond=None)
            fits.append({"model": "p fixed, three largest N", "p": p, "limit": sol[0],
                         "max_residual": float(abs(A @ sol - y[-3:]).max())})
        N1, N2 = N[-2], N[-1]
        fits.append({"model": "Richardson p=2, two largest N",
                     "limit": float((y[-1] * N2 ** 2 - y[-2] * N1 ** 2) / (N2 ** 2 - N1 ** 2))})
        out["fits"] = fits
        lims = [ft["limit"] for ft in fits]
        out["limit_range"] = [min(lims), max(lims)]
    summary["dh_cstar"] = out


def zeta_nstar(summary):
    data = {}
    with open(ROOT / "results" / "exp3" / "n_convergence.csv") as fh:
        for r in csv.DictReader(fh):
            c = Fraction(r["cutoff"])
            data.setdefault(c, {})[int(r["N"])] = {"log10_lambda": log10s(r["lowest_eigenvalue"]),
                                                   "lambda": r["lowest_eigenvalue"],
                                                   "err1": r["err_1"], "source": "exp3 (certified)"}
    for c, runs in load_sweeps("zeta").items():
        for N, r in runs.items():
            if N not in data.setdefault(c, {}):
                data[c][N] = {"log10_lambda": log10s(r["even"]["eigenvalue"]),
                              "lambda": r["even"]["eigenvalue"], "err1": None,
                              "source": "exp17 (eigenvalue with residual bound)"}
    out = {}
    conv = []
    for c in sorted(data):
        runs = dict(sorted(data[c].items()))
        Ns = list(runs)
        if len(Ns) < 4:
            continue
        ref = runs[Ns[-1]]["log10_lambda"]
        entry = {"cutoff": float(c), "N_max": Ns[-1], "log10_lambda_at_N_max": ref,
                 "lambda_at_N_max": runs[Ns[-1]]["lambda"][:12] + "e" + runs[Ns[-1]]["lambda"].split("e")[-1],
                 "ratio_to_N_max": {str(N): 10 ** min(300.0, runs[N]["log10_lambda"] - ref) for N in Ns}}
        for name, fac in (("Nstar_factor2", 2.0), ("Nstar_factor1p4", 1.4), ("Nstar_factor10", 10.0)):
            ok = [N for N in Ns if runs[N]["log10_lambda"] - ref <= math.log10(fac)]
            # the first N from which all larger N of the sweep stay within the factor
            first = None
            for N in Ns:
                if all(runs[M]["log10_lambda"] - ref <= math.log10(fac) for M in Ns if M >= N):
                    first = N
                    break
            below = [N for N in Ns if N < first] if first is not None else []
            entry[name] = {"first_N_within": first, "largest_N_outside": (below[-1] if below else None),
                           "ratio_N_over_c": (first / float(c) if first else None)}
        last2 = 10 ** (runs[Ns[-2]]["log10_lambda"] - ref)
        entry["ratio_of_two_largest_N"] = {"N": [Ns[-2], Ns[-1]], "ratio": last2}
        out[str(c)] = entry
        if entry["Nstar_factor2"]["first_N_within"] and entry["Nstar_factor2"]["first_N_within"] < Ns[-1]:
            conv.append((float(c), ref))
    summary["zeta_N_dependence"] = out
    # slope of log10(lambda_min) against c at the largest N of each cut-off
    pts = [(c, v) for c, v in conv if c >= 12]
    if len(pts) >= 3:
        x = np.array([p[0] for p in pts])
        y = np.array([p[1] for p in pts])
        sl, ic = np.polyfit(x, y, 1)
        summary["zeta_slope_lambda"] = {"cutoffs": x.tolist(), "log10_lambda": y.tolist(),
                                        "digits_per_unit_cutoff": -sl, "intercept": ic,
                                        "max_deviation_digits": float(abs(np.polyval([sl, ic], x) - y).max()),
                                        "local_slopes": [float(-(y[i + 1] - y[i]) / (x[i + 1] - x[i]))
                                                         for i in range(len(x) - 1)]}


def large_cutoffs(summary):
    out = {}
    old = {}
    with open(ROOT / "results" / "exp4" / "runs.csv") as fh:
        for r in csv.DictReader(fh):
            old.setdefault((r["spec"], Fraction(r["cutoff"])), {})[int(r["N"])] = r
    for spec in ("chi3", "chi4", "chi5"):
        sw = load_sweeps(spec)
        for c, runs in sw.items():
            rows = {}
            for N, r in old.get((spec, c), {}).items():
                rows[N] = {"lambda": r["lowest_eigenvalue"], "log10": log10s(r["lowest_eigenvalue"]),
                           "positive_definite_certified": r["n_negative_even"] == "0" and r["n_negative_odd"] == "0",
                           "source": "exp4"}
            for N, r in runs.items():
                rows[N] = {"lambda": r["even"]["eigenvalue"], "log10": log10s(r["even"]["eigenvalue"]),
                           "odd": (r["odd"] or {}).get("eigenvalue"),
                           "positive_definite_certified": bool(r.get("certified") and r["even"]["sign"] > 0
                                                               and r["odd"] and r["odd"]["sign"] > 0
                                                               and r["even"]["proved_lowest"] and r["odd"]["proved_lowest"]),
                           "source": "exp17"}
            rows = dict(sorted(rows.items()))
            Ns = list(rows)
            e = {"rows": {str(N): rows[N] for N in Ns}}
            if len(Ns) >= 2:
                e["ratio_of_two_largest_N"] = {"N": Ns[-2:], "ratio": 10 ** min(300.0, rows[Ns[-2]]["log10"] - rows[Ns[-1]]["log10"])}
            out["%s c=%s" % (spec, c)] = e
    summary["characters_large_cutoff"] = out
    counts = {}
    for f in sorted(glob.glob(str(RUNS / "inertia_dh_c*_N*.json"))):
        r = json.loads(Path(f).read_text())
        counts.setdefault(r["cutoff"], {})[r["N"]] = [r["negative_even"], r["negative_odd"]]
    for (spec, c), runs in old.items():
        if spec == "dh" and c in (Fraction(100), Fraction(200), Fraction(150), Fraction(70), Fraction(80)):
            for N, r in runs.items():
                counts.setdefault(str(c), {}).setdefault(N, [int(r["n_negative_even"]), int(r["n_negative_odd"])])
    summary["dh_negative_counts"] = {c: {str(N): v for N, v in sorted(d.items())} for c, d in sorted(counts.items(), key=lambda t: float(Fraction(t[0])))}


def cstar_from_lambda(summary):
    """Second estimate of c*(inf): lambda_inf(c0) at a cut-off c0 just below
    c*(N_max), divided by the local slope d lambda / d c taken from the
    bracket evaluations of the c* search at the largest N."""
    d = summary.get("dh_lambda_vs_N", {})
    best = None
    for f in sorted(glob.glob(str(RUNS / "cstar_dh_N*.json"))):
        r = json.loads(Path(f).read_text())
        if "evaluations" in r and (best is None or r["N"] > best["N"]):
            best = r
    if best is None:
        return
    ev = sorted(best["evaluations"], key=lambda e: e["cutoff_float"])
    near = [e for e in ev if abs(e["cutoff_float"] - best["cstar_estimate"]) < 0.08]
    x = np.array([e["cutoff_float"] for e in near])
    y = np.array([e["eigenvalue"] for e in near])
    slope = float(np.polyfit(x, y, 1)[0]) if len(near) >= 2 else None
    out = {"N_of_slope": best["N"], "slope_dlambda_dc": slope, "points_for_slope": len(near), "estimates": {}}
    for key in ("3057/100", "61/2"):
        e = d.get(key)
        if e and "limit_range" in e and slope:
            c0 = float(Fraction(key))
            out["estimates"][key] = {"lambda_inf_range": e["limit_range"],
                                     "cstar_inf_range": [c0 + e["limit_range"][0] / abs(slope), c0 + e["limit_range"][1] / abs(slope)],
                                     "note": "linear in c with the slope at c*(N); only meaningful for c0 close to c*"}
    summary["dh_cstar_from_lambda_inf"] = out


def rates(summary):
    """-log10(lambda_min) per unit of c/q between c = 13 and c = 30 at N = 240 (tables of experiment 4)."""
    old = {}
    with open(ROOT / "results" / "exp4" / "runs.csv") as fh:
        for r in csv.DictReader(fh):
            if r["N"] == "240":
                old[(r["spec"], r["cutoff"])] = r["lowest_eigenvalue"]
    q = {"zeta": 1, "chi3": 3, "chi4": 4, "chi5": 5, "dh": 5}
    out = {}
    for spec in q:
        if (spec, "13") in old and (spec, "30") in old:
            out[spec] = (log10s(old[(spec, "13")]) - log10s(old[(spec, "30")])) / (17.0 / q[spec])
    summary["digits_of_lambda_per_unit_c_over_q_13_to_30_N240"] = out


def n2880_test(summary):
    """Test of the extrapolation: eigenvalues at N = 2880 (not certified, computed
    after the fits) against what the N <= 1920 data predict."""
    sw = load_sweeps("dh")
    out = {"note": "N = 2880 values are eigenvalue-only (no certificate); predictions use lambda = lim + a N^-p through N = 960 and 1920",
           "lambda": {}}
    for c, runs in sw.items():
        if 2880 in runs and 960 in runs and 1920 in runs:
            y = {N: float(runs[N]["even"]["eigenvalue"]) for N in (960, 1920, 2880)}
            e = {"observed_2880": y[2880], "value_1920": y[1920]}
            for p in (2.0, 2.2):
                a = (y[960] - y[1920]) / (960.0 ** -p - 1920.0 ** -p)
                lim = y[1920] - a * 1920.0 ** -p
                a2 = (y[1920] - y[2880]) / (1920.0 ** -p - 2880.0 ** -p)
                e["p=%.1f" % p] = {"predicted_2880": lim + a * 2880.0 ** -p, "limit_from_960_1920": lim,
                                   "limit_from_1920_2880": y[2880] - a2 * 2880.0 ** -p}
            out["lambda"][str(c)] = e
    cst = {r["N"]: 0.5 * (r["c_pos"] + r["c_neg"]) for r in summary.get("dh_cstar", {}).get("rows", [])}
    lo, hi = Fraction(3057, 100), Fraction(7643, 250)
    if 2880 in sw.get(lo, {}) and 2880 in sw.get(hi, {}) and 960 in cst and 1920 in cst:
        y0 = float(sw[lo][2880]["even"]["eigenvalue"])
        y1 = float(sw[hi][2880]["even"]["eigenvalue"])
        c2880 = float(lo) + float(hi - lo) * y0 / (y0 - y1)
        e = {"lambda_at_30.57": y0, "lambda_at_30.572": y1, "cstar_2880_linear_interpolation": c2880,
             "cstar_960_midpoint": cst[960], "cstar_1920_midpoint": cst[1920]}
        for p in (1.5, 2.0, 2.5):
            a = (cst[960] - cst[1920]) / (960.0 ** -p - 1920.0 ** -p)
            lim = cst[1920] - a * 1920.0 ** -p
            a2 = (cst[1920] - c2880) / (1920.0 ** -p - 2880.0 ** -p)
            e["p=%.1f" % p] = {"predicted_cstar_2880": lim + a * 2880.0 ** -p, "limit_from_960_1920": lim,
                               "limit_from_1920_2880": c2880 - a2 * 2880.0 ** -p}
        out["cstar"] = e
    summary["dh_N2880_test_of_extrapolation"] = out


def latex_tables(summary):
    lines = []
    sw = load_sweeps("dh")
    cs = [Fraction(30), Fraction(121, 4), Fraction(61, 2), Fraction(123, 4)]
    cst = {r["N"]: r for r in summary.get("dh_cstar", {}).get("rows", [])}
    for N in (60, 120, 240, 480, 960, 1920):
        row = ["%d" % N]
        for c in cs:
            r = sw.get(c, {}).get(N)
            row.append("$%+.2f$" % (float(r["even"]["eigenvalue"]) / 1e-30) if r else "")
        row.append("$%.4f$" % cst[N]["estimate"] if N in cst else "")
        lines.append(" & ".join(row) + r" \\")
    row = [r"$\infty$ (extrap.)"]
    for c in cs:
        e = summary.get("dh_lambda_vs_N", {}).get(str(c), {})
        row.append("$%+.2f$" % (e["limit_central"] / 1e-30) if "limit_central" in e else "")
    rng = summary.get("dh_cstar", {}).get("limit_range")
    row.append("$%.3f$" % (0.5 * (rng[0] + rng[1])) if rng else "")
    lines.append(r"\midrule")
    lines.append(" & ".join(row) + r" \\")
    lines.append("")
    for c, e in summary.get("zeta_N_dependence", {}).items():
        n2 = e["Nstar_factor2"]
        lines.append("zeta c=%s: N* in (%s, %s], N*/c = %s, N_max = %d, lambda(N_max) = %s, last two %s" % (
            c, n2["largest_N_outside"], n2["first_N_within"],
            None if not n2["ratio_N_over_c"] else "%.1f" % n2["ratio_N_over_c"], e["N_max"], e["lambda_at_N_max"],
            e["ratio_of_two_largest_N"]))
    (OUT / "tables_for_paper.txt").write_text("\n".join(lines) + "\n")


def main():
    summary = {"note": "written by experiments/exp17_analysis.py; every 'limit' is an extrapolation in the matrix size N"}
    for fn in (dh_extrapolation, cstar, cstar_from_lambda, n2880_test, zeta_nstar, large_cutoffs, rates, latex_tables):
        try:
            fn(summary)
        except Exception as exc:        # noqa: BLE001
            summary[fn.__name__ + "_error"] = repr(exc)
            print("ERROR in", fn.__name__, repr(exc))
    (OUT / "summary.json").write_text(json.dumps(summary, indent=1, default=float))

    for c, e in summary.get("dh_lambda_vs_N", {}).items():
        print("DH c=%s: largest N %d value %.5e certified PD at N=%s" % (c, e["largest_N"], e["value_at_largest_N"], e["certified_positive_definite_N"]))
        for ft in e["fits"]:
            print("   Nmin=%4d n=%2d p=%.3f limit=%.4f e-30 maxres=%.1e" % (ft["Nmin"], ft["points"], ft["p"], ft["limit"], ft["max_residual"]))
        if "richardson_p2" in e:
            print("   Richardson p=2 %s: %.4f e-30;  range %s" % (e["richardson_p2"]["N"], e["richardson_p2"]["limit"], e.get("limit_range")))
    cs = summary.get("dh_cstar", {})
    for r in cs.get("rows", []):
        print("c*(N=%d) in (%.5f, %.5f], estimate %.5f" % (r["N"], r["c_pos"], r["c_neg"], r["estimate"]))
    for ft in cs.get("fits", []):
        print("   ", ft)
    print("   exp14:", cs.get("exp14_rows"))
    for c, e in summary.get("zeta_N_dependence", {}).items():
        print("zeta c=%s N_max=%d log10 lam=%.3f  N*(2)=%s (outside: %s) N*/c=%s  N*(1.4)=%s  last two: %s" % (
            c, e["N_max"], e["log10_lambda_at_N_max"], e["Nstar_factor2"]["first_N_within"],
            e["Nstar_factor2"]["largest_N_outside"],
            None if e["Nstar_factor2"]["ratio_N_over_c"] is None else round(e["Nstar_factor2"]["ratio_N_over_c"], 2),
            e["Nstar_factor1p4"]["first_N_within"], e["ratio_of_two_largest_N"]))
    print("slope:", summary.get("zeta_slope_lambda"))
    for k, e in summary.get("characters_large_cutoff", {}).items():
        print(k, {N: (r["lambda"][:9] + "e" + r["lambda"].split("e")[-1], r["positive_definite_certified"]) for N, r in e["rows"].items()},
              e.get("ratio_of_two_largest_N"))
    print("DH negative counts:", summary.get("dh_negative_counts"))
    print("c* from lambda_inf:", json.dumps(summary.get("dh_cstar_from_lambda_inf"), default=float))
    print("rates:", summary.get("digits_of_lambda_per_unit_c_over_q_13_to_30_N240"))
    print((OUT / "tables_for_paper.txt").read_text())


if __name__ == "__main__":
    main()
