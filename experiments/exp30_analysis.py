"""Experiment 30, part 2: is the curve a property of the window or of the primes?

Reads results/exp30/runs/*.json (written by exp30_runs.py) and tests, for every input,

    ln |F(t_j) / F(0)|  -  ln |Lambda(1/2 + i t_j) / Lambda(1/2)|   =   d g(x) + f1_n(x)  ?

at the ring points t_j = 2 pi j / L, with d = c / conductor, x = t / (4 pi d),

    g(x)    = 2 pi (x arcsin x + sqrt(1 - x^2) - 1),
    f1_n(x) = -(n + 1/2) ln cos(p/2) - (1/2) ln cos p,   sin p = x.

The left side is called PHI(x) below ("the factor"). n_pred = 4 when the function has a pole (zeta),
otherwise n_pred = parity (0 for an even character, 1 for an odd one).

Sections: C (controls), K (matrix size, precision, IEEE double precision), T1 (Davenport-Heilbronn),
T2 (family true -> fake), T3 (damaged prime weights), T4 (no arithmetic), T5 (one number per case).

    PYTHONPATH=src ./.venv/bin/python experiments/exp30_analysis.py

Writes results/exp30/summary.json and results/exp30/fig1_window_or_primes.png; prints the tables.
Nothing here is certified: the numbers are high-precision numerical values.
"""
from __future__ import annotations

import importlib.util
import json
import math
import sys
from fractions import Fraction

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from flint import arb
from scipy.interpolate import CubicSpline

from zv import RESULTS
from zv import ccm
from zv import ccm_general as cg

_spec = importlib.util.spec_from_file_location("exp30_runs", str(RESULTS.parent / "experiments" / "exp30_runs.py"))
R30 = importlib.util.module_from_spec(_spec)
sys.modules["exp30_runs"] = R30
_spec.loader.exec_module(R30)

OUT = RESULTS / "exp30"
XMAX = 0.8
AWAY = 0.25      # "away from the zeros": ring points farther than this from every true zero on the line
SURFACE, TEXT, TEXT_2, GRID = "#ffffff", "#191919", "#666666", "#e6e6e6"
BLUE, ORANGE, AQUA, YELLOW, MAGENTA, GREEN, VIOLET, RED = (
    "#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647")
DH_OFF1 = None      # height of the first off-line zero pair of the Davenport-Heilbronn function (from the run files)

LINES = []


def say(s=""):
    print(s, flush=True)
    LINES.append(s)


# ------------------------------------------------------------------------------------------------
# the law
# ------------------------------------------------------------------------------------------------
def g_closed(x):
    x = np.asarray(x, dtype=float)
    return 2 * math.pi * (x * np.arcsin(x) + np.sqrt(1 - x * x) - 1)


def f1(x, n):
    p = np.arcsin(np.asarray(x, dtype=float))
    return -(n + 0.5) * np.log(np.cos(p / 2)) - 0.5 * np.log(np.cos(p))


def n_pred_of(run):
    return 4 if run["pole"] else run["parity"]


# ------------------------------------------------------------------------------------------------
# reading runs
# ------------------------------------------------------------------------------------------------
def load_all():
    runs = {}
    for path in sorted((OUT / "runs").glob("*.json")):
        e = json.load(open(path))
        runs[e["id"]] = e
    return runs


def state_of(run, label):
    for st in run["states"]:
        if label in st["labels"]:
            return st
    return None


def phi(run, st, ref):
    """t, x, PHI, sign agreement, at the stored ring points (j = 0 .. jmax)."""
    d = run["d"]
    t = np.array(run["ring_t"])
    x = t / (4 * math.pi * d)
    lnF = np.array([np.nan if v is None else v for v in st["ring_ln_abs_F_over_F0"]])
    rf = np.array([r[0] for r in run["ref"][ref]])
    sg = np.array([0 if r[1] is None else r[1] for r in run["ref"][ref]])
    ok = np.array(st["ring_sign_F_over_F0"]) == sg * sg[0]
    tz = np.array(run.get("true_zeros_online") or [])
    dist = np.min(np.abs(t[:, None] - tz[None, :]), axis=1) if len(tz) else np.full(len(t), np.inf)
    return {"t": t, "x": x, "lnF": lnF, "lnref": rf - rf[0], "phi": lnF - (rf - rf[0]), "sign_ok": ok, "dist": dist}


def law_stats(run, st, ref, n_pred, xmax=XMAX):
    f = phi(run, st, ref)
    d = run["d"]
    sel = (f["x"] > 0) & (f["x"] <= xmax) & np.isfinite(f["phi"])
    xs = f["x"][sel]
    Rr = f["phi"][sel] - d * g_closed(xs)
    p = np.arcsin(xs)
    a, b = -np.log(np.cos(p / 2)), -np.log(np.cos(p))
    nu = float(np.sum(a * (Rr - 0.5 * b)) / np.sum(a * a))
    res_fit = Rr - nu * a - 0.5 * b
    out = {"points": int(sel.sum()), "misfit_g_only": float(np.max(np.abs(Rr))),
           "n_pred": n_pred, "misfit_n_pred": float(np.max(np.abs(Rr - f1(xs, n_pred)))),
           "n_fit": nu - 0.5, "misfit_n_fit": float(np.max(np.abs(res_fit))),
           "rms_n_fit": float(np.sqrt(np.mean(res_fit ** 2))),
           "signs_agree": int(f["sign_ok"][sel].sum()),
           "misfit_n_pred_x_below_0.5": float(np.max(np.abs((Rr - f1(xs, n_pred))[xs <= 0.5]))) if (xs <= 0.5).any() else None}
    for n in (0, 1, 2, 4):
        out["misfit_n%d" % n] = float(np.max(np.abs(Rr - f1(xs, n))))
    # where the largest misfit (predicted n) sits, and how close that ring point is to a true zero on the line
    rp = Rr - f1(xs, n_pred)
    k = int(np.argmax(np.abs(rp)))
    out["worst_x"] = float(xs[k])
    out["worst_t"] = float(f["t"][sel][k])
    tz = run.get("true_zeros_online") or []
    out["worst_point_distance_to_nearest_true_zero"] = float(min(abs(z - out["worst_t"]) for z in tz)) if tz else None
    # the "extra factor" of experiment 24: residual (predicted n) fitted by k (t / d)^2
    q = (4 * math.pi * xs) ** 2
    kk = float(np.sum(rp * q) / np.sum(q * q))
    out["extra_k"] = kk
    out["misfit_after_extra_k"] = float(np.max(np.abs(rp - kk * q)))
    # the same numbers on the ring points that are not close to a true zero (see AWAY)
    aw = f["dist"][sel] > AWAY
    out["points_away"] = int(aw.sum())
    if aw.sum() >= 3:
        out["misfit_n_pred_away"] = float(np.max(np.abs(rp[aw])))
        nu2 = float(np.sum(a[aw] * (Rr[aw] - 0.5 * b[aw])) / np.sum(a[aw] * a[aw]))
        out["n_fit_away"] = nu2 - 0.5
        out["misfit_n_fit_away"] = float(np.max(np.abs((Rr - nu2 * a - 0.5 * b)[aw])))
    else:
        out["misfit_n_pred_away"] = out["n_fit_away"] = out["misfit_n_fit_away"] = None
    return out


def zero_errors(st, true_on, T_edge):
    """Largest distance from a true zero on the line to the nearest zero of S, for zeros below x = 0.5 and x = 0.8."""
    if not st.get("zeros_S") or not true_on:
        return {"zero_error_x_below_0.5": None, "zero_error_x_below_0.8": None}
    zs = np.array([complex(a, b) for a, b in st["zeros_S"]])
    out = {}
    for lab, xm in (("0.5", 0.5), ("0.8", 0.8)):
        errs = [float(np.min(np.abs(zs - gz))) for gz in true_on if gz <= xm * T_edge]
        out["zero_error_x_below_" + lab] = max(errs) if errs else None
    return out


def eig_text(st):
    return "%s1e%.2f" % ("+" if st["mu_sign"] > 0 else "-", st["mu_log10"])


def base_row(run, st):
    return {"id": run["id"], "name": run["name"], "cutoff": float(Fraction(run["cutoff"])), "d": run["d"], "N": run["N"],
            "prec_bits": run["prec"], "state": "+".join(st["labels"]), "eigenvalue": st["mu"][:14] + st["mu"][st["mu"].find("e"):]
            if "e" in st["mu"] else st["mu"][:14], "eig_sign": st["mu_sign"], "eig_log10": st["mu_log10"],
            "n_negative_even": run["n_negative_even"], "n_negative_odd": run["n_negative_odd"],
            "lowest_is_even": run["lowest_is_even"], "residual_log10": st["residual_log10"], "gap_log10": st["gap_log10"]}


def match_zeros(zeros_S, true_on, H, tol):
    """How many of the true zeros below H are zeros of S (within tol); which zeros of S below H are extra."""
    zs = [complex(a, b) for a, b in zeros_S]
    used = set()
    found, worst = 0, 0.0
    ntrue = 0
    for gz in true_on:
        if gz > H:
            break
        ntrue += 1
        k = min(range(len(zs)), key=lambda i: abs(zs[i] - gz))
        if abs(zs[k] - gz) < tol:
            found += 1
            used.add(k)
            worst = max(worst, abs(zs[k] - gz))
    extra = [zs[k] for k in range(len(zs)) if k not in used and zs[k].real < H]
    return {"true_below": ntrue, "found": found, "worst_error_of_found": worst, "extra": extra}


def interp_phi(f_from, x_to, away=False):
    """PHI of one run at the x values of another (cubic spline through its ring points)."""
    sel = np.isfinite(f_from["phi"]) & (f_from["x"] <= 1.0)
    if away:
        sel = sel & ((f_from["dist"] > AWAY) | (f_from["x"] == 0))
    cs = CubicSpline(f_from["x"][sel], f_from["phi"][sel])
    return cs(x_to)


def max_phi_diff(run_a, st_a, run_b, st_b, ref_a="own", ref_b="own", xmax=XMAX, minus_f1=None, away=False):
    """max |PHI_a - PHI_b| for 0 < x <= xmax; same ring points if the two windows are equal, else spline.
    minus_f1 = (n_a, n_b): subtract f1 with these n from the two factors first (for functions of different parity)."""
    fa, fb = phi(run_a, st_a, ref_a), phi(run_b, st_b, ref_b)
    if minus_f1 is not None:
        for f, n in ((fa, minus_f1[0]), (fb, minus_f1[1])):
            f["phi"] = f["phi"] - np.where(f["x"] < 1, f1(np.minimum(f["x"], 0.999999), n), np.nan)
    sel = (fa["x"] > 0) & (fa["x"] <= xmax) & np.isfinite(fa["phi"])
    if away:
        sel = sel & (fa["dist"] > AWAY)
        if run_a["L"] == run_b["L"]:
            sel = sel & (fb["dist"][: len(sel)] > AWAY)
        if sel.sum() == 0:
            return float("nan"), float("nan")
    if run_a["L"] == run_b["L"] and len(fb["phi"]) >= sel.sum() + 1:
        diff = fa["phi"][sel] - fb["phi"][: len(fa["phi"])][sel]
    else:
        diff = fa["phi"][sel] - interp_phi(fb, fa["x"][sel], away=away)
    k = int(np.nanargmax(np.abs(diff)))
    return float(np.abs(diff[k])), float(fa["x"][sel][k])


# ------------------------------------------------------------------------------------------------
# sections
# ------------------------------------------------------------------------------------------------
def fmt_law(o):
    aw = ("away: n=%d: %7.4f, fit n = %6.3f: %7.4f (%d pts)" % (o["n_pred"], o["misfit_n_pred_away"], o["n_fit_away"],
                                                                 o["misfit_n_fit_away"], o["points_away"])
          if o["misfit_n_pred_away"] is not None else "away: too few points")
    return "pts %2d  g only %7.4f  n=%d: %7.4f (x<=0.5: %6.4f) | fit n = %6.3f: %7.4f  | %s | signs %d/%d" % (
        o["points"], o["misfit_g_only"], o["n_pred"], o["misfit_n_pred"], o["misfit_n_pred_x_below_0.5"],
        o["n_fit"], o["misfit_n_fit"], aw, o["signs_agree"], o["points"])


def fe(v):
    return "none" if v is None else ("%.1e" % v)


def section_controls(runs, res):
    say("=" * 110)
    say("C. Controls: true L-functions through this code (lowest state; PHI against d g + f1_n; x <= %.1f)" % XMAX)
    say("   columns: largest |PHI - d g|, largest |PHI - d g - f1_n| for the predicted n, fitted n and its misfit, signs")
    rows = []
    for rid, e in sorted(runs.items(), key=lambda kv: (kv[1]["name"], kv[1]["d"])):
        if e["group"] != "C":
            continue
        st = state_of(e, "lowest")
        o = law_stats(e, st, "own", n_pred_of(e))
        row = base_row(e, st)
        row.update(o)
        row.update(zero_errors(st, e["true_zeros_online"], 4 * math.pi * e["d"]))
        rows.append(row)
        say("  %-6s c = %5.1f d = %5.2f N = %3d  eig %-11s %s" % (e["name"], row["cutoff"], e["d"], e["N"], eig_text(st), fmt_law(o)))
        say("         worst point x = %.3f, %.3f from a true zero; largest zero error %s (x <= 0.5), %s (x <= 0.8); "
            "extra factor k (t/d)^2: k = %+.5f, misfit after it %.4f" % (
                o["worst_x"], o["worst_point_distance_to_nearest_true_zero"], fe(row["zero_error_x_below_0.5"]),
                fe(row["zero_error_x_below_0.8"]), o["extra_k"], o["misfit_after_extra_k"]))
    res["C_controls"] = rows
    # two true L-functions of the same parity and the same d against each other
    cmp_rows = []
    for a, b, d in (("chi3", "chi4", 4), ("chi3", "chi4", 6), ("chi5", "chi4", 4), ("chi5", "chi4", 6), ("chi5", "chi4", 8)):
        ra = next((e for e in runs.values() if e["group"] == "C" and e["name"] == a and abs(e["d"] - d) < 1e-9), None)
        rb = next((e for e in runs.values() if e["group"] == "C" and e["name"] == b and abs(e["d"] - d) < 1e-9), None)
        if ra is None or rb is None:
            continue
        dm, xat = max_phi_diff(ra, state_of(ra, "lowest"), rb, state_of(rb, "lowest"))
        dm5 = max_phi_diff(ra, state_of(ra, "lowest"), rb, state_of(rb, "lowest"), xmax=0.5)[0]
        nn = (n_pred_of(ra), n_pred_of(rb))
        df = max_phi_diff(ra, state_of(ra, "lowest"), rb, state_of(rb, "lowest"), minus_f1=nn)[0]
        df5 = max_phi_diff(ra, state_of(ra, "lowest"), rb, state_of(rb, "lowest"), xmax=0.5, minus_f1=nn)[0]
        dfa = max_phi_diff(ra, state_of(ra, "lowest"), rb, state_of(rb, "lowest"), minus_f1=nn, away=True)[0]
        cmp_rows.append({"a": a, "b": b, "d": d, "max_abs_phi_difference": dm, "at_x": xat,
                         "max_abs_phi_difference_x_below_0.5": dm5, "n_a": nn[0], "n_b": nn[1],
                         "max_abs_difference_after_removing_f1": df, "max_abs_difference_after_removing_f1_x_below_0.5": df5,
                         "max_abs_difference_after_removing_f1_away_from_zeros": dfa})
        say("  two true L-functions at the same d = %d: largest |PHI(%s) - PHI(%s)| for x <= %.1f: %.4f (at x = %.2f); for x <= 0.5: %.4f; "
            "after taking f1 (n = %d and n = %d) away from each: %.4f, for x <= 0.5: %.4f, away from the zeros (x <= 0.8): %.4f" % (
                d, a, b, XMAX, dm, xat, dm5, nn[0], nn[1], df, df5, dfa))
    res["C_true_against_true"] = cmp_rows


def section_checks(runs, res):
    say("=" * 110)
    say("K. Checks: matrix size N, working precision, IEEE double precision")
    out = {"matrix_size": [], "precision_doubled": [], "ieee_double": []}
    scans = [("zeta", "13"), ("dh", "20"), ("chi4", "16"), ("dh", "25"), ("chi4", "20"), ("dh", "30"), ("chi4", "24"),
             ("fam7_t0", "35"), ("fam7_tinf", "35"), ("fam7_t0", "56"), ("fam7_tinf", "56")]
    for name, ctxt in scans:
        fam = sorted((e for e in runs.values() if e["group"] in ("K", "C", "T1", "T2") and e["name"] == name
                      and e["cutoff"] == ctxt and "_p" not in e["id"].split("_N")[-1]), key=lambda e: e["N"])
        if not fam:
            continue
        ref = fam[-1]
        lab = "closest" if name == "fam7_tinf" else "lowest"      # the pure fake: the even state closest to zero
        for e in fam:
            st = state_of(e, lab)
            o = law_stats(e, st, "own", n_pred_of(e))
            row = {"name": name, "cutoff": ctxt, "d": e["d"], "N": e["N"], "N_over_2dlnc": e["N"] / (2 * e["d"] * float(e["L"])),
                   "state": lab, "misfit_n_pred_x_below_0.5": o["misfit_n_pred_x_below_0.5"],
                   "eigenvalue": st["mu"][:10] + st["mu"][st["mu"].find("e"):], "eigenvalue_log10": st["mu_log10"],
                   "n_fit": o["n_fit"], "misfit_n_pred": o["misfit_n_pred"], "misfit_n_fit": o["misfit_n_fit"]}
            if e is not ref:
                dm, xat = max_phi_diff(e, st, ref, state_of(ref, lab))
                row["max_abs_phi_difference_to_largest_N"] = dm
                row["max_abs_phi_difference_to_largest_N_x_below_0.5"] = max_phi_diff(e, st, ref, state_of(ref, lab), xmax=0.5)[0]
            out["matrix_size"].append(row)
            say("  %-9s c = %s d = %g N = %3d (N / (2 d ln c) = %5.2f): eig %s  fitted n = %7.3f  misfit n_pred %.4f (x<=0.5: %.4f)  n_fit %.4f%s" % (
                name, ctxt, e["d"], e["N"], row["N_over_2dlnc"], row["eigenvalue"], o["n_fit"], o["misfit_n_pred"],
                o["misfit_n_pred_x_below_0.5"], o["misfit_n_fit"],
                ("  |PHI - PHI(N=%d)| <= %.4f (x<=0.5: %.4f)" % (ref["N"], row["max_abs_phi_difference_to_largest_N"],
                                                                 row["max_abs_phi_difference_to_largest_N_x_below_0.5"]))
                if "max_abs_phi_difference_to_largest_N" in row else ""))
    pairs = [("K_dh_c30_N120_p2", "K_dh_c30_N120"), ("K_zeta_c13_N120_p2", "K_zeta_c13_N120"),
             ("K_noisy_s1_1e-30_c13_N160_p2", "T3_noisy_s1_1e-30_c13_N160"), ("K_dh_c60_N240_p2", "T1_dh_c60_N240")]
    for hi, lo in pairs:
        a, b = runs.get(hi), runs.get(lo)
        if a is None or b is None:
            continue
        for sa in a["states"]:
            sb = state_of(b, sa["labels"][0])
            if sb is None:
                continue
            la = np.array([np.nan if v is None else v for v in sa["ring_ln_abs_F_over_F0"]])
            lb = np.array([np.nan if v is None else v for v in sb["ring_ln_abs_F_over_F0"]])
            x = np.array(a["ring_t"]) / (4 * math.pi * a["d"])
            sel = (x > 0) & (x <= XMAX)
            row = {"case": lo, "state": "+".join(sa["labels"]), "bits": [b["prec"], a["prec"]],
                   "max_abs_diff_ln_F_x_below_0.8": float(np.nanmax(np.abs(la[sel] - lb[sel]))),
                   "max_abs_diff_ln_F_all_stored_points": float(np.nanmax(np.abs(la - lb))),
                   "eigenvalue_rel_diff": abs(float(arb(sa["mu"]) / arb(sb["mu"]) - 1)),
                   "signs_equal": sa["ring_sign_F_over_F0"] == sb["ring_sign_F_over_F0"]}
            out["precision_doubled"].append(row)
            small = lambda v: ("%.1e" % v) if v > 0 else "0 (equal in every stored digit)"
            say("  precision %d -> %d bits, %s (%s): largest change of ln|F(t_j)/F(0)|: %s (x <= 0.8), %s (all stored "
                "points, x <= 1.6); relative change of the eigenvalue: %s; signs equal: %s" % (
                    b["prec"], a["prec"], lo, row["state"], small(row["max_abs_diff_ln_F_x_below_0.8"]),
                    small(row["max_abs_diff_ln_F_all_stored_points"]), small(row["eigenvalue_rel_diff"]), row["signs_equal"]))
    # IEEE double precision: the same matrix as floats, numpy eigh
    for rid in ("T1_dh_c10_N240", "T1_dh_c15_N240", "T1_dh_c20_N240", "C_zeta_c5_N240"):
        e = runs.get(rid)
        if e is None:
            continue
        spec = R30.build_spec(e)
        with ccm.working_precision(192):
            tab = cg.general_tables(spec, Fraction(e["cutoff"]), e["N"])
            E, _ = ccm.parity_blocks(None, e["N"], tab)
            A = np.array([[float(E[i, j].mid()) for j in range(e["N"] + 1)] for i in range(e["N"] + 1)])
        w, V = np.linalg.eigh(A)
        v = V[:, 0]
        st = state_of(e, "lowest")
        x = np.array(e["ring_t"]) / (4 * math.pi * e["d"])
        hp = np.array(st["ring_ln_abs_F_over_F0"], dtype=float)
        with np.errstate(divide="ignore"):
            fl = np.log(np.abs(v[: len(x)] / v[0])) - np.where(np.arange(len(x)) > 0, 0.5 * math.log(2), 0.0)
        sel = (x > 0) & (x <= XMAX)
        row = {"case": rid, "eigenvalue_high_precision": st["mu"][:12] + st["mu"][st["mu"].find("e"):],
               "eigenvalue_double": float(w[0]),
               "max_abs_diff_ln_F_x_below_0.8": float(np.max(np.abs(fl[sel] - hp[sel]))),
               "max_abs_diff_ln_F_x_below_0.5": float(np.max(np.abs(fl[sel & (x <= 0.5)] - hp[sel & (x <= 0.5)])))}
        out["ieee_double"].append(row)
        say("  IEEE double precision (numpy eigh), %s: lowest eigenvalue %.3e (high precision: %s); largest change of "
            "ln|F(t_j)/F(0)|: %.2e for x <= 0.5, %.2e for x <= 0.8" % (rid, w[0], row["eigenvalue_high_precision"],
                                                                 row["max_abs_diff_ln_F_x_below_0.5"],
                                                                 row["max_abs_diff_ln_F_x_below_0.8"]))
    res["K_checks"] = out


def offline_check(run, st, T_edge):
    """Complex zeros of S below the edge, against the known zeros off the line (DH: stored list; family:
    Newton from the zero of S). Returns a list of dicts."""
    out = []
    zs = [complex(a, b) for a, b in st["zeros_S"]] if st["zeros_S"] else []
    cplx = [z for z in zs if z.real < 1.3 * T_edge and abs(z.imag) > 1e-8 and z.imag > 0]
    spec = R30.build_spec(run)
    for z in cplx:
        # zero of S at t = z  <->  s = 1/2 + i z = (1/2 - Im z) + i Re z
        try:
            s, resid, step = cg.refine_offline_zero(spec, 0.5 - z.imag, z.real, 128)
            s = complex(float(s.real.mid()), float(s.imag.mid()))
            # back to the t variable: t = (s - 1/2) / i
            tz = complex(s.imag, -(s.real - 0.5))
            dist = abs(tz - z)
            ok = resid < 1e-25
        except Exception as exc:  # Newton failed
            tz, dist, ok, resid = None, None, False, None
        out.append({"zero_of_S_re": z.real, "zero_of_S_im": z.imag, "x": z.real / T_edge,
                    "nearest_true_zero_height": tz.real if tz is not None else None,
                    "nearest_true_zero_distance_from_line": abs(tz.imag) if tz is not None else None,
                    "distance": dist, "newton_converged": bool(ok)})
    return out


def section_t1(runs, res):
    global DH_OFF1
    say("=" * 110)
    say("T1. The Davenport-Heilbronn function (conductor 5, odd; d = c / 5; predicted n = 1)")
    rows = []
    t1 = sorted((e for e in runs.values() if e["group"] == "T1"), key=lambda e: e["d"])
    for e in t1:
        if e["true_zeros_offline"]:
            DH_OFF1 = e["true_zeros_offline"][0]
    off_h = None
    for e in t1:
        if len(e["true_zeros_offline"]) and off_h is None:
            off_h = e["true_zeros_offline"][0][1]
    if off_h is None:
        z = json.load(open(RESULTS / "exp4" / "zeros" / "dh.json"))
        off_h = z["offline"][0][1]
    res["T1_first_offline_zero_height_used"] = off_h
    for e in t1:
        T_edge = 4 * math.pi * e["d"]
        for st in e["states"]:
            o = law_stats(e, st, "own", 1)
            row = base_row(e, st)
            row.update(o)
            row["x_of_first_offline_zero"] = off_h / T_edge
            m = match_zeros(st["zeros_S"], e["true_zeros_online"], XMAX * T_edge, 1e-3)
            row.update({"online_zeros_below_0.8": m["true_below"], "online_found_within_1e-3": m["found"],
                        "extra_zeros_of_S_below_0.8": [[z.real, z.imag] for z in m["extra"]]})
            row.update(zero_errors(st, e["true_zeros_online"], T_edge))
            # same d, true odd character mod 4
            comp = next((r for r in runs.values() if r["group"] == "C" and r["name"] == "chi4" and abs(r["d"] - e["d"]) < 1e-9), None)
            if comp is not None:
                dm, xat = max_phi_diff(e, st, comp, state_of(comp, "lowest"))
                row["max_abs_phi_difference_to_chi4_same_d"] = dm
                row["max_abs_phi_difference_to_chi4_same_d_x_below_0.5"] = max_phi_diff(e, st, comp, state_of(comp, "lowest"), xmax=0.5)[0]
                row["max_abs_phi_difference_to_chi4_same_d_away_from_zeros"] = max_phi_diff(
                    e, st, comp, state_of(comp, "lowest"), away=True)[0]
                oc4 = law_stats(comp, state_of(comp, "lowest"), "own", 1)
                row["chi4_same_d_n_fit_away"] = oc4["n_fit_away"]
                row["chi4_same_d_misfit_n_pred_away"] = oc4["misfit_n_pred_away"]
                row["chi4_same_d_n_fit"] = oc4["n_fit"]
                row["chi4_same_d_misfit_n_pred"] = oc4["misfit_n_pred"]
                row["chi4_same_d_misfit_n_pred_x_below_0.5"] = oc4["misfit_n_pred_x_below_0.5"]
                row["chi4_same_d_eig_log10"] = state_of(comp, "lowest")["mu_log10"]
            # ring points near the first off-line zero
            f = phi(e, st, "own")
            sel = (f["x"] > 0) & (f["x"] <= 0.95) & np.isfinite(f["phi"])
            resid = f["phi"] - e["d"] * g_closed(np.minimum(f["x"], 0.999)) - f1(np.minimum(f["x"], 0.999), o["n_fit"])
            near = sel & (np.abs(f["t"] - off_h) < 4.0)
            row["ring_points_within_4_of_offline_height"] = int(near.sum())
            row["max_abs_residual_near_offline_height"] = float(np.max(np.abs(resid[near]))) if near.any() else None
            row["offline_zero_check"] = offline_check(e, st, T_edge) if (e["n_negative_even"] > 0 or off_h < 1.3 * T_edge) else []
            rows.append(row)
            say("  c = %5.2f d = %5.2f  %-14s eig %-11s neg(even,odd) = (%d,%d)  %s | x(off-line) = %.3f%s" % (
                row["cutoff"], e["d"], row["state"], eig_text(st), e["n_negative_even"], e["n_negative_odd"], fmt_law(o),
                row["x_of_first_offline_zero"],
                ("  | vs chi4 same d: %.4f (x<=0.5: %.4f)" % (row["max_abs_phi_difference_to_chi4_same_d"],
                                                              row["max_abs_phi_difference_to_chi4_same_d_x_below_0.5"]))
                if "max_abs_phi_difference_to_chi4_same_d" in row else ""))
            say("        worst point x = %.3f, %.3f from a true zero; largest zero error %s (x <= 0.5), %s (x <= 0.8)" % (
                o["worst_x"], o["worst_point_distance_to_nearest_true_zero"], fe(row["zero_error_x_below_0.5"]),
                fe(row["zero_error_x_below_0.8"])))
            say("        on-line zeros below x = 0.8: %d of %d found within 1e-3; extra zeros of S below x = 0.8: %s%s" % (
                m["found"], m["true_below"],
                ", ".join("%.3f%+.3fi" % (z.real, z.imag) for z in m["extra"]) if m["extra"] else "none",
                ("; residual at the %d ring points within 4 of height %.1f: %.4f" % (
                    row["ring_points_within_4_of_offline_height"], off_h, row["max_abs_residual_near_offline_height"]))
                if near.any() else ""))
            for oc in row["offline_zero_check"]:
                if oc["newton_converged"]:
                    say("        complex zero of S at %.6f %+.6f i (x = %.2f): true zero off the line at height %.6f, %.6f "
                        "from the line; distance %s" % (oc["zero_of_S_re"], oc["zero_of_S_im"], oc["x"],
                                                           oc["nearest_true_zero_height"],
                                                           oc["nearest_true_zero_distance_from_line"],
                                                           ("%.2e" % oc["distance"]) if oc["distance"] > 1e-12 else "below 1e-12"))
                else:
                    say("        complex zero of S at %.6f %+.6f i (x = %.2f): no true zero found near it" % (
                        oc["zero_of_S_re"], oc["zero_of_S_im"], oc["x"]))
    res["T1_davenport_heilbronn"] = rows
    say("  Short table: the fake (state closest to zero) next to the true character mod 4 at the same d")
    say("  ('away' = only ring points farther than %.2f from every true zero on the line, x <= 0.8)" % AWAY)
    say("      c      d    negative   log10|eig|  log10|eig|   fitted n (away)     misfit n=1 (all)    misfit n=1 (away)    largest |PHI(fake) - PHI(true)|")
    say("                  (even,odd)   fake        true        fake      true       fake      true      fake      true       x <= 0.8   x <= 0.5   away")
    for r in rows:
        if "closest" not in r["state"] and r["n_negative_even"] > 0:
            continue
        if "chi4_same_d_n_fit" not in r or r["n_fit_away"] is None or r["chi4_same_d_n_fit_away"] is None:
            continue
        say("    %5.2f  %5.2f    (%d,%d)     %s%7.2f    %7.2f    %7.3f   %7.3f    %7.4f   %7.4f   %7.4f   %7.4f     %7.4f    %7.4f   %7.4f" % (
            r["cutoff"], r["d"], r["n_negative_even"], r["n_negative_odd"], "+" if r["eig_sign"] > 0 else "-", r["eig_log10"],
            r["chi4_same_d_eig_log10"], r["n_fit_away"], r["chi4_same_d_n_fit_away"], r["misfit_n_pred"],
            r["chi4_same_d_misfit_n_pred"], r["misfit_n_pred_away"], r["chi4_same_d_misfit_n_pred_away"],
            r["max_abs_phi_difference_to_chi4_same_d"], r["max_abs_phi_difference_to_chi4_same_d_x_below_0.5"],
            r["max_abs_phi_difference_to_chi4_same_d_away_from_zeros"]))


def section_t2(runs, res):
    say("=" * 110)
    say("T2. The family at modulus 7, f_t = (L + t g) / (1 + t) (odd; d = c / 7; predicted n = 1)")
    say("    'vs t=0': largest |PHI_t - PHI_0| at the same ring points, x <= %.1f (PHI_0: the true L-function)" % XMAX)
    rows = []
    order = ["0", "1/100", "-1/100", "-1/20", "1/10", "1/4", "1/2", "1", "2", "inf"]
    for c in (35, 56):
        base = runs.get("T2_fam7_t0_c%d_N240" % c)
        for t in order:
            e = runs.get("T2_fam7_t%s_c%d_N240" % (t.replace("/", "_"), c))
            if e is None:
                continue
            T_edge = 4 * math.pi * e["d"]
            for st in e["states"]:
                o = law_stats(e, st, "own", 1)
                row = base_row(e, st)
                row.update(o)
                row["t"] = t
                if base is not None:
                    dm, xat = max_phi_diff(e, st, base, state_of(base, "lowest"))
                    row["max_abs_phi_difference_to_t0"] = dm
                    row["at_x"] = xat
                    dm5, _ = max_phi_diff(e, st, base, state_of(base, "lowest"), xmax=0.5)
                    row["max_abs_phi_difference_to_t0_x_below_0.5"] = dm5
                    row["max_abs_phi_difference_to_t0_away_from_zeros"] = max_phi_diff(e, st, base, state_of(base, "lowest"), away=True)[0]
                m = match_zeros(st["zeros_S"], e["true_zeros_online"], XMAX * T_edge, 1e-3)
                row.update({"online_zeros_below_0.8": m["true_below"], "online_found_within_1e-3": m["found"],
                            "extra_zeros_of_S_below_0.8": [[z.real, z.imag] for z in m["extra"]]})
                row["offline_zero_check"] = offline_check(e, st, T_edge) if "closest" in st["labels"] else []
                row.update(zero_errors(st, e["true_zeros_online"], T_edge))
                rows.append(row)
                say("  c = %2d t = %-6s %-14s eig %-11s neg (%d,%d)  %s%s" % (
                    c, t, row["state"], eig_text(st), e["n_negative_even"], e["n_negative_odd"], fmt_law(o),
                    ("  | vs t=0: %.2e (x<=0.5: %.2e; away: %.2e)" % (row["max_abs_phi_difference_to_t0"],
                                                                       row["max_abs_phi_difference_to_t0_x_below_0.5"],
                                                                       row["max_abs_phi_difference_to_t0_away_from_zeros"]))
                    if "max_abs_phi_difference_to_t0" in row else ""))
                say("        on-line zeros below x = 0.8: %d of %d found; extra zeros of S below x = 0.8: %s" % (
                    m["found"], m["true_below"],
                    ", ".join("%.3f%+.3fi" % (z.real, z.imag) for z in m["extra"]) if m["extra"] else "none"))
                for oc in row["offline_zero_check"]:
                    if oc["newton_converged"] and oc["x"] < 1.0:
                        say("        complex zero of S at %.5f %+.5f i (x = %.2f): true zero off the line at height %.5f, %.5f "
                            "from the line; distance %.2e" % (oc["zero_of_S_re"], oc["zero_of_S_im"], oc["x"],
                                                               oc["nearest_true_zero_height"],
                                                               oc["nearest_true_zero_distance_from_line"], oc["distance"]))
    res["T2_family"] = rows


def compare_to_exact(st, st0, t, x, T_edge, tol=0.01):
    """A state against the exact ground state (same matrix size, same ring points).

    lost   = zeros of the exact ground state below 4 pi c that the state does not have (within tol)
    x_keep = height of the lowest lost zero / (4 pi c)  (1 if none): the state keeps every zero below it
    false  = zeros z of the state with |z| < (height of the lowest lost zero) - 0.5 that the exact ground state
             does not have (the margin 0.5 keeps a zero that only moved a little from being counted as new)
    D0     = largest |ln|F(t_j)/F(0)| - ln|F_exact(t_j)/F_exact(0)||
    D1     = the same after subtracting sum over the false zeros z of ln|1 - t_j^2/z^2|
    (each for ring points with 0 < x <= 0.5 and 0 < x <= 0.8)."""
    zd = [complex(a, b) for a, b in st["zeros_S"]]
    ze = [complex(a, b) for a, b in st0["zeros_S"]]
    lost = sorted((w for w in ze if w.real < T_edge and min(abs(z - w) for z in zd) >= tol), key=lambda w: w.real)
    x_keep = lost[0].real / T_edge if lost else 1.0
    top = (lost[0].real if lost else T_edge) - 0.5
    false = sorted((z for z in zd if abs(z) < top and min(abs(z - w) for w in ze) >= tol),
                   key=lambda z: (z.real, z.imag))
    lnF = np.array([np.nan if v is None else v for v in st["ring_ln_abs_F_over_F0"]])
    lnF0 = np.array([np.nan if v is None else v for v in st0["ring_ln_abs_F_over_F0"]])
    diff = lnF - lnF0
    corr = diff - poly_log(t, false)
    out = {"x_keep": x_keep, "lost_below_edge": len(lost), "false_zeros": [[z.real, z.imag] for z in false],
           "n_false": len(false)}
    for lab, xm in (("0.5", 0.5), ("0.8", 0.8)):
        sel = (x > 0) & (x <= xm)
        out["D0_x_below_" + lab] = float(np.nanmax(np.abs(diff[sel])))
        out["D1_x_below_" + lab] = float(np.nanmax(np.abs(corr[sel])))
    return out


def poly_log(t, zs):
    """sum over the zeros z of ln |1 - t^2 / z^2|."""
    tot = np.zeros(len(t))
    for z in zs:
        tot += np.log(np.abs(1 - (t.astype(complex) ** 2) / (z * z)))
    return tot


def ztext(zs, n=7):
    out = []
    for a, b in zs[:n]:
        out.append(("%.2f" % a) if abs(b) < 1e-9 else ("%.2f%+.2fi" % (a, b)))
    return ", ".join(out) + (" ..." if len(zs) > n else "")


def section_t3(runs, res):
    say("=" * 110)
    say("T3. Zeta with damaged prime weights, c = 13, N = 160")
    ex = runs.get("T3_exact_c13_N160")
    if ex is None:
        say("  (exact run missing)")
        return
    st0 = state_of(ex, "lowest")
    eps = arb(st0["mu"])
    ev_exact = [arb(v) for v in ex["even_eigs"]]
    c = 13.0
    T_edge = 4 * math.pi * c
    t = np.array(ex["ring_t"])
    x = t / T_edge
    zeta_on = ex["true_zeros_online"]
    o_ex = law_stats(ex, st0, "xi", 4)
    say("  exact matrix: lowest even eigenvalue %s; even eigenvalues: %s" % (st0["mu"][:12] + st0["mu"][st0["mu"].find("e"):],
                                                                         ", ".join("1e%.1f" % (float(abs(v).log()) / math.log(10)) for v in ev_exact[:11])))
    say("  exact matrix against the law: %s" % fmt_law(o_ex))
    kept0 = match_zeros(st0["zeros_S"], zeta_on, 0.8 * T_edge, 1e-6)
    say("  exact matrix: %d of %d zeta zeros below x = 0.8 are zeros of F within 1e-6" % (kept0["found"], kept0["true_below"]))
    res["T3_exact"] = {"eigenvalue": st0["mu"], "even_eigenvalues_log10": [float(abs(v).log()) / math.log(10) for v in ev_exact[:12]],
                       "law": o_ex, "zeta_zeros_below_0.8": kept0["true_below"], "zeta_zeros_found_within_1e-6": kept0["found"]}

    # the higher even states of the exact matrix: Xi x window factor x polynomial?
    say("  the higher even states of the exact matrix (state k) against the lowest state:")
    say("     k   eigenvalue   keeps zeros to x =   false zeros (heights)                              D0(x<=0.5)  D1(x<=0.5)  D0(x<=0.8)  D1(x<=0.8)")
    hrows = []
    for k in range(1, 11):
        stk = state_of(ex, "even_%d" % k)
        if stk is None or stk["zeros_S"] is None:
            continue
        cmpx = compare_to_exact(stk, st0, t, x, T_edge)
        cmpx.update({"k": k, "eigenvalue_log10": stk["mu_log10"]})
        hrows.append(cmpx)
        say("    %2d   1e%-7.2f     %5.3f           %-2d: %-46s %9.3f   %9.4f   %9.3f   %9.4f" % (
            k, stk["mu_log10"], cmpx["x_keep"], cmpx["n_false"], ztext(cmpx["false_zeros"]), cmpx["D0_x_below_0.5"],
            cmpx["D1_x_below_0.5"], cmpx["D0_x_below_0.8"], cmpx["D1_x_below_0.8"]))
    res["T3_exact_higher_states"] = hrows

    rows = []
    kinds = [("scale_plus", "every weight x (1 + eta)"), ("scale_minus", "every weight x (1 - eta)"),
             ("noisy_s1", "random error per prime, seed 1"), ("noisy_s2", "random error per prime, seed 2")]
    for kind, text in kinds:
        say("  %s" % text)
        say("     eta      state     eigenvalue   lowest odd   rule  false  false<101.5  keeps to x =  zeta kept<101.5   D0(x<=0.5)  D1(x<=0.5)  "
            "D0(x<=0.8)  D1(x<=0.8)  false zeros")
        es = sorted((e for e in runs.values() if e["group"] == "T3" and e["name"].startswith(kind + "_")),
                    key=lambda e: float(e["eta"].lstrip("-")))
        for e in es:
            eta = float(e["eta"].lstrip("-"))
            for st in e["states"]:
                if st["zeros_S"] is None:
                    continue
                mu = arb(st["mu"])
                shift = abs(mu - eps)
                rule = sum(1 for v in ev_exact if v < shift) - 1
                cmpx = compare_to_exact(st, st0, t, x, T_edge)
                false_low = [z for z in cmpx["false_zeros"] if z[0] < 101.5]
                kept = match_zeros(st["zeros_S"], zeta_on, 101.5, 0.01)
                o = law_stats(e, st, "xi", 4)
                odd0 = arb(e["odd_eigs"][0])
                row = {"kind": kind, "eta": eta, "eta_text": e["eta"], "state": "+".join(st["labels"]),
                       "eigenvalue": st["mu"][:10] + st["mu"][st["mu"].find("e"):],
                       "eig_sign": st["mu_sign"], "eig_log10": st["mu_log10"],
                       "lowest_odd_sign": 1 if odd0 > 0 else -1, "lowest_odd_log10": float(abs(odd0).log()) / math.log(10),
                       "lowest_is_even": e["lowest_is_even"],
                       "shift_log10": float(abs(shift).log()) / math.log(10) if not (shift == 0) else None, "rule_F21_1": rule,
                       "false_zeros_below_101.5": len(false_low), "zeta_zeros_below_101.5": kept["true_below"],
                       "zeta_zeros_kept_within_0.01": kept["found"],
                       "misfit_law_n4": o["misfit_n_pred"], "signs_agree": o["signs_agree"], "points": o["points"]}
                row.update(cmpx)
                rows.append(row)
                say("    %-8s %-8s %s1e%-7.2f  %s1e%-7.2f  %2d    %2d      %2d          %5.3f        %2d of %2d       %9.2e   %9.2e   %9.2e   %9.2e   %s" % (
                    e["eta"], row["state"][:8], "+" if st["mu_sign"] > 0 else "-", st["mu_log10"],
                    "+" if odd0 > 0 else "-", row["lowest_odd_log10"], rule, cmpx["n_false"], len(false_low), cmpx["x_keep"],
                    kept["found"], kept["true_below"], cmpx["D0_x_below_0.5"], cmpx["D1_x_below_0.5"], cmpx["D0_x_below_0.8"],
                    cmpx["D1_x_below_0.8"], ztext(cmpx["false_zeros"], 5)))
    res["T3_damaged"] = rows
    low = [r for r in rows if "lowest" in r["state"] and r["eta"] <= 1e-12 and r["n_false"] > 0]
    if low:
        per = [r["D1_x_below_0.5"] / r["n_false"] for r in low]
        per8 = [r["D1_x_below_0.8"] / r["n_false"] for r in low]
        hit = sum(1 for r in rows if "lowest" in r["state"] and r["eta"] <= 1e-12 and r["n_false"] == max(r["rule_F21_1"], 0))
        tot = sum(1 for r in rows if "lowest" in r["state"] and r["eta"] <= 1e-12)
        within1 = sum(1 for r in rows if "lowest" in r["state"] and r["eta"] <= 1e-12 and abs(r["n_false"] - max(r["rule_F21_1"], 0)) <= 1)
        res["T3_summary"] = {"lowest_states_eta_up_to_1e-12": tot, "false_zero_count_equals_rule": hit,
                             "false_zero_count_within_one_of_rule": within1,
                             "remainder_per_false_zero_x_below_0.5": [min(per), max(per)],
                             "remainder_per_false_zero_x_below_0.8": [min(per8), max(per8)],
                             "all_30_zeta_zeros_kept_up_to_eta_1e-12": all(r["zeta_zeros_kept_within_0.01"] == 30 for r in rows
                                                                          if "lowest" in r["state"] and r["eta"] <= 1e-12)}
        say("  lowest states with eta <= 1e-12 (all four kinds of damage): %d; number of false zeros equal to the rule F21.1: %d; "
            "within one of it: %d; remainder D1 per false zero: %.3f to %.3f (x <= 0.5), %.3f to %.3f (x <= 0.8); all 30 zeta "
            "zeros below 101.5 kept in every one: %s" % (tot, hit, within1, min(per), max(per), min(per8), max(per8),
                                                         res["T3_summary"]["all_30_zeta_zeros_kept_up_to_eta_1e-12"]))
    # where the plain law breaks
    for kind in ("scale_plus", "scale_minus", "noisy_s1", "noisy_s2"):
        rr = [r for r in rows if r["kind"] == kind and "lowest" in r["state"]]
        if not rr:
            continue
        ok = [r["eta"] for r in rr if r["D0_x_below_0.8"] < 0.01]
        bad = [r["eta"] for r in rr if r["D0_x_below_0.8"] >= 0.01]
        res["T3_break_%s" % kind] = {"largest_eta_with_D0_below_0.01": max(ok) if ok else None,
                                     "smallest_eta_with_D0_above_0.01": min(bad) if bad else None,
                                     "exact_eigenvalue": float(eps)}
        say("  %s: the factor is unchanged (D0 < 0.01 for x <= 0.8) up to eta = %s and changed from eta = %s (exact eigenvalue %.2e)" % (
            kind, max(ok) if ok else None, min(bad) if bad else None, float(eps)))


def section_t4(runs, res):
    say("=" * 110)
    say("T4. No arithmetic (reference: Riemann's Xi and the Gamma factor alone)")
    rows = []
    zex = runs.get("T3_exact_c13_N160")
    for e in sorted((e for e in runs.values() if e["group"] == "T4"), key=lambda e: (e["d"], e["name"])):
        c = e["d"]
        T_edge = 4 * math.pi * c
        Lf = float(e["L"])
        for st in e["states"]:
            fx = phi(e, st, "xi")
            fg = phi(e, st, "gamma0")
            sel = (fx["x"] > 0) & (fx["x"] <= XMAX) & np.isfinite(fx["lnF"])
            xs, ts = fx["x"][sel], fx["t"][sel]
            law_xi = fx["lnref"][sel] + c * g_closed(xs) + f1(xs, 4)
            law_ga = fg["lnref"][sel] + c * g_closed(xs) + f1(xs, 0)
            lnF = fx["lnF"][sel]
            # power law: ln|F(t_j)/F(0)| = a - p ln t for 0.2 <= x <= 0.8
            s2 = (xs >= 0.2)
            pfit = np.polyfit(np.log(ts[s2]), lnF[s2], 1)
            rms_p = float(np.sqrt(np.mean((np.polyval(pfit, np.log(ts[s2])) - lnF[s2]) ** 2)))
            sgn = np.array(st["ring_sign_F_over_F0"])[: len(fx["x"])][sel]
            alt = float(np.mean(sgn[1:] != sgn[:-1]))
            zs = [complex(a, b) for a, b in st["zeros_S"]] if st["zeros_S"] else []
            H = 0.62 * T_edge
            real_below = [z.real for z in zs if abs(z.imag) < 1e-9 * max(1.0, abs(z.real)) and z.real < H]
            zeta_on = e["true_zeros_online"]
            mz = match_zeros(st["zeros_S"], zeta_on, H, 0.05) if zs else {"true_below": 0, "found": 0}
            mxi = law_stats(e, st, "xi", 4)
            row = base_row(e, st)
            row.update({"lowest_odd": e["odd_eigs"][0], "misfit_law_xi_n4": float(np.max(np.abs(lnF - law_xi))),
                        "misfit_law_gamma_n0": float(np.max(np.abs(lnF - law_ga))),
                        "signs_agree_with_xi": mxi["signs_agree"], "points": int(sel.sum()),
                        "ln_F_ratio_at_x_0.8": float(lnF[-1]), "law_xi_at_x_0.8": float(law_xi[-1]), "law_gamma_at_x_0.8": float(law_ga[-1]),
                        "x_last": float(xs[-1]), "t_last": float(ts[-1]),
                        "window_factor_n4_at_last": float(c * g_closed(xs[-1]) + f1(xs[-1], 4)),
                        "ln_F_minus_window_factor_at_last": float(lnF[-1] - c * g_closed(xs[-1]) - f1(xs[-1], 4)),
                        "ln_xi_ratio_at_last": float(fx["lnref"][sel][-1]), "ln_gamma_ratio_at_last": float(fg["lnref"][sel][-1]),
                        "power_law_exponent": float(-pfit[0]), "power_law_rms": rms_p,
                        "fraction_of_sign_changes_between_ring_points": alt,
                        "height_H": H, "real_zeros_of_S_below_H": len(real_below), "ring_points_below_H": H * Lf / (2 * math.pi),
                        "zeta_zeros_below_H": mz["true_below"], "zeta_zeros_hit_within_0.05": mz["found"]})
            # the reciprocal of the archimedean symbol: xi_j ~ const / (j (w(t_j) - eigenvalue)),
            # w(t) = Re psi(1/4 + i t / 2) - ln pi  (the diagonal of the matrix without primes)
            import mpmath as mp
            lam = float(arb(st["mu"]))
            w = np.array([float(mp.re(mp.digamma(mp.mpc(0.25, tt / 2))) - mp.log(mp.pi)) for tt in ts])
            jj = np.arange(len(fx["x"]))[sel]
            qv = lnF + np.log(jj) + np.log(np.abs(w - lam))
            row["spread_ln_F_x_0.2_to_0.8"] = float(lnF[s2].max() - lnF[s2].min())
            row["spread_after_reciprocal_symbol_x_0.2_to_0.8"] = float(qv[s2].max() - qv[s2].min())
            rows.append(row)
            if e["name"] in ("arch_only", "no_primes"):
                say("  %-10s c = %2d %-8s: ln|F(t_j)/F(0)| changes by %.3f between x = 0.2 and 0.8; "
                    "ln|F| + ln j + ln|w(t_j) - eigenvalue| changes by %.3f there (w = Re digamma(1/4 + i t/2) - ln pi)" % (
                        e["name"], c, row["state"], row["spread_ln_F_x_0.2_to_0.8"], row["spread_after_reciprocal_symbol_x_0.2_to_0.8"]))
            say("  %-10s c = %2d %-8s eig %-11s (lowest odd %s): |ln F - law|: Xi %.1f, Gamma alone %.1f; ln|F/F0| at x = 0.8: %.1f "
                "(law: %.1f); power law t^-%.2f (rms %.2f); F changes sign between %.0f%% of ring points; zeros below %.0f: %d "
                "(ring %.1f, zeta %d, hit %d); signs as Xi %d/%d" % (
                    e["name"], c, row["state"], eig_text(st), e["odd_eigs"][0][:9] + e["odd_eigs"][0][e["odd_eigs"][0].find("e"):] if "e" in e["odd_eigs"][0] else e["odd_eigs"][0][:9],
                    row["misfit_law_xi_n4"], row["misfit_law_gamma_n0"],
                    row["ln_F_ratio_at_x_0.8"], row["law_xi_at_x_0.8"], row["power_law_exponent"], rms_p, 100 * alt, H, len(real_below),
                    row["ring_points_below_H"], mz["true_below"], mz["found"], mxi["signs_agree"], mxi["points"]))
    res["T4_no_arithmetic"] = rows
    for r in rows:
        if r["name"] in ("arch_only", "no_primes") and "lowest" in r["state"]:
            say("  %-10s c = %2d lowest: at the last ring point below x = 0.8 (t = %.1f): ln|F/F0| = %.2f; window factor c g + f1 (n = 4) = %.2f; "
                "so ln|F/F0| - window factor = %.2f; ln|Xi/Xi(0)| = %.2f; ln|Gamma factor ratio| = %.2f" % (
                    r["name"], r["d"], r["t_last"], r["ln_F_ratio_at_x_0.8"], r["window_factor_n4_at_last"],
                    r["ln_F_minus_window_factor_at_last"], r["ln_xi_ratio_at_last"], r["ln_gamma_ratio_at_last"]))
    # the no-pole form: its state closest to zero against the exact zeta states
    e = runs.get("T4_no_pole_c13_N160")
    if e is not None and zex is not None:
        st = state_of(e, "closest")
        st0 = state_of(zex, "lowest")
        T_edge = 4 * math.pi * 13
        t = np.array(zex["ring_t"])
        x = t / T_edge
        sel = (x > 0) & (x <= XMAX)
        cmpx = compare_to_exact(st, st0, t, x, T_edge)
        kept = match_zeros(st["zeros_S"], zex["true_zeros_online"], XMAX * T_edge, 1e-6)
        cmpx.update({"eigenvalue": st["mu"], "zeta_zeros_below_0.8": kept["true_below"],
                     "zeta_zeros_kept_within_1e-6": kept["found"]})
        res["T4_no_pole_closest_state"] = cmpx
        say("  true primes, no pole, state closest to zero (eigenvalue %s): %d of %d zeta zeros below x = 0.8 are zeros of F "
            "(within 1e-6); keeps the zeros of the zeta ground state up to x = %.3f; false zeros: %s; difference to the zeta "
            "ground state D0 = %.3f (x <= 0.5), %.3f (x <= 0.8); after dividing by the polynomial of the false zeros "
            "D1 = %.4f (x <= 0.5), %.4f (x <= 0.8)" % (st["mu"][:10] + st["mu"][st["mu"].find("e"):], kept["found"],
                                                      kept["true_below"], cmpx["x_keep"], ztext(cmpx["false_zeros"]),
                                                      cmpx["D0_x_below_0.5"], cmpx["D0_x_below_0.8"],
                                                      cmpx["D1_x_below_0.5"], cmpx["D1_x_below_0.8"]))
        say("  its false zero, with more digits: %s (t = i/2 is s = 0 and s = 1, the place of the pole)" % (
            ", ".join("%.8f%+.8fi" % (a, b) for a, b in cmpx["false_zeros"])))
        ex1 = state_of(zex, "even_1")
        if ex1 is not None:
            c1 = compare_to_exact(st, ex1, t, x, T_edge)
            res["T4_no_pole_closest_state_against_first_excited_zeta_state"] = c1
            say("  the same state against the first excited even state of the zeta matrix (eigenvalue 1e%.2f): D0 = %.3f (x <= 0.5), "
                "%.3f (x <= 0.8)" % (ex1["mu_log10"], c1["D0_x_below_0.5"], c1["D0_x_below_0.8"]))


def section_t5(runs, res):
    say("=" * 110)
    say("T5. One number per case: largest |PHI - (d g + f1_n)| over ring points with 0 < x <= %.1f (natural-log units)" % XMAX)
    say("    (experiment 24 for zeta, leading order: 0.00032 x c)")
    rows = []

    def add(label, group, e, st, ref, n, note=""):
        o = law_stats(e, st, ref, n)
        rows.append({"case": label, "group": group, "id": e["id"], "state": "+".join(st["labels"]), "d": e["d"], "n": n,
                     "misfit": o["misfit_n_pred"], "misfit_over_d": o["misfit_n_pred"] / e["d"], "n_fit": o["n_fit"],
                     "misfit_with_fitted_n": o["misfit_n_fit"], "misfit_x_below_0.5": o["misfit_n_pred_x_below_0.5"],
                     "misfit_away_from_zeros": o["misfit_n_pred_away"], "eig_sign": st["mu_sign"],
                     "eig_log10": st["mu_log10"], "note": note})
        say("  %-46s d = %5.2f  n = %d  misfit %9.4f  (/d: %8.5f; x<=0.5: %8.4f; away: %s)   fitted n %8.3f -> %8.4f   %s" % (
            label, e["d"], n, o["misfit_n_pred"], o["misfit_n_pred"] / e["d"], o["misfit_n_pred_x_below_0.5"],
            ("%8.4f" % o["misfit_n_pred_away"]) if o["misfit_n_pred_away"] is not None else "   -    ",
            o["n_fit"], o["misfit_n_fit"], note))

    for e in sorted((e for e in runs.values() if e["group"] == "C"), key=lambda e: (e["name"], e["d"])):
        add("control %s, c = %s" % (e["name"], e["cutoff"]), "C", e, state_of(e, "lowest"), "own", n_pred_of(e))
    for e in sorted((e for e in runs.values() if e["group"] == "T1"), key=lambda e: e["d"]):
        for st in e["states"]:
            neg = st["mu_sign"] < 0
            add("Davenport-Heilbronn, c = %.2f, %s" % (float(Fraction(e["cutoff"])), "+".join(st["labels"])), "T1", e, st,
                "own", 1, "eigenvalue %s" % eig_text(st))
    for c in (35, 56):
        for tt in ["0", "1/100", "-1/100", "-1/20", "1/10", "1/4", "1/2", "1", "2", "inf"]:
            e = runs.get("T2_fam7_t%s_c%d_N240" % (tt.replace("/", "_"), c))
            if e is None:
                continue
            for st in e["states"]:
                add("family mod 7, t = %s, c = %d, %s" % (tt, c, "+".join(st["labels"])), "T2", e, st, "own", 1,
                    "eigenvalue %s" % eig_text(st))
    for kind in ("scale_plus", "noisy_s1"):
        es = sorted((e for e in runs.values() if e["group"] == "T3" and e["name"].startswith(kind + "_")),
                    key=lambda e: float(e["eta"].lstrip("-")))
        for e in es:
            st = state_of(e, "lowest")
            add("damaged zeta (%s), eta = %s, lowest" % (kind, e["eta"]), "T3", e, st, "xi", 4, "eigenvalue %s" % eig_text(st))
    for e in sorted((e for e in runs.values() if e["group"] == "T4"), key=lambda e: (e["d"], e["name"])):
        st = state_of(e, "lowest")
        add("no arithmetic: %s, c = %s, lowest (against Xi)" % (e["name"], e["cutoff"]), "T4", e, st, "xi", 4,
            "eigenvalue %s" % eig_text(st))
    res["T5_one_number_per_case"] = rows


# ------------------------------------------------------------------------------------------------
# figure
# ------------------------------------------------------------------------------------------------
def figure(runs, res):
    plt.rcParams.update({
        "figure.facecolor": SURFACE, "axes.facecolor": SURFACE, "savefig.facecolor": SURFACE,
        "font.family": "sans-serif", "font.size": 10, "text.color": TEXT, "axes.labelcolor": TEXT_2,
        "axes.edgecolor": GRID, "xtick.color": TEXT_2, "ytick.color": TEXT_2, "xtick.major.size": 0,
        "ytick.major.size": 0, "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False,
    })
    fig, axs = plt.subplots(2, 3, figsize=(18, 10))
    xg = np.linspace(0.0, XMAX, 300)

    # ---- (a) what is left after d g(x): controls and the fake zeta
    ax = axs[0, 0]
    for n, lab in ((0, "f1, n = 0"), (1, "f1, n = 1"), (4, "f1, n = 4")):
        ax.plot(xg, f1(xg, n), color=TEXT_2, lw=0.8, ls="--")
        ax.text(XMAX + 0.008, float(f1(XMAX, n)), lab, color=TEXT_2, fontsize=8, va="center")
    series = [("C_zeta_c13_N240", "zeta, c = 13", BLUE, "o"), ("C_chi5_c30_N240", "character mod 5 (even), d = 6", ORANGE, "s"),
              ("C_chi4_c24_N240", "character mod 4 (odd), d = 6", AQUA, "^"), ("T1_dh_c30_N240", "fake zeta (D-H), d = 6", RED, "x")]
    for rid, lab, col, mk in series:
        e = runs.get(rid)
        if e is None:
            continue
        f = phi(e, state_of(e, "lowest"), "own")
        sel = (f["x"] > 0) & (f["x"] <= XMAX)
        ax.plot(f["x"][sel], f["phi"][sel] - e["d"] * g_closed(f["x"][sel]), ls="none", marker=mk, ms=4.5, color=col,
                mfc="none" if mk != "x" else col, mew=1.0, label=lab)
    ax.set_xlim(0, 0.93)
    ax.set_xlabel("x = height / (4 pi d)")
    ax.set_ylabel("ln(factor) - d g(x)")
    ax.set_title("(a) What is left after the main curve d g(x)", loc="left", fontsize=11)
    ax.legend(fontsize=8.5, loc="upper left")
    ax.grid(True, color=GRID, lw=0.6)

    # ---- (b) family: distance of the factor from the factor of the true member
    ax = axs[0, 1]
    order = ["0", "1/100", "-1/100", "-1/20", "1/10", "1/4", "1/2", "1", "2", "inf"]
    rows = res.get("T2_family", [])
    for c, col, mk in ((35, BLUE, "o"), (56, ORANGE, "s")):
        xs_pos, ys_pos, xs_neg, ys_neg = [], [], [], []
        for i, t in enumerate(order[1:]):
            cand = [r for r in rows if r["t"] == t and abs(r["cutoff"] - c) < 1e-9 and "closest" in r["state"]]
            if not cand or "max_abs_phi_difference_to_t0" not in cand[0]:
                continue
            r = cand[0]
            if r["n_negative_even"] + r["n_negative_odd"] == 0:
                xs_pos.append(i), ys_pos.append(max(r["max_abs_phi_difference_to_t0"], 1e-12))
            else:
                xs_neg.append(i), ys_neg.append(max(r["max_abs_phi_difference_to_t0"], 1e-12))
        ax.plot(xs_pos, ys_pos, ls="none", marker=mk, ms=7, color=col, label="c = %d, form still positive" % c)
        ax.plot(xs_neg, ys_neg, ls="none", marker=mk, ms=7, color=col, mfc="none", mew=1.4,
                label="c = %d, form negative (state closest to zero)" % c)
    ax.set_yscale("log")
    ax.set_ylim(1e-3, 1e3)
    ax.set_xlim(-0.5, len(order) - 1.5)
    ax.set_xticks(range(len(order) - 1))
    ax.set_xticklabels(order[1:])
    ax.set_xlabel("family member t (t = 0 is the true L-function, inf the pure fake)")
    ax.set_ylabel("largest |ln factor(t) - ln factor(0)|, x <= 0.8")
    ax.set_title("(b) Family at modulus 7: the factor against the true member", loc="left", fontsize=11)
    ax.legend(fontsize=8.5, loc="upper left")
    ax.grid(True, color=GRID, lw=0.6)

    # ---- (c) Davenport-Heilbronn after the sign change: residual against height
    ax = axs[0, 2]
    off = res.get("T1_first_offline_zero_height_used")
    for c, col, mk in (("40", BLUE, "o"), ("50", ORANGE, "s"), ("60", AQUA, "^"), ("80", VIOLET, "D")):
        e = runs.get("T1_dh_c%s_N240" % c)
        if e is None:
            continue
        st = state_of(e, "closest")
        f = phi(e, st, "own")
        sel = (f["x"] > 0) & (f["x"] <= XMAX) & np.isfinite(f["phi"])
        resid = f["phi"][sel] - e["d"] * g_closed(f["x"][sel]) - f1(f["x"][sel], 1)
        ax.plot(f["t"][sel], resid, lw=1.0, marker=mk, ms=3, color=col, mfc="none", label="c = %s (d = %g)" % (c, e["d"]))
        ax.text(f["t"][sel][-1] + 2, resid[-1], "c = %s" % c, color=TEXT, fontsize=8, va="center")
    if off:
        ax.axvline(off, color=TEXT_2, lw=0.8, ls=":")
        ax.text(off + 1.5, -0.012, "first zero off the line (height %.1f)" % off, color=TEXT_2, fontsize=8, va="top")
        ax.set_ylim(bottom=-0.03)
    ax.set_xlabel("height t")
    ax.set_ylabel("ln(factor) - d g(x) - f1 (n = 1)")
    ax.set_title("(c) Fake zeta, form negative: the state closest to zero", loc="left", fontsize=11)
    ax.legend(fontsize=8.5, loc="upper left")
    ax.set_xlim(0, 178)
    ax.grid(True, color=GRID, lw=0.6)

    # ---- (d) damaged primes: change of the factor
    ax = axs[1, 0]
    t3 = res.get("T3_damaged", [])
    for kind, col, lab in (("noisy_s1", BLUE, "random errors"), ("scale_plus", ORANGE, "all weights x (1 + eta)")):
        rr = sorted((r for r in t3 if r["kind"] == kind and "lowest" in r["state"]), key=lambda r: r["eta"])
        if not rr:
            continue
        et = [r["eta"] for r in rr]
        ax.plot(et, [max(r["D0_x_below_0.5"], 1e-14) for r in rr], color=col, lw=1.2, marker="o", ms=4,
                label=lab)
        ax.plot(et, [max(r["D1_x_below_0.5"], 1e-14) for r in rr], color=col, lw=1.2, ls="--", marker="s", ms=4, mfc="none",
                label="%s, false zeros divided out" % lab)
    if "T3_exact" in res:
        e0 = float(arb(res["T3_exact"]["eigenvalue"]))
        ax.axvline(e0, color=TEXT_2, lw=0.8, ls=":")
        ax.text(e0 / 4, 1e-4, "lowest eigenvalue", color=TEXT_2, fontsize=8, rotation=90, va="bottom", ha="right")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("relative error eta of the prime weights (c = 13)")
    ax.set_ylabel("largest change of ln|F(t_j)/F(0)|, x <= 0.5")
    ax.set_title("(d) Damaged primes: when the factor law breaks", loc="left", fontsize=11)
    ax.legend(fontsize=8.5, loc="lower right")
    ax.grid(True, color=GRID, lw=0.6)

    # ---- (e) number of false zeros against the rule of F21.1
    ax = axs[1, 1]
    for kind, col, mk, lab in (("noisy_s1", BLUE, "o", "random errors: false zeros below 101.5"),
                               ("scale_plus", ORANGE, "s", "all weights x (1 + eta): false zeros below 101.5")):
        rr = sorted((r for r in t3 if r["kind"] == kind and "lowest" in r["state"]), key=lambda r: r["eta"])
        if rr:
            ax.plot([r["eta"] for r in rr], [r["false_zeros_below_101.5"] for r in rr], ls="none", marker=mk, ms=6, color=col,
                    mfc="none", mew=1.3, label=lab)
    rr = sorted((r for r in t3 if r["kind"] == "noisy_s1" and "lowest" in r["state"]), key=lambda r: r["eta"])
    if rr:
        ax.step([r["eta"] for r in rr], [max(r["rule_F21_1"], 0) for r in rr], where="mid", color=TEXT_2, lw=1.0,
                label="rule F21.1 (states below the shift, minus 1)")
    ax.set_xscale("log")
    ax.set_xlabel("relative error eta of the prime weights (c = 13)")
    ax.set_ylabel("number of false zeros")
    ax.set_title("(e) False zeros come one by one", loc="left", fontsize=11)
    ax.legend(fontsize=8.5, loc="upper left")
    ax.grid(True, color=GRID, lw=0.6)

    # ---- (f) no arithmetic: the ring values themselves
    ax = axs[1, 2]
    series = [("T3_exact_c13_N160", "lowest", "zeta (true primes and pole)", BLUE, "o"),
              ("T4_no_pole_c13_N160", "closest", "true primes, no pole: state closest to zero", AQUA, "^"),
              ("T4_arch_only_c13_N160", "lowest", "no primes, no pole", ORANGE, "s"),
              ("T4_cramer_s1_c13_N160", "lowest", "random primes (seed 1)", VIOLET, "D")]
    for rid, lab_state, lab, col, mk in series:
        e = runs.get(rid)
        if e is None:
            continue
        st = state_of(e, lab_state)
        f = phi(e, st, "xi")
        sel = (f["x"] > 0) & (f["x"] <= 0.9) & np.isfinite(f["lnF"])
        ax.plot(f["t"][sel], f["lnF"][sel], lw=0.8, marker=mk, ms=3.5, color=col, mfc="none", label=lab)
    e = runs.get("T3_exact_c13_N160")
    if e is not None:
        f = phi(e, state_of(e, "lowest"), "xi")
        sel = (f["x"] > 0) & (f["x"] <= 0.9)
        ax.plot(f["t"][sel], f["lnref"][sel] + 13 * g_closed(f["x"][sel]) + f1(f["x"][sel], 4), color=TEXT, lw=0.8, ls="--",
                label="law: Xi x exp(c g + f1)")
    ax.set_xlabel("height t (c = 13; 4 pi c = 163)")
    ax.set_ylabel("ln |F(t_j) / F(0)|")
    ax.set_title("(f) Without the true primes there is no Xi-like fall", loc="left", fontsize=11)
    ax.legend(fontsize=8.5, loc="lower left")
    ax.grid(True, color=GRID, lw=0.6)

    fig.tight_layout()
    fig.savefig(OUT / "fig1_window_or_primes.png", dpi=150)
    plt.close(fig)


def main():
    runs = load_all()
    res = {"note": "numerical values at high precision, not certified; PHI = ln|F(t_j)/F(0)| - ln|Lambda(1/2+it_j)/Lambda(1/2)| "
                   "at the ring points; misfit = largest |PHI - d g(x) - f1_n(x)| for 0 < x <= 0.8",
           "definitions": {"d": "c / conductor", "x": "t / (4 pi d)", "g": "2 pi (x arcsin x + sqrt(1 - x^2) - 1)",
                           "f1_n": "-(n + 1/2) ln cos(p/2) - (1/2) ln cos p, sin p = x",
                           "n_pred": "4 with a pole (zeta), else the parity (0 even, 1 odd)",
                           "D0": "largest |ln|F_damaged(t_j)/F_damaged(0)| - ln|F_exact(t_j)/F_exact(0)||, 0 < x <= 0.8",
                           "D1": "the same after subtracting sum over the false zeros z of ln|1 - t_j^2/z^2|",
                           "x_keep": "height of the lowest zero of the exact state that the damaged state does not have within 0.01, divided by 4 pi c",
                           "false zero": "zero z of the damaged state with |z| < (height of the lowest lost zero) - 0.5 and no zero of the exact state within 0.01"},
           "number_of_runs": len(runs)}
    say("Experiment 30 analysis: %d runs" % len(runs))
    section_controls(runs, res)
    section_checks(runs, res)
    section_t1(runs, res)
    section_t2(runs, res)
    section_t3(runs, res)
    section_t4(runs, res)
    section_t5(runs, res)
    res["tables_text"] = LINES
    (OUT / "summary.json").write_text(json.dumps(res, indent=1))
    figure(runs, res)
    say("wrote %s and %s" % (OUT / "summary.json", OUT / "fig1_window_or_primes.png"))


if __name__ == "__main__":
    main()
