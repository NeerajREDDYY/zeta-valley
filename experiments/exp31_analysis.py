"""Experiment 31, analysis: the law of experiment 24 at larger cut-offs, and checks with published numbers.

    PYTHONPATH=src:experiments ./.venv/bin/python experiments/exp31_analysis.py > results/exp31/run.log

Input (all in results/exp31/runs/ unless said otherwise):
    factor_c<c>_N<N>.json        exp31_factor.py   (the factor G on the ring points)
    zeros_/weights_/far_ files   exp31_zeros.py    (new cut-offs)  and  results/exp28/runs (c = 5 ... 50, read only)
    first_c<c>_N<N>.json         exp31_zeros.py first  (first zero only; small matrices at c = 67)
    check_c<c>_N<N>.json         exp31_zeros.py check  (stability)
    delta4_exact.json, modelB_c<c>.json   exp31_prolate.py
    xi_prime_table.json, constants.json
Output: results/exp31/summary.json, the printed tables (run.log), results/exp31/fig1_large_cutoffs.png.

Parts:  A  the factor law (a)        B  the zero-error law (b)       C  the eigenvalue (c)
        G  Groskin's ratio           D  one summary table and the figure
Notation: see exp31_common.py. u = N / N* with N* = 2 c ln c. "rest" = ln G - c g(x) - f1(x).
All numbers are numerical; none is certified.
"""
from __future__ import annotations

import json
import math
import re

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from flint import arb, ctx
from scipy.optimize import least_squares

import exp28_common as cm
import exp31_common as ec
import exp28_analysis as ea

RUNS = ec.RUNS
EXP28 = ec.RESULTS / "exp28" / "runs"
XS = [0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9]
# the three series of matrix sizes
STAR = {9: 40, 13: 67, 16: 89, 20: 120, 30: 204, 40: 295, 50: 391, 64: 544, 80: 704, 90: 810, 100: 924}   # N nearest to N*
REF = {5: 240, 8: 240, 9: 240, 13: 240, 16: 240, 20: 240, 30: 280, 40: 400, 49: 420, 50: 520, 64: 544, 80: 704, 90: 810, 100: 924}
LARGE = {5: 1920, 8: 1920, 13: 1920, 20: 1920, 30: 1440, 40: 800, 50: 1040}
PUBLISHED = {
    "ACL_rho": {5: 7.06, 13: 9.49},
    "Oviedo_Briones_ln_eps": {9: -86.2, 16: -171.3, 49: -581.0},
    "Osman_ratio": {13: 7005.193, 17: 8052.033, 19: 8441.326, 23: 9097.646},
    "Groskin_ratio": {13: 6999.0, 67: 18489.0},
    "exp26_characters_eps_ratio": {2: 1.326, 4: 1.142, 8: 1.060, 16: 1.014},
}
SURFACE, TEXT, TEXT_2, GRID = "#ffffff", "#191919", "#666666", "#e6e6e6"
PALETTE = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17"]     # checked with the dataviz validator (light)
MARKERS = ["o", "s", "^", "D", "v", "P"]
CONST = json.load(open(RUNS / "constants.json"))
K_LIM = float(CONST["K_limit"])
M2_LIM = float(CONST["mean_t2_limit"])
I1_LIM = float(CONST["I_limit_first_zeros"][0]["I_limit"])       # limit of C_1 = I_1 for large c (T_1 -> 0)
D4 = json.load(open(RUNS / "delta4_exact.json"))
GAM, LXP = ec.xi_prime_table(1000)
GAM, LXP = np.array(GAM), np.array(LXP)
g_v = np.vectorize(ec.g_closed)
f1_v = np.vectorize(ec.f1_closed)


def jf(x):
    """Plain floats for json."""
    if isinstance(x, dict):
        return {str(k): jf(v) for k, v in x.items()}
    if isinstance(x, (list, tuple, np.ndarray)):
        return [jf(v) for v in x]
    if isinstance(x, (np.floating, float)):
        return None if not np.isfinite(x) else float(x)
    if isinstance(x, (np.integer,)):
        return int(x)
    if isinstance(x, (np.bool_,)):
        return bool(x)
    return x


# ----------------------------------------------------------------------------------------
# loaders
# ----------------------------------------------------------------------------------------
_fac = {}


def fac(c, N):
    if (c, N) not in _fac:
        p = RUNS / ("factor_c%d_N%d.json" % (c, N))
        if not p.exists():
            _fac[(c, N)] = None
        else:
            d = json.load(open(p))
            d["x"] = np.array(d["x"])
            d["lnG"] = np.array(d["lnG"])
            d["rest"] = np.array([np.nan if v is None else v for v in d["rest"]])
            d["sign"] = np.array(d["sign_of_G"])
            if "D_meas_minus_B" in d:
                D = np.full(len(d["x"]), np.nan)
                dd = [np.nan if v is None else v for v in d["D_meas_minus_B"]]
                D[:len(dd)] = dd
                d["D"] = D
            _fac[(c, N)] = d
    return _fac[(c, N)]


def at(d, key, xs):
    """Value of d[key] at heights xs (straight-line interpolation between ring points, x < 1, G > 0 only)."""
    x, y = d["x"], d[key]
    ok = np.isfinite(y) & (x < 0.999) & (d["sign"] > 0)
    first_bad = x[(d["sign"] < 0)].min() if (d["sign"] < 0).any() else 9.0
    out = np.interp(xs, x[ok], y[ok])
    return np.where(np.asarray(xs) < min(first_bad, x[ok].max()), out, np.nan)


def families():
    """Groups of stored matrices with the same relative size u = N/N*: {name: {c: N}}."""
    targets = [("u = 1.000", 1.0, 0.0016), ("u = 1.004", 1.0041, 0.0016), ("u = 1.02", 1.0205, 0.0035),
               ("u = 1.35", 1.35, 0.03), ("u = 2.7", 2.70, 0.06)]
    out = {}
    files = ec.all_ground_files()
    for name, target, tol in targets:
        fam = {}
        for c in sorted({c for c, _ in files}):
            best = None
            for cc, N in files:
                if cc != c or fac(c, N) is None:
                    continue
                u = N / ec.n_star(c)
                if abs(u - target) <= tol and (best is None or abs(u - target) < abs(best / ec.n_star(c) - target)):
                    best = N
            if best is not None and c >= 13:
                fam[c] = best
        out[name] = fam
    return out


def series(table):
    return {c: N for c, N in table.items() if fac(c, N) is not None}


def zeros_file(c, N):
    for folder in (RUNS, EXP28):
        p = folder / ("zeros_c%d_N%d.json" % (c, N))
        if p.exists():
            return p, folder
    return None, None


_zr = {}


def zrun(c, N):
    """The zeros of F against the zeta zeros for (c, N): arrays over k."""
    if (c, N) in _zr:
        return _zr[(c, N)]
    p, folder = zeros_file(c, N)
    if p is None:
        _zr[(c, N)] = None
        return None
    d = json.load(open(p))
    ctx.prec = 256
    rows = d["rows"]
    K = len(rows)
    out = {"c": c, "N": N, "folder": folder, "path": str(p.relative_to(ec.RESULTS.parent)), "prec_bits": d["prec_bits"],
           "rule_bits": d["prec_bits_needed_by_rule"], "finder": d.get("zero_finder"), "total": d["zeros_of_F_total"],
           "ln_eps": float(arb(d["eps"]).log().mid()), "eps_str": d["eps"][:14] + d["eps"][d["eps"].find("e"):],
           "k": np.arange(1, K + 1), "gamma": np.array([float(r["gamma"][:25]) for r in rows]),
           "lnd": np.array([float(abs(arb(r["delta"])).log().mid()) for r in rows]),
           "sign": np.array([-1 if r["delta"].startswith("-") else 1 for r in rows]),
           "C": np.array([float(r["C_exact"]) for r in rows]), "I": np.array([float(r["I"]) for r in rows]),
           "worst_rel_radius": max(r["delta_rel_radius"] for r in rows)}
    if np.abs(out["gamma"] - GAM[:K]).max() > 1e-8:
        raise ValueError("zeta zeros of %s do not match the table" % p)
    edge = 4 * math.pi * c
    out["x"] = out["gamma"] / edge
    out["below"] = out["x"] < 1
    out["lxp"] = LXP[:K]
    _zr[(c, N)] = out
    return out


def ln_d4_exact(c):
    return D4[str(c)]["ln_delta4"] if str(c) in D4 else None


def fmt_e(ln_value, digits=4):
    """A number given by its natural logarithm, printed as m.mmmme-xxx."""
    l10 = ln_value / math.log(10)
    e = math.floor(l10)
    return "%.*fe%+d" % (digits, 10 ** (l10 - e), e)


# ----------------------------------------------------------------------------------------
# part A
# ----------------------------------------------------------------------------------------
def prolate_rest(c):
    """x_j and the rest of the prolate guess, ln G_B - c g - f1, on the ring points (x < 0.97)."""
    star = STAR.get(c)
    d = fac(c, star) if star else None
    if d is not None and "D" in d:
        ok = np.isfinite(d["D"]) & np.isfinite(d["rest"]) & (d["x"] < 0.97)
        return d["x"][ok], (d["rest"] - d["D"])[ok]
    cache = RUNS / ("prolate_rest_c%d.json" % c)
    if cache.exists():
        t = json.load(open(cache))
        return np.array(t["x"]), np.array(t["rest_B"])
    src = ec.HELPER / ("t3_c%d.json" % c)
    if not src.exists():
        return None
    t = json.load(open(src))
    sub = t["sub"]
    rows = [r for r in t["rows"] if r["j"] % sub == 0]
    ctx.prec = 256
    b0 = arb(rows[0]["B_re"])
    ns = ec.n_star(c)
    l0 = ec.ln_abs_Xi(0)
    xs, rb = [], []
    for j, r in enumerate(rows):
        x = j / ns
        if j == 0 or x >= 0.97:
            continue
        ctx.prec = 256
        q = arb(r["B_re"]) / b0
        tj = 2 * math.pi * j / math.log(c)
        lg = float(abs(q).log().mid()) - (ec.ln_abs_Xi(2 * arb.pi() * j / arb(c).log(), prec=max(256, int(1.2 * tj) + 128)) - l0)
        xs.append(x)
        rb.append(lg - c * ec.g_closed(x) - ec.f1_closed(x))
    cache.write_text(json.dumps({"c": c, "source": str(src.relative_to(ec.RESULTS.parent)), "x": xs, "rest_B": rb}))
    return np.array(xs), np.array(rb)


def part_a(res):
    print("=" * 118)
    print("PART A. The factor law (a): ln G = c g(x) + f1(x) + rest, on the ring points")
    print("=" * 118)
    A = {}
    star = {c: N for c, N in series(STAR).items() if c >= 13}
    large = series(LARGE)
    fams = families()
    A["families"] = {}
    print("A1. rest = ln G - c g - f1 at fixed x, for matrices of the same relative size u = N/N* (N* = 2 c ln c)")
    print("    (the rest depends on u, most strongly near u = 1, so cut-offs are compared at equal u)")
    for name, fam in fams.items():
        if len(fam) < 2:
            continue
        print("   family %s" % name)
        print("     c     N     u       " + "".join("x=%.1f     " % v for v in XS))
        rec = {}
        for c, N in fam.items():
            r = at(fac(c, N), "rest", XS)
            rec[c] = {"N": N, "u": N / ec.n_star(c), "rest": r}
            print("   %4d  %4d  %.4f   " % (c, N, N / ec.n_star(c)) + "".join("%-10.5f" % v for v in r))
        A["families"][name] = {"members": rec}
    print("    The same, largest stored matrix of each cut-off")
    A["rest_at_largest_N"] = {}
    print("     c     N     u       " + "".join("x=%.1f     " % v for v in XS))
    for c, N in large.items():
        r = at(fac(c, N), "rest", XS)
        A["rest_at_largest_N"][c] = {"N": N, "u": N / ec.n_star(c), "rest": r}
        print("   %4d  %4d  %6.2f   " % (c, N, N / ec.n_star(c)) + "".join("%-10.5f" % v for v in r))
    print("A2. Does the rest fall like 1/c at fixed x?  c times rest (it would be the same in every row of a family if yes),")
    print("    and the power p of a fit rest = const * c^(-p) over the cut-offs from 30 of the family (p = 1 would mean 'falls like 1/c')")
    for name, fam in fams.items():
        if name not in A["families"]:
            continue
        rec = A["families"][name]["members"]
        print("   family %s" % name)
        print("     c     N      " + "".join("x=%.1f     " % v for v in XS))
        for c, N in fam.items():
            print("   %4d  %4d    " % (c, N) + "".join("%-10.4f" % v for v in c * rec[c]["rest"]))
        cs = np.array([c for c in fam if c >= 30], dtype=float)
        if len(cs) >= 3:
            ps = []
            for i in range(len(XS)):
                y = np.array([rec[int(c)]["rest"][i] for c in cs])
                ps.append(-np.polyfit(np.log(cs), np.log(y), 1)[0])
            A["families"][name]["power_p"] = {"cutoffs": [int(c) for c in cs], "x": XS, "p": ps}
            print("      p (c = %s): " % ", ".join("%d" % c for c in cs) + "".join("%-10.2f" % v for v in ps))

    print("A2b. How fast the rest changes with the matrix size near N*: rest at x = 0.5 for neighbouring sizes, and d ln(rest)/du between them")
    A["rest_sensitivity_to_u"] = {}
    for c in (25, 30, 35, 40):
        sizes = sorted(N for (cc, N) in ec.all_ground_files() if cc == c and 0.92 <= N / ec.n_star(c) <= 1.12 and fac(c, N) is not None)
        vals = [(N, N / ec.n_star(c), at(fac(c, N), "rest", [0.5])[0]) for N in sizes]
        sl = [((math.log(b[2]) - math.log(a[2])) / (b[1] - a[1])) if (a[2] > 0 and b[2] > 0) else None for a, b in zip(vals[:-1], vals[1:])]
        kap = [fac(c, N)["kappa_s_below_3"] if "kappa_s_below_3" in fac(c, N) else None for N in sizes]
        A["rest_sensitivity_to_u"][c] = {"N": [v[0] for v in vals], "u": [v[1] for v in vals], "rest_at_x_0.5": [v[2] for v in vals], "dlnrest_du": sl, "kappa_s_below_3": kap}
        print("     c = %d: " % c + ", ".join("N = %d (u = %.4f): %.5f" % v for v in vals) + ";  slopes: " + ", ".join(("%.1f" % v) if v is not None else "n/a" for v in sl))
        if all(k is not None for k in kap):
            print("             kappa(s<3) at the same sizes: " + ", ".join("%.3e" % k for k in kap))
        rl = [fac(c, N)["rho_large_c_form"] for N in sizes]
        A["rest_sensitivity_to_u"][c]["rho_large_c_form"] = rl
        print("             rho (large-c form) at the same sizes: " + ", ".join("%.3f" % k for k in rl))
        st = [100 * (b / a - 1) / (n2 - n1) for a, b, n1, n2 in zip(rl[:-1], rl[1:], sizes[:-1], sizes[1:])]
        A["rest_sensitivity_to_u"][c]["percent_change_of_eps_per_added_mode"] = st
        print("             change of eps per added mode between these sizes, in percent: " + ", ".join("%.2f" % k for k in st))
    print("A3. The rest in two parts: rest = [prolate guess - law] + [measured - prolate guess]")
    print("    First part: c times (ln G_B - c g - f1); G_B is the prolate guess (it does not depend on N)")
    cb = [c for c in (13, 20, 30, 40, 50, 64, 80, 90, 100, 200) if prolate_rest(c) is not None]
    print("     c     " + "".join("x=%.1f     " % v for v in XS))
    A["prolate_c_times_rest"] = {}
    for c in cb:
        x, rb = prolate_rest(c)
        v = c * np.interp(XS, x, rb)
        A["prolate_c_times_rest"][c] = v
        print("   %4d   " % c + "".join("%-10.4f" % t for t in v))
    big = [c for c in cb if c >= 50]
    if len(big) >= 3:
        f2, f3 = [], []
        for i in range(len(XS)):
            y = np.array([A["prolate_c_times_rest"][c][i] for c in big])
            co = np.linalg.lstsq(np.vstack([np.ones(len(big)), 1 / np.array(big, dtype=float)]).T, y, rcond=None)[0]
            f2.append(co[0])
            f3.append(co[1])
        A["f2_prolate"] = {"x": XS, "f2": f2, "next_term_over_c": f3, "cutoffs_used": big}
        print("   limit   " + "".join("%-10.4f" % t for t in f2) + "  = f2(x) of the prolate guess (fit a + b/c over c = %s)" % ", ".join(str(c) for c in big))
        print("   over s^2" + "".join("%-10.5f" % (t / (4 * math.pi * xv) ** 2) for t, xv in zip(f2, XS)))
    print("    Second part: D = ln G(measured) - ln G_B, divided by s^2 (s = t/c = 4 pi x); this is 'kappa' at each x")
    print("     c     N     u      " + "".join("x=%.1f     " % v for v in XS))
    A["D_over_s2"] = {}
    groups = [(name, list(fam.items())) for name, fam in fams.items()] + [("largest stored matrix", [(c, N) for c, N in large.items()])]
    for name, rows in groups:
        print("   family %s" % name)
        for c, N in rows:
            d = fac(c, N)
            if d is None or "D" not in d:
                continue
            v = at(d, "D", XS) / (4 * math.pi * np.array(XS)) ** 2
            A["D_over_s2"]["%d_%d" % (c, N)] = {"c": c, "N": N, "u": N / ec.n_star(c), "family": name, "D_over_s2": v}
            print("   %4d  %4d  %7.3f  " % (c, N, N / ec.n_star(c)) + "".join("%-10.6f" % t for t in v))

    print("    Second part divided by first part (how many times larger the part that does not fall with c is), at x = 0.1, 0.5, 0.9")
    A["second_over_first"] = {}
    for name, fam in fams.items():
        for c, N in fam.items():
            d = fac(c, N)
            if d is None or "D" not in d or c < 30:
                continue
            Dv = at(d, "D", [0.1, 0.5, 0.9])
            rv = at(d, "rest", [0.1, 0.5, 0.9])
            ratio = Dv / (rv - Dv)
            A["second_over_first"]["%d_%d" % (c, N)] = {"c": c, "N": N, "u": N / ec.n_star(c), "x": [0.1, 0.5, 0.9], "ratio": ratio}
            print("     c = %3d  N = %4d  u = %.3f:  %.1f, %.1f, %.1f" % (c, N, N / ec.n_star(c), ratio[0], ratio[1], ratio[2]))
    print("A4. kappa of the theory report: mean of D / s^2 over the ring points with s < 3, and D / s^2 at s = 8")
    print("     c     N      u     kappa(s<3)   kappa(s=8)   rho = eps/delta_4 (exact delta_4)")
    A["kappa"] = []
    for (c, N) in ec.all_ground_files():
        d = fac(c, N)
        if d is None or d.get("kappa_s_below_3") is None or N < 0.99 * ec.n_star(c):
            continue
        rho = math.exp(d["ln_eps"] - ln_d4_exact(c)) if ln_d4_exact(c) is not None else None
        A["kappa"].append({"c": c, "N": N, "u": N / ec.n_star(c), "kappa_s_below_3": d["kappa_s_below_3"],
                           "kappa_at_s_8": d.get("kappa_at_s_8"), "rho_exact": rho})
        print("   %4d  %5d  %6.2f   %.3e    %s    %s" % (c, N, N / ec.n_star(c), d["kappa_s_below_3"],
              "%.3e" % d["kappa_at_s_8"] if d.get("kappa_at_s_8") is not None else "    -    ", "%.4f" % rho if rho else "-"))
    # kappa against rho when N changes
    print("    When N grows at one cut-off, kappa and rho fall together: (change of kappa) / (change of rho), from one size to the next (u >= 2)")
    A["kappa_vs_rho"] = {}
    for c in (5, 8, 13, 20, 30):
        pts = [k for k in A["kappa"] if k["c"] == c and k["u"] >= 1.9 and k["rho_exact"]]
        sl = [(b["kappa_s_below_3"] - a["kappa_s_below_3"]) / (b["rho_exact"] - a["rho_exact"]) for a, b in zip(pts[:-1], pts[1:])]
        A["kappa_vs_rho"][c] = {"N": [k["N"] for k in pts], "slopes": sl}
        print("     c = %2d (N = %s): " % (c, ", ".join(str(k["N"]) for k in pts)) + ", ".join("%.2e" % v for v in sl))

    print("A5. The test of experiment 24 again: straight-line fit of ln G against c at fixed x; slope against g(x)")
    xs24 = np.round(np.arange(0.1, 0.951, 0.05), 2)
    A["exp24_style"] = {}
    sets = {"c = 30, 40, 50 at N = 560, 800, 1040 (the files of experiment 24)": {30: 560, 40: 800, 50: 1040}}
    for name, fam in fams.items():
        sets["family %s, cut-offs from 30" % name] = {c: N for c, N in fam.items() if c >= 30}
    for name, ss in sets.items():
        ss = {c: N for c, N in ss.items() if fac(c, N) is not None}
        if len(ss) < 3:
            continue
        cc = np.array(list(ss), dtype=float)
        worst, rows24 = 0.0, []
        for xv in xs24:
            y = np.array([at(fac(c, N), "lnG", [xv])[0] for c, N in ss.items()])
            slope, icpt = np.polyfit(cc, y, 1)
            rows24.append({"x": float(xv), "slope_minus_g": slope - ec.g_closed(xv), "intercept": icpt, "f1": ec.f1_closed(xv)})
            if xv <= 0.9:
                worst = max(worst, abs(slope - ec.g_closed(xv)))
        A["exp24_style"][name] = {"cutoffs": ss, "largest_abs_slope_minus_g_x_up_to_0.9": worst, "rows": rows24}
        print("    %s: largest |slope - g| for x <= 0.90: %.5f" % (name, worst))
        print("       x:              " + " ".join("%8.2f" % r["x"] for r in rows24[::2]))
        print("       slope - g:      " + " ".join("%+8.5f" % r["slope_minus_g"] for r in rows24[::2]))
        print("       intercept - f1: " + " ".join("%+8.4f" % (r["intercept"] - r["f1"]) for r in rows24[::2]))

    print("A6. Largest |rest| on the ring points with x <= 0.9, and the same divided by c (the unit of experiment 24); sign of G")
    print("     c     N      u     largest |rest|   at x     /c          G > 0 on all ring points below x =")
    A["largest_rest"] = {}
    for (c, N) in ec.all_ground_files():
        d = fac(c, N)
        if d is None or N < 0.99 * ec.n_star(c):
            continue
        if not (STAR.get(c) == N or REF.get(c) == N or LARGE.get(c) == N):
            continue
        ok = (d["x"] <= 0.9) & np.isfinite(d["rest"])
        i = np.argmax(np.abs(d["rest"][ok]))
        A["largest_rest"]["%d_%d" % (c, N)] = {"c": c, "N": N, "u": N / ec.n_star(c), "largest_abs_rest": abs(d["rest"][ok][i]),
                                               "at_x": d["x"][ok][i], "per_c": abs(d["rest"][ok][i]) / c,
                                               "first_negative_G_at_x": d["first_negative_G_at_x"]}
        print("   %4d  %5d  %6.2f   %.4f           %.3f    %.5f     %s" % (
            c, N, N / ec.n_star(c), abs(d["rest"][ok][i]), d["x"][ok][i], abs(d["rest"][ok][i]) / c,
            "%.4f" % d["first_negative_G_at_x"] if d["first_negative_G_at_x"] else "(none up to the last ring point used)"))
    res["A"] = A


# ----------------------------------------------------------------------------------------
# part B
# ----------------------------------------------------------------------------------------
def law_stats(c, N):
    z = zrun(c, N)
    if z is None:
        return None
    b = z["below"]
    x, gam = z["x"], z["gamma"]
    base = z["ln_eps"] - np.log(gam) - 2 * z["lxp"]
    lnK = np.full(len(x), np.nan)
    lnK[b] = z["lnd"][b] - (base[b] - 2 * c * g_v(x[b]))                       # the K of experiment 24 (g only)
    mis = np.full(len(x), np.nan)
    mis[b] = z["lnd"][b] - (math.log(K_LIM) + base[b] - 2 * c * g_v(x[b]) - 2 * f1_v(x[b]) + np.log(z["C"][b]))
    d = fac(c, N)
    out = {"c": c, "N": N, "u": N / ec.n_star(c), "file": z["path"], "prec_bits": z["prec_bits"], "rule_bits": z["rule_bits"],
           "zeros_of_F_found": z["total"], "compared": len(x), "zeros_below_4pic": int((GAM < 4 * math.pi * c).sum()),
           "eps": z["eps_str"], "ln_eps": z["ln_eps"], "worst_rel_radius_of_an_error": z["worst_rel_radius"],
           "delta1_over_eps": math.exp(z["lnd"][0] - z["ln_eps"]),
           "K_first": math.exp(lnK[0]), "lnK_first": lnK[0], "C_first": z["C"][0], "I_first": z["I"][0],
           "K_first_reduced": math.exp(lnK[0] + 2 * ec.f1_closed(x[0])) / z["C"][0],
           "log10_error_first": z["lnd"][0] / math.log(10)}
    for lim in (0.5, 0.8, 0.9, 0.95):
        m = b & (x < lim)
        out["lnK_min_max_x_below_%s" % lim] = [float(np.nanmin(lnK[m])), float(np.nanmax(lnK[m]))]
        out["misfit_min_max_x_below_%s" % lim] = [float(np.nanmin(mis[m])), float(np.nanmax(mis[m]))]
    m8 = b & (x < 0.8)
    out["log10_error_range_x_below_0.8"] = [float(z["lnd"][m8].min() / math.log(10)), float(z["lnd"][m8].max() / math.log(10))]
    neg = np.where(b & (z["sign"] < 0))[0]
    out["all_errors_positive_below_4pic"] = bool(len(neg) == 0)
    out["negative_errors_below_4pic"] = int(len(neg))
    out["first_negative_error_at_x"] = float(x[neg[0]]) if len(neg) else None
    gaps = GAM[1:len(x) + 1] - GAM[:len(x)]
    bigi = np.where(np.exp(z["lnd"]) > 0.5 * gaps)[0]
    out["first_error_above_half_gap_at_x"] = float(x[bigi[0]]) if len(bigi) else None
    out["first_error_above_half_gap_k"] = int(bigi[0] + 1) if len(bigi) else None
    if d is not None:
        out["Kn"] = d["Kn"]
        out["mean_t2"] = d["mean_t2"]
        pred = math.log(d["Kn"] / K_LIM) - 2 * at(d, "rest", x)
        dd = mis - pred
        for lim in (0.5, 0.8, 0.9):
            m = b & (x < lim) & np.isfinite(dd)
            out["misfit_minus_ring_point_prediction_max_abs_x_below_%s" % lim] = float(np.abs(dd[m]).max()) if m.any() else None
    # the closed form of FINDINGS F28.8: C_k = I_k + 1/sqrt(1 - x_k^2) - 1, and the norm factor 1 + <t^2>/(8 pi c)
    norm = 1 + M2_LIM / (8 * math.pi * c)
    Tm = z["C"] - z["I"]                                    # T_k measured (C = I + T holds to 1e-11)
    with np.errstate(invalid="ignore", divide="ignore"):
        Tf = 1 / np.sqrt(1 - x ** 2) - 1                    # T_k of the closed form
        Cc = z["I"] + Tf
    law0 = np.full(len(x), np.nan)
    law0[b] = math.log(K_LIM) + base[b] - 2 * c * g_v(x[b]) - 2 * f1_v(x[b])
    mis_norm = np.full(len(x), np.nan)
    mis_closed = np.full(len(x), np.nan)
    mis_norm[b] = z["lnd"][b] - (law0[b] + math.log(norm) + np.log(z["C"][b]))
    mis_closed[b] = z["lnd"][b] - (law0[b] + math.log(norm) + np.log(Cc[b]))
    out["norm_factor"] = norm
    out["first_zero_measured_over_law_with_norm_factor_exact_C1"] = math.exp(mis_norm[0])
    out["first_zero_measured_over_law_with_norm_factor_closed_C1"] = math.exp(mis_closed[0])
    out["first_zero_measured_over_law_no_matrix"] = math.exp(z["lnd"][0] - (law0[0] + math.log(norm) + math.log(I1_LIM + Tf[0])))
    out["T_first_measured"], out["T_first_closed_form"] = float(Tm[0]), float(Tf[0])
    out["T_over_closed_form_median"] = {}
    for lo, hi in ((0.0, 0.3), (0.3, 0.5), (0.5, 0.7), (0.7, 0.8), (0.8, 0.9), (0.9, 0.95)):
        m = b & (x >= lo) & (x < hi)
        out["T_over_closed_form_median"]["%.2f-%.2f" % (lo, hi)] = float(np.median(Tm[m] / Tf[m])) if m.any() else None
    for lim in (0.5, 0.8, 0.9):
        m = b & (x < lim)
        lr = np.log(Cc[m] / z["C"][m])
        out["ln_C_closed_over_C_exact_min_max_x_below_%s" % lim] = [float(lr.min()), float(lr.max())]
        out["misfit_norm_exactC_min_max_x_below_%s" % lim] = [float(np.nanmin(mis_norm[m])), float(np.nanmax(mis_norm[m]))]
        out["misfit_norm_closedC_min_max_x_below_%s" % lim] = [float(np.nanmin(mis_closed[m])), float(np.nanmax(mis_closed[m]))]
    z["lnK"], z["mis"], z["mis_closed"] = lnK, mis, mis_closed
    return out


def sum_rule(c, N):
    """The sum rule and C_k = I_k + T_k for one run that has the weights of 100,000 zeta zeros."""
    p, folder = zeros_file(c, N)
    if p is None or not (folder / ("weights_c%d_N%d.npy" % (c, N))).exists():
        return None
    old = cm.RUNS
    cm.RUNS = folder
    try:
        r = ea.Run(c, N)
        T = r.T_all()
        tail = r.tail(ea.NZ)
        b = r.below
        w, x = r.w, r.x
        direct = float(r.cum[-1])
        out = {"c": c, "N": N, "u": N / ec.n_star(c), "direct_sum_100000_zeros": direct, "tail_estimate": tail,
               "total_minus_1": direct + tail - 1,
               "share_below_2pic": float(w[x < 0.5].sum()), "share_below_4pic": float(w[x < 1].sum()),
               "share_4pic_to_8pic": float(w[(x >= 1) & (x < 2)].sum()), "share_above_8pic": float(w[x >= 2].sum()) + tail,
               "half_of_eps_below_x": float(x[int(np.searchsorted(r.cum, 0.5))]),
               "max_abs_C_minus_I_minus_T_below_4pic": float(np.abs((r.C_exact - r.I - T)[b]).max()),
               "T_at_x": {str(v): float(np.interp(v, r.gam[b] / r.edge, T[b])) for v in (0.3, 0.5, 0.7, 0.9)},
               "C_at_x": {str(v): float(np.interp(v, r.gam[b] / r.edge, r.C_exact[b])) for v in (0.3, 0.5, 0.7, 0.9)},
               "I_first": float(r.I[0]), "T_first": float(T[0]), "C_first": float(r.C_exact[0])}
    finally:
        cm.RUNS = old
    return out


def fit_inverse(cs, ys, order=1):
    cs = np.array(cs, dtype=float)
    M = np.vstack([cs ** -k for k in range(order + 1)]).T
    co = np.linalg.lstsq(M, np.array(ys), rcond=None)[0]
    resid = np.array(ys) - M @ co
    return co, float(np.abs(resid).max())


def part_b(res):
    print("=" * 118)
    print("PART B. The zero-error law (b):  z_k - gamma_k = K eps exp(-2 c g - 2 f1) C_k / (gamma_k Xi'(gamma_k)^2)")
    print("=" * 118)
    B = {"K_limit": K_LIM, "mean_t2_limit": M2_LIM, "I_1_limit": I1_LIM, "K_first_zero_predicted_limit": K_LIM * I1_LIM,
         "K_first_zero_limit_with_first_term_only": K_LIM * (1 + M2_LIM / GAM[0] ** 2)}
    runs = {}
    for name, table in (("reference sizes", REF), ("N nearest N*", STAR)):
        for c, N in table.items():
            if (c, N) not in runs:
                st = law_stats(c, N)
                if st is not None:
                    st["series"] = name
                    runs[(c, N)] = st
    B["runs"] = {"%d_%d" % k: v for k, v in runs.items()}
    print("B1. What was compared (precision in bits; 'rule' = 3.5 log2(1/eps) + 300)")
    print("     c     N      u     bits  rule   zeros of F  compared  below 4 pi c   error of zero 1 (log10)   errors for x < 0.8 (log10)")
    for (c, N), s in sorted(runs.items()):
        print("   %4d  %4d  %6.3f  %5d %5d   %4d        %4d      %4d           %9.2f                %8.1f to %7.1f" % (
            c, N, s["u"], s["prec_bits"], s["rule_bits"], s["zeros_of_F_found"], s["compared"], s["zeros_below_4pic"],
            s["log10_error_first"], s["log10_error_range_x_below_0.8"][0], s["log10_error_range_x_below_0.8"][1]))
    print("B2. The constant at the first zero")
    print("    K (experiment 24) = error * gamma_1 Xi'(gamma_1)^2 exp(2 c g(x_1)) / eps;   reduced K = K exp(2 f1(x_1)) / C_1;")
    print("    Kn = Xi(0)^2 / F(0)^2 from the vector alone. Limits for large c: reduced K and Kn -> %.6f; K -> %.6f (= limit * %.6f, the limit of C_1)" % (
        K_LIM, B["K_first_zero_predicted_limit"], I1_LIM))
    print("    (limit of C_1 = int Xi^2 gamma_1^2/(gamma_1^2 - t^2) dt / int Xi^2 dt = %.6f; its first term alone, 1 + %.4f/gamma_1^2 = %.6f, would give K -> %.6f)" % (
        I1_LIM, M2_LIM, 1 + M2_LIM / GAM[0] ** 2, B["K_first_zero_limit_with_first_term_only"]))
    print("     c     N      u      error/eps     K          ln K       C_1        I_1        reduced K   Kn         (Kn - limit) c")
    for (c, N), s in sorted(runs.items()):
        print("   %4d  %4d  %6.3f  %11.4f   %.6f   %+.5f   %.6f   %.6f   %.6f    %.6f   %.4f" % (
            c, N, s["u"], s["delta1_over_eps"], s["K_first"], s["lnK_first"], s["C_first"], s["I_first"], s["K_first_reduced"],
            s.get("Kn", float("nan")), (s.get("Kn", float("nan")) - K_LIM) * c))
    print("B3. Fit K(c) = K_inf + a/c at the first zero")
    B["fits"] = {}
    ref = [(c, runs[(c, N)]) for c, N in REF.items() if (c, N) in runs and c >= 13]
    sta = [(c, runs[(c, N)]) for c, N in STAR.items() if (c, N) in runs and c >= 13]
    for key, label in (("K_first", "K of experiment 24"), ("K_first_reduced", "reduced K"), ("Kn", "Kn (vector only)")):
        variants = {}
        for vname, pts, order in (("reference sizes, c >= 13, a/c", ref, 1), ("reference sizes, c >= 13, a/c + b/c^2", ref, 2),
                                  ("reference sizes, c >= 20, a/c", [p for p in ref if p[0] >= 20], 1),
                                  ("reference sizes, c >= 30, a/c", [p for p in ref if p[0] >= 30], 1),
                                  ("N nearest N*, c >= 13, a/c", sta, 1), ("N nearest N*, c >= 13, a/c + b/c^2", sta, 2)):
            if len(pts) < order + 2:
                continue
            co, worst = fit_inverse([p[0] for p in pts], [p[1][key] for p in pts], order)
            variants[vname] = {"K_inf": co[0], "a": co[1], "b": co[2] if order == 2 else None, "largest_residual": worst,
                               "cutoffs": [p[0] for p in pts]}
        vals = [v["K_inf"] for v in variants.values()]
        target = B["K_first_zero_predicted_limit"] if key == "K_first" else K_LIM
        B["fits"][key] = {"variants": variants, "K_inf_main": variants.get("reference sizes, c >= 13, a/c", {}).get("K_inf"),
                          "K_inf_min": min(vals) if vals else None, "K_inf_max": max(vals) if vals else None,
                          "K_inf_mean": float(np.mean(vals)) if vals else None,
                          "half_spread": (max(vals) - min(vals)) / 2 if vals else None, "expected_limit": target}
        print("    %s (expected limit %.6f):" % (label, target))
        for vname, v in variants.items():
            print("       %-40s K_inf = %.6f   a = %+.4f %s  largest residual %.1e   (c = %s)" % (
                vname, v["K_inf"], v["a"], ("b = %+.3f" % v["b"]) if v["b"] is not None else "          ", v["largest_residual"],
                ", ".join(str(t) for t in v["cutoffs"])))
        if vals:
            print("       -> K_inf between %.6f and %.6f: %.5f +- %.5f (mean and half spread of the variants); expected %.6f" % (
                min(vals), max(vals), np.mean(vals), (max(vals) - min(vals)) / 2, target))
    print("B4. All zeros below 4 pi c. ln K (experiment 24: only g taken out) and the misfit of the full law")
    print("    misfit = ln[ error / (%.5f eps exp(-2 c g - 2 f1) C_k / (gamma Xi'^2)) ], with the C_k of the identity (experiment 28)" % K_LIM)
    print("     c     N     ln K for x < 0.8       misfit x < 0.5         misfit x < 0.8         misfit x < 0.9        |misfit - (ln(Kn/limit) - 2 rest(x))|, x < 0.8")
    for (c, N), s in sorted(runs.items()):
        print("   %4d  %4d   %+.3f to %+.3f     %+.4f to %+.4f    %+.4f to %+.4f    %+.4f to %+.4f    %s" % (
            c, N, s["lnK_min_max_x_below_0.8"][0], s["lnK_min_max_x_below_0.8"][1],
            s["misfit_min_max_x_below_0.5"][0], s["misfit_min_max_x_below_0.5"][1],
            s["misfit_min_max_x_below_0.8"][0], s["misfit_min_max_x_below_0.8"][1],
            s["misfit_min_max_x_below_0.9"][0], s["misfit_min_max_x_below_0.9"][1],
            "%.1e" % s["misfit_minus_ring_point_prediction_max_abs_x_below_0.8"] if s.get("misfit_minus_ring_point_prediction_max_abs_x_below_0.8") is not None else "-"))
    print("B4b. The closed form of the tail term (FINDINGS F28.8): T_k = 1/sqrt(1 - x_k^2) - 1, so C_k = I_k + 1/sqrt(1 - x_k^2) - 1")
    print("     median of (measured T_k) / (closed form) for the zeros with x in a range; and ln(C closed / C exact), smallest to largest")
    print("     c     N      u      x: 0-0.3   0.3-0.5   0.5-0.7   0.7-0.8   0.8-0.9   0.9-0.95    ln(C closed/C exact) x<0.5        x<0.8               x<0.9")
    for (c, N), s in sorted(runs.items()):
        md = s["T_over_closed_form_median"]
        print("   %4d  %4d  %6.3f     " % (c, N, s["u"]) + "  ".join("%7.3f " % v if v is not None else "   -    " for v in md.values())
              + "    %+.4f to %+.4f   %+.4f to %+.4f   %+.4f to %+.4f" % tuple(
                  s["ln_C_closed_over_C_exact_min_max_x_below_%s" % l][i] for l in (0.5, 0.8, 0.9) for i in (0, 1)))
    print("B4c. The law with the norm factor (1 + %.4f/(8 pi c)) in the constant: misfit = ln[error / law]" % M2_LIM)
    print("     'exact C': C_k of the identity;  'closed C': C_k = I_k + 1/sqrt(1 - x_k^2) - 1;  'no matrix': also I_1 replaced by its limit %.6f" % I1_LIM)
    print("     c     N     first zero, measured/law: exact C   closed C   no matrix     misfit with closed C: x < 0.5          x < 0.8              x < 0.9          (with exact C, x < 0.8)")
    for (c, N), s in sorted(runs.items()):
        print("   %4d  %4d                             %.5f     %.5f    %.5f        %+.4f to %+.4f   %+.4f to %+.4f   %+.4f to %+.4f    %+.4f to %+.4f" % (
            c, N, s["first_zero_measured_over_law_with_norm_factor_exact_C1"], s["first_zero_measured_over_law_with_norm_factor_closed_C1"],
            s["first_zero_measured_over_law_no_matrix"],
            s["misfit_norm_closedC_min_max_x_below_0.5"][0], s["misfit_norm_closedC_min_max_x_below_0.5"][1],
            s["misfit_norm_closedC_min_max_x_below_0.8"][0], s["misfit_norm_closedC_min_max_x_below_0.8"][1],
            s["misfit_norm_closedC_min_max_x_below_0.9"][0], s["misfit_norm_closedC_min_max_x_below_0.9"][1],
            s["misfit_norm_exactC_min_max_x_below_0.8"][0], s["misfit_norm_exactC_min_max_x_below_0.8"][1]))
    print("B5. Sign of the errors, and where the error passes half the distance to the next zeta zero")
    print("     c     N     zeros below 4 pi c   all errors > 0 there   first error < 0 at x   error > half a gap first at x (zero number)")
    for (c, N), s in sorted(runs.items()):
        print("   %4d  %4d      %4d                %-5s                  %-8s              %s" % (
            c, N, s["zeros_below_4pic"], s["all_errors_positive_below_4pic"],
            "%.4f" % s["first_negative_error_at_x"] if s["first_negative_error_at_x"] else "none",
            "%.4f (%d)" % (s["first_error_above_half_gap_at_x"], s["first_error_above_half_gap_k"]) if s["first_error_above_half_gap_at_x"] else "none"))
    print("B6. The identity C_k = I_k + T_k and the sum rule (runs that have F at 100,000 zeta zeros)")
    print("     c     N      u     sum rule: direct + tail - 1   largest |C - I - T| below 4 pi c   T at x = 0.3, 0.5, 0.7, 0.9")
    B["sum_rule"] = {}
    for (c, N) in sorted(runs):
        if not (STAR.get(c) == N or c >= 64 or REF.get(c) == N):
            continue
        s = sum_rule(c, N)
        if s is None:
            continue
        B["sum_rule"]["%d_%d" % (c, N)] = s
        print("   %4d  %4d  %6.3f     %+.2e                    %.1e                            %s" % (
            c, N, s["u"], s["total_minus_1"], s["max_abs_C_minus_I_minus_T_below_4pic"],
            ", ".join("%.4f" % s["T_at_x"][str(v)] for v in (0.3, 0.5, 0.7, 0.9))))
    print("B7. Stability checks (exp31_zeros.py check)")
    B["checks"] = {}
    for p in sorted(RUNS.glob("check_c*_N*.json")):
        d = json.load(open(p))
        hi = max(s["rel_change_at_higher_precision"] for s in d["sample"])
        cuts = list(d["sample"][0]["rel_change_with_rounded_input"].keys())
        rr = {k: max(s["rel_change_with_rounded_input"][k] for s in d["sample"]) for k in cuts}
        B["checks"]["%d_%d" % (d["cutoff"], d["N"])] = {"prec_bits": d["prec_bits"], "higher_prec_bits": d["higher_prec_bits"],
                                                        "zeros_checked": [s["k"] for s in d["sample"]],
                                                        "largest_rel_change_at_higher_precision": hi,
                                                        "largest_rel_change_with_input_rounded_to_digits": rr,
                                                        "digits_with_information": d["digits_with_information"]}
        print("    c = %d, N = %d: zeros number %s; largest relative change of an error at %d bits instead of %d: %.1e;"
              " input vector rounded to %s digits: %s" % (d["cutoff"], d["N"], ", ".join(str(s["k"]) for s in d["sample"]),
                                                        d["higher_prec_bits"], d["prec_bits"], hi, "/".join(cuts),
                                                        "/".join("%.1e" % rr[k] for k in cuts)))
    res["B"] = B
    return runs


# ----------------------------------------------------------------------------------------
# part C
# ----------------------------------------------------------------------------------------
def eps_points():
    """Every stored (c, N) with N >= 0.995 N*: ln eps, rho with the large-c form and with the exact delta_4."""
    pts = {}
    for (c, N) in ec.all_ground_files():
        if N < 0.995 * ec.n_star(c):
            continue
        d = fac(c, N)
        if d is None:
            continue
        le = d["ln_eps"]
        pts.setdefault(c, []).append({"N": N, "u": N / ec.n_star(c), "ln_eps": le, "eps": fmt_e(le, 6),
                                      "rho_large_c_form": math.exp(le - ec.ln_delta4_large_c(c)),
                                      "rho_exact": math.exp(le - ln_d4_exact(c)) if ln_d4_exact(c) is not None else None,
                                      "source": d["source"]})
    return pts


def law_power(u, rho):
    """rho = r (1 + A u^-p), least squares on ln rho."""
    u, rho = np.asarray(u), np.asarray(rho)
    f = lambda q: np.log(q[0] * (1 + q[1] * u ** -q[2])) - np.log(rho)
    s = least_squares(f, [rho[-1] * 0.95, 0.6, 1.0], bounds=([0.1, 0.0, 0.2], [100.0, 50.0, 4.0]))
    return s.x, float(np.abs(f(s.x)).max())


def law_poly(u, rho):
    """rho = r + a/u + b/u^2."""
    u, rho = np.asarray(u), np.asarray(rho)
    M = np.vstack([np.ones(len(u)), 1 / u, 1 / u ** 2]).T
    co = np.linalg.lstsq(M, rho, rcond=None)[0]
    return co, float(np.abs(M @ co - rho).max() / rho.min())


def part_c(res, runs):
    print("=" * 118)
    print("PART C. The eigenvalue: rho = eps / delta_4, and how it depends on the matrix size N")
    print("=" * 118)
    C = {"published": PUBLISHED}
    pts = eps_points()
    C["points"] = pts
    print("C0. delta_4: exact value (1 - |chi_4| of the prolate function ps_4) against the large-c form (2^14 sqrt2 pi^5/3) c^4.5 exp(-4 pi c)")
    print("     " + "  ".join("c=%s: %.4f" % (c, D4[c]["ratio_to_large_c_form"]) for c in sorted(D4, key=int)))
    C["delta4_exact_over_large_c_form"] = {c: D4[c]["ratio_to_large_c_form"] for c in D4}
    print("     (1 - ratio) * c: " + "  ".join("c=%s: %.3f" % (c, (1 - D4[c]["ratio_to_large_c_form"]) * int(c)) for c in sorted(D4, key=int)))
    print("C1. eps and rho for every stored matrix with N >= 0.995 N*   (u = N/N*; rho_L uses the large-c form, rho_E the exact delta_4)")
    for c in sorted(pts):
        print("   c = %d (N* = %.1f)" % (c, ec.n_star(c)))
        for p in pts[c]:
            print("      N = %5d  u = %7.3f   eps = %-14s  ln eps = %10.4f   rho_L = %8.4f   rho_E = %s" % (
                p["N"], p["u"], p["eps"], p["ln_eps"], p["rho_large_c_form"], "%8.4f" % p["rho_exact"] if p["rho_exact"] else "-"))

    print("C2. Extrapolation to an infinite matrix (rho_E). Laws: P: rho = r (1 + A u^-p);  Q: rho = r + a/u + b/u^2;  L: straight line in 1/u through the two largest sizes.")
    print("    eps can only fall when N grows (the spaces are nested), so the value at the largest N is an upper bound for r.")
    print("     c    sizes used (u >= 1.9)                    largest u   rho there   P: r (A, p)                Q: r        L: r      -> r (half spread)")
    C["extrapolation"] = {}
    shape = {}
    for c in sorted(pts):
        p2 = [p for p in pts[c] if p["u"] >= 1.9 and p["rho_exact"]]
        if len(p2) < 4:
            continue
        u = np.array([p["u"] for p in p2])
        rho = np.array([p["rho_exact"] for p in p2])
        (r_p, A_p, p_p), res_p = law_power(u, rho)
        co, res_q = law_poly(u, rho)
        r_l = rho[-1] - (rho[-2] - rho[-1]) / (1 / u[-2] - 1 / u[-1]) / u[-1]
        vals = [r_p, co[0], r_l]
        centre = float(np.median(vals))
        half = (max(vals) - min(vals)) / 2
        C["extrapolation"][c] = {"N_used": [p["N"] for p in p2], "largest_u": u[-1], "rho_at_largest_N": rho[-1],
                                 "law_P": {"r": r_p, "A": A_p, "p": p_p, "largest_rel_residual": res_p},
                                 "law_Q": {"r": co[0], "a": co[1], "b": co[2], "largest_rel_residual": res_q},
                                 "law_L": {"r": r_l}, "rho_inf": centre, "half_spread": half,
                                 "eps_ratio_at_largest_N": rho[-1] / centre, "method": "own sizes"}
        shape[c] = (r_p, A_p, p_p)
        print("   %4d   %-40s %7.2f    %8.4f    %.4f (%.3f, %.2f)      %.4f     %.4f     %.3f +- %.3f" % (
            c, ", ".join(str(p["N"]) for p in p2), u[-1], rho[-1], r_p, A_p, p_p, co[0], r_l, centre, half))
    # the same law in u, compared across cut-offs and with the characters of experiment 26
    print("    eps(N)/eps(inf) from law P at u = 2, 4, 8, 16 (experiment 26, characters: 1.326, 1.142, 1.060, 1.014)")
    C["eps_ratio_law_P"] = {}
    for c, (r_p, A_p, p_p) in shape.items():
        v = [1 + A_p * uu ** -p_p for uu in (1.0, 2.0, 2.7, 4.0, 8.0, 16.0)]
        C["eps_ratio_law_P"][c] = {"u": [1.0, 2.0, 2.7, 4.0, 8.0, 16.0], "ratio": v}
        print("     c = %2d: %.3f, %.3f, %.3f, %.3f   (at u = 2.7: %.3f)" % (c, v[1], v[3], v[4], v[5], v[2]))
    # cut-offs with few sizes: borrow the shape of the law from the cut-offs that have their own law
    donors = [c for c in shape if c >= 9]
    print("    Cut-offs with fewer than 4 sizes above u = 1.9: rho(largest N) divided by eps(N)/eps(inf) of law P of c = %s at the same u," % ", ".join(str(c) for c in donors))
    print("    and, where two sizes above u = 1.9 exist, also law L of the cut-off itself. Centre = middle of the range, +- = half of the range.")
    for c in sorted(pts):
        if c in C["extrapolation"] or not donors:
            continue
        pl = [p for p in pts[c] if p["rho_exact"]]
        if not pl:
            continue
        p = pl[-1]
        if p["u"] < 1.9:
            continue
        vals = {"law P of c = %d" % d: p["rho_exact"] / (1 + shape[d][1] * p["u"] ** -shape[d][2]) for d in donors}
        p2 = [q for q in pl if q["u"] >= 1.9]
        if len(p2) >= 2:
            a, b = p2[-2], p2[-1]
            vals["own law L"] = b["rho_exact"] - (a["rho_exact"] - b["rho_exact"]) / (1 / a["u"] - 1 / b["u"]) / b["u"]
        lo, hi = min(vals.values()), max(vals.values())
        C["extrapolation"][c] = {"N_used": [q["N"] for q in p2], "largest_u": p["u"], "rho_at_largest_N": p["rho_exact"],
                                 "rho_inf": (lo + hi) / 2, "half_spread": (hi - lo) / 2,
                                 "borrowed_from": donors, "values": vals, "method": "borrowed law"}
        print("   %4d   N = %d (u = %.2f): rho = %.4f -> r = %s -> %.2f +- %.2f" % (
            c, p["N"], p["u"], p["rho_exact"], ", ".join("%.3f (%s)" % (v, k) for k, v in vals.items()), (lo + hi) / 2, (hi - lo) / 2))
    # cut-offs with one size near u = 1: only a rough range, from the measured ratio rho(u)/rho(inf) of other cut-offs at the same u
    print("    Cut-offs with only a matrix near N*: rho at that size divided by the measured rho(same u)/rho(inf) of other cut-offs (very rough)")
    C["rough_range_near_Nstar"] = {}
    for c in sorted(pts):
        if c in C["extrapolation"]:
            continue
        pl = [p for p in pts[c] if p["rho_exact"]]
        if not pl or pl[-1]["u"] >= 1.9 or pl[0]["u"] > 1.12:
            continue
        p = min(pl, key=lambda q: abs(q["u"] - 1.02))
        rat = {}
        for d in sorted(C["extrapolation"]):
            ql = [q for q in pts[d] if q["rho_exact"]]
            us = np.array([q["u"] for q in ql]); rh = np.array([q["rho_exact"] for q in ql])
            if d < 13 or us.min() > p["u"] or us.max() < p["u"]:
                continue
            rat[d] = float(np.exp(np.interp(p["u"], us, np.log(rh)))) / C["extrapolation"][d]["rho_inf"]
        if not rat:
            continue
        vals = [p["rho_exact"] / r for r in rat.values()]
        C["rough_range_near_Nstar"][c] = {"N": p["N"], "u": p["u"], "rho": p["rho_exact"], "ratio_of_other_cutoffs": rat,
                                          "rho_inf_range": [min(vals), max(vals)]}
        print("   %4d   N = %d (u = %.3f): rho = %.3f; rho(u)/rho(inf) at this u: %s -> rho(inf) between %.1f and %.1f" % (
            c, p["N"], p["u"], p["rho_exact"], ", ".join("%.2f (c=%d)" % (r, d) for d, r in rat.items()), min(vals), max(vals)))

    print("    rho_E of the matrix nearest N* divided by the infinite-matrix value r:")
    C["rho_at_Nstar_over_rho_inf"] = {}
    for c in sorted(C["extrapolation"]):
        pl = sorted([p for p in pts[c] if p["rho_exact"] and abs(p["u"] - 1) < 0.012], key=lambda t: abs(t["u"] - 1))
        if pl:
            C["rho_at_Nstar_over_rho_inf"][c] = {"N": pl[0]["N"], "u": pl[0]["u"], "ratio": pl[0]["rho_exact"] / C["extrapolation"][c]["rho_inf"]}
    print("       " + ", ".join("c=%d: %.2f" % (c, v["ratio"]) for c, v in C["rho_at_Nstar_over_rho_inf"].items()))
    # kappa (the extra factor of part A) brought to an infinite matrix with the measured link between kappa and rho
    print("C2b. The extra factor of part A at an infinite matrix: kappa(largest N) - slope x (rho(largest N) - r),")
    print("     slope = (change of kappa)/(change of rho) between stored sizes with u >= 1.9 (smallest and largest slope give the range)")
    C["kappa_at_infinite_N"] = {}
    for c in (5, 8, 13, 20, 30):
        if c not in C["extrapolation"]:
            continue
        pl = [q for q in pts[c] if q["rho_exact"] and q["u"] >= 1.9 and fac(c, q["N"]).get("kappa_s_below_3") is not None]
        if len(pl) < 2:
            continue
        kap = [fac(c, q["N"])["kappa_s_below_3"] for q in pl]
        sl = [(k2 - k1) / (q2["rho_exact"] - q1["rho_exact"]) for k1, k2, q1, q2 in zip(kap[:-1], kap[1:], pl[:-1], pl[1:])]
        e = C["extrapolation"][c]
        r_lo, r_hi = e["rho_inf"] - e["half_spread"], e["rho_inf"] + e["half_spread"]
        cand = [kap[-1] - sv * (pl[-1]["rho_exact"] - rv) for sv in (min(sl), max(sl)) for rv in (r_lo, r_hi)]
        C["kappa_at_infinite_N"][c] = {"N_largest": pl[-1]["N"], "kappa_at_largest_N": kap[-1], "slopes": [min(sl), max(sl)],
                                       "rho_inf_range": [r_lo, r_hi], "kappa_inf_range": [min(cand), max(cand)]}
        print("     c = %2d: kappa = %.3e at N = %d (rho_E %.4f); r = %.3f to %.3f; slopes %.2e to %.2e -> kappa(infinite N) between %.2e and %.2e" % (
            c, kap[-1], pl[-1]["N"], pl[-1]["rho_exact"], r_lo, r_hi, min(sl), max(sl), min(cand), max(cand)))
    f1_small = ec.f1_closed(0.1) / 0.1 ** 2
    C["f1_over_x2_at_x_0.1"] = f1_small
    print("     In units of x^2 the extra factor is exp(kappa (4 pi)^2 x^2); f1(x)/x^2 at x = 0.1 is %.4f." % f1_small)
    print("     kappa (4 pi)^2 = " + ", ".join("%.3f (kappa = %.1e)" % (k * (4 * math.pi) ** 2, k) for k in (2.7e-4, 3.6e-4, 5.0e-4, 6.0e-4, 1.0e-3)))
    print("C3. rho_E at the same relative matrix size")
    C["matched_u"] = {}
    for target in (1.0, 1.35, 2.7):
        row = {}
        for c in sorted(pts):
            pl = [p for p in pts[c] if p["rho_exact"]]
            if len(pl) < 1:
                continue
            us = np.array([p["u"] for p in pl])
            rh = np.array([p["rho_exact"] for p in pl])
            if us.min() > target * 1.03 or us.max() < target * 0.97:
                continue
            if len(pl) == 1 or us.max() < target:
                v, how = rh[np.argmin(abs(us - target))], "nearest (u = %.3f)" % us[np.argmin(abs(us - target))]
            else:
                v, how = float(np.exp(np.interp(target, us, np.log(rh)))), "interpolated"
                if us.min() > target:
                    v, how = rh[0], "nearest (u = %.3f)" % us[0]
            row[c] = {"rho": float(v), "how": how}
        C["matched_u"][target] = row
        print("    u = %.2f: " % target + "  ".join("c=%d: %.2f" % (c, r["rho"]) for c, r in row.items()))
    # local slope near u = 1, to bring c = 64 and 80 to u = 1 exactly
    print("    Near u = 1 the eigenvalue is steep in N: d ln(rho)/du between the size nearest N* and the size nearest u = 1.02")
    C["slope_near_1"] = {}
    for c in sorted(pts):
        pl = [p for p in pts[c] if p["rho_exact"] and p["u"] < 1.07]
        if pl:
            first = min(pl, key=lambda t: abs(t["u"] - 1))
            pl = [first] + [p for p in pl if p["u"] > first["u"]]
        if len(pl) >= 2 and pl[0]["u"] < 1.003:
            q = min(pl[1:], key=lambda t: abs(t["u"] - 1.02))
            if q["u"] - pl[0]["u"] < 0.012:
                continue
            s = (math.log(q["rho_exact"]) - math.log(pl[0]["rho_exact"])) / (q["u"] - pl[0]["u"])
            C["slope_near_1"][c] = {"u": [pl[0]["u"], q["u"]], "N": [pl[0]["N"], q["N"]], "rho": [pl[0]["rho_exact"], q["rho_exact"]], "slope": s}
            print("       c = %d: %.2f (N = %d to %d, u = %.3f to %.3f, rho_E %.2f to %.2f)" % (
                c, s, pl[0]["N"], q["N"], pl[0]["u"], q["u"], pl[0]["rho_exact"], q["rho_exact"]))
    if C["slope_near_1"]:
        sl = [v["slope"] for c, v in C["slope_near_1"].items() if c >= 30]
        if sl:
            C["rho_at_u_1_corrected"] = {}
            for c in (64, 80, 90, 100):
                pl = [p for p in pts.get(c, []) if p["rho_exact"]]
                if pl:
                    lo, hi = pl[0]["rho_exact"] * math.exp(-min(sl) * (pl[0]["u"] - 1)), pl[0]["rho_exact"] * math.exp(-max(sl) * (pl[0]["u"] - 1))
                    C["rho_at_u_1_corrected"][c] = {"rho_stored": pl[0]["rho_exact"], "u": pl[0]["u"], "rho_at_u_1": [min(lo, hi), max(lo, hi)],
                                                    "slopes_used": [min(sl), max(sl)]}
                    print("       c = %d: rho_E = %.3f at u = %.4f -> %.2f to %.2f at u = 1 (slopes %.1f to %.1f of the cut-offs above)" % (
                        c, pl[0]["rho_exact"], pl[0]["u"], min(lo, hi), max(lo, hi), min(sl), max(sl)))

    print("C4. Published numbers")
    C["compare"] = {"ACL": {}, "Oviedo_Briones": {}}
    for c, v in PUBLISHED["ACL_rho"].items():
        e = C["extrapolation"].get(c)
        pl = [p for p in pts[c] if p["rho_exact"]]
        C["compare"]["ACL"][c] = {"published": v, "ours_at_largest_N": pl[-1]["rho_exact"], "largest_N": pl[-1]["N"],
                                  "ours_extrapolated": e["rho_inf"] if e else None, "half_spread": e["half_spread"] if e else None}
        print("    ACL, rho at c = %d: published %.2f; ours %.4f at N = %d; extrapolated %s" % (
            c, v, pl[-1]["rho_exact"], pl[-1]["N"], "%.3f +- %.3f" % (e["rho_inf"], e["half_spread"]) if e else "-"))
    for c, v in PUBLISHED["Oviedo_Briones_ln_eps"].items():
        if c not in pts:
            continue
        pl = pts[c]
        e = C["extrapolation"].get(c)
        le_inf = math.log(e["rho_inf"]) + ln_d4_exact(c) if e else None
        le_err = e["half_spread"] / e["rho_inf"] if e else None
        ln_e = np.array([p["ln_eps"] for p in pl])
        Ns = np.array([p["N"] for p in pl], dtype=float)
        n_eq = float(np.interp(v, ln_e[::-1], Ns[::-1])) if ln_e.min() < v < ln_e.max() else None
        rr = C["rough_range_near_Nstar"].get(c)
        rough = [math.log(r) + ln_d4_exact(c) for r in rr["rho_inf_range"]] if (rr and not e) else None
        C["compare"]["Oviedo_Briones"][c] = {"published_ln_eps": v, "ours": [{"N": p["N"], "u": p["u"], "ln_eps": p["ln_eps"]} for p in pl],
                                             "ours_extrapolated_ln_eps": le_inf, "extrapolation_uncertainty": le_err,
                                             "ours_rough_range_ln_eps_infinite_N": rough,
                                             "N_where_ours_equals_published": n_eq, "u_where_ours_equals_published": n_eq / ec.n_star(c) if n_eq else None,
                                             "minus_ln_eps_over_4pic_extrapolated": -le_inf / (4 * math.pi * c) if le_inf else None}
        print("    Oviedo Briones, ln eps at c = %d (lambda = %d): published %.1f; ours: " % (c, round(math.sqrt(c)), v)
              + ", ".join("%.3f (N=%d)" % (p["ln_eps"], p["N"]) for p in pl)
              + "; infinite N: %s; ours equals the published value at N = %s" % (
                  "%.3f +- %.3f" % (le_inf, le_err) if e else ("between %.2f and %.2f (very rough, see C2)" % tuple(rough) if rough else "-"),
                  "%.0f (u = %.2f)" % (n_eq, n_eq / ec.n_star(c)) if n_eq else "none of the stored sizes"))

    print("C5. Where eps comes from (sum rule; share of eps carried by the zeta zeros in a range of heights)")
    print("     c     N      u     below 2 pi c   below 4 pi c   4 pi c to 8 pi c   above 8 pi c   half of eps below x =")
    for key, s in res["B"]["sum_rule"].items():
        print("   %4d  %4d  %6.3f   %.2e      %.4f         %.4f             %.4f         %.3f" % (
            s["c"], s["N"], s["u"], s["share_below_2pic"], s["share_below_4pic"], s["share_4pic_to_8pic"], s["share_above_8pic"], s["half_of_eps_below_x"]))
    res["C"] = C
    return pts


# ----------------------------------------------------------------------------------------
# part G: Groskin's ratio
# ----------------------------------------------------------------------------------------
def law_ratio(c, full=False):
    """(z_1 - gamma_1) / eps from the law with the limit constant (no matrix).
    full = False: C_1 = 1 + <t^2>/gamma_1^2 (the form used in the project so far); full = True: C_1 = its large-c limit I1_LIM."""
    x1 = GAM[0] / (4 * math.pi * c)
    c1 = I1_LIM if full else 1 + M2_LIM / GAM[0] ** 2
    return K_LIM * c1 * math.exp(-2 * c * ec.g_closed(x1) - 2 * ec.f1_closed(x1) - math.log(GAM[0]) - 2 * LXP[0])


def first_ratio(c, N):
    """(z_1 - gamma_1)/eps for one matrix, from a zeros file or a first-zero file."""
    z = zrun(c, N)
    if z is not None:
        return math.exp(z["lnd"][0] - z["ln_eps"]), z["C"][0], z["ln_eps"]
    p = RUNS / ("first_c%d_N%d.json" % (c, N))
    if p.exists():
        d = json.load(open(p))
        ctx.prec = 256
        return float(d["delta1_over_eps"]), float(d["C_exact"]), float(arb(d["eps"]).log().mid())
    return None


def part_g(res):
    print("=" * 118)
    print("PART G. The ratio (error of the first zero) / (lowest eigenvalue), and Groskin's value 18489 at c = 67")
    print("=" * 118)
    G = {"published": {"Groskin": PUBLISHED["Groskin_ratio"], "Osman": PUBLISHED["Osman_ratio"]}}
    G["law_limit_large_c"] = K_LIM * (1 + M2_LIM / GAM[0] ** 2) * math.exp(-math.log(GAM[0]) - 2 * LXP[0])
    G["law_full_limit_large_c"] = K_LIM * I1_LIM * math.exp(-math.log(GAM[0]) - 2 * LXP[0])
    print("G1. The law without any matrix (limit constant %.5f, C_1 = 1 + %.4f/gamma_1^2): ratio = " % (K_LIM, M2_LIM)
          + ", ".join("%.1f (c=%d)" % (law_ratio(c), c) for c in (13, 50, 64, 67, 80, 250)) + "; for c -> infinity: %.1f" % G["law_limit_large_c"])
    print("    The same with the full limit of C_1 (%.6f instead of %.6f): ratio = " % (I1_LIM, 1 + M2_LIM / GAM[0] ** 2)
          + ", ".join("%.1f (c=%d)" % (law_ratio(c, True), c) for c in (13, 50, 64, 67, 80, 250)) + "; for c -> infinity: %.1f" % G["law_full_limit_large_c"])
    G["law"] = {c: law_ratio(c) for c in (13, 17, 19, 23, 50, 64, 67, 80, 100, 250)}
    G["law_full"] = {c: law_ratio(c, True) for c in (13, 17, 19, 23, 50, 64, 67, 80, 100, 250)}
    G["law_full_norm"] = {c: law_ratio(c, True) * (1 + M2_LIM / (8 * math.pi * c)) for c in (13, 17, 19, 23, 50, 64, 67, 80, 100, 250)}
    print("    The same with the full limit of C_1 and the norm factor (1 + %.4f/(8 pi c)): ratio = " % M2_LIM
          + ", ".join("%.1f (c=%d)" % (G["law_full_norm"][c], c) for c in (13, 50, 64, 67, 80, 100, 250)))
    print("G2. Measured at full-size matrices: " + ", ".join(
        "c=%d N=%d: %.2f (law %.1f, full %.1f)" % (c, N, first_ratio(c, N)[0], law_ratio(c), law_ratio(c, True)) for c, N in REF.items() if first_ratio(c, N)))
    G["measured_full_size"] = {c: {"N": N, "ratio": first_ratio(c, N)[0], "law": law_ratio(c), "law_full": law_ratio(c, True),
                                   "measured_over_law_full_minus_1": first_ratio(c, N)[0] / law_ratio(c, True) - 1}
                               for c, N in REF.items() if first_ratio(c, N)}
    print("    measured / (law, full) - 1: " + ", ".join("c=%d: %+.4f" % (c, v["measured_over_law_full_minus_1"]) for c, v in G["measured_full_size"].items()))
    print("    the same times c:           " + ", ".join("c=%d: %.3f" % (c, v["measured_over_law_full_minus_1"] * c) for c, v in G["measured_full_size"].items()))
    for c, v in G["measured_full_size"].items():
        v["measured_over_law_full_minus_1_times_c"] = v["measured_over_law_full_minus_1"] * c
        v["law_full_norm"] = v["law_full"] * (1 + M2_LIM / (8 * math.pi * c))
        v["measured_over_law_full_norm"] = v["ratio"] / v["law_full_norm"]
    print("    (norm factor - 1) times c = %.4f;   measured / (law, full, with norm factor): " % (M2_LIM / (8 * math.pi))
          + ", ".join("c=%d: %.5f" % (c, v["measured_over_law_full_norm"]) for c, v in G["measured_full_size"].items()))
    print("G3. Small matrices: the ratio against N (the identity of experiment 28 holds for every N; here the ratio is simply measured)")
    G["by_size"] = {}
    for c in (13, 67):
        sizes = sorted({int(re.search(r"_N(\d+)", p.name).group(1)) for folder in (RUNS, EXP28)
                        for pat in ("zeros_c%d_N*.json" % c, "first_c%d_N*.json" % c) for p in folder.glob(pat)
                        if re.fullmatch(r"(zeros|first)_c%d_N\d+\.json" % c, p.name)})
        rows = []
        print("    c = %d (N* = %.1f; the law gives %.1f, with the full limit of C_1 %.1f):" % (c, ec.n_star(c), law_ratio(c), law_ratio(c, True)))
        print("        N      u       eps_N           ratio          C_1")
        for N in sizes:
            fr = first_ratio(c, N)
            if fr is None:
                continue
            rows.append({"N": N, "u": N / ec.n_star(c), "ratio": fr[0], "C_1": fr[1], "ln_eps": fr[2]})
            print("      %4d   %.3f   %-13s   %12.3f   %.6f" % (N, N / ec.n_star(c), fmt_e(fr[2], 4), fr[0], fr[1]))
        G["by_size"][c] = rows
    # stored runs of experiment 3 at c = 67 (table made by the referee of the draft note; not computed here)
    ref_file = ec.RESULTS / "noteD_referee" / "check3_c67_stored.txt"
    G["stored_exp3_c67"] = []
    if ref_file.exists():
        for line in ref_file.read_text().splitlines():
            m = re.match(r"c67_N(\d+)_fast\.json\s+N =\s*\d+ \(([\d.]+) N\*\)\s+eps = (\S+)\s+\|z1-gamma1\| = (\S+)\s+ratio = ([\d.]+)", line)
            if m:
                G["stored_exp3_c67"].append({"N": int(m.group(1)), "u": int(m.group(1)) / ec.n_star(67), "eps": m.group(3), "ratio": float(m.group(5))})
        print("    Stored runs of experiment 3 at c = 67 (copied from results/noteD_referee/check3_c67_stored.txt; not computed in this experiment):")
        print("        " + ", ".join("N = %d: %.1f" % (r["N"], r["ratio"]) for r in G["stored_exp3_c67"]))
        mine = {r["N"]: r["ratio"] for r in G["by_size"].get(67, [])}
        both = [(r["N"], r["ratio"], mine[r["N"]]) for r in G["stored_exp3_c67"] if r["N"] in mine]
        G["stored_against_mine"] = [{"N": a, "stored": b, "mine": c_} for a, b, c_ in both]
        print("        sizes that both have: " + ", ".join("N = %d: stored %.1f, this experiment %.3f" % t for t in both))
    target = PUBLISHED["Groskin_ratio"][67]
    rows = G["by_size"].get(67, [])
    hit = None
    for a, b in zip(rows[:-1], rows[1:]):
        if (a["ratio"] - target) * (b["ratio"] - target) <= 0:
            hit = a["N"] + (b["N"] - a["N"]) * (math.log(a["ratio"]) - math.log(target)) / (math.log(a["ratio"]) - math.log(b["ratio"]))
    G["N_where_ratio_is_18489_at_c67"] = hit
    r100 = {c: first_ratio(c, 100) for c in (13, 17, 19, 23, 67)}
    G["ratio_at_N_100"] = {c: v[0] for c, v in r100.items() if v}
    print("G4. The ratio 18489 at c = 67 is met at N = %s (between two measured sizes, log-linear)." % ("%.1f" % hit if hit else "no measured size"))
    print("    With N = 100 at every cut-off: " + ", ".join("c=%d: %.3f" % (c, v[0]) for c, v in r100.items() if v))
    cmp_ = []
    for c, v in r100.items():
        if not v:
            continue
        for who in ("Groskin", "Osman"):
            pub = G["published"][who].get(c)
            if pub:
                cmp_.append({"c": c, "who": who, "published": pub, "ours_N_100": v[0], "ours_over_published_minus_1": v[0] / pub - 1})
                print("       c = %d, %s: published %.3f, ours at N = 100: %.3f, ours/published - 1 = %+.2e" % (c, who, pub, v[0], v[0] / pub - 1))
    G["compare_at_N_100"] = cmp_
    res["G"] = G


# ----------------------------------------------------------------------------------------
# part D
# ----------------------------------------------------------------------------------------
def part_d(res, runs, pts):
    print("=" * 118)
    print("PART D. One table")
    print("=" * 118)
    print("   For each cut-off: the reference matrix (the one whose zeros were computed) and, for c = 13 ... 50, also the one nearest to N*.")
    print("     c     N      u      eps          rho_L    rho_E    rho_E for N -> inf   K (zero 1)  largest |rest| x<=0.9 (/c)   zeros < 4 pi c   error > half gap at x")
    rows = []
    keys = sorted(set([(c, N) for c, N in REF.items()] + [(c, N) for c, N in STAR.items() if c >= 13]))
    for (c, N) in keys:
        s = runs.get((c, N))
        d = fac(c, N)
        if d is None:
            continue
        lr = res["A"]["largest_rest"].get("%d_%d" % (c, N))
        e = res["C"]["extrapolation"].get(c)
        rr = res["C"]["rough_range_near_Nstar"].get(c)
        row = {"c": c, "N": N, "u": N / ec.n_star(c), "eps": fmt_e(d["ln_eps"], 4), "ln_eps": d["ln_eps"],
               "rho_inf_rough_range": rr["rho_inf_range"] if rr else None,
               "rho_large_c_form": d["rho_large_c_form"],
               "rho_exact": math.exp(d["ln_eps"] - ln_d4_exact(c)) if ln_d4_exact(c) is not None else None,
               "rho_inf": e["rho_inf"] if e else None, "rho_inf_half_spread": e["half_spread"] if e else None,
               "rho_inf_method": e["method"] if e else None,
               "K_first": s["K_first"] if s else None, "largest_abs_rest": lr["largest_abs_rest"] if lr else None,
               "largest_abs_rest_per_c": lr["per_c"] if lr else None,
               "zeros_below_4pic": int((GAM < 4 * math.pi * c).sum()),
               "half_gap_x": s["first_error_above_half_gap_at_x"] if s else None,
               "all_errors_positive": s["all_errors_positive_below_4pic"] if s else None}
        rows.append(row)
        print("   %4d  %4d  %6.3f  %-11s  %6.2f   %6.2f   %-18s   %-9s   %-8s (%s)           %4d             %s" % (
            c, N, row["u"], row["eps"], row["rho_large_c_form"], row["rho_exact"] if row["rho_exact"] else float("nan"),
            ("%.2f +- %.2f%s" % (e["rho_inf"], e["half_spread"], "*" if e["method"] != "own sizes" else "")) if e else (
                "%.1f to %.1f**" % tuple(rr["rho_inf_range"]) if rr else "-"),
            "%.5f" % row["K_first"] if row["K_first"] else "-",
            "%.4f" % row["largest_abs_rest"] if row["largest_abs_rest"] is not None else "-",
            "%.5f" % row["largest_abs_rest_per_c"] if row["largest_abs_rest_per_c"] is not None else "-",
            row["zeros_below_4pic"], "%.3f" % row["half_gap_x"] if row["half_gap_x"] else "-"))
    print("   (* = from the largest stored matrix and the law in N borrowed from the cut-offs that have their own law; rough)")
    print("   (** = only a matrix near N* exists; range from the measured ratio rho(same u)/rho(inf) of other cut-offs; very rough)")
    res["D"] = rows


def figure(res, runs, pts):
    plt.rcParams.update({
        "figure.facecolor": SURFACE, "axes.facecolor": SURFACE, "savefig.facecolor": SURFACE,
        "font.family": "sans-serif", "font.size": 10, "text.color": TEXT, "axes.labelcolor": TEXT_2,
        "axes.edgecolor": GRID, "xtick.color": TEXT_2, "ytick.color": TEXT_2, "xtick.major.size": 0,
        "ytick.major.size": 0, "axes.spines.top": False, "axes.spines.right": False, "axes.titlesize": 10.5,
    })
    fig, axs = plt.subplots(2, 3, figsize=(17.5, 9.6))
    ttl = lambda ax, s: ax.set_title(s, loc="left", color=TEXT)
    grid = lambda ax: ax.grid(True, color=GRID, lw=0.6)

    # (a) rest / s^2 at N nearest N*
    ax = axs[0, 0]
    cs = [c for c in (30, 40, 50, 64, 80, 90, 100) if c in STAR and fac(c, STAR[c]) is not None][-6:]
    for i, c in enumerate(cs):
        d = fac(c, STAR[c])
        ok = (d["x"] <= 0.95) & np.isfinite(d["rest"]) & (d["sign"] > 0)
        ax.plot(d["x"][ok], d["rest"][ok] / (4 * math.pi * d["x"][ok]) ** 2, color=PALETTE[i], lw=1.3,
                label="c = %d (N = %d)" % (c, STAR[c]))
    if "f2_prolate" in res["A"]:
        xb, rb = prolate_rest(cs[-1])
        ax.plot(xb[xb <= 0.95], rb[xb <= 0.95] / (4 * math.pi * xb[xb <= 0.95]) ** 2, color=TEXT_2, lw=1.0, ls="--",
                label="prolate guess alone, c = %d" % cs[-1])
    ax.set_ylim(0, 0.0032)
    ax.set_xlabel("x = height / (4 pi c)")
    ax.set_ylabel("(ln G - c g - f1) / s^2,   s = t/c")
    ttl(ax, "(a) What the two-term law leaves over, matrix size N = N*")
    ax.legend(frameon=False, fontsize=8.5, loc="upper left")
    grid(ax)

    # (b) prolate guess: c * rest collapses
    ax = axs[0, 1]
    cb = [c for c in (30, 64, 100, 200) if prolate_rest(c) is not None]
    for i, c in enumerate(cb):
        xb, rb = prolate_rest(c)
        m = xb <= 0.9
        ax.plot(xb[m], c * rb[m], color=PALETTE[i], lw=1.3, label="c = %d" % c)
    ax.set_yscale("log")
    ax.set_xlabel("x = height / (4 pi c)")
    ax.set_ylabel("c * (ln G_B - c g - f1)")
    ttl(ax, "(b) Prolate guess alone: its rest falls like 1/c (curves fall on each other)")
    ax.legend(frameon=False, fontsize=8.5, loc="upper left")
    grid(ax)

    # (c) misfit of the zero law
    ax = axs[0, 2]
    zs = [(c, N) for c, N in REF.items() if (c, N) in runs and c >= 30 and c != 49][-5:]
    for i, (c, N) in enumerate(zs):
        z = zrun(c, N)
        m = z["below"] & (z["x"] < 0.97)
        ax.plot(z["x"][m], z["mis"][m] / math.log(10), color=PALETTE[i], lw=1.2, label="c = %d (N = %d)" % (c, N))
    ax.axhline(0, color=TEXT_2, lw=0.8)
    ax.set_ylim(-0.42, 0.05)
    ax.set_xlabel("x = height of the zero / (4 pi c)")
    ax.set_ylabel("log10( measured error / law )")
    ttl(ax, "(c) Error of every zero against the law with K = 0.31975")
    ax.legend(frameon=False, fontsize=8.5, loc="lower left")
    grid(ax)

    # (d) K at the first zero
    ax = axs[1, 0]
    ref = [(c, runs[(c, N)]["K_first"]) for c, N in REF.items() if (c, N) in runs]
    sta = [(c, runs[(c, N)]["K_first"]) for c, N in STAR.items() if (c, N) in runs and c >= 13]
    ax.plot([1 / c for c, _ in ref], [k for _, k in ref], ls="none", marker="o", ms=6.5, color=PALETTE[0], mec=SURFACE, mew=0.8,
            label="reference matrix (c = 5 ... %d)" % max(c for c, _ in ref))
    ax.plot([1 / c for c, _ in sta], [k for _, k in sta], ls="none", marker="s", ms=3.5, color=PALETTE[1], mec=SURFACE, mew=0.5,
            label="matrix nearest N* (c >= 13)")
    fit = res["B"]["fits"]["K_first"]["variants"].get("reference sizes, c >= 13, a/c")
    if fit:
        xx = np.linspace(0, 1 / 12.0, 50)
        ax.plot(xx, fit["K_inf"] + fit["a"] * xx, color=PALETTE[0], lw=1.0,
                label="straight line K_inf + a/c through c >= 13: K_inf = %.4f" % fit["K_inf"])
    lim = res["B"]["K_first_zero_predicted_limit"]
    ax.axhline(lim, color=TEXT_2, lw=1.0, ls="--", label="limit expected from the law: %.4f = 0.31975 x %.4f" % (lim, I1_LIM))
    ax.set_xlim(0, 0.21)
    ax.set_ylim(0.3385, 0.3525)
    ax.legend(frameon=False, fontsize=8.5, loc="lower right", bbox_to_anchor=(1.0, 0.07))
    ax.set_xlabel("1 / c")
    ax.set_ylabel("K at the first zero (definition of experiment 24)")
    ttl(ax, "(d) The constant of the error law at the first zero")
    grid(ax)

    # (e) rho against matrix size
    ax = axs[1, 1]
    ce = [c for c in (9, 13, 20, 30, 50) if c in pts]
    for i, c in enumerate(ce):
        pl = [p for p in pts[c] if p["rho_exact"]]
        ax.plot([p["u"] for p in pl], [p["rho_exact"] for p in pl], color=PALETTE[i], lw=1.2, marker=MARKERS[i], ms=3.5, label="c = %d" % c)
    hi = [(c, pts[c][0]) for c in (64, 80, 90, 100) if c in pts]
    if hi:
        ax.plot([p["u"] for _, p in hi], [p["rho_exact"] for _, p in hi], ls="none", marker="*", ms=9, color=PALETTE[5], mec=SURFACE, mew=0.6,
                label="c = %s (one size%s)" % (", ".join(str(c) for c, _ in hi), " each" if len(hi) > 1 else ""))
    ax.set_xscale("log")
    ax.set_xlim(0.9, 40)
    ax.set_ylim(5, max(35.0, 2.5 + max([p["rho_exact"] for _, p in hi] or [0])))
    ax.set_xlabel("u = N / N*   (N* = 2 c ln c)")
    ax.set_ylabel("rho = eps / delta_4 (exact delta_4)")
    ttl(ax, "(e) The eigenvalue against the matrix size")
    ax.legend(frameon=False, fontsize=8.5, loc="upper right")
    grid(ax)

    # (f) Groskin
    ax = axs[1, 2]
    rows = res["G"]["by_size"].get(67, [])
    if rows:
        ax.plot([r["u"] for r in rows], [r["ratio"] for r in rows], color=PALETTE[0], lw=1.2, marker="o", ms=4,
                label="this experiment (N = %d ... %d)" % (rows[0]["N"], rows[-1]["N"]))
    st = res["G"].get("stored_exp3_c67", [])
    if st:
        ax.plot([r["u"] for r in st], [r["ratio"] for r in st], ls="none", marker="s", ms=4.5, color=PALETTE[1], mec=SURFACE, mew=0.6,
                label="stored runs of experiment 3 (N = %d ... %d)" % (st[0]["N"], st[-1]["N"]))
    ax.axhline(PUBLISHED["Groskin_ratio"][67], color=TEXT_2, lw=1.0, ls="--")
    ax.text(1.04, PUBLISHED["Groskin_ratio"][67] * 1.03, "Groskin: 18489", fontsize=8.5, color=TEXT, ha="right")
    ax.axhline(res["G"]["law_full_norm"][67], color=TEXT_2, lw=0.8, ls=":")
    ax.text(0.43, res["G"]["law_full_norm"][67] * 0.985, "law, full-size matrix: %.0f" % res["G"]["law_full_norm"][67], fontsize=8.5, color=TEXT, va="top")
    ax.set_yscale("log")
    ax.set_xlim(0.05, 1.06)
    ax.set_ylim(9500, 46000)
    ax.set_xlabel("u = N / N*")
    ax.set_ylabel("(error of the first zero) / eps_N")
    ax.legend(frameon=False, fontsize=8.5, loc="upper right")
    ttl(ax, "(f) c = 67: the ratio of Groskin's abstract against the matrix size")
    grid(ax)

    fig.tight_layout()
    fig.savefig(ec.OUT / "fig1_large_cutoffs.png", dpi=150)


def main():
    res = {"note": "all numbers are numerical (high precision, stability-checked), not certified",
           "constants": CONST,
           "new_ground_states": {str(c): bool((ec.RESULTS / "exp25" / "runs" / ("c%d_N%d.json" % (c, STAR[c]))).exists()) for c in (64, 80, 90, 100)}}
    print("Experiment 31. New large ground states present: " + ", ".join("c=%s: %s" % (c, "yes" if v else "NO") for c, v in res["new_ground_states"].items()))
    part_a(res)
    runs = part_b(res)
    pts = part_c(res, runs)
    part_g(res)
    part_d(res, runs, pts)
    (ec.OUT / "summary.json").write_text(json.dumps(jf(res), indent=1))
    figure(res, runs, pts)
    print("done")


if __name__ == "__main__":
    main()
