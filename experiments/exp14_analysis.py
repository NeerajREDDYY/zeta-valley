"""Experiment 14: tables, fits and figures from the cached results.

Reads results/exp14/ (zeros_summary_*, cstar/, synth/, runs/, critical_*, tracks_*,
amplify_*) and results/exp4/zeros/dh.json; writes

    results/exp14/tables.md      all tables
    results/exp14/summary.json   the same numbers, machine readable
    results/exp14/fig1_law.png   c*/q against the height of the first off-line zero, and the
                                 ratio gamma/(c*/q) against the distance from the line
    results/exp14/fig2_eigenvalue.png   lowest eigenvalue against the cut-off for several theta

    PYTHONPATH=src ./.venv/bin/python experiments/exp14_analysis.py

Everything here is arithmetic on stored numbers (double precision): ratios, least-squares
fits, interpolation.  Nothing in this script is certified.
"""
from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "exp14"
BLUE, ORANGE, GREEN, GRAY = "#257de0", "#f47230", "#00b894", "#8a8a8a"
TWO_PI_E = 2 * math.pi * math.e


def load_family(q, k):
    zs = json.loads((OUT / ("zeros_summary_q%d_k%d.json" % (q, k))).read_text())
    cst = {}
    for p in sorted((OUT / "cstar").glob("fam%d_%d_t*.json" % (q, k))):
        r = json.loads(p.read_text())
        cst.setdefault(r["t"], {})[r["N"]] = r
    rows = []
    for z in zs:
        t = z["t"]
        c = cst.get(t, {})
        row = {"q": q, "k": k, "t": t, "theta": z["theta"], "T": z["T"], "n_online": z["n_online"],
               "n_offline_pairs": z["n_offline_pairs"], "complete": z["complete"],
               "offline": z["first_offline"], "cstar": {}}
        for N, r in sorted(c.items()):
            row["cstar"][N] = {"c_pos": r["c_pos_float"], "c_neg": r["c_neg_float"],
                               "block": r["first_negative_block"],
                               "largest_c_tested": max(e["c_float"] for e in r["evaluations"]),
                               "smallest_c_tested": min(e["c_float"] for e in r["evaluations"]),
                               "nonmonotone": r["positive_above_a_negative"], "note": r["note"]}
        found = [N for N in row["cstar"] if row["cstar"][N]["c_neg"] is not None]
        row["N_best"] = max(found) if found else None
        row["c_best"] = row["cstar"][row["N_best"]]["c_neg"] if found else None
        rows.append(row)
    rows.sort(key=lambda r: r["theta"] if r["theta"] > 0 else r["theta"] + math.pi)
    return rows


def load_synth():
    rows = []
    for p in sorted((OUT / "synth").glob("*.json")):
        r = json.loads(p.read_text())
        r.pop("evaluations", None)
        r.setdefault("base", "q%d" % r["q"])
        rows.append(r)
    return rows


def load_blame():
    """{(spec, factor): record} of exp14_blame.py."""
    out = {}
    for p in sorted((OUT / "blame").glob("*.json")):
        r = json.loads(p.read_text())
        if r.get("failed"):
            continue
        out[(r["spec"], r.get("factor", 1.02))] = r
    return out


def carrier_of(rec):
    """Off-line zero with the most negative share in the block whose eigenvalue is smaller in
    size (the one that changed sign last, i.e. at c*): (beta, gamma, share, block)."""
    cst = json.loads((OUT / "cstar" / ("%s_N%d.json" % (rec["spec"], rec["N"]))).read_text())
    want = cst.get("first_negative_block")
    sel = [b for b in rec["blocks"] if b["block"] == want] or \
          [b for b in rec["blocks"] if b["block"] == "even"] or rec["blocks"]
    b = sel[0]
    z = min(b["zeros"], key=lambda z: z["N_j_over_abs_lambda"])
    tot = b["sum_N_j_over_abs_lambda"]
    return z["beta"], z["gamma"], (z["N_j_over_abs_lambda"] / tot if tot else float("nan")), b["block"]


def load_other(q, k):
    """Family mod q from the zero files and c* caches directly."""
    rows = []
    for p in sorted((OUT / "zeros").glob("fam%d_%d_t*.json" % (q, k))):
        if p.name.startswith("hp_"):
            continue
        z = json.loads(p.read_text())
        t = z["t"]
        cst = {}
        for pc in sorted((OUT / "cstar").glob(p.stem + "_N*.json")):
            r = json.loads(pc.read_text())
            cst[r["N"]] = r
        rows.append({"q": q, "k": k, "t": t, "theta": z["theta"], "T": z["T"],
                     "n_online": z["n_online"], "n_offline_pairs": z["n_offline_pairs"],
                     "offline": z["offline"], "cstar": cst, "spec": p.stem})
    rows.sort(key=lambda r: r["theta"] if r["theta"] > 0 else r["theta"] + math.pi)
    return rows


def fmt(x, d=3):
    return "" if x is None else ("%." + str(d) + "f") % x


def fit_law(pts):
    """Least squares  c/q = a0 + a1 gamma + (b0 + b1 gamma) l,  l = log10(1/delta)."""
    A = np.array([[1.0, g, l, g * l] for g, l, y in pts])
    y = np.array([p[2] for p in pts])
    coef, *_ = np.linalg.lstsq(A, y, rcond=None)
    res = A @ coef - y
    return coef, float(np.max(np.abs(res))), float(np.sqrt(np.mean(res ** 2)))


def law(coef, g, d):
    l = math.log10(1 / d)
    return coef[0] + coef[1] * g + (coef[2] + coef[3] * g) * l


def main():
    md = []
    summary = {}
    fam = load_family(7, 1)
    syn = load_synth()
    q = 7

    # ---------------------------------------------------------------- table A
    md.append("# Experiment 14: tables\n")
    md.append("Generated by `experiments/exp14_analysis.py` from the cached results. "
              "c* brackets are certified for the stated N; zeros off the line are Newton "
              "limits (not certified); ratios and fits are double-precision arithmetic.\n")
    md.append("## A. The family mod 7: first off-line zeros and critical cut-off\n")
    md.append("t = tan(theta); (beta, gamma) = first off-line zero (lowest height), "
              "delta = beta - 1/2; c* = upper end of the bracket (first certified negative "
              "eigenvalue) at the largest N for which a sign change was found; "
              "ratio = gamma1/(c*/q); 10.5 c*/q = height resolved to 1e-3 by the rule of "
              "Experiment 4.\n")
    md.append("carrier = the off-line zero with the largest negative share of the negative "
              "eigenvalue at 1.02 c* (exp14_blame.py, section K; blank = diagnostic not run); "
              "ratio (carrier) = gamma_carrier/(c*/q).\n")
    md.append("| t | theta | located up to T | on line | off-line pairs | beta1 | gamma1 | delta1 "
              "| 2nd (gamma; delta) | c* | N | block | c*/q | ratio | 10.5 c*/q | lost before resolved? "
              "| carrier (gamma; delta) | ratio (carrier) |")
    md.append("|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|")
    blame = load_blame()
    famrows = []
    for r in fam:
        off = r["offline"]
        b1, g1 = (off[0] if off else (None, None))
        d1 = b1 - 0.5 if off else None
        c = r["c_best"]
        ratio = g1 / (c / q) if (c and off) else None
        second = "%.2f; %.3f" % (off[1][1], off[1][0] - 0.5) if len(off) > 1 else ""
        note = ""
        if c is None:
            tested = [(N, v["largest_c_tested"]) for N, v in r["cstar"].items()]
            note = ("none up to " + ", ".join("%g (N=%d)" % (cm, N) for N, cm in tested)
                    if tested else "not searched")
        car = None
        for (spn, fac), rec in blame.items():
            if rec["q"] == q and rec["t"] == r["t"] and spn.startswith("fam7_") and abs(fac - 1.02) < 1e-9:
                car = carrier_of(rec)
        md.append("| %s | %.4f | %.0f | %d | %d | %s | %s | %s | %s | %s | %s | %s | %s | %s | %s | %s | %s | %s |"
                  % (r["t"], r["theta"], r["T"], r["n_online"], r["n_offline_pairs"],
                     fmt(b1, 4), fmt(g1, 3), fmt(d1, 4), second,
                     fmt(c, 3) if c else note, r["N_best"] or "",
                     r["cstar"][r["N_best"]]["block"] if c else "",
                     fmt(c / q if c else None, 3), fmt(ratio, 2),
                     fmt(10.5 * c / q if c else None, 1),
                     ("yes" if g1 > 10.5 * c / q else "NO") if c and off else "",
                     "%.2f; %.3f" % (car[1], car[0] - 0.5) if car else "",
                     fmt(car[1] / (c / q), 2) if car and c else ""))
        famrows.append({"t": r["t"], "theta": r["theta"], "beta1": b1, "gamma1": g1, "delta1": d1,
                        "c_star": c, "N": r["N_best"], "ratio": ratio, "offline": off,
                        "cstar_by_N": r["cstar"],
                        "carrier": list(car) if car else None,
                        "ratio_carrier": car[1] / (c / q) if car and c else None})
    with_c = [r for r in famrows if r["c_star"]]
    rat = sorted(r["ratio"] for r in with_c)
    md.append("\nMembers with a certified negative eigenvalue: %d of %d; c* from %.3f to %.3f; "
              "ratio gamma1 q/c* from %.2f to %.2f (median %.2f); between 11 and 15.3 for %d of them; "
              "members with delta1 <= 0.2: ratio from %.2f to %.2f (%d members).\n"
              % (len(with_c), len(famrows), min(r["c_star"] for r in with_c),
                 max(r["c_star"] for r in with_c), rat[0], rat[-1], rat[len(rat) // 2],
                 sum(1 for x in rat if 11 <= x <= 15.3),
                 min(r["ratio"] for r in with_c if r["delta1"] <= 0.2),
                 max(r["ratio"] for r in with_c if r["delta1"] <= 0.2),
                 sum(1 for r in with_c if r["delta1"] <= 0.2)))
    summary["family_counts"] = {"n_members": len(famrows), "n_with_cstar": len(with_c),
                                "ratio_min": rat[0], "ratio_max": rat[-1],
                                "n_ratio_11_15.3": sum(1 for x in rat if 11 <= x <= 15.3)}
    summary["family_q7"] = famrows

    # ---------------------------------------------------------------- table B
    md.append("\n## B. Dependence on the matrix size N (family mod 7)\n")
    md.append("Upper end of the certified bracket (c_pos, c_neg]; the bracket width is "
              "2e-4 relative.  '-' = not run; 'none <= c' = positive definite at every tested "
              "cut-off up to c.  The N = 480 runs start at c = 80.\n")
    Ns = sorted({N for r in fam for N in r["cstar"]})
    md.append("| t | gamma1 | " + " | ".join("N = %d" % N for N in Ns) + " | 2 pi N/log c* (N = 120) |")
    md.append("|---|---|" + "---|" * (len(Ns) + 1))
    for r in fam:
        if not r["cstar"]:
            continue
        cells = []
        for N in Ns:
            v = r["cstar"].get(N)
            if v is None:
                cells.append("-")
            elif v["c_neg"] is None:
                cells.append("none <= %g" % v["largest_c_tested"])
            else:
                cells.append("%.4f" % v["c_neg"])
        c = r["c_best"]
        md.append("| %s | %s | %s | %s |" % (r["t"], fmt(r["offline"][0][1], 2) if r["offline"] else "",
                                            " | ".join(cells),
                                            fmt(2 * math.pi * 120 / math.log(c), 0) if c else ""))
    nonmono = [(r["t"], N) for r in fam for N, v in r["cstar"].items() if v["nonmonotone"]]
    md.append("\nRuns in which a positive-definite matrix was found at a cut-off above a "
              "negative one (non-monotonicity in c at fixed N): %s.\n"
              % (", ".join("t=%s N=%d" % x for x in nonmono) if nonmono else "none"))
    summary["nonmonotone_runs"] = nonmono

    # ---------------------------------------------------------------- table C
    md.append("\n## C. Designed fakes: one pair of zeros of a genuine L-function moved off the line\n")
    md.append("Base = genuine L-function whose form is modified; gamma = midpoint of the two "
              "zeros that are replaced by the quadruple 1/2 +- delta +- i gamma; "
              "c* = first certified negative eigenvalue; ratio = gamma/(c*/q).\n")
    bases = sorted({(r["base"], r["q"]) for r in syn})
    synrows = []
    for base, qq in bases:
        for N in sorted({r["N"] for r in syn if r["base"] == base}):
            sel = [r for r in syn if r["base"] == base and r["N"] == N]
            gammas = sorted({round(r["gamma"], 3) for r in sel})
            deltas = sorted({r["delta"] for r in sel}, reverse=True)
            md.append("\nBase %s (conductor %d), N = %d: c*/q (ratio gamma q/c*)\n" % (base, qq, N))
            md.append("| gamma (gap) | " + " | ".join("delta = %g" % d for d in deltas) + " |")
            md.append("|---|" + "---|" * len(deltas))
            for g in gammas:
                cells = []
                gap = None
                for d in deltas:
                    m = [r for r in sel if round(r["gamma"], 3) == g and r["delta"] == d]
                    if not m:
                        cells.append("")
                        continue
                    r = m[0]
                    gap = r["gap"]
                    if r["c_neg_float"] is None:
                        cells.append("none <= %g" % r["cmax"])
                    else:
                        cq = r["c_neg_float"] / qq
                        cells.append("%.3f (%.2f)" % (cq, g / cq))
                        synrows.append({"base": base, "q": qq, "N": N, "j": r["j"], "gamma": r["gamma"],
                                        "gap": r["gap"], "delta": d, "c_star": r["c_neg_float"],
                                        "c_over_q": cq, "ratio": g / cq,
                                        "block": r["first_negative_block"]})
                md.append("| %.3f (%.3f) | %s |" % (g, gap or 0, " | ".join(cells)))
    summary["designed_fakes"] = synrows

    # ---------------------------------------------------------------- fit
    md.append("\n## D. Empirical law from the designed fakes (base q = 7)\n")
    best = {}
    for r in synrows:
        if r["base"] != "q7":
            continue
        key = (round(r["gamma"], 3), r["delta"])
        if key not in best or r["N"] > best[key]["N"]:
            best[key] = r
    pts = [(r["gamma"], math.log10(1 / r["delta"]), r["c_over_q"]) for r in best.values()
           if r["delta"] <= 0.1 + 1e-12 and 2 * math.pi * r["N"] / math.log(r["c_star"]) > 1.6 * r["gamma"]]
    coef, worst, rms = fit_law(pts)
    md.append("Least-squares fit of the %d points with delta <= 0.1 and basis frequency "
              "2 pi N/log c* > 1.6 gamma (largest N available for each point):\n" % len(pts))
    md.append("    c*/q = %.4f + gamma/%.3f + (%.4f + %.5f gamma) log10(1/delta)\n"
              % (coef[0], 1 / coef[1], coef[2], coef[3]))
    md.append("rms residual %.3f, largest residual %.3f (in units of c/q).\n" % (rms, worst))
    md.append("Fixed delta, c*/q against gamma (straight-line fit per delta):\n")
    md.append("| delta | slope = 1/A | A | intercept | points | largest residual |")
    md.append("|---|---|---|---|---|---|")
    perdelta = []
    for d in sorted({r["delta"] for r in best.values()}, reverse=True):
        sel = [(r["gamma"], r["c_over_q"]) for r in best.values() if r["delta"] == d
               and 2 * math.pi * r["N"] / math.log(r["c_star"]) > 1.6 * r["gamma"]]
        if len(sel) < 3:
            continue
        g = np.array([s[0] for s in sel])
        y = np.array([s[1] for s in sel])
        a1, a0 = np.polyfit(g, y, 1)
        resid = float(np.max(np.abs(a0 + a1 * g - y)))
        md.append("| %g | %.5f | %.2f | %.3f | %d | %.3f |" % (d, a1, 1 / a1, a0, len(sel), resid))
        perdelta.append({"delta": d, "slope": float(a1), "A": float(1 / a1), "intercept": float(a0),
                         "n": len(sel), "max_residual": resid})
    summary["law_fit"] = {"coef_a0_a1_b0_b1": [float(c) for c in coef], "rms": rms, "max": worst,
                          "n_points": len(pts), "per_delta": perdelta}

    # ---------------------------------------------------------------- family against the law
    md.append("\n## E. The family against the single-zero law\n")
    md.append("The zero used is the carrier of section K when the diagnostic was run, otherwise "
              "the first off-line zero.  The fit of section D was made for delta <= 0.1; it is "
              "applied when the zero has delta <= 0.2, otherwise the row is marked "
              "'delta > 0.2' (there the cut-off depends strongly on the neighbouring zeros, "
              "section I).\n")
    md.append("| t | c* measured (N) | zero used (gamma; delta) | carrier known? | predicted | measured/predicted |")
    md.append("|---|---|---|---|---|---|")
    cmp_rows = []
    for r in famrows:
        if not r["c_star"]:
            continue
        if r["carrier"]:
            g, d, known = r["carrier"][1], r["carrier"][0] - 0.5, "yes"
        else:
            g, d, known = r["gamma1"], r["delta1"], "no"
        if d > 0.2:
            md.append("| %s | %.3f (%d) | %.2f; %.4f | %s | delta > 0.2 | - |"
                      % (r["t"], r["c_star"], r["N"], g, d, known))
            continue
        cp = q * law(coef, g, d)
        md.append("| %s | %.3f (%d) | %.2f; %.4f | %s | %.2f | %.3f |"
                  % (r["t"], r["c_star"], r["N"], g, d, known, cp, r["c_star"] / cp))
        cmp_rows.append({"t": r["t"], "measured": r["c_star"], "predicted": cp, "gamma": g,
                         "delta": d, "carrier_known": known == "yes"})
    rr = [c["measured"] / c["predicted"] for c in cmp_rows]
    md.append("\nmeasured/predicted over the %d rows: from %.3f to %.3f; within 5 %% for %d rows.\n"
              % (len(rr), min(rr), max(rr), sum(1 for x in rr if abs(x - 1) <= 0.05)))
    summary["family_vs_law"] = cmp_rows

    # ---------------------------------------------------------------- staircase
    crit = json.loads((OUT / "critical_q7_k1.json").read_text())
    cr = crit["critical"]
    md.append("\n## F. How the first off-line zero moves up as theta -> 0 (scan to height %.0f)\n"
              % crit["T"])
    md.append("On the line the zeros of f_t solve rho(u) = t, rho = -Z_R/Z_g.  A pair leaves "
              "the line at a local maximum of rho with 0 < rho_max < t (t > 0) or at a local "
              "minimum with t < rho_min < 0 (t < 0).  Lowest such event for each range of t:\n")
    md.append("| range of t | height of the first birth |")
    md.append("|---|---|")
    stairs = {"pos": [], "neg": []}
    best_v = 1e9
    for c in cr:
        if c["kind"] == "max" and c["rho"] and 0 < c["rho"] < best_v:
            stairs["pos"].append((c["rho"], c["u"]))
            best_v = c["rho"]
    best_v = 1e9
    for c in cr:
        if c["kind"] == "min" and c["rho"] and c["rho"] < 0 and -c["rho"] < best_v:
            stairs["neg"].append((c["rho"], c["u"]))
            best_v = -c["rho"]
    for side in ("pos", "neg"):
        st = stairs[side]
        for i, (v, u) in enumerate(st):
            nxt = st[i - 1][0] if i > 0 else None
            if side == "pos":
                rng = "%.5g < t" % v + (" < %.5g" % nxt if nxt else "")
            else:
                rng = (("%.5g < " % nxt) if nxt else "") + "t < %.5g" % v
            md.append("| %s | %.2f |" % (rng, u))
        last = st[-1][0]
        md.append("| %s | above %.0f |" % (("0 < t < %.5g" % last) if side == "pos"
                                            else ("%.5g < t < 0" % last), crit["T"]))
    md.append("\nNumber of births below height %.0f with threshold |rho| < x:\n" % crit["T"])
    md.append("| x | t > 0 (maxima with 0 < rho < x) | t < 0 (minima with -x < rho < 0) |")
    md.append("|---|---|---|")
    counts = []
    for x in (0.003, 0.01, 0.02, 0.03, 0.05, 0.1, 0.2, 0.3):
        npos = sum(1 for c in cr if c["kind"] == "max" and c["rho"] and 0 < c["rho"] < x)
        nneg = sum(1 for c in cr if c["kind"] == "min" and c["rho"] and -x < c["rho"] < 0)
        md.append("| %g | %d | %d |" % (x, npos, nneg))
        counts.append((x, npos, nneg))
    xs = np.log([c[0] for c in counts if c[1] > 0 and c[0] <= 0.1])
    p_pos = np.polyfit(xs, np.log([c[1] for c in counts if c[1] > 0 and c[0] <= 0.1]), 1)[0]
    xs = np.log([c[0] for c in counts if c[2] > 0 and c[0] <= 0.1])
    p_neg = np.polyfit(xs, np.log([c[2] for c in counts if c[2] > 0 and c[0] <= 0.1]), 1)[0]
    md.append("\nLog-log slope of the count against x for x <= 0.1: %.2f (t > 0), %.2f (t < 0).\n"
              % (p_pos, p_neg))
    summary["staircase"] = {"positive": stairs["pos"], "negative": stairs["neg"],
                            "birth_counts": counts, "slope_pos": float(p_pos),
                            "slope_neg": float(p_neg), "T": crit["T"]}

    # ---------------------------------------------------------------- profiles
    runs = []
    for p in sorted((OUT / "runs").glob("*.json")):
        runs.append(json.loads(p.read_text()))
    ground = [r for r in runs if not r["key"].endswith("_sp")]
    md.append("\n## G. Lowest eigenvalue and zeros of the ground state (certified runs)\n")
    md.append("d1, d5 = distance from the 1st / 5th true zero on the line to the nearest zero of "
              "the ground state; resolved = number of consecutive true zeros matched to 1e-3 "
              "(height of the last).\n")
    for N in sorted({r["N"] for r in ground}):
        for t in sorted({r["t"] for r in ground if r["N"] == N},
                        key=lambda t: (lambda th: th if th > 0 else th + math.pi)(
                            [r["theta"] for r in ground if r["t"] == t][0]) if t != "0" else -1):
            sel = sorted([r for r in ground if r["t"] == t and r["N"] == N],
                         key=lambda r: r["cutoff_float"])
            md.append("\nt = %s, N = %d\n" % (t, N))
            md.append("| cut-off | lowest eigenvalue | ground state | neg. even + odd (approx.) | d1 | d5 | resolved (height) | non-real zeros |")
            md.append("|---|---|---|---|---|---|---|---|")
            for r in sel:
                ev = float(r["lowest_eigenvalue"])
                md.append("| %g | %.4e | %s | %d + %d | %.2e | %s | %d (%.1f) | %s |"
                          % (r["cutoff_float"], ev,
                             ("even, simple" if r["even_simple"] else r["parity"]),
                             r["n_negative_even_approx"], r["n_negative_odd_approx"],
                             float(r["dist_hp"][0]),
                             "%.2e" % float(r["dist_hp"][4]) if len(r["dist_hp"]) > 4 else "",
                             r["resolved_1e-3"], r["resolved_height"], r["n_nonreal_zeros"]))
    summary["n_ground_runs"] = len(ground)

    # ---------------------------------------------------------------- other functions
    md.append("\n## H. Other fakes: family mod 11 (odd), family mod 13 (even), Davenport-Heilbronn (mod 5)\n")
    md.append("Same construction with q = 11 (k = 1, complex characters of order 10, real "
              "character chi_-11) and q = 13 (k = 2, even characters of order 6, real character "
              "chi_13).  Zeros located up to T; c* at the largest N run; carrier as in section A.  "
              "Davenport-Heilbronn: zeros of Experiment 4 (results/exp4/zeros/dh.json), c* by the "
              "sign test of this experiment.\n")
    md.append("| function | t | T | off-line pairs | first zero (beta; gamma) | c* (N) | block | c*/q "
              "| ratio (first) | carrier (beta; gamma) | share | ratio (carrier) |")
    md.append("|---|---|---|---|---|---|---|---|---|---|---|---|")
    others = []
    for qq, kk in ((11, 1), (13, 2)):
        for r in load_other(qq, kk):
            found = [N for N, v in r["cstar"].items() if v["c_neg_float"] is not None]
            off = r["offline"]
            if not found:
                md.append("| mod %d | %s | %.0f | %d | %s | not searched / none | | | | | | |"
                          % (qq, r["t"], r["T"], r["n_offline_pairs"],
                             "%.4f; %.3f" % tuple(off[0]) if off else "none"))
                continue
            N = max(found)
            c = r["cstar"][N]["c_neg_float"]
            rec = blame.get((r["spec"], 1.02))
            car = carrier_of(rec) if rec else None
            md.append("| mod %d | %s | %.0f | %d | %.4f; %.3f | %.3f (%d) | %s | %.3f | %.2f | %s | %s | %s |"
                      % (qq, r["t"], r["T"], r["n_offline_pairs"], off[0][0], off[0][1], c, N,
                         r["cstar"][N]["first_negative_block"], c / qq, off[0][1] / (c / qq),
                         "%.4f; %.3f" % (car[0], car[1]) if car else "",
                         "%.2f" % car[2] if car else "",
                         "%.2f" % (car[1] / (c / qq)) if car else ""))
            others.append({"name": "mod %d, t = %s" % (qq, r["t"]), "q": qq, "t": r["t"],
                           "gamma1": off[0][1], "delta1": off[0][0] - 0.5, "c_star": c, "N": N,
                           "ratio": off[0][1] / (c / qq),
                           "gamma_carrier": car[1] if car else None,
                           "delta_carrier": car[0] - 0.5 if car else None,
                           "ratio_carrier": car[1] / (c / qq) if car else None,
                           "cstar_by_N": {str(n): v["c_neg_float"] for n, v in r["cstar"].items()}})
    dhz = json.loads((ROOT / "results" / "exp4" / "zeros" / "dh.json").read_text())
    dhc = {}
    for pth in sorted((OUT / "cstar").glob("dh_N*.json")):
        rr = json.loads(pth.read_text())
        dhc[rr["N"]] = rr
    if dhc:
        N = max(dhc)
        c = dhc[N]["c_neg_float"]
        b1, g1 = dhz["offline"][0]
        rec = blame.get(("dh", 1.02))
        car = carrier_of(rec) if rec else None
        md.append("| Davenport-Heilbronn | - | %.0f | %d | %.4f; %.3f | %.3f (%d) | %s | %.3f | %.2f | %s | %s | %s |"
                  % (dhz["T"], dhz["n_offline_pairs"], b1, g1, c, N, dhc[N]["first_negative_block"],
                     c / 5, g1 / (c / 5), "%.4f; %.3f" % (car[0], car[1]) if car else "",
                     "%.2f" % car[2] if car else "", "%.2f" % (car[1] / (c / 5)) if car else ""))
        md.append("\nDavenport-Heilbronn brackets of this experiment: " + "; ".join(
            "N = %d: (%s, %s]" % (n, dhc[n]["c_pos_float"], dhc[n]["c_neg_float"]) for n in sorted(dhc))
            + ".  Experiment 4 (N = 240): (30.5, 30.75].\n")
        others.append({"name": "Davenport-Heilbronn", "q": 5, "t": "dh", "gamma1": g1,
                       "delta1": b1 - 0.5, "c_star": c, "N": N, "ratio": g1 / (c / 5),
                       "gamma_carrier": car[1] if car else None,
                       "delta_carrier": car[0] - 0.5 if car else None,
                       "ratio_carrier": car[1] / (c / 5) if car else None,
                       "cstar_by_N": {str(n): dhc[n]["c_neg_float"] for n in dhc}})
    md.append("N-dependence, family mod 11, t = inf: " + ", ".join(
        "N = %s: %s" % kv for o in others if o["name"] == "mod 11, t = inf"
        for kv in sorted(o["cstar_by_N"].items(), key=lambda kv: int(kv[0]))) + ".\n")
    summary["other_functions"] = others

    # ---------------------------------------------------------------- holes
    md.append("\n## I. Designed fakes at one height, different pairs (base q = 7, N = 120)\n")
    md.append("Seven-plus-one neighbouring pairs of zeros of L(s, chi_-7) between heights 107 and "
              "121.  gap = distance of the two zeros that are removed, hole = distance between "
              "the next zeros on either side, both in units of the mean spacing "
              "2 pi/log(q gamma/2 pi).  Entries: ratio gamma/(c*/q).\n")
    on7 = json.loads((OUT / "zeros" / "fam7_1_t0.json").read_text())["online"]
    hole_rows = []
    md.append("| j | gamma | gap | hole | delta = 0.3 | delta = 0.1 | delta = 0.01 |")
    md.append("|---|---|---|---|---|---|---|")
    byj = {}
    for r in syn:
        if r["base"] == "q7" and r["N"] == 120 and 62 <= r["j"] <= 75 and r["c_neg_float"]:
            byj.setdefault(r["j"], {})[r["delta"]] = r
    for j in sorted(byj):
        g = 0.5 * (on7[j] + on7[j + 1])
        msp = 2 * math.pi / math.log(7 * g / (2 * math.pi))
        cells = []
        rec = {"j": j, "gamma": g, "gap": (on7[j + 1] - on7[j]) / msp,
               "hole": (on7[j + 2] - on7[j - 1]) / msp}
        for d in (0.3, 0.1, 0.01):
            if d in byj[j]:
                rt = g / (byj[j][d]["c_neg_float"] / 7)
                cells.append("%.2f" % rt)
                rec["ratio_%g" % d] = rt
            else:
                cells.append("")
        md.append("| %d | %.3f | %.2f | %.2f | %s |" % (j, g, rec["gap"], rec["hole"], " | ".join(cells)))
        hole_rows.append(rec)
    for d in (0.3, 0.1, 0.01):
        v = [r["ratio_%g" % d] for r in hole_rows if "ratio_%g" % d in r]
        h = [r["hole"] for r in hole_rows if "ratio_%g" % d in r]
        if len(v) > 2:
            cc = float(np.corrcoef(h, v)[0, 1])
            md.append("\ndelta = %g: ratio from %.2f to %.2f (spread %.1f %%), correlation with the hole %.2f"
                      % (d, min(v), max(v), 100 * (max(v) / min(v) - 1), cc))
    md.append("")
    summary["holes"] = hole_rows

    # ---------------------------------------------------------------- first-order law
    amp_p = OUT / "amplify_q7_N120.json"
    if amp_p.exists():
        amp = json.loads(amp_p.read_text())["thresholds"]
        md.append("\n## J. First-order law delta*(c) = 1/(2 sqrt(A(c))) at the measured c* (base q = 7, N = 120)\n")
        md.append("If the law were exact, log10 delta*(c*) = log10 delta.  Rows written at the time "
                  "of exp14_amplify.py (designed fakes then available).\n")
        md.append("| gamma | delta | c* | log10 delta | log10 delta* first order | log10 delta* ground-state form |")
        md.append("|---|---|---|---|---|---|")
        worst_small = 0.0
        for r in amp:
            md.append("| %.3f | %g | %.3f | %.3f | %.3f | %.3f |"
                      % (r["gamma"], r["delta"], r["c_star"], r["log10_delta"],
                         r["log10_delta_star_first_order_at_c_star"],
                         r["log10_delta_star_ground_state_even"]))
            if r["delta"] <= 0.1 + 1e-12 and 2 * math.pi * 120 / math.log(r["c_star"]) > 1.6 * r["gamma"]:
                worst_small = max(worst_small, abs(r["log10_delta"]
                                                   - r["log10_delta_star_first_order_at_c_star"]))
        md.append("\nLargest |difference| for delta <= 0.1 (rows with basis frequency > 1.6 gamma): %.4f\n"
                  % worst_small)
        summary["first_order_worst_log10_delta_le_0.1"] = worst_small

    # ---------------------------------------------------------------- blame
    md.append("\n## K. Which off-line zero carries the negative eigenvalue (exp14_blame.py)\n")
    md.append("At the cut-off factor x c* the eigenvector x of the most negative eigenvalue "
              "lambda of each block with a negative eigenvalue; N_j = 4 Re(xhat(g_j)^2)/|x|^2 for "
              "each located off-line quadruple.  lambda = P + sum N_j with P >= 0 the "
              "contribution of the zeros on the line.  Listed: the three most negative "
              "N_j/|lambda|.\n")
    md.append("| function | N | factor | block | lambda | sum N_j/abs(lambda) | most negative shares (beta + i gamma: N_j/abs(lambda)) | first zero is the carrier? |")
    md.append("|---|---|---|---|---|---|---|---|")
    n_first, n_not = 0, []
    for (spn, fac), rec in sorted(blame.items()):
        zs_all = None
        for b in rec["blocks"]:
            zr = sorted(b["zeros"], key=lambda z: z["N_j_over_abs_lambda"])[:3]
            first_g = min(z["gamma"] for z in b["zeros"])
            is_first = abs(zr[0]["gamma"] - first_g) < 1e-9
            md.append("| %s | %d | %g | %s | %s | %.4g | %s | %s |"
                      % (spn, rec["N"], fac, b["block"], b["lambda"], b["sum_N_j_over_abs_lambda"],
                         "; ".join("%.3f + %.2f i: %.3g" % (z["beta"], z["gamma"], z["N_j_over_abs_lambda"])
                                   for z in zr), "yes" if is_first else "NO"))
        if abs(fac - 1.02) < 1e-9:
            car = carrier_of(rec)
            first_g = min(z["gamma"] for z in rec["blocks"][0]["zeros"])
            if abs(car[1] - first_g) < 1e-9:
                n_first += 1
            else:
                n_not.append(spn)
    md.append("\nFunctions analysed (factor 1.02): %d; the lowest off-line zero is the carrier in "
              "%d; not in: %s.\n" % (n_first + len(n_not), n_first, ", ".join(n_not) or "none"))
    summary["blame"] = {"n": n_first + len(n_not), "first_is_carrier": n_first, "exceptions": n_not}

    # ---------------------------------------------------------------- sp runs
    sp = [r for r in runs if r["key"].endswith("_sp")]
    if sp:
        md.append("\n## L. Above c*: zeros of the smallest positive even eigenvector\n")
        md.append("dist = distance from each of the first off-line zeros of f_t to the nearest "
                  "zero (real or complex) of the transform of that eigenvector.\n")
        md.append("| t | cut-off | c/c* | eigenvalue | negative even + odd | non-real zeros | true on-line zeros matched to 1e-3 | dist to 1st, 2nd, 3rd off-line zero |")
        md.append("|---|---|---|---|---|---|---|---|")
        cst120 = {r["t"]: r["cstar_by_N"].get(120, {}).get("c_neg") for r in famrows}
        for r in sorted(sp, key=lambda r: (r["t"], r["cutoff_float"])):
            cs = cst120.get(r["t"])
            md.append("| %s | %.4f | %s | %.3e | %d + %d | %d | %d (to %.1f) | %s |"
                      % (r["t"], r["cutoff_float"], "%.2f" % (r["cutoff_float"] / cs) if cs else "",
                         float(r["sp_eigenvalue"]), r["n_negative_even"], r["n_negative_odd"],
                         r["n_nonreal_zeros"], r["resolved_1e-3"], r["resolved_height"],
                         ", ".join("%.2e (%.3f + %.2f i)" % (float(o["dist"]), o["beta"], o["gamma"])
                                   for o in r["offline"][:3])))
        summary["n_sp_runs"] = len(sp)

    # ---------------------------------------------------------------- short tables (for NOTES.md)
    sh = ["## S1. Family mod 7, members with a certified negative eigenvalue\n",
          "| t = tan(theta) | theta | first off-line zero | delta1 | c* | N | c*/q | gamma1 q/c* | carrier (gamma; delta) | gamma_carrier q/c* |",
          "|---|---|---|---|---|---|---|---|---|---|"]
    for r in famrows:
        if not r["c_star"]:
            continue
        car = r["carrier"]
        sh.append("| %s | %.4f | %.4f + %.3f i | %.4f | %.3f | %d | %.3f | %.2f | %s | %s |"
                  % (r["t"], r["theta"], r["beta1"], r["gamma1"], r["delta1"], r["c_star"], r["N"],
                     r["c_star"] / q, r["ratio"],
                     ("%.2f; %.3f" % (car[1], car[0] - 0.5)) if car else "not run",
                     ("%.2f" % r["ratio_carrier"]) if car else ""))
    sh.append("\n## S2. Designed fakes, base L(s, chi_-7): c*/q (ratio gamma q/c*), largest N available\n")
    dl = [0.3, 0.1, 0.01, 0.001, 0.0001, 1e-06]
    sh.append("| gamma | N | " + " | ".join("delta = %g" % d for d in dl) + " |")
    sh.append("|---|---|" + "---|" * len(dl))
    bestj = {}
    for r in synrows:
        if r["base"] != "q7" or (62 <= r["j"] <= 75 and r["j"] != 68):
            continue
        key = (r["j"], r["delta"])
        if key not in bestj or r["N"] > bestj[key]["N"]:
            bestj[key] = r
    for j in sorted({k[0] for k in bestj}):
        rs = {k[1]: v for k, v in bestj.items() if k[0] == j}
        g = next(iter(rs.values()))["gamma"]
        cells = []
        for d in dl:
            m = [v for dd, v in rs.items() if abs(dd - d) < 1e-12]
            cells.append("%.3f (%.2f)" % (m[0]["c_over_q"], m[0]["ratio"]) if m else "")
        sh.append("| %.2f | %s | %s |" % (g, "/".join(str(n) for n in sorted({v["N"] for v in rs.values()})),
                                        " | ".join(cells)))
    sh.append("\n## S3. Other fakes\n")
    sh.append("| function | first off-line zero (gamma; delta) | c* | N | c*/q | gamma1 q/c* | carrier (gamma; delta) | gamma_carrier q/c* |")
    sh.append("|---|---|---|---|---|---|---|---|")
    for o in others:
        sh.append("| %s | %.2f; %.3f | %.3f | %d | %.3f | %.2f | %s | %s |"
                  % (o["name"], o["gamma1"], o["delta1"], o["c_star"], o["N"], o["c_star"] / o["q"],
                     o["ratio"],
                     "%.2f; %.3f" % (o["gamma_carrier"], o["delta_carrier"]) if o["gamma_carrier"] else "not run",
                     "%.2f" % o["ratio_carrier"] if o["gamma_carrier"] else ""))
    (OUT / "tables_short.md").write_text("\n".join(sh) + "\n")
    (OUT / "tables.md").write_text("\n".join(md) + "\n")
    (OUT / "summary.json").write_text(json.dumps(summary, indent=1))
    print("\n".join(md[:400]))


if __name__ == "__main__":
    main()
