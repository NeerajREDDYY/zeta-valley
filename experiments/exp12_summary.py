"""Experiment 12: collect the tables of the report from the json files in results/exp12/ (nothing is recomputed).

    PYTHONPATH=src .venv/bin/python experiments/exp12_summary.py > results/exp12/summary.log

Output: results/exp12/summary.json and the tables on stdout.
"""

from __future__ import annotations

import json

from zv import RESULTS

OUT = RESULTS / "exp12"


def load(name):
    p = OUT / name
    return json.loads(p.read_text()) if p.exists() else None


def row_of(rows, lo, blur, window="abs"):
    return next((r for r in rows if r["window"] == window and abs(r["x_from"] - lo) < 1e-9 and abs(r["blur"] - blur) < 1e-9), None)


def main():
    summary = {}

    # ------------------------------------------------------------------ A: order by order
    print("A. ORDER BY ORDER (valleys built with scaled level shifts; exp12a)")
    print("   rd = rms of (level shift x density).  W1..W4 = rms of each order.  corr/share = formula against measured W2.")
    print("   expl = share of everything beyond first order that is explained by the measured W2 / by the formula.")
    A = []
    for kind in ("zeros", "transplant", "guefast"):
        for N in (500, 1000, 2000, 5000, 10000):
            s = load(f"orders_{kind}_{N}.json")
            if s is None:
                continue
            for lo in (2.0, 10.0, 30.0):
                for blur in (0.0, 0.05, 0.2):
                    r = row_of(s["rows"], lo, blur)
                    if r is None:
                        continue
                    e = {"kind": kind, "N": N, "x_from": lo, "x_to": r["x_to"], "blur": blur, "rms_shift_times_density": s["rms_fast_shift_times_density"],
                         "rms_W1": r["rms_W1"], "rms_W2": r["rms_W2"], "rms_W3": r["rms_W3"], "rms_W4": r["rms_W4"],
                         "W1_law_corr_plain": r["W1_plain_law"]["corr"], "W1_law_corr_uniform": r["W1_uniform_law"]["corr"],
                         "W2_formula_corr": r["W2_formula_F"]["corr"], "W2_formula_share": r["W2_formula_F"]["share_ms"], "W2_formula_share_without_orbit_fraction": r["W2_formula_H"]["share_ms"],
                         "mean_W2": r["mean_W2"], "mean_W2_formula": r["W2_formula_F"]["mean_pred"], "mean_W3": r["mean_W3"], "mean_W4": r["mean_W4"],
                         "rms_beyond_first_order": r["rms_beyond_first_order"], "explained_by_W2_measured": r["beyond_first_order_explained"]["by_W2_measured"],
                         "explained_by_W2_formula": r["beyond_first_order_explained"]["by_W2_formula_F"]}
                    if "W2_pair_terms" in r:
                        e["pair_terms"] = r["W2_pair_terms"]
                    if r.get("matrix_model"):
                        e["matrix_model"] = r["matrix_model"]
                    A.append(e)
                    print(f"   {kind:10s} N={N:6d} rd {e['rms_shift_times_density']:.3f} x {lo:4.0f}-{r['x_to']:3.0f} blur {blur:4.2f}: W1 {e['rms_W1']:7.3f} W2 {e['rms_W2']:6.3f} W3 {e['rms_W3']:6.3f} W4 {e['rms_W4']:6.3f} | "
                          f"W1 law {e['W1_law_corr_plain']:.4f}/{e['W1_law_corr_uniform']:.4f} | W2 formula corr {e['W2_formula_corr']:.3f} share {e['W2_formula_share']:.3f} | "
                          f"mean W2 {e['mean_W2']:+.3f} formula {e['mean_W2_formula']:+.3f} W3 {e['mean_W3']:+.3f} W4 {e['mean_W4']:+.3f} | expl {e['explained_by_W2_measured']:.2f}/{e['explained_by_W2_formula']:.2f}")
    summary["orders"] = A
    print()
    print("A2. LEVEL SHIFTS, exact second order (sinc-DVR, N <= 2000) against the formula d_n; and the matrix model")
    A2 = []
    for kind in ("zeros", "transplant", "guefast"):
        for N in (500, 1000, 2000):
            s = load(f"orders_{kind}_{N}.json")
            if s is None or not s.get("level_moments"):
                continue
            lm, mm = s["level_moments"], s.get("matrix_model_levels") or {}
            e = {"kind": kind, "N": N, **{k: lm[k] for k in ("levels_used", "m1_minus_delta_rms", "rms_m2", "rms_m3", "rms_m4")},
                 "d_plain": lm["m2_vs_d_H"], "d_with_orbit_fraction": lm["m2_vs_d_F"], "matrix_model": mm}
            for k in ("kernel_check", "W2_from_exact_level_shifts"):
                if k in s:
                    e[k] = s[k]
            A2.append(e)
            print(f"   {kind:10s} N={N:5d}: rms m2 {lm['rms_m2']:.4f} m3 {lm['rms_m3']:.4f} m4 {lm['rms_m4']:.4f} | formula with orbit fraction: corr {lm['m2_vs_d_F']['corr']:.4f} rms diff {lm['m2_vs_d_F']['rms_diff']:.4f} mean diff {lm['m2_vs_d_F']['mean_diff']:+.4f}"
                  f" | without: corr {lm['m2_vs_d_H']['corr']:.4f} mean diff {lm['m2_vs_d_H']['mean_diff']:+.4f} | matrix model corr a2 {mm.get('a2_vs_m2_corr', float('nan')):.3f} a3 {mm.get('a3_vs_m3_corr', float('nan')):.3f} a4 {mm.get('a4_vs_m4_corr', float('nan')):.3f}")
    summary["level_shifts"] = A2

    print()
    print("A3. MORE FROM exp12a: remainders after each order; kernel check with exact second-order level shifts; pair terms; lowest levels")
    import numpy as np

    A3 = []
    for kind in ("zeros", "transplant", "guefast"):
        for N in (500, 1000, 2000, 5000, 10000):
            s = load(f"orders_{kind}_{N}.json")
            if s is None:
                continue
            for lo in (2.0, 10.0):
                for blur in (0.0, 0.05, 0.2):
                    r = row_of(s["rows"], lo, blur)
                    if r is None:
                        continue
                    e = {"kind": kind, "N": N, "x_from": lo, "blur": blur, "rms_beyond_first_order": r["rms_beyond_first_order"], "rms_after_W2": r["rms_after_W2"],
                         "rms_after_W2_W3": r["rms_after_W2_W3"], "rms_after_W2_W3_W4": r["rms_after_W2_W3_W4"], "W1_plain_law_rms_resid": r["W1_plain_law"]["rms_resid"],
                         "W1_uniform_law_rms_resid": r["W1_uniform_law"]["rms_resid"], "floor_rms": r["rms_reference_minus_smooth"], "floor_mean": r["mean_reference_minus_smooth"],
                         "kernel_check": r.get("W2_from_exact_level_shifts"), "pair_terms": r.get("W2_pair_terms"), "W2_formula_share": r["W2_formula_F"]["share_ms"]}
                    A3.append(e)
                    kc, pt = e["kernel_check"], e["pair_terms"]
                    print(f"   {kind:10s} N={N:6d} x from {lo:4.0f} blur {blur:4.2f}: beyond first order {e['rms_beyond_first_order']:6.3f}, after W2 {e['rms_after_W2']:6.3f}, after W3 {e['rms_after_W2_W3']:6.3f}, after W4 {e['rms_after_W2_W3_W4']:6.3f}"
                          f" | W1 law left-over plain {e['W1_plain_law_rms_resid']:.3f} uniform {e['W1_uniform_law_rms_resid']:.3f} | floor rms {e['floor_rms']:.4f} mean {e['floor_mean']:+.4f}"
                          + (f" | kernel check corr {kc['corr']:.6f}" if kc else "")
                          + (f" | pair terms: corr {pt['corr_leftover_with_cross_part_of_G2']:.3f} fitted coefficient {pt['fitted_slope']:.3f} share of W2 {e['W2_formula_share']:.3f} -> {pt['share_ms_formula_plus_fitted_pair_terms']:.3f}" if pt else ""))
            f = OUT / f"orders_{kind}_{N}.npz"
            if f.exists():
                d = np.load(f)
                if "amp_m2" in d:
                    m2, dF = d["amp_m2"], d["amp_d_F"]
                    low = {"kind": kind, "N": N, "lowest_10_levels_exact": float(np.nanmean(m2[:10])), "lowest_10_levels_formula": float(np.nanmean(dF[:10])),
                           "levels_11_to_40_exact": float(np.nanmean(m2[10:40])), "levels_11_to_40_formula": float(np.nanmean(dF[10:40])),
                           "levels_41_to_200_exact": float(np.nanmean(m2[40:200])), "levels_41_to_200_formula": float(np.nanmean(dF[40:200]))}
                    A3.append(low)
                    print(f"   {kind:10s} N={N:6d} mean second-order shift, exact / formula: levels 1-10 {low['lowest_10_levels_exact']:.3f} / {low['lowest_10_levels_formula']:.3f}; "
                          f"11-40 {low['levels_11_to_40_exact']:.3f} / {low['levels_11_to_40_formula']:.3f}; 41-200 {low['levels_41_to_200_exact']:.3f} / {low['levels_41_to_200_formula']:.3f}")
    summary["orders_more"] = A3

    # ------------------------------------------------------------------ B: residual of the stored valleys
    print()
    print("B. RESIDUAL R = true wiggle - first-order law, stored valleys (exp12b)")
    print("   R/W = rms R / rms W.  share1 = share of the wiggle explained by first order (plain law), share2 = with the second-order formula.")
    print("   R expl = correlation and share of R explained by the formula; red = reduction of rms R in percent.")
    B = []
    for kind, suffix in (("zeros", ""), ("transplant", ""), ("picket", ""), ("gue", ""), ("gue", "_split")):
        for N in (500, 1000, 2000, 5000, 10000, 20000, 50000, 100000):
            s = load(f"residual_{kind}_{N}{suffix}.json")
            if s is None:
                continue
            for wtype, lo in (("abs", 2.0), ("abs", 10.0), ("abs", 30.0), ("rel", 0.1 * s["x_turn"])):
                for blur in (0.0, 0.05, 0.2):
                    r = row_of(s["rows"], lo, blur, wtype)
                    if r is None:
                        continue
                    e = {"kind": kind + suffix, "N": N, "window": wtype, "x_from": lo, "x_to": r["x_to"], "blur": blur, "rms_shift_times_density": s["rms_shift_times_density"],
                         "rms_W": r["rms_W"], "rms_R": r["rms_R"], "rms_R_over_rms_W": r["rms_R_over_rms_W"], "mean_R": r["mean_R"], "mean_W2_formula": r["mean_W2_formula"],
                         "first_order_share": r["first_order_plain"]["share_var"], "first_order_uniform_share": r["first_order_uniform"]["share_var"], "with_second_order_share": r["with_second_order"]["share_var"],
                         "R_corr": r["R_explained"]["corr"], "R_share": r["R_explained"]["share_ms"], "R_rms_after": r["R_explained"]["rms_after"], "R_rms_reduction_percent": r["R_explained"]["rms_reduction_percent"]}
                    B.append(e)
                    print(f"   {kind + suffix:10s} N={N:6d} {wtype} x {lo:5.1f}-{r['x_to']:6.1f} blur {blur:4.2f}: rms W {e['rms_W']:7.3f} R {e['rms_R']:6.3f} R/W {100 * e['rms_R_over_rms_W']:5.1f}% mean R {e['mean_R']:+.3f} (formula {e['mean_W2_formula']:+.3f}) | "
                          f"share1 {e['first_order_share']:.3f} share2 {e['with_second_order_share']:.3f} | R expl corr {e['R_corr']:.3f} share {e['R_share']:.3f} red {e['R_rms_reduction_percent']:.0f}%")
            prof = [q for q in s["profile"] if q["blur"] == 0.0]
            print(f"   {kind + suffix:10s} N={N:6d} profile of rms R / rms W against x/x_turn (unblurred): " + "  ".join(f"{q['x_over_xturn_from']:.2f}:{q['rms_R'] / q['rms_W']:.2f}" for q in prof))
            summary.setdefault("profiles", []).append({"kind": kind + suffix, "N": N, "profile": s["profile"]})
    summary["residual"] = B

    # ------------------------------------------------------------------ C: combination bumps
    for N in (50000, 100000):
        s = load(f"bumps_N{N}.json")
        if s is None:
            continue
        print()
        print(f"C. COMBINATION LINES, N = {N} (exp12c)")
        C = {"N": N}
        for kind, res in s["amplitudes"].items():
            print(f"   {kind}: second-order amplitude of the levels {res['levels_used']}: rms measured {res['rms_m_minus_delta']:.4f}, formula {res['rms_d_F']:.4f}, correlation {res['corr_m_minus_delta_with_d_F']:.3f}; "
                  f"mean measured {res['mean_m_minus_delta']:+.4f} formula {res['mean_d_F']:+.4f}; noise level of a line {res['median_abs_amplitude_at_random_frequencies']['measured']:.4f}")
            if "product_rule_test" in res:
                print("      product rule test:", json.dumps(res["product_rule_test"]))
            pure = [q for q in res["lines"] if not q["is_prime_power_frequency"]]
            import numpy as np

            pr, ms = np.array([q["product_rule"] for q in pure]), np.array([q["measured"] for q in pure])
            C[kind] = {"corr_d_F": res["corr_m_minus_delta_with_d_F"], "noise": res["median_abs_amplitude_at_random_frequencies"], "lines": len(pure),
                       "product_rule_corr": float(np.corrcoef(pr, ms)[0, 1]), "product_rule_slope": float(np.sum(pr * ms) / np.sum(pr * pr)),
                       "rms_measured_line": float(np.sqrt(np.mean(ms**2))), "strongest": pure[:14], "primes": res["primes"][:8]}
            print(f"      {len(pure)} lines that are not prime powers: corr with product rule {C[kind]['product_rule_corr']:+.3f}, slope {C[kind]['product_rule_slope']:+.3f}, rms measured amplitude {C[kind]['rms_measured_line']:.4f}")
            # refined rule. The sum over discrete levels is not a continuous Hilbert transform: a line at frequency tau is
            # multiplied by (1 - tau / (pi density)). The missing part, rule x tau / (pi density), sits in the level shifts themselves
            # (the prime sum is evaluated at the shifted level). u = Hann-weighted mean of 1 / (pi density) over the levels used.
            from zv import second_order as so

            E_all = so.smooth_levels(N)
            n_lo, n_hi = res["levels_used"]
            wgt = np.hanning(n_hi - n_lo)
            u = float(np.sum(wgt / (np.pi * so.level_density(E_all[n_lo:n_hi]))) / np.sum(wgt))
            fr = np.array([q["freq"] for q in pure])
            sh = np.array([q["in_delta_itself"] for q in pure])
            fm = np.array([q["formula"] for q in pure])
            is_sum = np.array([q["type"] == "sum" for q in pure])

            def fit(pred, meas, sel):
                return {"lines": int(sel.sum()), "corr": float(np.corrcoef(pred[sel], meas[sel])[0, 1]), "slope": float(np.sum(pred[sel] * meas[sel]) / np.sum(pred[sel] ** 2))}

            every = np.ones(len(pure), dtype=bool)
            refined = {"mean_of_1_over_pi_density": u}
            for name, sel in (("all", every), ("sum_lines", is_sum), ("difference_lines", ~is_sum)):
                refined[name] = {"valley_second_order_measured_vs_rule_times_(1-tau_u)": fit(pr * (1 - fr * u), ms, sel),
                                 "formula_vs_rule_times_(1-tau_u)": fit(pr * (1 - fr * u), fm, sel),
                                 "in_the_shifts_vs_rule_times_tau_u": fit(pr * fr * u, sh, sel),
                                 "total_(shifts+valley)_vs_rule": fit(pr, ms + sh, sel),
                                 "measured_vs_formula": fit(fm, ms, sel)}
            C[kind]["refined_rule"] = refined
            print(f"      refined rule, mean 1/(pi density) = {u:.4f}:")
            for name in ("all", "sum_lines", "difference_lines"):
                print(f"        {name:16s} " + "; ".join(f"{k}: corr {v['corr']:+.3f} slope {v['slope']:+.3f}" for k, v in refined[name].items()) + f"  ({refined[name]['measured_vs_formula']['lines']} lines)")
            for q in pure[:14]:
                q["rule_valley_part"], q["rule_shift_part"] = q["product_rule"] * (1 - q["freq"] * u), q["product_rule"] * q["freq"] * u
            for q in pure[:14]:
                print(f"      {q['type']:4s} {q['label']:>7s} tau {q['freq']:.3f}: rule {q['product_rule']:+.4f} | valley, second order: rule x (1 - tau u) {q['rule_valley_part']:+.4f} measured {q['measured']:+.4f} formula {q['formula']:+.4f}"
                      f" | in the shifts: rule x tau u {q['rule_shift_part']:+.4f} measured {q['in_delta_itself']:+.4f} | total {q['measured'] + q['in_delta_itself']:+.4f}")
            print("      prime powers (first-order theory | in the shifts | second order measured | formula | product rule): " +
                  "  ".join(f"{q['n']}: {q['first_order_theory']:.3f}|{q['delta']:+.3f}|{q['second_order_measured']:+.3f}|{q['second_order_formula']:+.3f}|{q['second_order_product_rule']:+.3f}" for q in res["primes"][:8]))
        for kind, e in s["spectra"].items():
            print(f"   spectrum {kind}: below ln 2 (in medians of the true spectrum): " + ", ".join(f"{k} {v:.3f}" for k, v in e["below_ln2"].items()))
            for k in ("bump_height_test", "curve_test", "peak_height_test"):
                if k in e:
                    print(f"      {k}: {json.dumps(e[k])}")
            h2 = next(q["true"] for q in e["prime_powers"] if q["n"] == 2)
            print(f"      height of the ln 2 ridge in the true spectrum: {h2:.3f} medians. 'ratio' = height / height of the ln 2 ridge; product rule predicts (rule / A1(2))^2 = 2 rule^2")
            for q in e["combinations"][:14]:
                if "residual" in q:
                    q["residual_over_ln2_ridge"], q["formula_over_ln2_ridge"], q["product_rule_power_ratio"] = q["residual"] / h2, q["second_order_formula"] / h2, 2 * q["product_rule_amplitude"] ** 2
                    print(f"      {q['type']:4s} {q['label']:>6s} tau {q['tau']:.3f} rule {q['product_rule_amplitude']:+.3f}: true {q['true']:.3f} first order {q['first_order']:.3f} residual {q['residual']:.3f} formula {q['second_order_formula']:.3f} left over {q['left_over']:.3f}"
                          f" | ratio: residual {q['residual_over_ln2_ridge']:.4f} formula {q['formula_over_ln2_ridge']:.4f} product rule {q['product_rule_power_ratio']:.4f}")
                else:
                    print(f"      {q['type']:4s} {q['label']:>6s} tau {q['tau']:.3f}: true {q['true']:.3f} (background {q['true_background']:.3f})")
            C["spectrum_" + kind] = {k: e.get(k) for k in ("below_ln2", "bump_height_test", "curve_test", "peak_height_test")}
            C["spectrum_" + kind]["combinations"] = e["combinations"][:14]
        summary[f"bumps_{N}"] = C

    # ------------------------------------------------------------------ D: drift
    s = load("drift.json")
    if s is not None:
        print()
        print("D. DRIFT of the blurred valley when levels are added (exp12d); window x 2-10")
        D = {}
        for kind, fam in s["families"].items():
            D[kind] = {"steps": [], "heights": fam["heights"], "mean_shift_removed": fam["mean_shift_removed"]}
            for st in fam["steps"]:
                w = {q["blur"]: q for q in st["windows"] if q["x_from"] == 2.0}
                if not w:
                    continue
                e = {"N_small": st["N_small"], "N_large": st["N_large"], "simple_formula": st["simple_formula"],
                     **{f"measured_blur_{b}": q["measured_mean"] for b, q in w.items()}, **{f"formula_blur_{b}": q["formula_mean"] for b, q in w.items()},
                     **{f"first_order_blur_{b}": q["first_order_mean"] for b, q in w.items()}}
                D[kind]["steps"].append(e)
                print(f"   {kind:10s} {st['N_small']:6d} -> {st['N_large']:6d}: measured " + " / ".join(f"{q['measured_mean']:+.4f}" for q in w.values()) + "  formula " + " / ".join(f"{q['formula_mean']:+.4f}" for q in w.values())
                      + f"  simple formula {st['simple_formula']:+.4f}  first-order part " + " / ".join(f"{q['first_order_mean']:+.4f}" for q in w.values()) + "   (blur " + " / ".join(str(b) for b in w) + ")")
            print(f"   {kind:10s} heights (blur 0.2): " + "  ".join(f"N={h['N']}: {h['mean_blurred_wiggle_x_2_10']:+.4f} (formula {h['formula_mean_W2']:+.4f}, first order {h['first_order_mean']:+.4f})" for h in fam["heights"]))
        hf = s["how_far"]
        print("   sum of shift^2 / (2E) up to level N:", json.dumps(hf["cumulative_sum_at"]))
        print(f"   growth law of the shifts: <(density x shift)^2> = a + b ln ln(E/2pi), b = 1/(2 pi^2) = {hf['theory_b']:.4f}, fitted a = {hf['fit_a']:.4f}; free fit slope {hf['free_fit_slope']:.4f}; check {json.dumps(hf['model_check'])}")
        for q in hf["extrapolation"]:
            print(f"   N = 10^{q['log10_N']}: total {q['total_sum_from_level_1']:.3f}, per doubling of N {q['per_doubling_at_top']:.4f}")
        D["how_far"] = hf
        c = hf["cumulative_sum_at"]
        ref = c["50000"]
        D["squares_only_extra_rise_after_50000"] = {str(q["log10_N"]): q["total_sum_from_level_1"] - ref for q in hf["extrapolation"]}
        print("   squares only: extra rise after N = 50,000: " + ", ".join(f"10^{k}: {v:+.3f}" for k, v in D["squares_only_extra_rise_after_50000"].items()))
        summary["drift"] = D
    # ------------------------------------------------------------------ E: drift with pair terms
    s = load("kapitza.json")
    if s is not None:
        print()
        print("E. DRIFT WITH THE PAIR TERMS KEPT (exp12e): rise = blur[(sum of new delta_l g_l)^2]; window x 2-10, blur 0.2 (and x 10-20)")
        for kind, fam in s["families"].items():
            for st in fam["steps"]:
                w = {(q["x_from"], q["blur"]): q for q in st["windows"]}
                a, b = w[(2.0, 0.2)], w[(10.0, 0.2)]
                print(f"   {kind:10s} {st['N_small']:6d} -> {st['N_large']:6d}: measured {a['measured_mean']:+.4f} squares only {a['squares_mean']:+.4f} with pair terms {a['full_mean']:+.4f} old x new {a['old_x_new_mean']:+.4f}"
                      f" | x 10-20: measured {b['measured_mean']:+.4f} squares only {b['squares_mean']:+.4f} with pair terms {b['full_mean']:+.4f}")
            print(f"   {kind:10s} mean ratio measured / prediction: squares only {fam['mean_ratio_measured_over_squares']:.3f}, with pair terms {fam['mean_ratio_measured_over_full']:.3f}")
        hf = s["how_far"]
        for q in hf["blocks"]:
            print(f"   zeros, levels {q['levels_from']:6d}-{q['levels_to']:6d}: mean square of (density x shift) {q['mean_square_u']:.4f}; power at the alternating frequency P {q['power_at_alternating_frequency']:.4f} +- {q['standard_error_of_power']:.4f}; ratio {q['ratio']:.3f}")
        print(f"   P used = {hf['P_used']:.4f};  law: rise = P pi [ln ln(E/2pi)] = {hf['P_used'] * 3.141592653589793:.3f} x change of ln ln(E / 2 pi)")
        for q in hf["steps"]:
            print(f"   zeros {q['N_small']:6d} -> {q['N_large']:6d}: measured {q['measured']:+.4f}, one-number law {q['one_number_law']:+.4f}, constant implied by the measured step {q['constant_implied_by_measured_step']:.4f}")
        for q in hf["extrapolation"]:
            print(f"   N = 10^{q['log10_N']}: extra rise after N = {hf['reference_N']}: {q['extra_rise_after_reference_N']:+.3f}, per doubling of N {q['rise_per_doubling_of_N']:.4f}")
        summary["drift_with_pair_terms"] = s
    (OUT / "summary.json").write_text(json.dumps(summary, indent=1))


if __name__ == "__main__":
    main()
