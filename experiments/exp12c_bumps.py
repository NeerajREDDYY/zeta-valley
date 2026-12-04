"""Experiment 12, part C: combination bumps in the travel-time spectrum (ln p +- ln q).

Second-order theory (NOTES.md). In units where a prime power n = p^a has the first-order amplitude
A1(n) = 1 / (a p^(a/2))  (that is, pi * density * level shift = sum_n A1(n) sin(E ln n)), the
second-order wave amplitudes d_n contain, for every pair of prime powers n1 < n2,

    + (1/2) A1(n1) A1(n2) sin(E (ln n1 + ln n2))    "sum bump"
    - (1/2) A1(n1) A1(n2) sin(E (ln n2 - ln n1))    "difference bump"

and for every prime power n the self term + (1/4) A1(n)^2 sin(2 E ln n).

Three tests
  1. Amplitudes, level by level. The second-order amplitude of every level of a stored valley is
     measured as  m_n - delta_n,  m_n = integral of (true wiggle) x psi_n^2  (uniform WKB psi_n).
     Its Fourier amplitude at each combination frequency is compared with the product rule above and
     with the same analysis of the formula d_n. Controls: transplant and random-matrix levels.
  2. The travel-time spectrum of Experiment 5 (same estimator), for the true wiggle, the first-order
     law, the residual R, and the second-order formula. Heights of the bumps, measured and predicted.
  3. The same spectra for the random-matrix valley (no bumps expected).

    PYTHONPATH=src NUMBA_NUM_THREADS=4 .venv/bin/python experiments/exp12c_bumps.py [N]

Needs results/exp12/fields_<kind>_<N>.npz from exp12b_residual.py. Outputs: results/exp12/bumps_N<N>.json, spectra_N<N>.npz
"""

from __future__ import annotations

import json
import sys
import time

import numpy as np

from zv import RESULTS, smooth
from zv import second_order as so

OUT = RESULTS / "exp12"
SRC = RESULTS / "exp7"
WINDOW = 2.0
TAU_MAX = 4.2
TAU_STEP = 0.01
SEED = {"zeros": 0, "transplant": 0, "gue": 1}


def prime_powers(limit):
    out = []
    for n in range(2, limit + 1):
        p = next(d for d in range(2, n + 1) if n % d == 0)
        m, a = n, 0
        while m % p == 0:
            m //= p
            a += 1
        if m == 1:
            out.append((n, p, a))
    return out


PP = prime_powers(200)
A1 = {n: 1.0 / (a * np.sqrt(n)) for n, p, a in PP}


def second_order_lines(tau_max=3.3, n_max=200):
    """All second-order lines: frequency -> signed amplitude (several pairs can share a frequency)."""
    lines = {}

    def add(key, freq, amp, label):
        e = lines.setdefault(key, {"freq": freq, "amp": 0.0, "pairs": []})
        e["amp"] += amp
        e["pairs"].append(label)

    names = [n for n, _, _ in PP if n <= n_max]
    for i, n1 in enumerate(names):
        if 2 * np.log(n1) <= tau_max:
            add(("sum", n1 * n1), 2 * np.log(n1), 0.25 * A1[n1] ** 2, f"{n1}x{n1}")
        for n2 in names[i + 1 :]:
            c = 0.5 * A1[n1] * A1[n2]
            if np.log(n1 * n2) <= tau_max:
                add(("sum", n1 * n2), float(np.log(n1 * n2)), c, f"{n1}x{n2}")
            from math import gcd

            g = gcd(n1, n2)
            if np.log(n2 / n1) <= tau_max:
                add(("diff", n2 // g, n1 // g), float(np.log(n2 / n1)), -c, f"{n2}/{n1}")
    return lines


# ------------------------------------------------------------------------------------------------
# travel-time spectrum (the estimator of exp5c_prime_ridges.py, applied to any field on the grid)
# ------------------------------------------------------------------------------------------------
class TravelTime:
    def __init__(self, top):
        a = np.linspace(0.05, np.sqrt(top - smooth.V0_LITERATURE) + 1.0, 400_000)
        self.V = smooth.V0_LITERATURE + a * a
        xs = smooth.x_of_V(self.V)
        self.dxdV = np.gradient(xs, self.V)
        nodes, weights = np.polynomial.legendre.leggauss(48)
        self.phi = 0.25 * np.pi * (nodes + 1.0)
        self.wphi = 0.25 * np.pi * weights

    def tau(self, V_here, q):
        V = V_here + 0.25 * q[:, None] ** 2 * np.cos(self.phi)[None, :] ** 2
        return q * np.sum(np.interp(V, self.V, self.dxdV) * (np.cos(self.phi) * self.wphi)[None, :], axis=1)


def travel_spectra(fields, Vs, dx, top, x_turn):
    """fields: dict name -> array on the grid x_i = i dx. Returns tau and dict name -> mean power per cell."""
    names = list(fields)
    n_win = int(round(WINDOW / dx))
    hann = np.hanning(n_win)
    q = 2 * np.pi * np.fft.rfftfreq(n_win, dx)
    travel = TravelTime(top)
    edges = np.arange(0.0, TAU_MAX + TAU_STEP, TAU_STEP)
    power = {k: np.zeros(len(edges) - 1) for k in names}
    count = np.zeros(len(edges) - 1)
    nx = len(Vs)
    start = int(round(0.08 * x_turn / dx))
    stop = min(int(round(0.85 * x_turn / dx)), nx) - n_win
    for i0 in range(start, stop, n_win // 2):
        V_here = float(Vs[i0 + n_win // 2])
        ok = (q > 0) & (V_here + 0.25 * q * q < 0.97 * top)
        t = travel.tau(V_here, q[ok])
        idx = np.floor(t / TAU_STEP).astype(int)
        inside = idx < len(count)
        np.add.at(count, idx[inside], 1)
        for k in names:
            seg = fields[k][i0 : i0 + n_win]
            Y = np.abs(np.fft.rfft((seg - seg.mean()) * hann)) ** 2 / np.sum(hann**2)
            np.add.at(power[k], idx[inside], Y[ok][inside])
    tau = 0.5 * (edges[1:] + edges[:-1])
    bad = count < 0.5 * np.median(count[count > 0])
    out = {}
    for k in names:
        P = power[k] / np.maximum(count, 1)
        P[bad] = np.nan
        out[k] = P
    return tau, out


def line_height(tau, P, t0, half=0.03):
    near = np.abs(tau - t0) <= half
    return float(np.nanmax(P[near])) if near.any() and np.isfinite(P[near]).any() else float("nan")


def local_background(tau, P, t0, avoid, inner=0.05, outer=0.16):
    ring = (np.abs(tau - t0) > inner) & (np.abs(tau - t0) <= outer) & np.isfinite(P)
    for a in avoid:
        ring &= np.abs(tau - a) > 0.035
    return float(np.median(P[ring])) if ring.sum() >= 4 else float("nan")


# ------------------------------------------------------------------------------------------------
# amplitudes level by level
# ------------------------------------------------------------------------------------------------
def signed_amplitude(y_scaled, E, freq, w):
    """Projection of the sequence y_n (already multiplied by pi * density) on sin(freq * E_n)."""
    s = np.sin(freq * E)
    c = np.cos(freq * E)
    norm = 0.5 * np.sum(w)
    return float(np.sum(w * y_scaled * s) / norm), float(np.sum(w * y_scaled * c) / norm)


def amplitude_analysis(kind, N, lines):
    """Measured second-order amplitudes (level moments of the stored valley) against formula and product rule."""
    d = np.load(SRC / f"valley_{kind}_{N}_{SEED[kind]}.npz")
    x, Vs, lev = d["x"], d["V_smooth"], d["levels"]
    dx = float(x[1] - x[0])
    W = d["V"] - Vs
    E = so.smooth_levels(N)
    delta = lev - E
    if kind == "gue":
        slow, fast = so.split_slow_fast(delta, E, 0.25)
    else:
        slow, fast = np.zeros(N), delta - delta.mean()  # a constant shift only moves the valley up or down
    c_count, E_c, V0c = so.count_offset_reference(lev)
    if kind != "gue" and abs(c_count) > 0.02:
        # constant offset of the level COUNT (transplant: +0.15 levels): work relative to the Wu-Sprung valley with moved bottom
        Vs = smooth.V_of_x_fast(np.maximum(x, 1e-12), V0=V0c)
        W = d["V"] - Vs
        E, delta = E_c, lev - E_c
        slow, fast = np.zeros(N), delta
        print(f"  {kind} {N}: constant offset of the level count {c_count:+.4f} put into the reference", flush=True)
    t = time.time()
    n_lo, n_hi = int(0.1 * N), int(0.6 * N)
    sl = slice(n_lo, n_hi)
    m = np.full(N, np.nan)
    m[sl] = so.level_moments(E[sl], Vs, dx, W, count=np.arange(n_lo + 1, n_hi + 1) - 0.5)
    print(f"  {kind} {N}: level moments in {time.time() - t:.0f} s", flush=True)
    d_F = so.repulsion_shift(fast, E, orbit_fraction=True)
    d_H = so.repulsion_shift(fast, E, orbit_fraction=False)
    second = (m - delta)[sl]  # measured second-order amplitude (plus third order and beyond)
    rho = so.level_density(E[sl])
    w = np.hanning(n_hi - n_lo)
    res = {"levels_used": [n_lo, n_hi], "rms_delta": float(delta[sl].std()), "rms_m_minus_delta": float(np.std(second)), "mean_m_minus_delta": float(np.mean(second)),
           "rms_d_F": float(d_F[sl].std()), "mean_d_F": float(d_F[sl].mean()), "mean_d_H": float(d_H[sl].mean()),
           "corr_m_minus_delta_with_d_F": float(np.corrcoef(second, d_F[sl])[0, 1]), "corr_m_minus_delta_with_d_H": float(np.corrcoef(second, d_H[sl])[0, 1]),
           "rms_m_minus_delta_minus_d_F": float(np.std(second - d_F[sl])), "corr_m_with_delta": float(np.corrcoef(m[sl], delta[sl])[0, 1]), "lines": [], "primes": []}
    print(f"     measured second-order amplitudes: rms {res['rms_m_minus_delta']:.4f} mean {res['mean_m_minus_delta']:+.4f}; formula d: rms {res['rms_d_F']:.4f} mean {res['mean_d_F']:+.4f}; "
          f"correlation {res['corr_m_minus_delta_with_d_F']:.3f}; left over rms {res['rms_m_minus_delta_minus_d_F']:.4f}", flush=True)
    scaled = {"measured": np.pi * rho * second, "formula": np.pi * rho * d_F[sl], "delta": np.pi * rho * delta[sl], "m": np.pi * rho * m[sl]}
    # noise level of each sequence: amplitudes at 400 random frequencies between 0.2 and 3.3
    rng = np.random.default_rng(1)
    noise = {k: float(np.median([abs(signed_amplitude(v, E[sl], f, w)[0]) for f in rng.uniform(0.2, 3.3, 300)])) for k, v in scaled.items()}
    res["median_abs_amplitude_at_random_frequencies"] = noise
    for n, p, a in PP:
        if np.log(n) > 3.3:
            break
        f = float(np.log(n))
        res["primes"].append({"n": n, "first_order_theory": A1[n], "delta": signed_amplitude(scaled["delta"], E[sl], f, w)[0],
                              "valley_total_m": signed_amplitude(scaled["m"], E[sl], f, w)[0],
                              "second_order_measured": signed_amplitude(scaled["measured"], E[sl], f, w)[0], "second_order_formula": signed_amplitude(scaled["formula"], E[sl], f, w)[0],
                              "second_order_product_rule": sum(v["amp"] for k, v in lines.items() if abs(v["freq"] - f) < 1e-9)})
    for key, v in sorted(lines.items(), key=lambda kv: -abs(kv[1]["amp"])):
        if abs(v["amp"]) < 0.02 or v["freq"] < 0.2:
            continue
        f = v["freq"]
        res["lines"].append({"type": key[0], "label": "x".join(str(k) for k in key[1:]) if key[0] == "sum" else f"{key[1]}/{key[2]}", "freq": f, "pairs": v["pairs"][:6],
                             "product_rule": v["amp"], "measured": signed_amplitude(scaled["measured"], E[sl], f, w)[0], "formula": signed_amplitude(scaled["formula"], E[sl], f, w)[0],
                             "in_delta_itself": signed_amplitude(scaled["delta"], E[sl], f, w)[0], "is_prime_power_frequency": bool(any(abs(f - np.log(n)) < 1e-9 for n, _, _ in PP))})
    return res


def main():
    N = int(sys.argv[1]) if len(sys.argv) > 1 else 50000
    OUT.mkdir(parents=True, exist_ok=True)
    lines = second_order_lines()
    summary = {"N": N, "amplitudes": {}, "spectra": {}}

    # ---------------------------------------------------------------- 1: amplitudes level by level
    for kind in ("zeros", "transplant", "gue"):
        if not (SRC / f"valley_{kind}_{N}_{SEED[kind]}.npz").exists():
            continue
        res = amplitude_analysis(kind, N, lines)
        summary["amplitudes"][kind] = res
        if kind == "zeros":
            pure = [q for q in res["lines"] if not q["is_prime_power_frequency"]]
            pr = np.array([q["product_rule"] for q in pure])
            ms = np.array([q["measured"] for q in pure])
            fm = np.array([q["formula"] for q in pure])
            res["product_rule_test"] = {"lines": len(pure), "corr_measured": float(np.corrcoef(pr, ms)[0, 1]), "slope_measured": float(np.sum(pr * ms) / np.sum(pr * pr)),
                                        "corr_formula": float(np.corrcoef(pr, fm)[0, 1]), "slope_formula": float(np.sum(pr * fm) / np.sum(pr * pr))}
            print("     product rule over", len(pure), "lines that are not prime powers:", json.dumps(res["product_rule_test"]), flush=True)
        for q in res["lines"][:24]:
            print(f"     {q['type']:4s} {q['label']:>7s} tau {q['freq']:.3f}: product rule {q['product_rule']:+.4f} measured {q['measured']:+.4f} formula {q['formula']:+.4f} (in the shifts themselves {q['in_delta_itself']:+.4f})"
                  + ("  [also a prime power]" if q["is_prime_power_frequency"] else ""), flush=True)
        print("     noise level:", json.dumps(res["median_abs_amplitude_at_random_frequencies"]), flush=True)

    # ---------------------------------------------------------------- 2 and 3: travel-time spectra
    store = {}
    for kind, tag in (("zeros", f"zeros_{N}"), ("transplant", f"transplant_{N}"), ("gue", f"gue_{N}"), ("gue_split", f"gue_{N}_split")):
        path = OUT / f"fields_{tag}.npz"
        if path.exists():
            d = np.load(path)
            dx, x_turn, top, Vs_f = float(d["dx"]), float(d["x_turn"]), float(d["top_level"]), d["V_smooth"]
            Wt, W1, W2 = d["W_true"].astype(float), d["W1_plain"].astype(float), d["W2"].astype(float)
            fields = {"true": Wt, "first_order": W1, "residual": Wt - W1, "second_order_formula": W2, "first_plus_second": W1 + W2, "left_over": Wt - W1 - W2}
        elif kind in SEED and (SRC / f"valley_{kind}_{N}_{SEED[kind]}.npz").exists():
            # no first-order fields for this valley: only the spectrum of its true wiggle
            d = np.load(SRC / f"valley_{kind}_{N}_{SEED[kind]}.npz")
            meta = json.loads(str(d["meta"]))
            dx, x_turn, top, Vs_f = float(d["x"][1] - d["x"][0]), meta["x_turn"], meta["top_level"], d["V_smooth"]
            fields = {"true": d["V"] - d["V_smooth"]}
        else:
            continue
        t = time.time()
        tau, P = travel_spectra(fields, Vs_f, dx, top, x_turn)
        print(f"  {kind}: spectra in {time.time() - t:.0f} s", flush=True)
        base = float(np.nanmedian(P["true"][(tau > 0.3) & (tau < 3.6)]))
        store[kind] = (tau, P, base)
        avoid = [np.log(n) for n, _, _ in PP if np.log(n) < 4.2]
        entry = {"median_power_true": base, "below_ln2": {k: float(np.nanmean(v[(tau > 0.15) & (tau < 0.5)]) / base) for k, v in P.items()}, "prime_powers": [], "combinations": []}
        for n, p, a in PP:
            if np.log(n) > 3.3:
                break
            entry["prime_powers"].append({"n": n, **{k: line_height(tau, v, np.log(n), 0.03) / base for k, v in P.items()}})
        for key, v in sorted(lines.items(), key=lambda kv: -abs(kv[1]["amp"])):
            f = v["freq"]
            if abs(v["amp"]) < 0.035 or f < 0.2 or f > 3.3 or any(abs(f - a) < 0.035 for a in avoid):
                continue
            row = {"type": key[0], "label": "x".join(str(k) for k in key[1:]) if key[0] == "sum" else f"{key[1]}/{key[2]}", "tau": f, "product_rule_amplitude": v["amp"]}
            for k, pw in P.items():
                row[k] = line_height(tau, pw, f) / base
                # background: median of the ring 0.05 < |tau - line| < 0.16, away from prime powers and from the other strong lines.
                # The second-order lines are dense, so this "background" is itself made of weaker lines (see the curve test below).
                row[k + "_background"] = local_background(tau, pw, f, avoid + [u["freq"] for u in lines.values() if abs(u["amp"]) >= 0.08 and abs(u["freq"] - f) > 1e-6]) / base
            entry["combinations"].append(row)
        summary["spectra"][kind] = entry
        print(f"     median power of the true spectrum {base:.4g}; below ln 2 (in medians): " + ", ".join(f"{k} {v:.2f}" for k, v in entry["below_ln2"].items()), flush=True)
        print("     prime powers (" + " / ".join(P) + "): " + "  ".join(f"{q['n']}: " + "/".join(f"{q[k]:.1f}" for k in P) for q in entry["prime_powers"][:10]), flush=True)
        if "residual" not in P:
            print("     combinations (true spectrum only): " + "  ".join(f"{q['label']}: {q['true']:.2f}" for q in entry["combinations"][:16]), flush=True)
            continue
        for q in entry["combinations"][:16]:
            print(f"     {q['type']:4s} {q['label']:>6s} tau {q['tau']:.3f} rule {q['product_rule_amplitude']:+.3f}: true {q['true']:.2f} (bg {q['true_background']:.2f}) | first order {q['first_order']:.2f} | residual {q['residual']:.2f} (bg {q['residual_background']:.2f}) | "
                  f"formula {q['second_order_formula']:.2f} (bg {q['second_order_formula_background']:.2f}) | first+second {q['first_plus_second']:.2f} | left over {q['left_over']:.2f}", flush=True)
        if kind == "zeros":
            rows = [q for q in entry["combinations"] if np.isfinite(q["residual"]) and np.isfinite(q["residual_background"])]
            ex_meas = np.array([q["residual"] - q["residual_background"] for q in rows])
            ex_form = np.array([q["second_order_formula"] - q["second_order_formula_background"] for q in rows])
            rule = np.array([q["product_rule_amplitude"] ** 2 for q in rows])
            entry["bump_height_test"] = {"lines": len(rows), "corr_measured_excess_with_formula_excess": float(np.corrcoef(ex_meas, ex_form)[0, 1]),
                                         "slope_measured_over_formula": float(np.sum(ex_meas * ex_form) / np.sum(ex_form**2)),
                                         "corr_measured_excess_with_rule_squared": float(np.corrcoef(ex_meas, rule)[0, 1])}
            print("     bump heights above local background, measured (residual) against formula:", json.dumps(entry["bump_height_test"]), flush=True)
            # curve test: the whole residual spectrum against the whole formula spectrum, bin by bin, away from the prime powers
            keep = (tau > 0.2) & (tau < 3.3) & np.isfinite(P["residual"]) & np.isfinite(P["second_order_formula"])
            for a in avoid:
                keep &= np.abs(tau - a) > 0.04
            r_, f_ = P["residual"][keep], P["second_order_formula"][keep]
            lo_ = keep & (tau < np.log(2.0))
            entry["curve_test"] = {"bins": int(keep.sum()), "corr_residual_with_formula": float(np.corrcoef(r_, f_)[0, 1]),
                                   "corr_of_logs": float(np.corrcoef(np.log(r_), np.log(f_))[0, 1]),
                                   "mean_power_residual_in_medians": float(r_.mean() / base), "mean_power_formula_in_medians": float(f_.mean() / base),
                                   "mean_power_left_over_in_medians": float(P["left_over"][keep].mean() / base),
                                   "below_ln2_bins": int(lo_.sum()),
                                   "below_ln2_corr": float(np.corrcoef(P["residual"][lo_], P["second_order_formula"][lo_])[0, 1]) if lo_.sum() > 5 else float("nan")}
            peak_r = np.array([q["residual"] for q in rows])
            peak_f = np.array([q["second_order_formula"] for q in rows])
            entry["peak_height_test"] = {"lines": len(rows), "corr_residual_peak_with_formula_peak": float(np.corrcoef(peak_r, peak_f)[0, 1]) if len(rows) > 2 else float("nan"),
                                         "slope": float(np.sum(peak_r * peak_f) / np.sum(peak_f**2)) if len(rows) else float("nan"),
                                         "corr_residual_peak_with_rule_squared": float(np.corrcoef(peak_r, rule)[0, 1]) if len(rows) > 2 else float("nan")}
            print("     whole curve, residual against formula (prime powers cut out):", json.dumps(entry["curve_test"]), flush=True)
            print("     peak heights at the combination lines, residual against formula:", json.dumps(entry["peak_height_test"]), flush=True)
    (OUT / f"bumps_N{N}.json").write_text(json.dumps(summary, indent=1))
    np.savez_compressed(OUT / f"spectra_N{N}.npz", **{f"{kind}__tau": v[0] for kind, v in store.items()}, **{f"{kind}__base": v[2] for kind, v in store.items()},
                        **{f"{kind}__{k}": pw for kind, v in store.items() for k, pw in v[1].items()})


if __name__ == "__main__":
    main()
