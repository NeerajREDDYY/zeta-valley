"""Experiment 8b, everything that needs no symbolic regression.

    PYTHONPATH=src .venv/bin/python experiments/exp8b_baselines.py [part ...]

Parts (all are run if none is named); each writes one file in results/exp8b/:

  reread     exp8_reread.json     The formulas of Experiment 8 read again with products of sines expanded.
  fourier    fourier.json         Fourier baseline at 100, 1000, 10,000 zeros, from the zero counts ("staircase")
                                  and from the samples (t_n, d_n); counts at equal thresholds; chance of a false match.
  elsewhere  elsewhere_peaks.json The peaks of the sample transform that are not at prime powers: where are they?
  gue        gue_peak_check.json  The staircase transform of random-matrix levels (three samples of 10,000 levels).
  greedy     greedy.json          Classical greedy fit on the same samples: strongest wave, refit, subtract, repeat.
  greedy_splits  greedy_splits.json  The greedy fit on the zeros for ten other choices of the held-out quarter.
  fake_leak  fake_leak.json       Why a wave at ln 2 helps to fit the fake-prime control when it is sampled at the zeros.
  residual   residual_fourier.json  Wave search in the residual after the primes, against shuffled residuals.
"""

from __future__ import annotations

import json
import sys
import time

import numpy as np
from scipy.optimize import least_squares

import exp8b_common as c
from zv import surrogate
from zv.zeros import load_zeros_float

OUT = c.OUT
BASE_FLOOR = 0.003


# ---------------------------------------------------------------- Fourier tools (same definitions as exp8_baseline.py)


def amplitude_staircase(t, w):
    """Amplitude of the wave of frequency w in (count of levels - smooth count), from the list of levels only."""
    taper = np.sin(np.pi * (t - t[0]) / (t[-1] - t[0])) ** 2
    out = np.empty(len(w), complex)
    for i in range(0, len(w), 400):
        out[i : i + 400] = 2 * (taper[None, :] * np.exp(-1j * w[i : i + 400, None] * t[None, :])).sum(1)
    return out / (w * 0.5 * (t[-1] - t[0]))


def amplitude_smooth_count(t, w, w_cut=1.0):
    """What the smooth count adds to amplitude_staircase: the same transform of the smooth density
    ln(t / 2 pi) / (2 pi). It matters only at low frequency; it is computed for w < w_cut and set to 0 above."""
    g = np.arange(t[0], t[-1], 0.05)
    taper = np.sin(np.pi * (g - g[0]) / (g[-1] - g[0])) ** 2
    f = taper * np.log(g / (2 * np.pi)) / (2 * np.pi) * (g[1] - g[0])
    out = np.zeros(len(w), complex)
    low = np.flatnonzero(w < w_cut)
    for i in range(0, len(low), 200):
        j = low[i : i + 200]
        out[j] = 2 * (f[None, :] * np.exp(-1j * w[j, None] * g[None, :])).sum(1)
    return out / (w * 0.5 * (t[-1] - t[0]))


def amplitude_samples(t, d, w):
    """Amplitude of the wave of frequency w in the samples d_n = d(t_n) (Hann taper, each sample weighted by its gap)."""
    taper = np.sin(np.pi * (t - t[0]) / (t[-1] - t[0])) ** 2
    weight = taper * np.gradient(t)
    out = np.empty(len(w), complex)
    wd = weight * d
    for i in range(0, len(w), 400):
        out[i : i + 400] = 2 * (wd[None, :] * np.exp(-1j * w[i : i + 400, None] * t[None, :])).sum(1)
    return out / weight.sum()


def find_peaks(w, a, floor, width):
    """Local maxima of a above floor, at least `width` apart, strongest first. Position refined by a parabola."""
    idx = [i for i in range(1, len(a) - 1) if a[i] > a[i - 1] and a[i] >= a[i + 1] and a[i] > floor]
    idx.sort(key=lambda i: -a[i])
    chosen = []
    for i in idx:
        if all(abs(w[i] - w[j]) > width for j in chosen):
            chosen.append(i)
    peaks = []
    for i in chosen:
        y0, y1, y2 = a[i - 1], a[i], a[i + 1]
        shift = 0.5 * (y0 - y2) / (y0 - 2 * y1 + y2)
        peaks.append((float(w[i] + shift * (w[1] - w[0])), float(y1 - 0.25 * (y0 - y2) * shift)))
    return peaks


def count_peaks(peaks, resolution):
    hits, other = [], []
    for f, a in peaks:
        n = c.match_prime_power(f, resolution)
        if n is None:
            other.append((round(f, 5), round(a, 5)))
        else:
            hits.append(n)
    return sorted(set(hits)), other


# ---------------------------------------------------------------- parts


def part_reread():
    """Experiment 8 chose its formulas with the 2% rule and read the numbers inside the sines.
    Here the same formulas are read with products expanded (no new runs)."""
    old = json.loads((c.OLD / "summary.json").read_text())["direct_search"]
    rows = []
    for r in old:
        n = r["points"]
        d = c.dataset(("gue1" if "random" in r["case"] else "zeta") + f"_N{n}")  # only t and the resolution are used
        a = c.analyse_formula(r["equation"], d["X"][:, 0], d["resolution"])
        rows.append(
            {
                "case": r["case"],
                "points": n,
                "seed": r["seed"],
                "experiment8_prime_powers": r["prime_powers_found"],
                "experiment8_other_frequencies": r["other_frequencies"],
                "reread_prime_powers": a["prime_powers"],
                "reread_other_frequencies": a["other_frequencies"],
                "reread_terms_that_are_not_waves": a["other_terms"],
                "waves": a["waves"],
                "changed": a["prime_powers"] != r["prime_powers_found"] or len(a["other_frequencies"]) != len(r["other_frequencies"]),
                "equation": r["equation"],
            }
        )
        print(f"{r['case']:34s} seed {r['seed']}: Exp. 8 {r['prime_powers_found']} + {len(r['other_frequencies'])} other  ->  {a['prime_powers']} + {len(a['other_frequencies'])} other {'  CHANGED' if rows[-1]['changed'] else ''}")
    (OUT / "exp8_reread.json").write_text(json.dumps(rows, indent=1))


def part_fourier():
    zeros = load_zeros_float(100000)
    old = json.loads((c.OLD / "baseline.json").read_text())
    result = {"floor": BASE_FLOOR, "match_tolerance_in_resolutions": c.TOL, "staircase": {}, "samples": {}, "chance_of_false_match": {}, "floor_sensitivity": {}}
    for count in (100, 1000, 10000):
        t = zeros[:count]
        d = c.shifts(t)
        res = 2 * np.pi / (t[-1] - t[0])
        w = np.arange(0.05, c.W_MAX, res / 4)
        var = float(d.var())
        two_percent = float(np.sqrt(2 * 0.02 * var))  # amplitude of a wave that carries 2% of the variance of d
        result.setdefault("staircase_minus_smooth", {})
        for kind in ("staircase", "staircase_minus_smooth", "samples"):
            if kind == "staircase":
                stair = amplitude_staircase(t, w)
                a = np.abs(stair)
            elif kind == "staircase_minus_smooth":
                a = np.abs(stair - amplitude_smooth_count(t, w))
            else:
                a = np.abs(amplitude_samples(t, d - d.mean(), w))
            floor = max(6 * np.median(a), BASE_FLOOR)
            peaks = find_peaks(w, a, floor, 6 * res)
            hits, other = count_peaks(peaks, res)
            strong = [p for p in peaks if p[1] >= two_percent]
            hits2, other2 = count_peaks(strong, res)
            key = f"first_{count}"
            result[kind][key] = {
                "zeros": count,
                "resolution": float(res),
                "floor_used": float(floor),
                "peaks": len(peaks),
                "at_prime_powers": len(hits),
                "prime_powers": hits,
                "elsewhere": len(other),
                "elsewhere_list": other[:60],
                "variance_of_d": var,
                "amplitude_of_2_percent_of_variance": two_percent,
                "above_2_percent_at_prime_powers": hits2,
                "above_2_percent_elsewhere": other2,
            }
            stored = old.get(f"{'staircase' if kind == 'staircase' else 'at_zeros'}_first_{count}") if kind != "staircase_minus_smooth" else None
            if stored:
                result[kind][key]["experiment8_stored"] = [stored["peaks_found"], stored["peaks_at_prime_powers"], stored["peaks_elsewhere"]]
            print(f"{kind:9s} N={count:6d}: floor {floor:.4f}, {len(peaks)} peaks, {len(hits)} at prime powers, {len(other)} elsewhere; above 2% of variance ({two_percent:.4f}): {len(hits2)} + {len(other2)}; stored in Exp. 8: {result[kind][key].get('experiment8_stored')}", flush=True)
            if kind == "staircase":
                np.savez_compressed(OUT / f"spectrum_staircase_first_{count}.npz", w=w, amplitude=a)
                sens = {}
                for fl in (0.001, 0.002, 0.003, 0.004, float(6 * np.median(a))):
                    h, o = count_peaks(find_peaks(w, a, fl, 6 * res), res)
                    sens[f"{fl:.6f}"] = [len(h), len(o)]
                result["floor_sensitivity"][key] = sens
        result["chance_of_false_match"][f"first_{count}"] = {
            "quarter_resolution_w_0.5_to_2.6": c.chance_cover(res, 0.5, 2.6),
            "quarter_resolution_w_0.05_to_5": c.chance_cover(res, 0.05, 5.0),
            "one_resolution_w_0.5_to_2.6": c.chance_cover(res, 0.5, 2.6, tol=1.0),
            "one_resolution_w_0.05_to_5": c.chance_cover(res, 0.05, 5.0, tol=1.0),
        }
    # 100,000 zeros: recount the stored peaks of Experiment 8 with the quarter-resolution rule
    for kind, label in (("staircase", "staircase_first_100000"), ("samples", "at_zeros_first_100000")):
        v = old[label]
        hits, other = count_peaks([(r["frequency"], r["amplitude"]) for r in v["peaks"]], v["frequency_resolution"])
        result[kind]["first_100000"] = {"zeros": 100000, "resolution": v["frequency_resolution"], "floor_used": v["noise_floor_used"], "peaks": len(v["peaks"]), "at_prime_powers": len(hits), "prime_powers": hits, "elsewhere": len(other), "source": "peaks stored by Experiment 8, recounted"}
        print(f"{kind:9s} N=100000: {len(v['peaks'])} peaks, {len(hits)} at prime powers, {len(other)} elsewhere (stored peaks, recounted)")
    (OUT / "fourier.json").write_text(json.dumps(result, indent=1))


def part_elsewhere():
    """Where are the peaks of the sample transform that are not at prime powers?
    Test 1: at ln(integer) for an integer that is not a prime power (products of primes: sums of prime frequencies).
    Test 2: at ln(a / b) or ln(a b) for a, b among the eight strongest waves 2, 3, 5, 7, 11, 13, 4, 17 (sums and differences).
    For each test the share of the frequency axis covered by the windows is given (the count expected by chance)."""
    old = json.loads((c.OLD / "baseline.json").read_text())
    zeros = load_zeros_float(100000)
    strong = [2, 3, 5, 7, 11, 13, 4, 17]
    combos = {}
    for i, a in enumerate(strong):
        for b in strong[i:]:
            combos[f"ln({a}*{b})"] = np.log(a * b)
            if a != b:
                combos[f"ln({max(a, b)}/{min(a, b)})"] = abs(np.log(a / b))

    def is_prime_power_frequency(v):
        n = int(round(np.exp(v)))
        return abs(np.exp(v) - n) < 1e-9 and c.prime_power(n) is not None

    combos = {k: v for k, v in combos.items() if 0.05 <= v <= c.W_MAX and not is_prime_power_frequency(v)}
    result = {"strong_waves": strong, "cases": {}}
    cases = [(f"zeta_first_{n}", old[f"at_zeros_first_{n}"]["peaks"], old[f"at_zeros_first_{n}"]["frequency_resolution"]) for n in (1000, 10000, 100000)]
    # control: three pure waves (2, 3, 5) sampled at the zeros
    for count in (1000, 10000):
        t = zeros[:count]
        res = 2 * np.pi / (t[-1] - t[0])
        w = np.arange(0.05, c.W_MAX, res / 4)
        y = c.three_waves(t)
        a = np.abs(amplitude_samples(t, y - y.mean(), w))
        peaks = find_peaks(w, a, max(6 * np.median(a), BASE_FLOOR), 6 * res)
        cases.append((f"three_pure_waves_at_first_{count}_zeros", [{"frequency": f, "amplitude": x} for f, x in peaks], res))
    for label, peaks, res in cases:
        rows, n_pp = [], 0
        for p in peaks:
            f = p["frequency"]
            if c.match_prime_power(f, res) is not None:
                n_pp += 1
                continue
            n = int(round(np.exp(f)))
            at_integer = n if n >= 2 and abs(np.log(n) - f) <= c.TOL * res else None
            combo = next((k for k, v in combos.items() if abs(v - f) <= c.TOL * res), None)
            ratio = None
            if at_integer is None:
                for q in (2, 3, 5, 7):
                    m = int(round(np.exp(f) * q))
                    if m >= 2 and abs(np.log(m / q) - f) <= c.TOL * res:
                        ratio = f"{m}/{q}"
                        break
            rows.append({"frequency": f, "amplitude": p["amplitude"], "ln_of_composite_integer": at_integer, "sum_or_difference_of_strong_waves": combo, "ln_of_fraction_with_denominator_2_3_5_7": ratio})
        composite_targets = [np.log(n) for n in range(2, int(np.exp(c.W_MAX)) + 1) if c.prime_power(n) is None]
        fraction_targets = [np.log(m / q) for q in (2, 3, 5, 7) for m in range(q + 1, int(np.exp(c.W_MAX) * q) + 1) if m % q]
        result["cases"][label] = {
            "resolution": res,
            "peaks_at_prime_powers": n_pp,
            "peaks_elsewhere": len(rows),
            "elsewhere_at_ln_of_composite_integer": sum(1 for r in rows if r["ln_of_composite_integer"]),
            "chance_share_composite_integer": c.chance_cover(res, 0.05, c.W_MAX, targets=composite_targets),
            "elsewhere_at_sum_or_difference_of_strong_waves": sum(1 for r in rows if r["sum_or_difference_of_strong_waves"]),
            "chance_share_sum_or_difference": c.chance_cover(res, 0.05, c.W_MAX, targets=list(combos.values())),
            "elsewhere_at_ln_of_fraction_with_denominator_2_3_5_7": sum(1 for r in rows if r["ln_of_fraction_with_denominator_2_3_5_7"]),
            "chance_share_fraction": c.chance_cover(res, 0.05, c.W_MAX, targets=fraction_targets),
            "elsewhere_at_integer_or_fraction": sum(1 for r in rows if r["ln_of_composite_integer"] or r["ln_of_fraction_with_denominator_2_3_5_7"]),
            "chance_share_integer_or_fraction": c.chance_cover(res, 0.05, c.W_MAX, targets=composite_targets + fraction_targets),
            "elsewhere_at_either": sum(1 for r in rows if r["ln_of_composite_integer"] or r["sum_or_difference_of_strong_waves"]),
            "strongest_elsewhere": sorted(rows, key=lambda r: -r["amplitude"])[:25],
        }
        v = result["cases"][label]
        print(f"{label}: {n_pp} at prime powers, {len(rows)} elsewhere; of these {v['elsewhere_at_ln_of_composite_integer']} at ln(composite integer) (chance share {v['chance_share_composite_integer']:.3f}), {v['elsewhere_at_sum_or_difference_of_strong_waves']} at a sum/difference of strong waves (chance share {v['chance_share_sum_or_difference']:.3f}), {v['elsewhere_at_ln_of_fraction_with_denominator_2_3_5_7']} at ln(m/q), q in 2,3,5,7 (chance share {v['chance_share_fraction']:.3f}); integer or fraction: {v['elsewhere_at_integer_or_fraction']} (chance share {v['chance_share_integer_or_fraction']:.3f})")
    (OUT / "elsewhere_peaks.json").write_text(json.dumps(result, indent=1))


def part_gue():
    """Same staircase transform and peak rule as for the zeros, on three samples of 10,000 random-matrix levels."""
    out = {}
    for seed in (1, 2, 3):
        t = surrogate.surrogate_levels("gue", 10000, seed)
        res = 2 * np.pi / (t[-1] - t[0])
        w = np.arange(0.05, c.W_MAX, res / 4)
        a = np.abs(amplitude_staircase(t, w))
        floor = max(6 * np.median(a), BASE_FLOOR)
        peaks = find_peaks(w, a, floor, 6 * res)
        hits, other = count_peaks(peaks, res)
        f = np.array([p[0] for p in peaks])
        high = a[w > 0.65]
        out[str(seed)] = {
            "peaks": len(peaks),
            "floor": float(floor),
            "median_amplitude": float(np.median(a)),
            "at_prime_powers": len(hits),
            "freq_min": float(f.min()),
            "freq_median": float(np.median(f)),
            "freq_max": float(f.max()),
            "largest_amplitude_above_w_0.65": float(high.max()),
            "peaks_above_0.003_when_the_floor_is_0.003": len(find_peaks(w, a, BASE_FLOOR, 6 * res)),
            "of_these_at_prime_powers": len(count_peaks(find_peaks(w, a, BASE_FLOOR, 6 * res), res)[0]),
            "chance_share_quarter_resolution": c.chance_cover(res, 0.05, c.W_MAX),
            "rms_shift": float(c.shifts(t).std()),
        }
        if seed == 1:
            np.savez_compressed(OUT / "spectrum_staircase_gue_10000_seed1.npz", w=w, amplitude=a)
        print(seed, out[str(seed)], flush=True)
    old = json.loads((c.OLD / "gue_peak_check.json").read_text())
    out["agrees_with_experiment8_file"] = all(out[s]["peaks"] == old[s]["peaks"] and abs(out[s]["freq_max"] - old[s]["freq_max"]) < 1e-6 for s in ("1", "2", "3"))
    print("agrees with results/exp8/gue_peak_check.json:", out["agrees_with_experiment8_file"])
    (OUT / "gue_peak_check.json").write_text(json.dumps(out, indent=1))


# ---------------------------------------------------------------- greedy classical fit


def _design(t, freqs):
    cols = [np.ones_like(t)]
    for f in freqs:
        cols += [np.sin(f * t), np.cos(f * t)]
    return np.stack(cols, axis=1)


def _fit(t, y, freqs):
    A = _design(t, freqs)
    coef, *_ = np.linalg.lstsq(A, y, rcond=None)
    return coef, y - A @ coef


def greedy_fit(t, y, train, test, resolution, w_max=c.W_MAX, max_waves=60, patience=6):
    """Classical baseline on the samples: repeat { find the strongest wave in what is left (least-squares periodogram),
    refit all frequencies and amplitudes together, subtract }. Returns the models after 0, 1, 2, ... waves with the error
    on the search points and on the held-out points."""
    tt, yt = t[train], y[train]
    wgrid = np.arange(0.02, w_max, resolution / 8)
    freqs, steps = [], []
    coef, resid = _fit(tt, yt, freqs)
    steps.append({"waves": 0, "loss_train": float(np.mean(resid**2)), "loss_test": float(np.mean((y[test] - _design(t[test], freqs) @ coef) ** 2)), "frequencies": [], "amplitudes": []})
    for _ in range(max_waves):
        best = (-1.0, None)
        for i in range(0, len(wgrid), 1000):
            wg = wgrid[i : i + 1000]
            C, S = np.cos(wg[:, None] * tt[None, :]), np.sin(wg[:, None] * tt[None, :])
            cc, ss, cs = (C * C).sum(1), (S * S).sum(1), (C * S).sum(1)
            yc, ys = C @ resid, S @ resid
            gain = (yc * yc * ss - 2 * yc * ys * cs + ys * ys * cc) / (cc * ss - cs * cs)  # drop of the squared error
            j = int(np.argmax(gain))
            if gain[j] > best[0]:
                best = (float(gain[j]), float(wg[j]))
        trial = freqs + [best[1]]
        lo = np.maximum(np.array(trial) - resolution, 1e-4)
        hi = np.array(trial) + resolution
        sol = least_squares(lambda f: _fit(tt, yt, list(f))[1], np.array(trial), bounds=(lo, hi), x_scale=resolution, max_nfev=15)
        freqs = [float(f) for f in sol.x]
        coef, resid = _fit(tt, yt, freqs)
        amps = [float(np.hypot(coef[1 + 2 * k], coef[2 + 2 * k])) for k in range(len(freqs))]
        steps.append({"waves": len(freqs), "loss_train": float(np.mean(resid**2)), "loss_test": float(np.mean((y[test] - _design(t[test], freqs) @ coef) ** 2)), "frequencies": list(freqs), "amplitudes": amps})
        best_at = min(range(len(steps)), key=lambda i: steps[i]["loss_test"])
        if 2 * len(freqs) + 1 >= len(tt) // 2 or len(steps) - 1 - best_at >= patience:
            break  # too many numbers for the data, or the held-out error has not improved for `patience` waves
    return steps


def part_greedy():
    names = [f"{k}_N{n}" for n in (100, 1000) for k in ("zeta", "planted1", "planted3", "planted3_noise", "planted3_noise_strong", "fake", "fakegue", "gue1", "gue2", "gue3", "gue4", "gue5")]
    path = OUT / "greedy.json"
    result = json.loads(path.read_text()) if path.exists() else {}
    fake_targets = {f"{p}+1/2": float(np.log(p + 0.5)) for p in c.FAKE_PRIMES}
    for name in names:
        if name in result:
            continue
        d = c.dataset(name)
        t, y = d["X"][:, 0], d["y"]
        t0 = time.time()
        steps = greedy_fit(t, y, d["train"], d["test"], d["resolution"], max_waves=60 if len(t) > 100 else 25)
        pick = min(range(len(steps)), key=lambda i: (steps[i]["loss_test"], i))
        s = steps[pick]
        waves = [{"frequency": f, "amplitude": a, "modulated": False} for f, a in zip(s["frequencies"], s["amplitudes"]) if a >= c.FLOOR]
        cl = c.classify_waves(waves, d["resolution"], fake_targets if name.startswith("fake") else None)
        hits, fake_hits, other = cl["prime_powers"], cl["fake_hits"], cl["other_frequencies"]
        var_test = float(np.mean((y[d["test"]] - y[d["train"]].mean()) ** 2))
        result[name] = {
            "points": len(t),
            "waves_selected": s["waves"],
            "prime_powers": hits,
            "fake_hits": fake_hits,
            "other_frequencies": other,
            "near_misses": cl["near_misses"],
            "slow": cl["slow"],
            "held_out_share_explained": 1 - s["loss_test"] / var_test,
            "search_share_explained": 1 - s["loss_train"] / float(np.var(y[d["train"]])),
            "selected": s,
            "path": [{"waves": x["waves"], "loss_train": x["loss_train"], "loss_test": x["loss_test"]} for x in steps],
            "seconds": time.time() - t0,
        }
        path.write_text(json.dumps(result, indent=1))
        print(f"{name:28s}: {s['waves']:2d} waves chosen, prime powers {hits}, fake {fake_hits}, other {len(other)} {other[:6]}, held-out share explained {result[name]['held_out_share_explained']:.3f} ({time.time() - t0:.0f} s)", flush=True)


def part_greedy_splits():
    """How much does the greedy fit on the zeros depend on which quarter is held out? Ten other random splits."""
    out = {}
    for count in (100, 1000):
        d = c.dataset(f"zeta_N{count}")
        t, y0 = d["X"][:, 0], c.shifts(d["X"][:, 0])
        rows = []
        for seed in range(1, 11):
            perm = np.random.default_rng(seed).permutation(count)
            test, train = np.sort(perm[: count // 4]), np.sort(perm[count // 4 :])
            y = y0 - y0[train].mean()
            steps = greedy_fit(t, y, train, test, d["resolution"], max_waves=60 if count > 100 else 25)
            s = steps[min(range(len(steps)), key=lambda i: (steps[i]["loss_test"], i))]
            waves = [{"frequency": f, "amplitude": a, "modulated": False} for f, a in zip(s["frequencies"], s["amplitudes"]) if a >= c.FLOOR]
            cl = c.classify_waves(waves, d["resolution"])
            rows.append({"split_seed": seed, "prime_powers": cl["prime_powers"], "other_frequencies": cl["other_frequencies"], "near_misses": cl["near_misses"]})
            print(count, seed, len(cl["prime_powers"]), cl["other_frequencies"], flush=True)
        out[f"zeta_N{count}"] = {"prime_powers_found_per_split": [len(r["prime_powers"]) for r in rows], "other_waves_per_split": [len(r["other_frequencies"]) for r in rows], "splits": rows}
    (OUT / "greedy_splits.json").write_text(json.dumps(out, indent=1))


def part_fake_leak():
    """Why can a wave at ln 2 help to fit the fake-prime data sampled at the zeros, although no such wave was planted?
    A wave sin(a t) sampled at the zeros is not independent of sin(b t) when a + b or |a - b| is the logarithm of a prime
    power, because the zeros themselves carry these frequencies. Here a = ln(p + 1/2) and b = ln 2, so a + b = ln(2p + 1).
    For each fake wave alone: the least-squares amplitude at ln 2 (and at ln 2.1 for comparison), at the zeros and at
    random-matrix levels. And for the whole fake signal with its three strongest waves in the model."""
    out = {"single_fake_waves": [], "three_waves_in_the_model": {}}
    for label in ("fake_N1000", "fakegue_N1000"):
        d = c.dataset(label)
        t, y, tr, te = d["X"][:, 0], d["y"], d["train"], d["test"]

        def amp_at(freq, yy, model=()):
            A = np.stack([np.ones(len(t))] + [f(w * t) for w in list(model) + [freq] for f in (np.sin, np.cos)], 1)
            co, *_ = np.linalg.lstsq(A[tr], yy[tr], rcond=None)
            return float(np.hypot(co[-2], co[-1])), float(np.mean((yy[te] - A[te] @ co) ** 2))

        three = [float(np.log(p + 0.5)) for p in c.FAKE_PRIMES[:3]]
        A3 = np.stack([np.ones(len(t))] + [f(w * t) for w in three for f in (np.sin, np.cos)], 1)
        co, *_ = np.linalg.lstsq(A3[tr], y[tr], rcond=None)
        base = float(np.mean((y[te] - A3[te] @ co) ** 2))
        out["three_waves_in_the_model"][label] = {"held_out_error_three_fake_waves": base}
        for name, w in (("ln 2", np.log(2)), ("ln 2.1", np.log(2.1)), ("ln 1.9", np.log(1.9)), ("ln 3", np.log(3))):
            a, err = amp_at(float(w), y, three)
            out["three_waves_in_the_model"][label][name] = {"amplitude": a, "held_out_error": err}
        if label == "fake_N1000":
            for p in c.FAKE_PRIMES:
                yy = -np.sin(np.log(p + 0.5) * t) / (np.pi * np.sqrt(p))
                out["single_fake_waves"].append({"p": p, "2p+1": 2 * p + 1, "2p+1_is_a_prime_power": c.prime_power(2 * p + 1) is not None, "amplitude_at_ln2": amp_at(float(np.log(2)), yy)[0], "amplitude_at_ln2.1": amp_at(float(np.log(2.1)), yy)[0]})
    for r in out["single_fake_waves"]:
        print(r)
    print(json.dumps(out["three_waves_in_the_model"], indent=1))
    (OUT / "fake_leak.json").write_text(json.dumps(out, indent=1))


def part_residual():
    """Is there a wave in the residual after the primes? Classical test on all 2000 zeros: the largest amplitude of the
    least-squares periodogram, against the same number for 200 shuffles. And the greedy fit with the odd/even split."""
    t, resid = c.residual_after_primes()
    res = 2 * np.pi / (t[-1] - t[0])
    wgrid = np.arange(0.02, 6.5, res / 4)

    def largest(y):
        best, where = 0.0, 0.0
        for i in range(0, len(wgrid), 500):
            wg = wgrid[i : i + 500]
            C, S = np.cos(wg[:, None] * t[None, :]), np.sin(wg[:, None] * t[None, :])
            cc, ss, cs = (C * C).sum(1), (S * S).sum(1), (C * S).sum(1)
            yc, ys = C @ y, S @ y
            det = cc * ss - cs * cs
            a, b = (yc * ss - ys * cs) / det, (ys * cc - yc * cs) / det
            amp = np.hypot(a, b)
            j = int(np.argmax(amp))
            if amp[j] > best:
                best, where = float(amp[j]), float(wg[j])
        return best, where

    real = largest(resid)
    rng = np.random.default_rng(5)
    null = [largest(rng.permutation(resid))[0] for _ in range(200)]
    planted = {}
    for amp in (0.0005, 0.0008, 0.0013, 0.0026):
        y = np.random.default_rng(200).permutation(resid) + amp * np.sin(0.9 * t)
        a, w = largest(y)
        planted[str(amp)] = {"largest_amplitude": a, "at_frequency": w, "found": bool(abs(w - 0.9) < res), "above_all_200_shuffles": bool(a > max(null))}
    out = {
        "rms_residual_in_gaps": float(resid.std()),
        "frequency_range": [0.02, 6.5],
        "largest_amplitude_real": real[0],
        "at_frequency": real[1],
        "shuffles": 200,
        "largest_amplitude_shuffles_median": float(np.median(null)),
        "largest_amplitude_shuffles_95_percent": float(np.quantile(null, 0.95)),
        "largest_amplitude_shuffles_max": float(max(null)),
        "share_of_shuffles_with_a_larger_peak": float(np.mean(np.array(null) >= real[0])),
        "planted_wave_in_a_shuffled_residual": planted,
    }
    print(json.dumps(out, indent=1), flush=True)
    # does the residual have structure in its order that a shuffle destroys (neighbours alike, size growing with height)?
    lag1 = float(np.corrcoef(resid[:-1], resid[1:])[0, 1])
    lag1_null = [float(np.corrcoef(p[:-1], p[1:])[0, 1]) for p in (rng.permutation(resid) for _ in range(200))]
    half = len(resid) // 2
    out["neighbour_correlation_real"] = lag1
    out["correlation_at_distance_1_to_4_real"] = [float(np.corrcoef(resid[:-k], resid[k:])[0, 1]) for k in (1, 2, 3, 4)]
    out["neighbour_correlation_in_blocks_of_500"] = [float(np.corrcoef(resid[a : a + 499], resid[a + 1 : a + 500])[0, 1]) for a in (0, 500, 1000, 1500)]
    out["neighbour_correlation_shuffles_95_percent_range"] = [float(np.quantile(lag1_null, 0.025)), float(np.quantile(lag1_null, 0.975))]
    out["rms_first_half_and_second_half"] = [float(resid[:half].std()), float(resid[half:].std())]
    # the same number for other cut-offs X of the prime sum (is it a property of this residual or of the method?)
    from zv import RESULTS
    from zv import primesum as ps

    parts = [np.load(RESULTS / "exp6" / f"predictions_{w}.npz") for w in ("1-100", "101-1000", "1001-2000")]
    zero = np.concatenate([p["zero"] for p in parts])
    out["neighbour_correlation_for_other_cutoffs"] = {}
    for key in ("gonek_13", "gonek_100", "gonek_500", "gonek_1000", "gonek_3162"):
        r = (zero - np.concatenate([p[key] for p in parts])) / ps.mean_spacing(zero)
        out["neighbour_correlation_for_other_cutoffs"][key] = {"rms": float(r.std()), "neighbour_correlation": float(np.corrcoef(r[:-1], r[1:])[0, 1]), "correlation_at_distance_2": float(np.corrcoef(r[:-2], r[2:])[0, 1])}
    print("neighbour correlation", lag1, out["neighbour_correlation_shuffles_95_percent_range"], "rms halves", out["rms_first_half_and_second_half"])
    # greedy fit with the odd/even split, on the real residual, 10 shuffles and planted waves (same data sets as the SR runs)
    out["greedy_odd_even"] = {}
    for name in ["resid_real"] + [f"resid_shuf{k}" for k in range(1, 11)] + ["resid_plantA", "resid_plantB", "resid_plantC"]:
        d = c.dataset(name)
        tt, y = d["X"][:, 0], d["y"]
        steps = greedy_fit(tt, y, d["train"], d["test"], d["resolution"], w_max=6.5, max_waves=12)
        pick = min(range(len(steps)), key=lambda i: (steps[i]["loss_test"], i))
        s = steps[pick]
        var_test = float(np.mean((y[d["test"]] - y[d["train"]].mean()) ** 2))
        out["greedy_odd_even"][name] = {
            "waves_selected": s["waves"],
            "held_out_share_explained": 1 - s["loss_test"] / var_test,
            "frequencies": s["frequencies"],
            "search_share_explained_with_12_waves": 1 - steps[-1]["loss_train"] / float(np.var(y[d["train"]])),
            "held_out_share_explained_with_12_waves": 1 - steps[-1]["loss_test"] / var_test,
        }
        print(name, out["greedy_odd_even"][name], flush=True)
    (OUT / "residual_fourier.json").write_text(json.dumps(out, indent=1))


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    parts = {"reread": part_reread, "fourier": part_fourier, "elsewhere": part_elsewhere, "gue": part_gue, "greedy": part_greedy, "greedy_splits": part_greedy_splits, "fake_leak": part_fake_leak, "residual": part_residual}
    for name in sys.argv[1:] or list(parts):
        print(f"--- {name}", flush=True)
        parts[name]()


if __name__ == "__main__":
    main()
