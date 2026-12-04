"""Experiment 5d: the travel-time spectrum again, with like-for-like statistics and more controls.

The travel-time spectrum is that of experiments/exp5c_prime_ridges.py (same algorithm, copied so that
the stored numbers of experiment 5 are reproduced): short-window Fourier transform of the fluctuating
part W (windows of width 2.0 in x, Hann, half overlap, centres from 0.08 to 0.85 of the turning point),
each cell (x, q) mapped to the travel time tau(x, E), E = V_s(x) + q^2/4 < 0.97 E_N, power averaged in
bins of tau of width 0.01, normalised by the median over 0.3 < tau < 3.6.

What is new here

  1. One statistic for everything: the MAXIMUM of the spectrum within +-0.06 of ln n, for prime powers,
     for the other integers, and for windows that are clear of prime powers (centre at least 0.12 from
     every ln p^m), for the zeros and for the controls (random-matrix levels, both seeds where stored;
     transplanted zeros, including N = 50,000).
  2. Peak heights against the expected relative strength 1/(m^2 p^m) (the squared amplitude of the term
     of S(t)); widths and areas of the peaks; all as a function of N.
  3. The test of the second-order bumps: the same spectrum for the first-order sum W1 (eq. 4) and for
     the residual W - W1.
  4. Positions of the bumps of the transplanted zeros, with the expected stretch factor.

    PYTHONPATH=src:experiments .venv/bin/python experiments/exp5d_peaks.py

Output: results/exp5d/peaks.json, fig_travel_time_spectrum_N<N>.png, fig_first_order_and_residual_N<N>.png
"""

from __future__ import annotations

import json

import numpy as np

import exp7b_common as C
from zv import RESULTS

WINDOW = 2.0
TAU_MAX = 4.2
HALF = 0.06  # half-width of the window around ln n
SECOND_ORDER = [  # (label, tau): differences and sums of two prime frequencies
    ("ln3-ln2", np.log(3 / 2)),
    ("ln5-ln3", np.log(5 / 3)),
    ("ln7-ln5", np.log(7 / 5)),
    ("ln4-ln3", np.log(4 / 3)),
    ("ln5-ln2", np.log(5 / 2)),
    ("ln7-ln3", np.log(7 / 3)),
    ("ln7-ln2", np.log(7 / 2)),
    ("ln6", np.log(6)),
    ("ln10", np.log(10)),
    ("ln12", np.log(12)),
    ("ln14", np.log(14)),
    ("ln15", np.log(15)),
]


def local_spectrum(x, w, Vs, top, xt, travel, tau_step=0.01):
    """Travel-time spectrum of the curve w(x). Returns (tau, mean power per tau bin, cells per bin)."""
    dx = x[1] - x[0]
    n_win = int(round(WINDOW / dx))
    hann = np.hanning(n_win)
    q = 2 * np.pi * np.fft.rfftfreq(n_win, dx)
    tau_edges = np.arange(0.0, TAU_MAX + tau_step, tau_step)
    power = np.zeros(len(tau_edges) - 1)
    count = np.zeros(len(tau_edges) - 1)
    start = int(np.searchsorted(x, 0.08 * xt))
    stop = int(np.searchsorted(x, 0.85 * xt)) - n_win
    for i0 in range(start, stop, n_win // 2):
        seg = w[i0 : i0 + n_win]
        Y = np.abs(np.fft.rfft((seg - seg.mean()) * hann)) ** 2 / np.sum(hann**2)
        V_here = float(Vs[i0 + n_win // 2])
        ok = (q > 0) & (V_here + 0.25 * q * q < 0.97 * top)
        t = travel.tau(V_here, q[ok])
        idx = np.floor(t / tau_step).astype(int)
        inside = idx < len(power)
        np.add.at(power, idx[inside], Y[ok][inside])
        np.add.at(count, idx[inside], 1)
    tau = 0.5 * (tau_edges[1:] + tau_edges[:-1])
    spectrum = power / np.maximum(count, 1)
    spectrum[count < 0.5 * np.median(count[count > 0])] = np.nan
    return tau, spectrum, count


def factor(n):
    """(p, m) if n = p^m, else None."""
    p = next(d for d in range(2, n + 1) if n % d == 0)
    m, k = n, 0
    while m % p == 0:
        m //= p
        k += 1
    return (p, k) if m == 1 else None


PRIME_POWERS = [n for n in range(2, 80) if factor(n)]


def window_max(tau, P, centre, half=HALF):
    near = (np.abs(tau - centre) <= half) & np.isfinite(P)
    if not near.any():
        return None, None
    i = np.argmax(P[near])
    return float(P[near][i]), float(tau[near][i])


def statistics(tau, P):
    """Like-for-like numbers from a spectrum (P is NOT yet normalised)."""
    step = tau[1] - tau[0]
    base = float(np.nanmedian(P[(tau > 0.3) & (tau < 3.6)]))
    Pn = P / base
    tau_end = float(tau[np.isfinite(P)][-1])
    out = {"median_power": base, "tau_end": tau_end, "below_ln2_mean_0.15_to_0.5": float(np.nanmean(Pn[(tau > 0.15) & (tau < 0.5)])), "integers": []}
    for n in range(2, 40):
        if np.log(n) + HALF > tau_end:
            break
        height, pos = window_max(tau, Pn, np.log(n))
        pm = factor(n)
        near3 = (np.abs(tau - np.log(n)) <= 0.03) & np.isfinite(Pn)
        row = {"n": n, "ln_n": float(np.log(n)), "prime_power": pm is not None, "max_within_0.06": height, "position_of_max": pos, "mean_within_0.03": float(Pn[near3].mean())}
        if pm:
            p, m = pm
            row["expected_strength_1_over_m2_n"] = 1.0 / (m * m * n)
            row["height_over_expected"] = height * m * m * n
            near = (np.abs(tau - np.log(n)) <= 0.04) & np.isfinite(Pn)
            row["area_above_median_within_0.04"] = float(np.sum(Pn[near] - 1.0) * step)
            row["area_over_expected"] = row["area_above_median_within_0.04"] * m * m * n
            half_level = 1.0 + 0.5 * (height - 1.0)
            row["bins_above_half_height"] = int(np.sum(Pn[near] >= half_level))
        out["integers"].append(row)
    # windows clear of prime powers, and all windows (the second is the null distribution for a control)
    centres = np.arange(0.76, min(3.6, tau_end - HALF), 0.01)
    lnpp = np.log(PRIME_POWERS)
    clear = np.array([np.min(np.abs(c - lnpp)) >= 2 * HALF for c in centres])
    maxima = np.array([window_max(tau, Pn, c)[0] for c in centres])
    for name, sel in (("clear_windows", clear), ("all_windows", np.ones(len(centres), bool))):
        m = maxima[sel]
        out[name] = {"count": int(sel.sum()), "from": float(centres[sel][0]), "to": float(centres[sel][-1]), "median": float(np.median(m)), "p95": float(np.quantile(m, 0.95)), "p99": float(np.quantile(m, 0.99)), "max": float(m.max())}
    return out, Pn


def second_order_table(tau, full, first, resid):
    """Spectra of W, of the first-order sum and of the residual, all in units of the median of the FULL spectrum."""
    base = float(np.nanmedian(full[(tau > 0.3) & (tau < 3.6)]))
    rows = []
    for label, t0 in SECOND_ORDER:
        row = {"position": label, "tau": float(t0)}
        for name, P in (("full", full), ("first_order_sum", first), ("residual", resid)):
            row[name], row[name + "_position_of_max"] = window_max(tau, P / base, t0, 0.03)
        ring = (np.abs(tau - t0) > 0.05) & (np.abs(tau - t0) <= 0.2) & np.isfinite(resid)
        row["residual_local_background_median"] = float(np.median(resid[ring] / base))
        row["residual_over_local_background"] = row["residual"] / row["residual_local_background_median"]
        rows.append(row)
    below = (tau > 0.15) & (tau < 0.5)
    summary = {name: float(np.nanmean(P[below]) / base) for name, P in (("full", full), ("first_order_sum", first), ("residual", resid))}
    mid = (tau > 0.76) & (tau < 3.6)
    medians = {name: float(np.nanmedian(P[mid]) / base) for name, P in (("full", full), ("first_order_sum", first), ("residual", resid))}
    return {"rows": rows, "mean_0.15_to_0.5": summary, "median_0.76_to_3.6": medians}


def main():
    plt = C.style()
    have = [t for t in C.have_valleys() if t[0] != "picket" and t[1] >= 10000]
    out = {"window_width": WINDOW, "tau_bin": 0.01, "statistic": "maximum within +-0.06 of ln n, in units of the median over 0.3 < tau < 3.6", "spectra": [], "second_order_test": [], "peak_width_tau_bin_0.005": []}
    spectra = {}
    stored = {}
    for N in (10000, 20000, 50000):
        f = RESULTS / "exp5" / f"prime_ridges_N{N}.json"
        if f.exists():
            stored[N] = json.loads(f.read_text())["kinds"]
    worst = 0.0
    for kind, N, seed in have:
        v = C.load(kind, N, seed)
        top, xt = v["meta"]["top_level"], v["meta"]["x_turn"]
        travel = C.TravelTime(top)
        tau, P, _ = local_spectrum(v["x"], v["w"], v["Vs"], top, xt, travel)
        st, Pn = statistics(tau, P)
        spectra[(kind, N, seed)] = (tau, Pn)
        if (kind, seed) in (("zeros", 0), ("gue", 1)) and N in stored and kind in stored[N]:  # the stored numbers of experiment 5 must come out again
            old = {r["n"]: r["power_over_median"] for r in stored[N][kind]["prime_powers"]}
            worst = max(worst, max(abs(r["max_within_0.06"] - old[r["n"]]) for r in st["integers"] if r["n"] in old))
        entry = {"kind": kind, "N": N, "seed": seed, **st}
        pp = [r for r in st["integers"] if r["prime_power"]]
        nine = [r for r in pp if r["n"] <= 13]
        others = [r for r in st["integers"] if not r["prime_power"]]
        entry["nine_prime_powers_min_max"] = [min(r["max_within_0.06"] for r in nine), max(r["max_within_0.06"] for r in nine)]
        entry["other_integers_up_to_21_min_max"] = [min(r["max_within_0.06"] for r in others if r["n"] <= 21), max(r["max_within_0.06"] for r in others if r["n"] <= 21)]
        entry["other_integers_all_min_max"] = [min(r["max_within_0.06"] for r in others), max(r["max_within_0.06"] for r in others)]
        if kind == "transplant":  # broad bumps: the three highest local maxima of the lightly smoothed spectrum below tau = 2
            sm = np.convolve(np.nan_to_num(Pn), np.ones(5) / 5, mode="same")
            idx = [i for i in range(2, len(tau) - 2) if 0.3 < tau[i] < 2.0 and sm[i] == sm[i - 4 : i + 5].max()]
            idx = sorted(sorted(idx, key=lambda i: -sm[i])[:3])
            lev = v["levels"]
            from zv.zeros import load_zeros_float

            orig = load_zeros_float(100000)[50000 : 50000 + N]
            ratio = C.density(lev) / C.density(orig)  # local stretch factor of the frequencies
            entry["transplant_bumps"] = [{"tau": float(tau[i]), "height": float(sm[i])} for i in idx]
            entry["transplant_stretch_factor"] = {"at_top_level": float(ratio[-1]), "at_middle_level": float(ratio[N // 2]), "mean_over_upper_half": float(ratio[N // 2 :].mean())}
            entry["transplant_bump_over_ln_2_3_5"] = [float(tau[i] / np.log(p)) for i, p in zip(idx, (2, 3, 5))]
        out["spectra"].append(entry)
        print(
            f"{kind:10s} N={N:6d} seed={seed}: nine prime powers {entry['nine_prime_powers_min_max'][0]:.2f}-{entry['nine_prime_powers_min_max'][1]:.2f}"
            f"  other integers <=21 {entry['other_integers_up_to_21_min_max'][0]:.2f}-{entry['other_integers_up_to_21_min_max'][1]:.2f} (all {entry['other_integers_all_min_max'][0]:.2f}-{entry['other_integers_all_min_max'][1]:.2f})"
            f"  clear windows median {st['clear_windows']['median']:.2f} max {st['clear_windows']['max']:.2f}  all windows p95 {st['all_windows']['p95']:.2f} p99 {st['all_windows']['p99']:.2f} max {st['all_windows']['max']:.2f}"
            f"  below ln2 {st['below_ln2_mean_0.15_to_0.5']:.3f}",
            flush=True,
        )
        if kind == "zeros":
            print("     prime powers: " + "  ".join(f"{r['n']}:{r['max_within_0.06']:.2f}@{r['position_of_max']:.3f}" for r in pp))
            print("     others:       " + "  ".join(f"{r['n']}:{r['max_within_0.06']:.2f}" for r in others))
            print("     height x m^2 n: " + "  ".join(f"{r['n']}:{r['height_over_expected']:.0f}" for r in nine) + "   area x m^2 n: " + "  ".join(f"{r['n']}:{r['area_over_expected']:.2f}" for r in nine))
        if kind == "transplant":
            print("     bumps:", entry["transplant_bumps"], entry["transplant_stretch_factor"], entry["transplant_bump_over_ln_2_3_5"])
    out["largest_difference_from_stored_exp5_peak_heights"] = worst
    print("largest difference from the stored peak heights of experiment 5:", worst)

    # ------------------------------------------------------------ peak widths with a finer tau bin (zeros)
    for kind, N, seed in have:
        if kind != "zeros":
            continue
        v = C.load(kind, N, seed)
        travel = C.TravelTime(v["meta"]["top_level"])
        tau, P, _ = local_spectrum(v["x"], v["w"], v["Vs"], v["meta"]["top_level"], v["meta"]["x_turn"], travel, tau_step=0.0025)
        Pn = P / np.nanmedian(P[(tau > 0.3) & (tau < 3.6)])
        rows = []
        for n in (2, 3, 4, 5, 7, 8, 9, 11, 13):
            h, pos = window_max(tau, Pn, np.log(n))
            near = (np.abs(tau - np.log(n)) <= 0.04) & np.isfinite(Pn)
            rows.append({"n": n, "height": h, "position_minus_ln_n": pos - np.log(n), "full_width_at_half_height": float(np.sum(Pn[near] >= 1 + 0.5 * (h - 1)) * 0.0025), "area_above_median": float(np.sum(Pn[near] - 1.0) * 0.0025)})
        out["peak_width_tau_bin_0.005"].append({"N": N, "tau_bin": 0.0025, "peaks": rows})
        print(f"zeros N={N} (tau bin 0.0025): " + "  ".join(f"{r['n']}: h {r['height']:.1f} w {r['full_width_at_half_height']:.4f} a {r['area_above_median']:.3f}" for r in rows))

    # ------------------------------------------------------------ second-order test: first-order sum and residual
    second = {}
    for kind, N, seed in have:
        if not ((kind == "zeros") or (kind == "gue" and seed == 1 and N == 20000)):
            continue
        v = C.load(kind, N, seed)
        W1 = C.first_order_cached(kind, N, seed, v).astype(float)
        top, xt = v["meta"]["top_level"], v["meta"]["x_turn"]
        travel = C.TravelTime(top)
        tau, full, _ = local_spectrum(v["x"], v["w"], v["Vs"], top, xt, travel)
        _, first, _ = local_spectrum(v["x"], W1, v["Vs"], top, xt, travel)
        _, resid, _ = local_spectrum(v["x"], v["w"] - W1, v["Vs"], top, xt, travel)
        tab = second_order_table(tau, full, first, resid)
        base = float(np.nanmedian(full[(tau > 0.3) & (tau < 3.6)]))
        second[(kind, N)] = (tau, full / base, first / base, resid / base)
        out["second_order_test"].append({"kind": kind, "N": N, "seed": seed, **tab})
        print(f"second-order test, {kind} N={N}: mean 0.15<tau<0.5 {tab['mean_0.15_to_0.5']}  median 0.76<tau<3.6 {tab['median_0.76_to_3.6']}")
        for r in tab["rows"]:
            print(f"     {r['position']:8s} tau={r['tau']:.3f}: full {r['full']:.2f}  first-order {r['first_order_sum']:.3f}  residual {r['residual']:.2f} (local background {r['residual_local_background_median']:.2f}, ratio {r['residual_over_local_background']:.1f})")
    C.dump(C.OUT5D / "peaks.json", out)

    # ------------------------------------------------------------ figure 1: spectra of zeros and controls
    for N in sorted({n for k, n, s in have if k == "zeros"}):
        kinds = [(k, s) for k, s in (("zeros", 0), ("gue", 1), ("transplant", 0)) if (k, N, s) in spectra]
        fig, axes = plt.subplots(len(kinds), 1, figsize=(6.3, 1.7 * len(kinds) + 0.75), sharex=True)
        axes = np.atleast_1d(axes)
        tau_end = min(3.75, min(spectra[(k, N, s)][0][np.isfinite(spectra[(k, N, s)][1])][-1] for k, s in kinds))
        for ax, (kind, seed), lab in zip(axes, kinds, "abc"):
            tau, Pn = spectra[(kind, N, seed)]
            ax.plot(tau, Pn, color=C.COLOR[kind], lw=0.9)
            top = np.nanmax(Pn[(tau > 0.3) & (tau < tau_end)]) * 1.18
            for n in PRIME_POWERS:
                if np.log(n) < tau_end:
                    ax.axvline(np.log(n), color=C.GRAY, lw=0.5, ls=(0, (1, 2)), zorder=0)
                    if ax is axes[0] and n not in (16, 25, 27, 31, 32, 37, 41) and n < 42:
                        ax.text(np.log(n), top * 1.02, str(n), ha="center", va="bottom", fontsize=6.5, color=C.TEXT_2)
            ax.set_ylim(0, top)
            ax.set_xlim(0, tau_end)
            ax.grid(axis="x", visible=False)
            ax.set_title(f"({lab}) {C.NAME[kind]}", loc="left", fontsize=9, pad=3)
            ax.set_ylabel("power / median")
        axes[-1].set_xlabel(r"travel time $\tau$")
        fig.tight_layout()
        fig.savefig(C.OUT5D / f"fig_travel_time_spectrum_N{N}.png")
        plt.close(fig)

    # ------------------------------------------------------------ figure 2: first-order sum and residual
    for (kind, N), (tau, full, first, resid) in second.items():
        if kind != "zeros":
            continue
        fig, ax = plt.subplots(figsize=(6.3, 3.4))
        ax.plot(tau, full, color=C.BLUE, lw=1.2, label="fluctuating part $W$")
        ax.plot(tau, first, color=C.ORANGE, lw=0.9, ls=(0, (4, 1.5)), label="first-order sum, Eq. (4)")
        ax.plot(tau, resid, color=C.AQUA, lw=0.9, label="residual $W-W^{(1)}$")
        ax.set_yscale("log")
        ax.set_xlim(0, 2.6)
        ax.set_ylim(3e-4, 30)
        for label, t0 in SECOND_ORDER[:9]:
            ax.axvline(t0, color=C.GRAY, lw=0.5, ls=(0, (1, 2)), zorder=0)
        for n in (2, 3, 4, 5, 7, 8, 9, 11, 13):
            ax.text(np.log(n), 32, str(n), ha="center", va="bottom", fontsize=6.5, color=C.TEXT_2)
        ax.grid(axis="x", visible=False)
        ax.set_xlabel(r"travel time $\tau$")
        ax.set_ylabel("power / median of the full spectrum")
        C.legend_below(ax, ncol=3, y=-0.2)
        fig.tight_layout()
        fig.savefig(C.OUT5D / f"fig_first_order_and_residual_N{N}.png")
        plt.close(fig)


if __name__ == "__main__":
    main()
