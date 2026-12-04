"""Experiment 8, baseline: plain frequency analysis of the zeros (no machine learning).

For each zero n the "shift" is  d_n = (n - 1/2) - smooth count at the zero.
(How far the zero sits from where the smooth formula puts it, in units of gaps.)
Theory: d(t) = (1/pi) * sum over prime powers p^m of sin(t ln p^m) / (m p^(m/2)).

This script computes the Fourier amplitude of d_n at every frequency w and
lists the peaks. It is the baseline that symbolic regression has to beat, and
it also makes the peak table used by exp8_symbolic.py.

    PYTHONPATH=src .venv/bin/python experiments/exp8_baseline.py
"""

from __future__ import annotations

import json

import numpy as np
from numba import njit, prange

from zv import RESULTS, surrogate
from zv import primesum as ps
from zv.zeros import load_zeros_float

OUT = RESULTS / "exp8"
W_MAX = 5.0
FLOOR = 0.003  # smallest amplitude counted as a peak (the weakest prime power below e^5 has 0.004)


@njit(cache=True, parallel=True)
def _amplitude(t, d, weight, w):
    out_re = np.empty(w.shape[0])
    out_im = np.empty(w.shape[0])
    total = weight.sum()
    for j in prange(w.shape[0]):
        re = 0.0
        im = 0.0
        for n in range(t.shape[0]):
            re += weight[n] * d[n] * np.cos(w[j] * t[n])
            im -= weight[n] * d[n] * np.sin(w[j] * t[n])
        out_re[j] = 2.0 * re / total
        out_im[j] = 2.0 * im / total
    return out_re + 1j * out_im


def amplitude(t, d, w):
    """Complex amplitude c(w), so that d ~ |c| sin(w t + phase) near a peak.

    A Hann taper (in t, times the local gap so that every stretch of t counts equally)
    removes the false side peaks that a sharp start and end of the data would give.
    """
    taper = np.sin(np.pi * (t - t[0]) / (t[-1] - t[0])) ** 2
    weight = taper * np.gradient(t)
    return _amplitude(t, d, weight, w)


def amplitude_staircase(t, w):
    """Amplitude of the wave of frequency w in S(t) = (number of zeros up to t) - (smooth count).

    S jumps by 1 at every zero, so its Fourier transform is the sum of exp(-i w zero) divided by i w
    (the smooth count gives nothing at these frequencies once the ends are tapered).
    Theory, exact for S: amplitude = 1 / (pi m p^(m/2)) at w = ln p^m, zero elsewhere.
    """
    taper = np.sin(np.pi * (t - t[0]) / (t[-1] - t[0])) ** 2
    c = _amplitude(t, np.ones_like(t), taper, w) * taper.sum()  # = 2 * sum taper exp(-i w t)
    area = 0.5 * (t[-1] - t[0])  # integral of the taper over t
    return c / (w * area)


def shifts(levels: np.ndarray) -> np.ndarray:
    n = np.arange(1, len(levels) + 1)
    return (n - 0.5) - ps.smooth_count(levels)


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


def classify(freq: float, resolution: float):
    """Is exp(freq) an integer, and is that integer a prime power?"""
    n = int(round(np.exp(freq)))
    if n < 2 or abs(np.log(n) - freq) > resolution:
        return None, None, None
    p = next(d for d in range(2, n + 1) if n % d == 0)
    m, r = 0, n
    while r % p == 0:
        r //= p
        m += 1
    return n, (p if r == 1 else None), (m if r == 1 else None)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    zeros = load_zeros_float(100000)
    result = {}
    cases = [(f"{kind}_first_{count}", kind, count) for kind in ("staircase", "at_zeros") for count in (1000, 10000, 100000)]
    for label, kind, count in cases:
        t = zeros[:count]
        d = shifts(t)
        span = t[-1] - t[0]
        resolution = 2 * np.pi / span
        w = np.arange(0.05, W_MAX, resolution / 4)
        c = amplitude(t, d - d.mean(), w) if kind == "at_zeros" else amplitude_staircase(t, w)
        a = np.abs(c)
        floor = max(6 * np.median(a), FLOOR)
        peaks = find_peaks(w, a, floor, 6 * resolution)  # 6 resolutions: skips the side ripples of a strong peak
        rows = []
        for freq, amp in peaks:
            n, p, m = classify(freq, 2 * resolution)
            rows.append(
                {
                    "frequency": freq,
                    "amplitude": amp,
                    "nearest_integer": n,
                    "ln_of_integer": float(np.log(n)) if n else None,
                    "prime": p,
                    "power": m,
                    "theory_amplitude": float(1 / (np.pi * m * np.sqrt(n))) if p else None,
                }
            )
        pp = [r for r in rows if r["prime"]]
        not_pp = [r for r in rows if not r["prime"]]
        expected = [n for n in range(2, int(np.exp(W_MAX)) + 1) if classify(np.log(n), 1e-9)[1] and 1 / (np.pi * classify(np.log(n), 1e-9)[2] * np.sqrt(n)) > floor]
        found = {r["nearest_integer"] for r in pp}
        result[label] = {
            "zeros": count,
            "frequency_resolution": resolution,
            "noise_floor_used": floor,
            "peaks_found": len(rows),
            "peaks_at_prime_powers": len(pp),
            "peaks_elsewhere": len(not_pp),
            "prime_powers_expected_above_floor": len(expected),
            "expected_and_found": len([n for n in expected if n in found]),
            "max_frequency_error_at_prime_powers": max(abs(r["frequency"] - r["ln_of_integer"]) for r in pp),
            "median_amplitude_ratio_to_theory": float(np.median([r["amplitude"] / r["theory_amplitude"] for r in pp])),
            "peaks": rows,
        }
        np.savez_compressed(OUT / f"spectrum_{label}.npz", w=w, amplitude=a)
        print(
            f"{label}: resolution {resolution:.2e}, {len(rows)} peaks, {len(pp)} at prime powers, {len(not_pp)} elsewhere; "
            f"expected above floor {len(expected)}, of which found {result[label]['expected_and_found']}; "
            f"max freq error {result[label]['max_frequency_error_at_prime_powers']:.2e}; amplitude/theory median {result[label]['median_amplitude_ratio_to_theory']:.3f}",
            flush=True,
        )
        print("   strongest:", "  ".join(f"{r['nearest_integer']}:{r['amplitude']:.4f}/{r['theory_amplitude']:.4f}" if r["prime"] else f"[{r['frequency']:.4f}:{r['amplitude']:.4f}]" for r in rows[:12]))

    # the same analysis on random-matrix levels (no primes): how many "peaks" does pure chance give?
    for seed in (1, 2, 3):
        t = surrogate.surrogate_levels("gue", 10000, seed)
        d = shifts(t)
        resolution = 2 * np.pi / (t[-1] - t[0])
        w = np.arange(0.05, W_MAX, resolution / 4)
        a = np.abs(amplitude_staircase(t, w))
        peaks = find_peaks(w, a, max(6 * np.median(a), FLOOR), 6 * resolution)
        result[f"gue_10000_seed{seed}"] = {"peaks_found": len(peaks), "largest_amplitude": float(a.max()), "median_amplitude": float(np.median(a)), "rms_shift": float(d.std())}
        print(f"gue seed {seed}: {len(peaks)} peaks above the floor; largest amplitude {a.max():.4f}; median {np.median(a):.5f}", flush=True)
    (OUT / "baseline.json").write_text(json.dumps(result, indent=1))


if __name__ == "__main__":
    main()
