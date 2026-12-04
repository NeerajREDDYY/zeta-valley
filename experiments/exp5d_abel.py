"""Experiment 5d, part 2: why the simple (classical, Abel-inversion) picture of the primes in the potential fails.

Simple picture. The Abel inversion that gives the smooth potential from the smooth count is linear:
x(V) = integral_{V0}^{V} N'(E) / sqrt(V - E) dE. Applied to one term of the fluctuating count,
-(1/pi) sin(E ln p) / sqrt(p), it gives a displacement of the wall of the potential

    dx_p(V) ~ -sqrt(ln p / (pi p)) cos(V ln p - pi/4)        (V large),

so one would expect W(x) * dx/dV, as a function of V, to oscillate with "frequency" ln p, and its
Fourier transform against V,

    F(s) = integral W(x) exp(-i s V_s(x)) dx ,

to have peaks at s = ln p^m. This script

  A. checks the displacement amplitude sqrt(ln p / (pi p)) by doing the Abel integral numerically,
     and compares it with the finest wavelength of the fluctuating part, pi / sqrt(E_N);
  B. computes |F(s)|^2 for the stored potentials of the zeros and reports where the peak near ln 2
     really is and how strong the spectrum is at ln 3, ln 5 (maximum within +-0.02), in units of the
     median over 0.3 < s < 2.5.

    PYTHONPATH=src:experiments .venv/bin/python experiments/exp5d_abel.py

Output: results/exp5d/abel.json
"""

from __future__ import annotations

import numpy as np
from numba import njit, prange

import exp7b_common as C
from zv import smooth


@njit(cache=True, parallel=True)
def transform(w, V, dx, s):
    out = np.empty(s.shape[0])
    for j in prange(s.shape[0]):
        re = 0.0
        im = 0.0
        for i in range(w.shape[0]):
            ph = s[j] * V[i]
            re += w[i] * np.cos(ph)
            im -= w[i] * np.sin(ph)
        out[j] = (re * re + im * im) * dx * dx
    return out


def displacement_amplitude(p, V_lo=400.0, V_hi=440.0):
    """Largest |dx_p(V)| on V_lo..V_hi from the Abel integral (substitution E = V - u^2)."""
    V0 = smooth.V0_LITERATURE
    best = 0.0
    for V in np.linspace(V_lo, V_hi, 400):
        u = np.linspace(0.0, np.sqrt(V - V0), 200_001)
        f = 2.0 * np.cos((V - u * u) * np.log(p))
        best = max(best, abs(-(np.log(p) / (np.pi * np.sqrt(p))) * np.trapezoid(f, u)))
    return best


def main():
    out = {"A_wall_displacement": [], "B_transform_against_V": []}
    for p in (2, 3, 5, 7):
        num = displacement_amplitude(p)
        out["A_wall_displacement"].append({"p": p, "amplitude_numerical": float(num), "amplitude_formula_sqrt_lnp_over_pi_p": float(np.sqrt(np.log(p) / (np.pi * p)))})
        print(f"A  p={p}: displacement of the wall {num:.4f} (formula {np.sqrt(np.log(p) / (np.pi * p)):.4f})", flush=True)

    s = np.arange(0.3, 2.5, 0.0005)
    for kind, N, seed in C.have_valleys():
        if kind != "zeros":
            continue
        v = C.load(kind, N, seed)
        xt = v["meta"]["x_turn"]
        sel = (v["x"] >= 0.08 * xt) & (v["x"] <= 0.85 * xt)
        w = v["w"][sel] - v["w"][sel].mean()
        P = transform(np.ascontiguousarray(w), np.ascontiguousarray(v["Vs"][sel]), float(v["x"][1] - v["x"][0]), s)
        base = float(np.median(P))
        row = {"N": N, "finest_wavelength": float(np.pi / np.sqrt(v["meta"]["top_level"])), "median_power": base}
        near = np.abs(s - np.log(2)) <= 0.05
        i = np.argmax(P[near])
        row["peak_near_ln2_position"] = float(s[near][i])
        row["peak_near_ln2_minus_ln2"] = float(s[near][i] - np.log(2))
        row["peak_near_ln2_over_median"] = float(P[near][i] / base)
        row["at_ln2_exactly_over_median"] = float(P[np.argmin(np.abs(s - np.log(2)))] / base)
        for n in (3, 4, 5, 7):
            near = np.abs(s - np.log(n)) <= 0.02
            row[f"max_within_0.02_of_ln{n}_over_median"] = float(P[near].max() / base)
        row["largest_peak_position"] = float(s[np.argmax(P)])
        row["largest_peak_over_median"] = float(P.max() / base)
        row["p99_over_median"] = float(np.quantile(P, 0.99) / base)
        out["B_transform_against_V"].append(row)
        print(
            f"B  N={N:6d}: finest wavelength {row['finest_wavelength']:.4f}; peak near ln 2 at {row['peak_near_ln2_position']:.4f} (ln 2 = 0.6931), height {row['peak_near_ln2_over_median']:.1f} x median;"
            f" at ln 3, 4, 5, 7: {row['max_within_0.02_of_ln3_over_median']:.1f}, {row['max_within_0.02_of_ln4_over_median']:.1f}, {row['max_within_0.02_of_ln5_over_median']:.1f}, {row['max_within_0.02_of_ln7_over_median']:.1f};"
            f" largest peak at {row['largest_peak_position']:.4f} ({row['largest_peak_over_median']:.1f}); 99th percentile {row['p99_over_median']:.1f}",
            flush=True,
        )
    C.dump(C.OUT5D / "abel.json", out)


if __name__ == "__main__":
    main()
