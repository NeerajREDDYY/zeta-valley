"""Experiment 5, part C: where do the primes sit inside the valley?

First-order picture (checked in part B): the wiggle is a sum of one wave per
level, wiggle(x) = sum_n 2 * shift_n * sin(theta_n(x)), where theta_n(x) is the
phase collected between x and the turning point of level n. At position x a
ripple of wavenumber q belongs to the level with energy E = V(x) + q^2/4, and
the phase changes from level to level at the rate

    tau(x, E) = d theta / dE = integral from x to the turning point of dx / sqrt(E - V).

So a short-window Fourier transform of the wiggle at (x, q) reads the Fourier
transform of the level shifts at "frequency" tau(x, E). For zeta zeros the
level shifts oscillate with frequencies ln(p^m) (the primes). Prediction: the
local spectrum of the valley is bright on the curves tau(x, V(x) + q^2/4) = ln(p^m)
and dark between them; below ln 2 it is dark. A random-matrix spectrum has no
such lines.

    PYTHONPATH=src .venv/bin/python experiments/exp5c_prime_ridges.py [N]

Uses the large valleys of experiment 7. Outputs go to results/exp5/.
"""

from __future__ import annotations

import json
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from zv import RESULTS, smooth

OUT = RESULTS / "exp5"
SRC = RESULTS / "exp7"
SURFACE, TEXT, TEXT_2, GRID = "#ffffff", "#191919", "#666666", "#e6e6e6"
COLOR = {"zeros": "#257de0", "gue": "#f47230", "transplant": "#00b894", "picket": "#8a8a8a"}
NAME = {"zeros": "Zeta zeros", "gue": "Random-matrix levels (no primes)", "transplant": "Zeros 50,001+ moved down", "picket": "Evenly spaced levels"}
WINDOW = 2.0  # width in x of each short window
TAU_MAX = 4.2
TAU_STEP = 0.01

plt.rcParams.update(
    {
        "figure.facecolor": SURFACE,
        "axes.facecolor": SURFACE,
        "savefig.facecolor": SURFACE,
        "font.family": "sans-serif",
        "font.sans-serif": ["Helvetica Neue", "Helvetica", "Arial", "DejaVu Sans"],
        "font.size": 11,
        "text.color": TEXT,
        "axes.labelcolor": TEXT_2,
        "axes.edgecolor": GRID,
        "xtick.color": TEXT_2,
        "ytick.color": TEXT_2,
        "xtick.major.size": 0,
        "ytick.major.size": 0,
        "axes.grid": True,
        "grid.color": GRID,
        "grid.linewidth": 1,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.spines.left": False,
        "lines.linewidth": 2,
        "legend.frameon": False,
        "legend.fontsize": 9,
        "axes.axisbelow": True,
    }
)


def title(ax, main, sub=None):
    ax.set_title(main, loc="left", fontsize=13, fontweight="bold", color=TEXT, pad=22 if sub else 10)
    if sub:
        ax.text(0, 1.03, sub, transform=ax.transAxes, fontsize=10, color=TEXT_2, va="bottom")


class TravelTime:
    """tau(x, E) for the smooth valley, from the closed form of x(V)."""

    def __init__(self, top: float):
        a = np.linspace(0.05, np.sqrt(top - smooth.V0_LITERATURE) + 1.0, 400_000)  # a = sqrt(V - V0)
        self.V = smooth.V0_LITERATURE + a * a
        xs = smooth.x_of_V(self.V)
        self.dxdV = np.gradient(xs, self.V)
        nodes, weights = np.polynomial.legendre.leggauss(48)
        self.phi = 0.25 * np.pi * (nodes + 1.0)
        self.wphi = 0.25 * np.pi * weights

    def tau(self, V_here: float, q: np.ndarray) -> np.ndarray:
        # tau = q * integral_0^{pi/2} x'(V_here + (q^2/4) cos^2 phi) cos phi dphi
        V = V_here + 0.25 * q[:, None] ** 2 * np.cos(self.phi)[None, :] ** 2
        return q * np.sum(np.interp(V, self.V, self.dxdV) * (np.cos(self.phi) * self.wphi)[None, :], axis=1)


def local_spectrum(kind: str, N: int, seed: int):
    d = np.load(SRC / f"valley_{kind}_{N}_{seed}.npz")
    meta = json.loads(str(d["meta"]))
    x, w, Vs = d["x"], d["V"] - d["V_smooth"], d["V_smooth"]
    top, xt = meta["top_level"], meta["x_turn"]
    dx = x[1] - x[0]
    n_win = int(round(WINDOW / dx))
    hann = np.hanning(n_win)
    q = 2 * np.pi * np.fft.rfftfreq(n_win, dx)
    travel = TravelTime(top)
    tau_edges = np.arange(0.0, TAU_MAX + TAU_STEP, TAU_STEP)
    power = np.zeros(len(tau_edges) - 1)
    count = np.zeros(len(tau_edges) - 1)
    centres, rows = [], []
    start = int(np.searchsorted(x, 0.08 * xt))
    stop = int(np.searchsorted(x, 0.85 * xt)) - n_win
    for i0 in range(start, stop, n_win // 2):
        seg = w[i0 : i0 + n_win]
        Y = np.abs(np.fft.rfft((seg - seg.mean()) * hann)) ** 2 / np.sum(hann**2)
        V_here = float(Vs[i0 + n_win // 2])
        ok = (q > 0) & (V_here + 0.25 * q * q < 0.97 * top)  # stay below the top level
        t = travel.tau(V_here, q[ok])
        idx = np.floor(t / TAU_STEP).astype(int)
        inside = idx < len(power)
        np.add.at(power, idx[inside], Y[ok][inside])
        np.add.at(count, idx[inside], 1)
        # one row of the picture: power against tau at this position
        tau_mid = 0.5 * (tau_edges[1:] + tau_edges[:-1])
        rows.append(np.interp(tau_mid, t, Y[ok], left=np.nan, right=np.nan))  # t grows with q
        centres.append(float(x[i0 + n_win // 2]))
    tau = 0.5 * (tau_edges[1:] + tau_edges[:-1])
    spectrum = power / np.maximum(count, 1)
    spectrum[count < 0.5 * np.median(count[count > 0])] = np.nan  # too few cells: the end of the range that the valley covers
    return tau, spectrum, np.array(centres), np.array(rows), meta


def prime_powers(limit: int):
    out = []
    for n in range(2, limit + 1):
        m = n
        p = next(d for d in range(2, n + 1) if n % d == 0)
        k = 0
        while m % p == 0:
            m //= p
            k += 1
        if m == 1:
            out.append((n, p, k))
    return out


def main():
    N = int(sys.argv[1]) if len(sys.argv) > 1 else 10000
    OUT.mkdir(parents=True, exist_ok=True)
    kinds = [(k, s) for k, s in (("zeros", 0), ("gue", 1), ("transplant", 0)) if (SRC / f"valley_{k}_{N}_{s}.npz").exists()]
    spectra = {}
    for kind, seed in kinds:
        spectra[kind] = local_spectrum(kind, N, seed)
        print(kind, "windows:", len(spectra[kind][2]), flush=True)

    # --------------------------------------------- numbers: contrast at prime powers
    summary = {"N": N, "window_width": WINDOW, "kinds": {}}
    pp = prime_powers(40)
    not_pp = [n for n in range(6, 40) if n not in {a for a, _, _ in pp}]
    for kind, (tau, P, centres, rows, meta) in spectra.items():
        base = np.nanmedian(P[(tau > 0.3) & (tau < 3.6)])
        entry = {"median_power": float(base), "power_below_ln2": float(np.nanmean(P[(tau > 0.15) & (tau < 0.5)]) / base), "prime_powers": [], "other_integers": []}
        for n, p, k in pp:
            t0 = np.log(n)
            near = (np.abs(tau - t0) <= 0.06) & np.isfinite(P)
            if not near.any():
                continue
            peak = tau[near][np.argmax(P[near])]
            entry["prime_powers"].append({"n": n, "ln_n": float(t0), "power_over_median": float(P[near].max() / base), "peak_position": float(peak), "expected_relative_strength": float(np.log(p) ** 2 / n)})
        for n in not_pp:
            near = (np.abs(tau - np.log(n)) <= 0.03) & np.isfinite(P)
            if not near.any():
                continue
            entry["other_integers"].append({"n": n, "power_over_median": float(P[near].mean() / base)})
        summary["kinds"][kind] = entry
    (OUT / f"prime_ridges_N{N}.json").write_text(json.dumps(summary, indent=2))

    # --------------------------------------------- figure 1: spectrum against tau
    fig, axes = plt.subplots(len(kinds), 1, figsize=(12, 2.6 * len(kinds) + 1.0), sharex=True)
    axes = np.atleast_1d(axes)
    for ax, (kind, seed) in zip(axes, kinds):
        tau, P, *_ = spectra[kind]
        base = np.nanmedian(P[(tau > 0.3) & (tau < 3.6)])
        ax.plot(tau, P / base, color=COLOR[kind], lw=1.5)
        top = np.nanmax(P[(tau > 0.3)] / base) * 1.15
        tau_end = tau[np.isfinite(P)][-1]
        for n, p, k in pp:
            ax.axvline(np.log(n), color=TEXT_2, lw=0.8, ls=(0, (2, 3)), zorder=0)
            if ax is axes[0] and n not in (16, 25, 27, 32) and np.log(n) < min(3.75, tau_end):
                ax.text(np.log(n), top * 1.02, str(n), ha="center", va="bottom", fontsize=8, color=TEXT_2)
        ax.set_ylim(0, top)
        ax.set_xlim(0, min(3.75, tau_end))
        ax.grid(axis="x", visible=False)
        ax.text(0.005, 0.9, NAME[kind], transform=ax.transAxes, ha="left", va="top", fontsize=11, fontweight="bold", color=TEXT)
        ax.set_ylabel("ripple strength\n(median = 1)")
    axes[-1].set_xlabel("travel time tau read from the valley (a prime power p^m should appear at tau = ln p^m)")
    fig.suptitle(f"Primes read from the shape of the valley alone (N = {N:,} levels)", x=0.01, y=0.985, ha="left", fontsize=14, fontweight="bold")
    fig.text(0.01, 0.985 - 0.33 / fig.get_figheight() - 0.02, "Dotted lines mark ln 2, ln 3, ln 4, ln 5, ln 7, ... (the prime powers, labelled on top)", fontsize=10, color=TEXT_2, va="top")
    fig.tight_layout(rect=(0, 0, 1, 1 - 0.75 / fig.get_figheight()))
    fig.savefig(OUT / f"fig_prime_ridges_N{N}.png", dpi=160)
    plt.close(fig)

    # --------------------------------------------- figure 2: the picture over position and tau
    fig, axes = plt.subplots(1, len(kinds), figsize=(6 * len(kinds), 5.2), sharey=True)
    axes = np.atleast_1d(axes)
    for ax, (kind, seed) in zip(axes, kinds):
        tau, P, centres, rows, meta = spectra[kind]
        base = np.nanmedian(P[(tau > 0.3) & (tau < 3.6)])
        img = np.log10(np.clip(rows / base, 1e-3, None))
        mesh = ax.pcolormesh(tau, centres, img, cmap="Blues", vmin=-1.5, vmax=1.2, shading="auto", rasterized=True)
        ax.set_xlim(0, 2.6)
        ax.set_ylim(centres[0], centres[-1])
        ax.grid(False)
        ax.set_xticks([np.log(n) for n in (2, 3, 4, 5, 7, 8, 9, 11, 13)], [f"ln {n}" for n in (2, 3, 4, 5, 7, 8, 9, 11, 13)], fontsize=8)
        ax.set_xlabel("travel time tau")
        ax.set_title(NAME[kind], loc="left", fontsize=12, fontweight="bold", color=TEXT)
    axes[0].set_ylabel("position x in the valley")
    cb = fig.colorbar(mesh, ax=list(axes), fraction=0.025, pad=0.02)
    cb.set_label("ripple strength (log10, median = 0)", color=TEXT_2)
    cb.outline.set_visible(False)
    fig.suptitle("Local ripple strength across the valley: vertical stripes are prime powers", x=0.01, y=1.02, ha="left", fontsize=14, fontweight="bold")
    fig.savefig(OUT / f"fig_prime_map_N{N}.png", dpi=150, bbox_inches="tight")
    plt.close(fig)

    for kind, entry in summary["kinds"].items():
        print(kind, "median", f"{entry['median_power']:.3g}", "below ln2:", f"{entry['power_below_ln2']:.3f}")
        print("   prime powers:", "  ".join(f"{r['n']}:{r['power_over_median']:.1f}@{r['peak_position']:.3f}" for r in entry["prime_powers"][:14]))
        print("   others:      ", "  ".join(f"{r['n']}:{r['power_over_median']:.1f}" for r in entry["other_integers"][:12]))


if __name__ == "__main__":
    main()
