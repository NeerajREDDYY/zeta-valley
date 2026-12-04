"""Experiment 7b, part 4: power spectrum of the fluctuating part on a fixed interval (2 < x < 10), by N.

Each stored potential is used on its own stored grid (no interpolation), so nothing beyond the
cut-off is created by the analysis. Numbers stored:

  * the drop of the spectrum across the wavenumber q_c = 2 sqrt(E_N): mean power in 0.5-0.95 q_c
    against 1.05-1.5 q_c, the level of the second band (up to 2 q_c) and beyond it (2.1-3 q_c);
  * how well the spectra for different N agree below the smallest cut-off (band averages).

    PYTHONPATH=src:experiments .venv/bin/python experiments/exp7b_spectrum.py

Output: results/exp7b/spectrum.json, fig_spectrum.png
"""

from __future__ import annotations

import numpy as np

import exp7b_common as C

X0, X1 = 2.0, 10.0


def spectrum(v):
    x, w = v["x"], v["w"]
    sel = (x >= X0) & (x <= X1)
    y = w[sel] - w[sel].mean()
    dx = x[1] - x[0]
    hann = np.hanning(len(y))
    P = np.abs(np.fft.rfft(y * hann)) ** 2 / np.sum(hann**2) * dx / np.pi  # power per unit wavenumber
    q = 2 * np.pi * np.fft.rfftfreq(len(y), dx)
    return q, P


def band_mean(q, P, lo, hi):
    s = (q >= lo) & (q < hi)
    return float(P[s].mean()) if s.sum() >= 2 else float("nan")


def main():
    plt = C.style()
    sizes = sorted(n for k, n, s in C.have_valleys() if k == "zeros")
    spectra, rows = {}, []
    for n in sizes:
        v = C.load("zeros", n, 0)
        q, P = spectrum(v)
        spectra[n] = (q, P)
        qc = 2 * np.sqrt(v["meta"]["top_level"])
        plateau, above = band_mean(q, P, 0.5 * qc, 0.95 * qc), band_mean(q, P, 1.05 * qc, 1.5 * qc)
        second, beyond = band_mean(q, P, 1.1 * qc, 1.9 * qc), band_mean(q, P, 2.1 * qc, 3.0 * qc)
        rows.append(
            {
                "N": n,
                "cutoff_2_sqrt_E_N": float(qc),
                "nyquist_of_stored_grid": float(q[-1]),
                "mean_power_0.5_to_0.95_cutoff": plateau,
                "mean_power_1.05_to_1.5_cutoff": above,
                "drop_in_orders_of_magnitude": float(np.log10(plateau / above)),
                "mean_power_1.1_to_1.9_cutoff": second,
                "mean_power_2.1_to_3_cutoff": beyond,
                "orders_below_plateau_second_band": float(np.log10(plateau / second)),
                "orders_below_plateau_beyond_second_band": float(np.log10(plateau / beyond)),
            }
        )
        print(f"N={n:6d}: cut-off {qc:7.1f}  drop across it {rows[-1]['drop_in_orders_of_magnitude']:.2f} orders; second band {rows[-1]['orders_below_plateau_second_band']:.2f}, beyond {rows[-1]['orders_below_plateau_beyond_second_band']:.2f} orders below the plateau")

    # agreement of the spectra for different N below the smallest cut-off
    q_min = min(r["cutoff_2_sqrt_E_N"] for r in rows)
    edges = np.geomspace(2.0, 0.9 * q_min, 21)
    ref = sizes[-1]
    agree = []
    for n in sizes[:-1]:
        ratio = np.array([band_mean(*spectra[n], lo, hi) / band_mean(*spectra[ref], lo, hi) for lo, hi in zip(edges[:-1], edges[1:])])
        ratio = ratio[np.isfinite(ratio)]
        agree.append({"N": n, "reference_N": ref, "bands": int(len(ratio)), "median_abs_relative_difference": float(np.median(np.abs(ratio - 1))), "max_abs_relative_difference": float(np.max(np.abs(ratio - 1)))})
        print(f"N={n:6d} against N={ref}: band-averaged power differs by {100 * agree[-1]['median_abs_relative_difference']:.1f}% (median), {100 * agree[-1]['max_abs_relative_difference']:.1f}% (largest) in {len(ratio)} bands from q = 2 to {0.9 * q_min:.0f}")
    C.dump(C.OUT7B / "spectrum.json", {"interval": [X0, X1], "by_N": rows, "agreement_below_smallest_cutoff": agree})

    fig, ax = plt.subplots(figsize=(6.3, 3.5))
    ramp = C.RAMP[-len(sizes):] if len(sizes) <= len(C.RAMP) else C.RAMP
    for color, n in zip(ramp, sizes):
        q, P = spectra[n]
        e = np.geomspace(2.0, q[-1], 140)
        qc_, Pc_ = [], []
        for lo, hi in zip(e[:-1], e[1:]):
            s = (q >= lo) & (q < hi)
            if s.sum() >= 1:
                qc_.append(np.sqrt(lo * hi))
                Pc_.append(P[s].mean())
        ax.plot(qc_, Pc_, color=color, lw=1.1, label=f"$N={C.n_label(n)}$".replace(",", "{,}"))
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_ylim(1e-13, 30)
    ax.set_xlim(2, 5000)
    ax.set_xlabel("wavenumber $q$")
    ax.set_ylabel("power per unit wavenumber")
    C.legend_below(ax, ncol=4, y=-0.2)
    fig.tight_layout()
    fig.savefig(C.OUT7B / "fig_spectrum.png")
    plt.close(fig)


if __name__ == "__main__":
    main()
