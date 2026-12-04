"""Experiment 7b, part 3: the first-order law at large N, and the size of the fluctuating part for the controls.

First-order law (eq. 4 of the paper):  W1(x) = sum_n 2 delta_n sin(theta_n(x)).

For every stored potential (zeta zeros, random-matrix levels, transplanted zeros, evenly spaced levels)
in the central part (0.1 to 0.5 of the turning point):

  rms_W               measured size of the fluctuating part (mean removed)
  rms_first_order     size of W1, the law evaluated with the actual shifts
  share, correlation  how much of W is reproduced point by point by W1
  shortcut            sqrt(2 * sum delta_n^2): the size the law gives IF the shifts of neighbouring
                      levels are uncorrelated
  with_correlations   size from the law when the correlation between the shifts is kept:
                      <W1(x)^2> = 2 * sum_n P(f_n(x)), where P is the power spectrum of the sequence
                      delta_n and f_n(x) = tau(x, E_n) / rho(E_n) is the phase advance of the wave per
                      level at x (between 0 at the turning point and pi at the centre)

and statistics of the shifts themselves (mean offset in units of the mean spacing, rms, the part that
is "fast", lag-1 correlation). The random-matrix control has large slow fluctuations of the shifts and a
common offset from pinning its first level; both enter the shortcut but not the potential.

    PYTHONPATH=src:experiments .venv/bin/python experiments/exp7b_first_order.py

Output: results/exp7b/first_order.json, fig_size.png, first_order/W1_<kind>_<N>_<seed>.npy (cache)
"""

from __future__ import annotations

import numpy as np

import exp7b_common as C
from zv import smooth

RUNNING = 21  # levels in the running mean that defines the "slow" part of the shifts


def spectrum_of_shifts(delta):
    """Smoothed power spectrum P(f) of the sequence delta_n, f in [0, pi] per level; mean over f = mean delta^2."""
    n = len(delta)
    P = np.abs(np.fft.rfft(delta)) ** 2 / n
    width = max(5, int(round(np.sqrt(len(P)))))
    Ps = np.convolve(P, np.ones(width) / width, mode="same")
    f = 2 * np.pi * np.fft.rfftfreq(n)
    return f, Ps


def size_with_correlations(delta, E_s, x_points, Vs_points, travel):
    f, P = spectrum_of_shifts(delta)
    rho = C.density(E_s)
    ms = []
    for xp, vp in zip(x_points, Vs_points):
        inside = E_s > vp + 1e-9
        q = 2.0 * np.sqrt(E_s[inside] - vp)
        fn = travel.tau(float(vp), q) / rho[inside]
        ms.append(2.0 * np.sum(np.interp(np.clip(fn, 0, np.pi), f, P)))
    return float(np.sqrt(np.mean(ms)))


def main():
    plt = C.style()
    rows = []
    for kind, N, seed in C.have_valleys():
        v = C.load(kind, N, seed)
        E_s = C.smooth_levels(N)
        delta = v["levels"] - E_s
        unfolded = smooth.smooth_count(v["levels"]) - (np.arange(1, N + 1) - 0.5)  # shift in units of the mean spacing
        slow = np.convolve(delta, np.ones(RUNNING) / RUNNING, mode="same")
        mid = C.mid_window(v)
        w = v["w"][mid]
        row = {
            "kind": kind,
            "N": N,
            "seed": seed,
            "rms_shift": C.rms(delta),
            "mean_shift": float(delta.mean()),
            "mean_unfolded_shift": float(unfolded.mean()),
            "rms_unfolded_shift": C.rms(unfolded),
            "rms_fast_part_of_shift": C.rms((delta - slow)[RUNNING:-RUNNING]),
            "lag1_correlation_of_shifts": float(np.corrcoef(delta[:-1], delta[1:])[0, 1]) if kind != "picket" else None,
            "rms_W": float(w.std()),
            "mean_W": float(w.mean()),
            "shortcut_sqrt_2_sum_delta2": float(np.sqrt(2 * np.sum(delta**2))),
            "shortcut_mean_shift_removed": float(np.sqrt(2 * np.sum((delta - delta.mean()) ** 2))),
        }
        if kind != "picket":
            W1 = C.first_order_cached(kind, N, seed, v)
            a = W1[mid].astype(float)
            row["rms_first_order"] = float(a.std())
            row["share_of_W_reproduced"] = C.share(a, w)
            row["correlation"] = float(np.corrcoef(a, w)[0, 1])
            fixed = (v["x"] >= 2) & (v["x"] <= 10)
            row["share_2_to_10"] = C.share(W1[fixed].astype(float), v["w"][fixed])
            travel = C.TravelTime(float(E_s[-1]))
            xs = np.linspace(0.1, 0.5, 41) * v["meta"]["x_turn"]
            row["size_with_correlations"] = size_with_correlations(delta, E_s, xs, np.interp(xs, v["x"], v["Vs"]), travel)
        rows.append(row)
        print(
            f"{kind:10s} N={N:6d} seed={seed}: rms W {row['rms_W']:7.2f}  shortcut {row['shortcut_sqrt_2_sum_delta2']:7.2f}"
            + (f"  first-order sum {row['rms_first_order']:7.2f}  with correlations {row['size_with_correlations']:7.2f}  share {row['share_of_W_reproduced']:.3f}  corr {row['correlation']:.3f}  share(2<x<10) {row['share_2_to_10']:.3f}" if kind != "picket" else "")
            + f" | shift rms {row['rms_shift']:.3f} fast {row['rms_fast_part_of_shift']:.3f} mean unfolded {row['mean_unfolded_shift']:+.3f}"
            + (f" lag1 {row['lag1_correlation_of_shifts']:+.2f}" if kind != "picket" else ""),
            flush=True,
        )

    out = {"window": "0.1 to 0.5 of the turning point of the top level; rms values have the mean removed", "running_mean_levels": RUNNING, "potentials": rows}
    z = sorted((r for r in rows if r["kind"] == "zeros"), key=lambda r: r["N"])
    Nz = np.array([r["N"] for r in z], float)
    E_top = np.array([C.smooth_levels(int(n))[-1] for n in Nz])
    fit = lambda y: float(np.polyfit(np.log(Nz), np.log(y), 1)[0])  # noqa: E731
    out["growth_exponents_zeros"] = {
        "N_values": [int(n) for n in Nz],
        "measured_rms_W": fit([r["rms_W"] for r in z]),
        "first_order_sum": fit([r["rms_first_order"] for r in z]),
        "shortcut": fit([r["shortcut_sqrt_2_sum_delta2"] for r in z]),
        "model_sqrtN_over_ln_E": fit(np.sqrt(Nz) / np.log(E_top / (2 * np.pi))),
        "model_local_exponent_at_largest_N": float(0.5 - (Nz[-1] / (E_top[-1] * C.density(E_top[-1]))) / np.log(E_top[-1] / (2 * np.pi))),
        "measured_over_shortcut": [r["rms_W"] / r["shortcut_sqrt_2_sum_delta2"] for r in z],
        "measured_over_first_order_sum": [r["rms_W"] / r["rms_first_order"] for r in z],
    }
    print("growth exponents:", out["growth_exponents_zeros"])
    C.dump(C.OUT7B / "first_order.json", out)

    # ------------------------------------------------------------ figure: size against N
    from matplotlib.lines import Line2D
    from matplotlib.ticker import NullFormatter

    fig, axes = plt.subplots(1, 2, figsize=(6.3, 3.3))
    mark = {"zeros": "o", "gue": "s", "transplant": "^", "picket": "D"}
    ax = axes[0]
    for kind, seed in (("zeros", 0), ("gue", 1), ("transplant", 0), ("picket", 0)):
        r = sorted((q for q in rows if q["kind"] == kind and q["seed"] == seed), key=lambda q: q["N"])
        ax.plot([q["N"] for q in r], [q["rms_W"] for q in r], marker=mark[kind], ms=4, color=C.COLOR[kind], lw=1.2, ls=C.LINESTYLE[kind], label=C.NAME[kind])
    r2 = sorted((q for q in rows if q["kind"] == "gue" and q["seed"] == 2), key=lambda q: q["N"])
    if r2:
        ax.plot([q["N"] for q in r2], [q["rms_W"] for q in r2], marker="x", ms=5, color=C.ORANGE, lw=0, label="random-matrix levels, second seed")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("number of levels $N$")
    ax.set_ylabel(r"root-mean-square size of $W_N$")
    C.legend_below(ax, ncol=1, y=-0.24)
    C.panel_label(ax, "(a)")
    ax = axes[1]
    ax.axhline(1.0, color=C.TEXT_2, lw=0.6)
    for kind, seed in (("zeros", 0), ("gue", 1), ("transplant", 0)):
        r = sorted((q for q in rows if q["kind"] == kind and q["seed"] == seed), key=lambda q: q["N"])
        ax.plot([q["N"] for q in r], [q["shortcut_sqrt_2_sum_delta2"] / q["rms_W"] for q in r], color=C.COLOR[kind], lw=1.0, ls=(0, (1, 1.5)), marker=mark[kind], ms=3)
        ax.plot([q["N"] for q in r], [q["rms_first_order"] / q["rms_W"] for q in r], color=C.COLOR[kind], lw=1.2, marker=mark[kind], ms=4.5, mfc="white")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_yticks([0.8, 1, 2, 3, 5], ["0.8", "1", "2", "3", "5"])
    ax.yaxis.set_minor_formatter(NullFormatter())
    ax.set_xlabel("number of levels $N$")
    ax.set_ylabel("predicted size / measured size")
    handles = [Line2D([], [], color=C.TEXT_2, lw=1.2, marker="o", ms=4.5, mfc="white", label="first-order sum, Eq. (4)"), Line2D([], [], color=C.TEXT_2, lw=1.0, ls=(0, (1, 1.5)), marker="o", ms=3, label=r"$(2\sum_n\delta_n^2)^{1/2}$")]
    ax.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, -0.24), ncol=1, handlelength=2.6)
    C.panel_label(ax, "(b)")
    fig.tight_layout()
    fig.savefig(C.OUT7B / "fig_size.png")
    plt.close(fig)


if __name__ == "__main__":
    main()
