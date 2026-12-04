"""Experiment 7b, part 6: two figures redrawn from stored results, with the checks that go with them.

  1. Two potentials with the same 500 levels (experiment 1): the fluctuating part from the fit
     method and from the dressing method on a short stretch, and their difference inside the
     turning point. Numbers: size of W and of the difference in named windows, on the stored grid.
  2. Prediction test (experiment 2): error of levels N+1..N+50 for the smooth potential and for
     both fitted potentials, for every N. Numbers: the values of N for which the smallest-change
     fit is better than the smooth potential; the ratio of errors by distance beyond N.

    PYTHONPATH=src:experiments .venv/bin/python experiments/exp7b_small_figures.py

Output: results/exp7b/fig_two_methods.png, fig_prediction.png, small_figures.json
"""

from __future__ import annotations

import json

import numpy as np
from matplotlib.ticker import NullFormatter
from scipy.interpolate import CubicSpline

import exp7b_common as C
from zv import RESULTS, smooth


def main():
    plt = C.style()
    out = {}

    # ------------------------------------------------------------ 1: two methods, N = 500
    d = np.load(RESULTS / "exp1" / "valleys.npz")
    x = d["x"]
    m = len(x)
    w_fit = d["V_fit"] - d["V_smooth"]
    w_dress = d["V_dress"][:m] - d["V_smooth"]
    diff = w_fit - w_dress
    xt = float(smooth.x_of_V(d["zeros"][-1]))
    rows = []
    for lo, hi in ((0.0, 10.0), (2.0, 10.0), (10.0, 20.0), (20.0, 30.0), (0.0, xt)):
        s = (x >= lo) & (x < hi)
        rows.append({"x_from": lo, "x_to": hi, "rms_W_fit": C.rms(w_fit[s]), "std_W_fit": float(w_fit[s].std()), "rms_difference": C.rms(diff[s]), "std_difference": float(diff[s].std()), "difference_over_size": float(diff[s].std() / w_fit[s].std())})
        print(f"two methods, {lo:g} < x < {hi:.4g}: W {rows[-1]['std_W_fit']:.3f}, difference {rows[-1]['rms_difference']:.3f} (std {rows[-1]['std_difference']:.3f}) = {100 * rows[-1]['difference_over_size']:.1f}%")
    out["two_methods_N500_stored_grid"] = {"grid_step": float(x[1] - x[0]), "x_turn": xt, "rows": rows}

    fig, axes = plt.subplots(2, 1, figsize=(6.3, 4.3))
    g = np.arange(4.0, 6.0, 0.001)
    axes[0].plot(g, CubicSpline(x, w_fit)(g), color=C.BLUE, lw=1.3, label="fit method")
    axes[0].plot(g, CubicSpline(x, w_dress)(g), color=C.ORANGE, lw=1.1, ls=(0, (4, 1.5)), label="dressing method")
    axes[0].set_xlabel("position $x$")
    axes[0].set_ylabel(r"fluctuating part $W_{500}$")
    axes[0].legend(loc="upper center", bbox_to_anchor=(0.5, 1.22), ncol=2)
    C.panel_label(axes[0], "(a)")
    s = x < xt
    axes[1].plot(x[s], diff[s], color=C.BLUE, lw=0.6)
    axes[1].set_xlabel("position $x$")
    axes[1].set_ylabel("fit minus dressing")
    C.panel_label(axes[1], "(b)")
    fig.tight_layout()
    fig.savefig(C.OUT7B / "fig_two_methods.png")
    plt.close(fig)

    # ------------------------------------------------------------ 2: prediction test
    s2 = json.loads((RESULTS / "exp2" / "summary.json").read_text())
    per = s2["per_valley_size"]
    better = [r["N"] for r in per if r["rms_fit_smallest"] < r["rms_smooth"]]
    out["prediction_test"] = {
        "N_where_smallest_change_fit_is_better_than_smooth": better,
        "count": len(better),
        "of": len(per),
        "largest_gain_percent": float(max(100 * (1 - r["rms_fit_smallest"] / r["rms_smooth"]) for r in per)),
        "largest_loss_percent": float(max(100 * (r["rms_fit_smallest"] / r["rms_smooth"] - 1) for r in per)),
        "ratio_fit_over_smooth_by_distance": {r["levels_beyond_N"]: r["rms_fit_smallest"] / r["rms_smooth"] for r in s2["by_distance_beyond_N"]},
        "smoothest_change_range": [min(r["rms_fit_smoothest"] for r in per), max(r["rms_fit_smoothest"] for r in per)],
    }
    info = json.loads((RESULTS / "exp2" / "per_N.json").read_text())["per_N"]
    out["prediction_test"]["largest_fit_error_of_fitted_levels"] = float(max(max(v["fit_error_smallest"], v["fit_error_smoothest"]) for v in info.values()))
    print("prediction test:", json.dumps(out["prediction_test"]))
    C.dump(C.OUT7B / "small_figures.json", out)

    fig, ax = plt.subplots(figsize=(6.3, 3.3))
    Ns = [r["N"] for r in per]
    ax.plot(Ns, [r["rms_fit_smoothest"] for r in per], color=C.ORANGE, marker="s", ms=3.5, lw=1.0, label="fitted, smoothest change")
    ax.plot(Ns, [r["rms_fit_smallest"] for r in per], color=C.BLUE, marker="o", ms=3.5, lw=1.2, label="fitted, smallest change")
    ax.plot(Ns, [r["rms_smooth"] for r in per], color=C.GRAY, marker="D", ms=2.5, lw=1.0, ls=(0, (4, 1.5)), label=r"smooth potential $V_{\mathrm{s}}$ (no zeros used)")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_yticks([0.3, 0.5, 1.0, 2.0], ["0.3", "0.5", "1", "2"])
    ax.yaxis.set_minor_formatter(NullFormatter())
    ax.set_xlabel("number of fitted zeros $N$")
    ax.set_ylabel("rms error of levels $N{+}1$ to $N{+}50$")
    C.legend_below(ax, ncol=3, y=-0.2)
    fig.tight_layout()
    fig.savefig(C.OUT7B / "fig_prediction.png")
    plt.close(fig)


if __name__ == "__main__":
    main()
