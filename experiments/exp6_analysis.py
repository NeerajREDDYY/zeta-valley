"""Analysis and figures for experiment 6. Run after exp6_primes_benchmark.py:

    PYTHONPATH=src .venv/bin/python experiments/exp6_analysis.py
"""

from __future__ import annotations

import json

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from zv import RESULTS
from zv import primesum as ps

OUT = RESULTS / "exp6"
SURFACE, TEXT, TEXT_2, GRID = "#ffffff", "#191919", "#666666", "#e6e6e6"
RAMP = ["#84b9f3", "#6aabf1", "#519ced", "#338ced", "#257de0", "#1b64be", "#0f4a96", "#0e3d7e"]  # light to dark = low to high zeros
ORANGE = "#f47230"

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
        "xtick.minor.size": 0,
        "ytick.minor.size": 0,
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


def main():
    rows = json.loads((OUT / "benchmark.json").read_text())
    windows = []
    for r in rows:
        if r["window"] not in windows:
            windows.append(r["window"])
    summary = {"windows": []}

    def get(window, method):
        sel = [r for r in rows if r["window"] == window and r["method"] == method]
        return sorted(sel, key=lambda r: r["X"])

    primes = ps.primes_up_to(10**7)
    for w in windows:
        base = get(w, "smooth")[0]
        entry = {
            "window": w,
            "zeros": base["zeros"],
            "mean_height": base["mean_height"],
            "height_over_2pi": base["mean_height"] / (2 * np.pi),
            "baseline_rms_in_spacings": base["rms_error_in_spacings"],
        }
        for method in ("sharp", "euler", "gonek"):
            data = [r for r in get(w, method) if r["rms_error_in_spacings"] is not None]
            best = min(data, key=lambda r: r["rms_error_in_spacings"])
            at13 = next(r for r in data if r["X"] == 13)
            entry[method] = {
                "best_rms_in_spacings": best["rms_error_in_spacings"],
                "best_X": best["X"],
                "improvement_over_baseline": base["rms_error_in_spacings"] / best["rms_error_in_spacings"],
                "rms_at_X_13": at13["rms_error_in_spacings"],
                "rms_at_largest_X": data[-1]["rms_error_in_spacings"],
                "largest_X": data[-1]["X"],
                "fraction_several_solutions_at_largest_X": data[-1]["fraction_several_solutions"],
                "fraction_no_solution_at_largest_X": data[-1]["fraction_no_solution"],
            }
        # LeClair's rule for the Euler-product method: error/spacing ~ cos(t log p_N) / (pi sqrt(log N))
        pred = np.load(OUT / f"predictions_{w}.npz")
        law = []
        for r in get(w, "euler"):
            X, n_primes = r["X"], r["terms"]
            if n_primes < 10 or f"euler_{X}" not in pred:
                continue
            t_pred = pred[f"euler_{X}"]
            ok = np.isfinite(t_pred)
            gamma = pred["zero"][ok]
            err = (gamma - t_pred[ok]) / ps.mean_spacing(gamma)
            p_N = primes[n_primes - 1]
            predicted = np.cos(gamma * np.log(p_N)) / (np.pi * np.sqrt(np.log(n_primes)))
            law.append(
                {
                    "X": X,
                    "primes": int(n_primes),
                    "measured_rms": float(np.sqrt(np.mean(err**2))),
                    "rule_rms": float(1 / (np.pi * np.sqrt(2 * np.log(n_primes)))),
                    "correlation_with_rule": float(np.corrcoef(err, predicted)[0, 1]),
                    "inside_stated_range": bool(n_primes < base["mean_height"] ** 2),
                }
            )
        entry["leclair_rule"] = law
        summary["windows"].append(entry)
    # ------------------------------------------------ one curve for all heights?
    # u = ln X / ln(height / 2 pi): which power of the height the cut-off is
    collapse = []
    for e in summary["windows"]:
        log_h = np.log(e["mean_height"] / (2 * np.pi))
        for r in get(e["window"], "sharp"):
            collapse.append({"window": e["window"], "X": r["X"], "u": float(np.log(r["X"]) / log_h), "rms": r["rms_error_in_spacings"]})
    summary["collapse_sharp"] = collapse
    at_u = {}
    for target in (0.25, 0.5, 0.8, 1.0, 1.5):
        vals = {}
        for e in summary["windows"]:
            pts = sorted((c["u"], c["rms"]) for c in collapse if c["window"] == e["window"])
            us, rs = np.array([q[0] for q in pts]), np.array([q[1] for q in pts])
            if us[0] <= target <= us[-1]:
                vals[e["window"]] = float(np.exp(np.interp(target, us, np.log(rs))))
        at_u[str(target)] = vals
    summary["error_at_fixed_u"] = at_u

    # ------------------------------------------------ first 50 zeros with primes up to 13 (the CCM setting)
    pred = np.load(OUT / "predictions_1-100.npz")
    first50 = {}
    for method in ("smooth", "sharp_13", "euler_13", "gonek_13", "gonek_3"):
        err = np.abs(pred[method][:50] - pred["zero"][:50])
        first50[method] = {"error_zero_1": float(err[0]), "median_abs_error": float(np.median(err)), "max_abs_error": float(np.max(err)), "error_zero_50": float(err[49])}
    summary["first_50_zeros_absolute_error"] = first50

    # ------------------------------------------------ pole term (experiment 6b)
    pole_rows = json.loads((OUT / "pole_correction.json").read_text()) if (OUT / "pole_correction.json").exists() else []
    summary["pole_correction"] = pole_rows
    (OUT / "summary.json").write_text(json.dumps(summary, indent=2))

    # ---------------------------------------------------------- figure 3: collapse
    fig, ax = plt.subplots(figsize=(11, 5))
    for color, e in zip(RAMP, summary["windows"]):
        pts = sorted((c["u"], c["rms"]) for c in collapse if c["window"] == e["window"])
        ax.plot([q[0] for q in pts], [q[1] for q in pts], "-o", ms=4, color=color, lw=1.6, label=f"zeros {e['window']}")
    ax.axvline(2.0, color=TEXT_2, lw=1, ls=(0, (4, 3)))
    ax.text(2.03, 0.3, "cut-off = height squared", fontsize=9, color=TEXT_2, va="center")
    ax.set_yscale("log")
    ax.set_xlim(0, 3.6)
    ax.set_xlabel("u = ln(prime cut-off) / ln(height / 2π)   (cut-off as a power of the height)")
    ax.set_ylabel("typical error, fraction of the gap")
    ax.legend(loc="lower left", ncol=2, title="window of zeros", title_fontsize=9)
    title(ax, "One curve for all heights", "Sharp cut-off sum. The error depends mostly on which power of the height the cut-off is, up to the breakdown at u = 2")
    fig.tight_layout()
    fig.savefig(OUT / "fig3_collapse.png", dpi=160)
    plt.close(fig)

    # ---------------------------------------------------------- figure 4: the pole term repairs the breakdown
    if pole_rows:
        labels = [w for w in ("1-100", "101-1000", "1001-2000") if any(r["window"] == w for r in pole_rows)]
        fig, axes = plt.subplots(1, len(labels), figsize=(5 * len(labels), 4.6), sharey=True)
        for ax, w in zip(np.atleast_1d(axes), labels):
            for method, color, lab in (("sharp", ORANGE, "Prime sum alone"), ("sharp_pole", "#257de0", "Prime sum + pole term")):
                data = sorted((r["X"], r["rms_error_in_spacings"]) for r in pole_rows if r["window"] == w and r["method"] == method)
                ax.plot([q[0] for q in data], [q[1] for q in data], "-o", ms=4, color=color, label=lab)
            ax.set_xscale("log")
            ax.set_yscale("log")
            ax.set_xlabel("prime cut-off X")
            title(ax, f"Zeros {w}")
        np.atleast_1d(axes)[0].set_ylabel("typical error, fraction of the gap")
        np.atleast_1d(axes)[0].legend(loc="lower left")
        fig.suptitle("Adding the pole term removes the breakdown at large cut-offs", x=0.01, ha="left", fontsize=14, fontweight="bold")
        fig.tight_layout(rect=(0, 0, 1, 0.94))
        fig.savefig(OUT / "fig4_pole_term.png", dpi=160)
        plt.close(fig)

    # ---------------------------------------------------------- figure 1: error against cut-off, three methods
    names = {"sharp": "Sharp cut-off (prime powers up to X)", "euler": "Euler product (primes up to X)", "gonek": "Tapered (Gonek; uses primes up to X squared)"}
    fig, axes = plt.subplots(1, 3, figsize=(15, 5), sharey=True)
    for ax, method in zip(axes, ("sharp", "euler", "gonek")):
        for color, w in zip(RAMP, windows):
            data = [r for r in get(w, method) if r["rms_error_in_spacings"] is not None]
            xs = [r["X"] for r in data]
            ys = [r["rms_error_in_spacings"] for r in data]
            ax.plot(xs, ys, color=color, lw=1.8, label=f"zeros {w}")
            if w in (windows[0], windows[-1]) or method == "gonek":
                ax.annotate(w, (xs[-1], ys[-1]), xytext=(4, 0), textcoords="offset points", fontsize=8, color=TEXT_2, va="center")
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlabel("prime cut-off X")
        ax.set_xlim(1.5, 10**8.3 if method != "gonek" else 10**4.4)
        title(ax, names[method])
    axes[0].set_ylabel("typical error, as a fraction of the gap between zeros")
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", ncol=len(windows), title="window of zeros (named by the number of its first zero); light = low, dark = high", title_fontsize=9)
    fig.suptitle("Zeros estimated from primes only: error against the prime cut-off", x=0.01, ha="left", fontsize=14, fontweight="bold")
    fig.tight_layout(rect=(0, 0.1, 1, 0.95))
    fig.savefig(OUT / "fig1_error_vs_cutoff.png", dpi=150)
    plt.close(fig)

    # ---------------------------------------------------------- figure 2: best gain over the baseline
    fig, ax = plt.subplots(figsize=(11, 4.6))
    pos = np.arange(len(windows))
    base = [e["baseline_rms_in_spacings"] for e in summary["windows"]]
    best = [min(e[m]["best_rms_in_spacings"] for m in ("sharp", "euler", "gonek")) for e in summary["windows"]]
    ax.bar(pos - 0.2, base, width=0.38, color=ORANGE, label="No primes (smooth formula)")
    ax.bar(pos + 0.2, best, width=0.38, color="#257de0", label="Best primes-only estimate (any method, any cut-off tested)")
    for p, b in zip(pos, best):
        ax.text(p + 0.2, b, f"{b:.3f}", ha="center", va="bottom", fontsize=9, color=TEXT)
    for p, b in zip(pos, base):
        ax.text(p - 0.2, b, f"{b:.3f}", ha="center", va="bottom", fontsize=9, color=TEXT)
    ax.set_xticks(pos, windows)
    ax.grid(axis="x", visible=False)
    ax.set_xlabel("window of zeros (number of the first zero)")
    ax.set_ylabel("typical error, fraction of the gap")
    ax.legend(loc="upper left")
    ax.set_ylim(0, max(base) * 1.35)
    title(ax, "How much the primes help, by height", "Root-mean-square error of each zero, in units of the average gap between zeros at that height")
    fig.tight_layout()
    fig.savefig(OUT / "fig2_gain_by_height.png", dpi=160)
    plt.close(fig)
    print(json.dumps({k: summary[k] for k in ("error_at_fixed_u", "first_50_zeros_absolute_error")}, indent=1))


if __name__ == "__main__":
    main()
