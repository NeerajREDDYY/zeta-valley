"""Experiment 24, part 2 (phase 2, dig 1): one curve for the bump, for the error of every zero,
and for the place where the method ends.

Claim to test. With x = t / (4 pi c) and

    g(x) = 2 pi ( x arcsin x + sqrt(1 - x^2) - 1 )  =  pi x^2 + (pi/12) x^4 + (pi/40) x^6 + ...

(a) the transform of the Connes ground state at cut-off c is Riemann's Xi(t) times exp(c g(x)),
    up to a factor that does not grow with c;
(b) the zero of the transform that belongs to the zeta zero gamma is off by
        K * eps_c * exp(-2 c g(gamma / 4 pi c)) / (gamma * Xi'(gamma)^2),   K about 0.35,
    where eps_c is the lowest eigenvalue;
(c) g(1) = pi^2 - 2 pi, and this is exactly what makes the error reach the size of the spacing
    of the zeros at height 4 pi c, for every c.

g comes from a two-line saddle-point (WKB) estimate for the Mellin transform of a prolate
function; see FINDINGS.md, experiment 24. Here it is only tested.

Input: results/exp19/runs (ground states, 60 digits) and results/exp24/runs (errors of all zeros).
    PYTHONPATH=src ./.venv/bin/python experiments/exp24_analysis.py
"""
from __future__ import annotations

import json
import math

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import mpmath as mp
import numpy as np

from zv import RESULTS

OUT = RESULTS / "exp24"
SURFACE, TEXT, TEXT_2, GRID = "#ffffff", "#191919", "#666666", "#e6e6e6"
COLORS = {5: "#9aa0a6", 8: "#666666", 13: "#257de0", 20: "#00b894", 30: "#f47230", 40: "#8e5bd0", 50: "#d6336c"}
GROUND = {13: 480, 20: 480, 30: 560, 40: 800, 50: 1040}          # exp19 files
ERRORS = {5: 240, 8: 240, 13: 240, 20: 240, 30: 280, 40: 400, 50: 520}   # exp24 files
mp.mp.dps = 60


def g_closed(x):
    x = np.asarray(x, dtype=float)
    return 2 * math.pi * (x * np.arcsin(x) + np.sqrt(1 - x * x) - 1)


def ln_xi(t):
    s = mp.mpc(0.5, t)
    return mp.log(abs(s * (s - 1) / 2 * mp.pi ** (-s / 2) * mp.gamma(s / 2) * mp.zeta(s)))


def ln_xi_prime(gamma):
    """ln |Xi'(gamma)| at a zero: |xi'(rho)| = |rho (rho-1)/2 pi^(-rho/2) Gamma(rho/2) zeta'(rho)|."""
    rho = mp.mpc(0.5, gamma)
    return float(mp.log(abs(rho * (rho - 1) / 2)) - mp.log(mp.pi) / 4 + mp.re(mp.loggamma(rho / 2))
                 + mp.log(abs(mp.zeta(rho, derivative=1))))


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    result = {"g_at_1": float(g_closed(1.0)), "pi2_minus_2pi": math.pi ** 2 - 2 * math.pi}

    # ---------- (a) the factor of the ground state
    l0 = ln_xi(0)
    factor = {}
    for c, N in GROUND.items():
        e = json.load(open(RESULTS / "exp19" / "runs" / ("c%d_N%d.json" % (c, N))))
        L = mp.mpf(e["L"])
        xi = [mp.mpf(v) for v in e["xi"]]
        xx, lg, alt = [], [], []
        for j in range(1, len(xi)):
            t = 2 * mp.pi * j / L
            if t > 0.98 * 4 * math.pi * c:
                break
            xx.append(float(t) / (4 * math.pi * c))
            lg.append(float(mp.log(abs(xi[j] / xi[0])) - (ln_xi(t) - l0)))
            alt.append((xi[j] / xi[0] > 0) == (j % 2 == 0))
        factor[c] = (np.array(xx), np.array(lg), all(alt))
    xs = np.round(np.arange(0.1, 0.951, 0.05), 2)
    print("(a) ln G / c against the closed form g(x)")
    print("   x      closed    " + "   ".join("c=%-5d" % c for c in factor) + "  limit c->inf   limit - closed")
    rows_a = []
    for v in xs:
        vals = [float(np.interp(v, factor[c][0], factor[c][1])) for c in factor]
        cs = np.array([30, 40, 50], dtype=float)
        y = np.array([np.interp(v, factor[c][0], factor[c][1]) for c in (30, 40, 50)])
        slope, icpt = np.polyfit(cs, y, 1)
        rows_a.append({"x": float(v), "closed_form": float(g_closed(v)), "per_cutoff": {str(c): val / c for c, val in zip(factor, vals)},
                       "limit": float(slope), "remainder_h": float(icpt)})
        print("  %.2f   %.5f   " % (v, g_closed(v)) + "  ".join("%.5f" % (val / c) for c, val in zip(factor, vals))
              + "   %.5f      %+.5f" % (slope, slope - g_closed(v)))
    result["a_factor"] = rows_a
    result["a_signs_alternate"] = {str(c): bool(factor[c][2]) for c in factor}
    worst = max(abs(r["limit"] - r["closed_form"]) for r in rows_a if r["x"] <= 0.9)
    print("   largest |limit - closed form| for x <= 0.90: %.5f" % worst)
    result["a_worst_difference_up_to_0.9"] = worst

    # ---------- (b) the error of every zero
    err = {}
    for c, N in ERRORS.items():
        path = OUT / "runs" / ("c%d_N%d.json" % (c, N))
        if not path.exists():
            print("   (no file for c = %d yet)" % c)
            continue
        d = json.load(open(path))
        gam = [mp.mpf(v) for v in d["true_zeros"]]
        se = [mp.mpf(v) for v in d["signed_errors"]]
        g = np.array([float(v) for v in gam])
        err[c] = {"gamma": g, "sign": np.array([1 if v > 0 else -1 for v in se]),
                  "ln_err": np.array([float(mp.log(abs(v))) for v in se]),
                  "ln_xip": np.array([ln_xi_prime(v) for v in gam]),
                  "ln_eps": float(mp.log(mp.mpf(d["smallest_eigenvalue"])))}
    print("(b) error of every zero: ln|error| against ln[ eps exp(-2 c g) / (gamma Xi'^2) ]")
    rows_b = []
    for c, e in err.items():
        x = e["gamma"] / (4 * math.pi * c)
        ok = x < 1
        pred0 = e["ln_eps"] - np.log(e["gamma"][ok]) - 2 * e["ln_xip"][ok] - 2 * c * g_closed(x[ok])
        lnK = e["ln_err"][ok] - pred0
        e["x"], e["lnK"] = x, np.full(len(x), np.nan)
        e["lnK"][ok] = lnK
        low = x[ok] < 0.3
        mid = x[ok] < 0.8
        row = {"cutoff": c, "zeros_below_4pic": int(ok.sum()), "ln_error_first": float(e["ln_err"][0]),
               "ln_error_range_below_0.8": [float(e["ln_err"][ok][mid].min()), float(e["ln_err"][ok][mid].max())],
               "lnK_first_zero": float(lnK[0]), "lnK_mean_x_below_0.3": float(lnK[low].mean()) if low.any() else None,
               "lnK_min_max_x_below_0.8": [float(lnK[mid].min()), float(lnK[mid].max())],
               "all_errors_same_sign_below_4pic": bool((e["sign"][ok] == e["sign"][0]).all()), "sign": int(e["sign"][0])}
        # where the error first exceeds half the gap to the next zero
        gaps = np.diff(e["gamma"])
        big = np.where(np.exp(e["ln_err"][:-1]) > 0.5 * gaps)[0]
        row["first_error_above_half_gap_at_x"] = float(x[big[0]]) if len(big) else None
        rows_b.append(row)
        print("  c = %2d: %3d zeros below 4 pi c; ln|error| runs from %.1f to %.1f for x < 0.8; ln K = %.3f at the first zero,"
              " between %.2f and %.2f for x < 0.8; same sign: %s; error passes half a gap at x = %s" % (
                  c, row["zeros_below_4pic"], row["ln_error_range_below_0.8"][0], row["ln_error_range_below_0.8"][1],
                  row["lnK_first_zero"], row["lnK_min_max_x_below_0.8"][0], row["lnK_min_max_x_below_0.8"][1],
                  row["all_errors_same_sign_below_4pic"],
                  "%.3f" % row["first_error_above_half_gap_at_x"] if row["first_error_above_half_gap_at_x"] else "none"))
    result["b_zero_errors"] = rows_b
    print("   K = exp(ln K at the first zero): " + ", ".join("c=%d: %.3f" % (r["cutoff"], math.exp(r["lnK_first_zero"])) for r in rows_b))

    # the remainder: ln K(x) - ln K(0) against -2 h(x), h from part (a)
    hx = np.array([r["x"] for r in rows_a])
    hh = np.array([r["remainder_h"] for r in rows_a])
    print("   remainder of (b) against twice the remainder of (a), cut-off 30 and 40:")
    for c in (30, 40):
        if c in err:
            e = err[c]
            sel = np.isfinite(e["lnK"])
            line = []
            for v in (0.2, 0.4, 0.6, 0.8, 0.9):
                line.append("x=%.1f: %.2f vs %.2f" % (v, np.interp(v, e["x"][sel], e["lnK"][sel]) - e["lnK"][0], -2 * np.interp(v, hx, hh)))
            print("     c = %d: " % c + "; ".join(line))

    # ---------- (c) the end of the method
    result["c_end"] = {str(r["cutoff"]): r["first_error_above_half_gap_at_x"] for r in rows_b}
    (OUT / "summary.json").write_text(json.dumps(result, indent=1))

    # ---------- figure
    plt.rcParams.update({
        "figure.facecolor": SURFACE, "axes.facecolor": SURFACE, "savefig.facecolor": SURFACE,
        "font.family": "sans-serif", "font.size": 11, "text.color": TEXT, "axes.labelcolor": TEXT_2,
        "axes.edgecolor": GRID, "xtick.color": TEXT_2, "ytick.color": TEXT_2, "xtick.major.size": 0,
        "ytick.major.size": 0, "axes.spines.top": False, "axes.spines.right": False,
    })
    fig, ax = plt.subplots(1, 3, figsize=(17, 5))
    xg = np.linspace(0, 1, 400)
    ax[0].plot(xg, g_closed(xg), color=TEXT, lw=1.2, ls="--", label="formula g(x)")
    ax[0].plot(xg, math.pi * xg ** 2, color=TEXT_2, lw=1.0, ls=":", label="first term only, pi x^2")
    for c in (13, 30, 50):
        xx, lg, _ = factor[c]
        ax[0].plot(xx[::3], lg[::3] / c, ls="none", marker="o", ms=3.5, color=COLORS[c], label="measured, cut-off %d" % c)
    ax[0].set_xlabel("x = height / (4 pi c)")
    ax[0].set_ylabel("ln(factor) / c")
    ax[0].set_title("Shape of the lowest state against Riemann's function", loc="left", fontsize=12)
    ax[0].legend(frameon=False, fontsize=9)
    ax[0].grid(True, color=GRID, lw=0.6)

    for c in (13, 30, 50):
        if c not in err:
            continue
        e = err[c]
        sel = e["x"] < 1
        pred = (math.log(0.35) + e["ln_eps"] - np.log(e["gamma"]) - 2 * e["ln_xip"] - 2 * c * g_closed(np.minimum(e["x"], 1))) / math.log(10)
        ax[1].plot(e["x"][sel], pred[sel], color=COLORS[c], lw=1.2)
        ax[1].plot(e["x"], e["ln_err"] / math.log(10), ls="none", marker="o", ms=3, color=COLORS[c], label="cut-off %d" % c)
    ax[1].axvline(1.0, color=TEXT_2, lw=0.8, ls=":")
    ax[1].set_xlabel("x = height of the zero / (4 pi c)")
    ax[1].set_ylabel("error of the zero (power of ten)")
    ax[1].set_title("Error of every zero: measured (dots) and formula (lines)", loc="left", fontsize=12)
    ax[1].legend(frameon=False, fontsize=9)
    ax[1].grid(True, color=GRID, lw=0.6)

    for c in err:
        e = err[c]
        gaps = np.diff(e["gamma"])
        ax[2].plot(e["x"][:-1], np.exp(e["ln_err"][:-1]) / gaps, color=COLORS[c], lw=1.4, label="cut-off %d" % c)
    ax[2].axvline(1.0, color=TEXT_2, lw=0.8, ls=":")
    ax[2].axhline(0.5, color=TEXT_2, lw=0.8, ls=":")
    ax[2].set_yscale("log")
    ax[2].set_ylim(1e-6, 5)
    ax[2].set_xlim(0.5, 1.16)
    ax[2].set_xlabel("x = height of the zero / (4 pi c)")
    ax[2].set_ylabel("error / distance to the next zero")
    ax[2].set_title("The method ends at height 4 pi c", loc="left", fontsize=12)
    ax[2].legend(frameon=False, fontsize=9)
    ax[2].grid(True, color=GRID, lw=0.6)
    fig.tight_layout()
    fig.savefig(OUT / "fig1_one_curve.png", dpi=150)
    print("done")


if __name__ == "__main__":
    main()
