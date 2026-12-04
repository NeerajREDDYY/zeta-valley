"""Experiment 6e (dig B): does the one-curve law also hold for other L-functions?

Experiment 6c: for zeta, the error of "zeros from primes up to X" follows one curve in
u = ln X / ln(t / 2 pi), and the curve is predicted by random-matrix levels with no fitted number.
If the explanation is right, the same curve must appear for Dirichlet L-functions, with

    u = ln X / ln(q t / 2 pi)        (q = modulus of the character)

because the mean gap between zeros at height t is 2 pi / ln(q t / 2 pi).

Zeros of L(s, chi) for the real characters mod 3, 4, 5 up to t = 790 come from experiment 4
(results/exp4/zeros). They are estimated here from primes only:

    theta_chi(t) / pi  -  (1/pi) sum_{n <= X} chi(n) Lambda(n) sin(t ln n) / (sqrt(n) ln n)  =  n - 1/2

with theta_chi(t) = (t/2) ln(q/pi) + Im ln Gamma((1/2 + a + i t)/2), a = 0 (even) or 1 (odd).
Zeta in the same range of heights (zeros 31 to 483) is run through the same code as a check.

    PYTHONPATH=src .venv/bin/python experiments/exp6e_other_lfunctions.py

Outputs: results/exp6/other_lfunctions.json, results/exp6/fig7_other_lfunctions.png
"""

from __future__ import annotations

import json

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from numba import njit, prange
from scipy.special import loggamma

from zv import RESULTS
from zv import primesum as ps
from zv import zeros as zz

OUT = RESULTS / "exp6"
CUTS = [2, 3, 5, 7, 11, 13, 20, 30, 50, 100, 200, 500, 1000, 3000, 10**4, 3 * 10**4, 10**5, 3 * 10**5, 10**6]
U_EDGES = np.array([0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0, 1.15, 1.3, 1.5, 1.75, 2.0, 2.3, 2.6, 3.0])
SKIP = 30  # the lowest zeros are left out (the gap changes fast there)
STEP = 0.004
FAMILIES = {
    "zeta": {"q": 1, "a": 0, "values": [1], "pole": 1},
    "chi3": {"q": 3, "a": 1, "values": [1, -1, 0], "pole": 0},
    "chi4": {"q": 4, "a": 1, "values": [1, 0, -1, 0], "pole": 0},
    "chi5": {"q": 5, "a": 0, "values": [1, -1, -1, 1, 0], "pole": 0},
}


def theta(t, q, a):
    t = np.asarray(t, dtype=float)
    return 0.5 * t * np.log(q / np.pi) + np.imag(loggamma(0.5 * (0.5 + a + 1j * t)))


@njit(cache=True, parallel=True)
def partial_sums(t, log_n, coef, cut_index):
    out = np.zeros((cut_index.shape[0], t.shape[0]))
    for i in prange(t.shape[0]):
        acc = 0.0
        c = 0
        while c < cut_index.shape[0] and cut_index[c] == 0:  # cut-offs below the first term: empty sum
            c += 1
        for j in range(log_n.shape[0]):
            acc += coef[j] * np.sin(t[i] * log_n[j])
            while c < cut_index.shape[0] and cut_index[c] == j + 1:
                out[c, i] = acc
                c += 1
    return out


def run(name, spec, zero):
    q, a, values, pole = spec["q"], spec["a"], np.array(spec["values"]), spec["pole"]
    n, p, m = ps.prime_power_terms(max(CUTS))
    chi = values[(n - 1) % len(values)].astype(float)
    keep = chi != 0
    n, p, chi = n[keep], p[keep], chi[keep]
    log_n = np.log(n.astype(float))
    coef = -(1 / np.pi) * chi * np.log(p.astype(float)) / (np.sqrt(n.astype(float)) * log_n)
    cut_index = np.searchsorted(n, CUTS, side="right").astype(np.int64)
    t = np.arange(zero[SKIP] - 3.0, zero[-1] + 3.0, STEP)
    smooth = theta(t, q, a) / np.pi + pole
    sums = partial_sums(t, log_n, coef, cut_index)
    index = np.arange(1, len(zero) + 1)
    gap = 2 * np.pi / np.log(q * zero / (2 * np.pi))
    # check of the smooth count: theta(gamma_n)/pi + pole should be n - 1/2 on average
    offset = float(np.mean(theta(zero[SKIP:], q, a) / np.pi + pole - (index[SKIP:] - 0.5)))
    rows = []  # (u, error in gaps) for every zero and every cut-off
    baseline = []
    for c in range(-1, len(CUTS)):
        count = smooth + (sums[c] if c >= 0 else 0.0)
        for i in range(SKIP, len(zero)):
            lo = np.searchsorted(t, zero[i] - 1.5 * gap[i])
            hi = np.searchsorted(t, zero[i] + 1.5 * gap[i])
            seg = count[lo:hi] - (index[i] - 0.5)
            cross = np.nonzero((seg[:-1] < 0) & (seg[1:] >= 0))[0]
            if len(cross) == 0:
                continue
            j = cross[len(cross) // 2]
            pos = t[lo + j] + STEP * (-seg[j]) / (seg[j + 1] - seg[j])
            e = (pos - zero[i]) / gap[i]
            if c < 0:
                baseline.append(e)
            else:
                rows.append((np.log(CUTS[c]) / np.log(q * zero[i] / (2 * np.pi)), e, CUTS[c]))
    rows = np.array(rows)
    centres, rms, counts = [], [], []
    for lo, hi in zip(U_EDGES[:-1], U_EDGES[1:]):
        sel = (rows[:, 0] >= lo) & (rows[:, 0] < hi)
        if sel.sum() < 150:
            continue
        centres.append(float(np.exp(np.mean(np.log(rows[sel, 0])))))
        rms.append(float(np.sqrt(np.mean(rows[sel, 1] ** 2))))
        counts.append(int(sel.sum()))
    return {
        "zeros_used": int(len(zero) - SKIP), "height_range": [float(zero[SKIP]), float(zero[-1])],
        "smooth_count_offset": offset, "baseline_rms": float(np.sqrt(np.mean(np.square(baseline)))),
        "u": centres, "rms_error": rms, "points": counts,
    }


def main():
    curve = json.loads((OUT / "universal_curve.json").read_text())
    u_rm, e_rm = np.array(curve["u"]), np.array(curve["random_matrix"]["rms_error"])
    result = {"random_matrix": {"u": u_rm.tolist(), "rms_error": e_rm.tolist()}, "families": {}}
    for name, spec in FAMILIES.items():
        if name == "zeta":
            zero = zz.load_zeros(600)
            zero = zero[zero < 790.3137]
        else:
            zero = np.array(json.loads((RESULTS / "exp4" / "zeros" / f"{name}.json").read_text())["online"])
        r = run(name, spec, zero)
        r["random_matrix_at_u"] = [float(np.exp(np.interp(np.log(u), np.log(u_rm), np.log(e_rm)))) for u in r["u"]]
        r["ratio_to_random_matrix"] = [m / p for m, p in zip(r["rms_error"], r["random_matrix_at_u"])]
        result["families"][name] = r
        print(f"{name}: zeros used {r['zeros_used']}, heights {r['height_range'][0]:.0f}-{r['height_range'][1]:.0f}, "
              f"smooth count offset {r['smooth_count_offset']:+.4f}, error without primes {r['baseline_rms']:.3f} gaps", flush=True)
        for u, m, p, k in zip(r["u"], r["rms_error"], r["random_matrix_at_u"], r["points"]):
            print(f"   u = {u:.2f}: measured {m:.4f}   random matrices {p:.4f}   ratio {m / p:.2f}   ({k} points)", flush=True)
    (OUT / "other_lfunctions.json").write_text(json.dumps(result, indent=1))

    SURFACE, TEXT, TEXT_2, GRID = "#ffffff", "#191919", "#666666", "#e6e6e6"
    colors = {"zeta": "#257de0", "chi3": "#f47230", "chi4": "#00b894", "chi5": "#8a63d2"}
    labels = {"zeta": "zeta", "chi3": "character mod 3", "chi4": "character mod 4", "chi5": "character mod 5"}
    markers = {"zeta": "o", "chi3": "s", "chi4": "^", "chi5": "D"}
    plt.rcParams.update(
        {
            "figure.facecolor": SURFACE, "axes.facecolor": SURFACE, "savefig.facecolor": SURFACE,
            "font.family": "sans-serif", "font.sans-serif": ["Helvetica Neue", "Helvetica", "Arial", "DejaVu Sans"],
            "font.size": 11, "text.color": TEXT, "axes.labelcolor": TEXT_2, "axes.edgecolor": GRID,
            "xtick.color": TEXT_2, "ytick.color": TEXT_2, "xtick.major.size": 0, "ytick.major.size": 0,
            "xtick.minor.size": 0, "ytick.minor.size": 0, "axes.grid": True, "grid.color": GRID, "grid.linewidth": 1,
            "axes.spines.top": False, "axes.spines.right": False, "axes.spines.left": False,
            "legend.frameon": False, "legend.fontsize": 10, "axes.axisbelow": True,
        }
    )
    fig, ax = plt.subplots(figsize=(9.6, 5.6))
    sel = (u_rm >= 0.2) & (u_rm <= 3.0)
    ax.plot(u_rm[sel], e_rm[sel], color=TEXT_2, lw=2, label="random-matrix prediction (no fitted number)", zorder=2)
    for name, r in result["families"].items():
        ax.plot(r["u"], r["rms_error"], markers[name], ms=6.5, color=colors[name], mec=SURFACE, mew=1, label=labels[name], zorder=3)
    ax.set_yscale("log")
    ax.set_xlabel("u = ln(largest prime used) / ln(q × height / 2π)")
    ax.set_ylabel("typical error, fraction of the gap")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.15), ncol=3)
    ax.set_title("The same curve for other L-functions", loc="left", fontsize=13, fontweight="bold", color=TEXT, pad=24)
    ax.text(0, 1.03, "Error of zeros estimated from primes only: zeta and three Dirichlet L-functions, all zeros between heights 65 and 790 (zeta: from 104)", transform=ax.transAxes, fontsize=10, color=TEXT_2, va="bottom")
    fig.tight_layout()
    fig.savefig(OUT / "fig7_other_lfunctions.png", dpi=160)
    plt.close(fig)


if __name__ == "__main__":
    main()
