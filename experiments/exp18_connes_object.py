"""Experiment 18: a look at the Connes operator as an "object" with a spectrum.

Question (from the project owner): is there a physical object whose spectrum is the zeta zeros?
The closest construction known today is the operator of Connes, Consani and Moscovici
(arXiv:2511.22755), which experiment 3 reproduced. This script does not search for anything
new. It draws that operator as an object, so that one can see what it is and where it stops:

  A. The starting system has equally spaced levels 2 pi j / L, L = ln(cut-off). These are the
     levels of a wave running round a ring of length L. They contain no primes.
  B. One extra term (rank one), built from the prime powers below the cut-off, changes the
     levels into the zeros of  S(z) = sum_j xi_j / (z - 2 pi j / L).  We list them next to the
     true zeros.
  C. The shape of that extra term on the ring:  xi(y) = xi_0 + 2 sum_n xi_n cos(2 pi n y / L).
  D. How many zeros does the object get right at each cut-off, and how does this number
     compare with simple counts (zeros below 2 pi c, zeros below 2 pi e c)?

    PYTHONPATH=src .venv/bin/python experiments/exp18_connes_object.py

Time: a few minutes. Outputs go to results/exp18/.
"""

from __future__ import annotations

import json
import math
from concurrent.futures import ProcessPoolExecutor

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from zv import RESULTS
from zv import ccm

OUT = RESULTS / "exp18"
CUTOFFS = [5, 8, 13, 20, 30]
N = 240
NZEROS = 200
SURFACE, TEXT, TEXT_2, GRID = "#ffffff", "#191919", "#666666", "#e6e6e6"
COLORS = ["#257de0", "#f47230", "#00b894", "#8e5bd0", "#d64f7a"]


def smooth_count(t: float) -> float:
    """Average number of zeros below height t."""
    if t <= 2 * math.pi:
        return 0.0
    x = t / (2 * math.pi)
    return x * (math.log(x) - 1) + 7 / 8


def gap(t: float) -> float:
    """Average distance between neighbouring zeros near height t."""
    return 2 * math.pi / math.log(t / (2 * math.pi))


def one_cutoff(c: int) -> dict:
    res, attempts = ccm.run_adaptive(c, N=N, prec=1024, nzeros=NZEROS, method="fast")
    with ccm.working_precision(res["prec_bits"]):
        L = float(res["L"].mid())
        xi = [float(x.mid()) for x in res["xi"]]
        levels = [float(z.mid()) for z in res["zeros"][:NZEROS]]
        true = [float(g.mid()) for g in res["true_zeros"]]
        errs = [float(e.mid()) for e in res["errors"]]
        eps = float(res["even_eigs"][0].mid()) if res.get("even_eigs") else None
    rel = [e / gap(g) for e, g in zip(errs, true)]
    good = lambda tol: next((k for k, r in enumerate(rel) if r >= tol), len(rel))
    return {
        "cutoff": c, "N": N, "prec_bits": res["prec_bits"], "L": L,
        "ring_spacing": 2 * math.pi / L, "xi": xi,
        "levels": levels, "true_zeros": true, "abs_errors": errs, "errors_in_gaps": rel,
        "zeros_right_1e-2": good(1e-2), "zeros_right_1e-6": good(1e-6),
        "zeros_below_2pi_c": smooth_count(2 * math.pi * c),
        "zeros_below_2pi_e_c": smooth_count(2 * math.pi * math.e * c),
        "smallest_eigenvalue": eps,
    }


def profile(xi, L, points=2001):
    y = np.linspace(0.0, L, points)
    n = np.arange(1, len(xi))
    val = xi[0] + 2 * (np.asarray(xi[1:])[None, :] * np.cos(2 * np.pi * n[None, :] * y[:, None] / L)).sum(1)
    return y, val


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    with ProcessPoolExecutor(len(CUTOFFS)) as pool:
        runs = list(pool.map(one_cutoff, CUTOFFS))

    plt.rcParams.update({
        "figure.facecolor": SURFACE, "axes.facecolor": SURFACE, "savefig.facecolor": SURFACE,
        "font.family": "sans-serif", "font.size": 11, "text.color": TEXT,
        "axes.labelcolor": TEXT_2, "axes.edgecolor": GRID, "xtick.color": TEXT_2,
        "ytick.color": TEXT_2, "xtick.major.size": 0, "ytick.major.size": 0,
        "axes.spines.top": False, "axes.spines.right": False,
    })
    fig, ax = plt.subplots(1, 3, figsize=(16, 4.6))

    # A/B: three rows of levels at cut-off 13
    r13 = next(r for r in runs if r["cutoff"] == 13)
    top = 62.0
    ring = np.arange(1, int(top / r13["ring_spacing"]) + 1) * r13["ring_spacing"]
    rows = [("ring alone (no primes)", ring, TEXT_2),
            ("ring + prime term", [z for z in r13["levels"] if z < top], COLORS[0]),
            ("true zeta zeros", [z for z in r13["true_zeros"] if z < top], COLORS[1])]
    for i, (name, vals, col) in enumerate(rows):
        ax[0].vlines(vals, 2 - i - 0.32, 2 - i + 0.32, color=col, lw=2)
    ax[0].set_yticks([2, 1, 0], [r[0] for r in rows])
    ax[0].set_xlim(0, top)
    ax[0].set_ylim(-0.6, 2.6)
    ax[0].set_xlabel("level (height t)")
    ax[0].set_title("Cut-off 13: the levels of the object", loc="left", fontsize=12)

    # D: error of each zero
    for r, col in zip(runs, COLORS):
        k = np.arange(1, len(r["errors_in_gaps"]) + 1)
        ax[1].semilogy(k, r["errors_in_gaps"], color=col, lw=2, label="cut-off %d" % r["cutoff"])
    ax[1].axhline(1e-2, color=GRID, lw=1)
    ax[1].set_xlabel("zero number")
    ax[1].set_ylabel("error (fraction of the average gap)")
    ax[1].set_title("How many zeros each cut-off gets right", loc="left", fontsize=12)
    ax[1].legend(frameon=False)
    ax[1].grid(True, color=GRID, lw=0.6)

    # C: shape of the prime term on the ring
    for r, col in zip(runs, COLORS):
        y, val = profile(r["xi"], r["L"])
        ax[2].plot(y / r["L"], val / np.abs(val).max(), color=col, lw=2, label="cut-off %d" % r["cutoff"])
        r["profile_max_at"] = float(y[np.argmax(np.abs(val))] / r["L"])
    ax[2].set_xlabel("position on the ring (fraction of its length)")
    ax[2].set_ylabel("shape of the prime term (largest value = 1)")
    ax[2].set_title("The term that carries the primes", loc="left", fontsize=12)
    ax[2].legend(frameon=False)
    ax[2].grid(True, color=GRID, lw=0.6)

    fig.tight_layout()
    fig.savefig(OUT / "fig1_connes_object.png", dpi=160)

    (OUT / "summary.json").write_text(json.dumps(runs, indent=1))
    print("cut-off  L      ring spacing  right to 1e-2  right to 1e-6  zeros<2pi c  zeros<2pi e c  smallest eig")
    for r in runs:
        print("%7d  %.4f  %.4f        %3d            %3d            %6.1f       %6.1f         %s" % (
            r["cutoff"], r["L"], r["ring_spacing"], r["zeros_right_1e-2"], r["zeros_right_1e-6"],
            r["zeros_below_2pi_c"], r["zeros_below_2pi_e_c"],
            "%.3e" % r["smallest_eigenvalue"] if r["smallest_eigenvalue"] is not None else "n/a"))
    r = r13
    print("cut-off 13, first 8 levels of the object:", ["%.6f" % z for z in r["levels"][:8]])
    print("true zeros:                              ", ["%.6f" % z for z in r["true_zeros"][:8]])


if __name__ == "__main__":
    main()
