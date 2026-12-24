"""Experiment 29b: a formula for the levels of the Connes spectrum ABOVE the end of the method.

Run (about 5 seconds, a few MB of memory):

    PYTHONPATH=src ./.venv/bin/python experiments/exp29b_above_join.py

Input: the stored zeros of the transform F of the ground state
    results/exp29/levels_N480.json        cut-offs 5, 8, 13, 20 at matrix size 480 (experiment 29)
    results/exp24/runs/c{30,40,50}_N*.json   "all_zeros_of_transform" (experiment 24)
Output: results/exp29/above_join.json, results/exp29/fig4_above_join.png

What is tested.  Number the positive zeros of F as 1, 2, 3, ...  Zero number n sits at ring position
n + m, where the ring positions are t L / (2 pi), L = ln c.  Below the height 4 pi c the zeros of F
are the zeros of zeta, above it they go back to the plain ring.  Experiment 29 measured m above
4 pi c and fitted "m falls like 1/E".  Here m is compared with a formula that has no fitted number
in its main term (heuristic: WKB for the prolate operator written in the dilation variable; see
FINDINGS.md, F29.7):

    x = t / (4 pi c) = cosh w   (x >= 1)
    m(x) = 2 c [ e^{-w} - cosh(w) ln(1 + e^{-2w}) ]  -  (2n+1)/(4 pi) * arcsin(1/x)  +  r0

with n = 4 (the prolate index of the ground state for zeta) and r0 a constant (measured here).
The same statement as a density: zeros of F per unit height = (1/2 pi) ln( c (1 + e^{-2w}) ) for
t > 4 pi c, against (1/2 pi) ln( t / 2 pi ) below it.  The two agree at t = 4 pi c.

The script prints, for every cut-off, the remainder  m - 2 c I(x)  (it must not depend on c), the
fitted coefficient of arcsin(1/x) (prediction 9/(4 pi) = 0.7162) and r0, and for comparison the
misfit of the fitted law of experiment 29, m = m_J / x.
"""
import json
import math
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
RES = ROOT / "results"
OUT = RES / "exp29"


def lead(x):
    """I(x) = e^{-w} - cosh(w) ln(1 + e^{-2w}), x = cosh w.  I(1) = 1 - ln 2, I(x) ~ 1/(4x)."""
    w = np.arccosh(x)
    return np.exp(-w) - np.cosh(w) * np.log1p(np.exp(-2.0 * w))


def load():
    runs = {}
    big = json.loads((OUT / "levels_N480.json").read_text())["levels"]
    for c in (5, 8, 13, 20):
        runs[c] = {"N": 480, "z": np.sort(np.array([float(v) for v in big[str(c)]])), "source": "results/exp29/levels_N480.json"}
    for c in (30, 40, 50):
        path = next((RES / "exp24" / "runs").glob("c%d_N*.json" % c))
        d = json.loads(path.read_text())
        z = np.sort(np.array([float(s) for s in d["all_zeros_of_transform"]]))
        runs[c] = {"N": int(d["N"]), "z": z[z > 0], "source": str(path.relative_to(ROOT))}
    return runs


def main():
    runs = load()
    a_pred = 9.0 / (4.0 * math.pi)
    out = {"formula": "m(x) = 2c[e^-w - cosh(w) ln(1+e^-2w)] - (2n+1)/(4 pi) arcsin(1/x) + r0, x = cosh w = t/(4 pi c), n = 4",
           "predicted_coefficient": a_pred, "cutoffs": {}}
    grid = (1.02, 1.1, 1.2, 1.3, 1.5, 2.0, 3.0, 4.0, 6.0)
    print("check: I(1) = %.9f, 1 - ln 2 = %.9f" % (lead(np.array([1.0]))[0], 1.0 - math.log(2.0)))
    print("\nremainder  m - 2c I(x), averaged in a small window around x  (prediction with n = 4, r0 = 1/8 in the last row)")
    print("    x:    " + "  ".join("%6.2f" % x for x in grid))
    curves = {}
    for c, r in runs.items():
        z, N = r["z"], r["N"]
        L = math.log(c)
        T = 4.0 * math.pi * c
        top = 2.0 * math.pi * N / L
        n = np.arange(1, len(z) + 1)
        m = z * L / (2.0 * math.pi) - n
        x = z / T
        ok = (x > 1.0) & (z < 0.9 * top)
        xo, mo = x[ok], m[ok]
        rem = mo - 2.0 * c * lead(xo)
        row = []
        for x0 in grid:
            sel = np.abs(xo - x0) < 0.06 * x0 + 0.02
            row.append(float(rem[sel].mean()) if sel.sum() >= 3 else None)
        print("  c=%2d    " % c + "  ".join("%6.2f" % v if v is not None else "   -  " for v in row))
        mJ = 2.0 * c * (1.0 - math.log(2.0)) - 11.0 / 8.0
        entry = {"N": N, "source": r["source"], "levels_above_join": int(ok.sum()), "x_max": float(xo.max()) if ok.sum() else None,
                 "largest_main_term": float(2.0 * c * lead(np.array([1.0]))[0]), "window_means_of_remainder": dict(zip(["%g" % g for g in grid], row)),
                 "rms_misfit_formula_n4_r0_eighth": float(np.sqrt(np.mean((rem - (0.125 - a_pred * np.arcsin(1.0 / xo))) ** 2))) if ok.sum() else None,
                 "rms_misfit_fitted_law_exp29": float(np.sqrt(np.mean((mo - mJ / xo) ** 2))) if ok.sum() else None}
        fit_ok = xo > 1.15
        if fit_ok.sum() >= 40 and xo.max() > 2.0:
            A = np.vstack([np.ones(fit_ok.sum()), -np.arcsin(1.0 / xo[fit_ok])]).T
            co, *_ = np.linalg.lstsq(A, rem[fit_ok], rcond=None)
            resid = rem[fit_ok] - A @ co
            cov = np.linalg.inv(A.T @ A) * resid.var() * 3.0      # times 3: the ripple of neighbours is correlated (rough)
            entry["fit"] = {"r0": float(co[0]), "r0_err": float(math.sqrt(cov[0, 0])), "a": float(co[1]), "a_err": float(math.sqrt(cov[1, 1])),
                            "index_n": float((4.0 * math.pi * co[1] - 1.0) / 2.0), "rms_left": float(resid.std()), "levels": int(fit_ok.sum())}
        out["cutoffs"][str(c)] = entry
        curves[c] = (xo, rem)
    print("  formula " + "  ".join("%6.2f" % (0.125 - a_pred * math.asin(1.0 / g)) for g in grid))

    print("\nfit of the remainder = r0 - a arcsin(1/x) for x > 1.15 (only where the list reaches x > 2); prediction a = %.4f" % a_pred)
    for c, e in out["cutoffs"].items():
        if "fit" in e:
            f = e["fit"]
            print("  c=%2s: a = %.3f +- %.3f (index n = %.2f), r0 = %+.3f +- %.3f, rms left %.3f ring spacings (the ripple), %d levels"
                  % (c, f["a"], f["a_err"], f["index_n"], f["r0"], f["r0_err"], f["rms_left"], f["levels"]))
    print("\nrms misfit of m over all levels above the join: formula (n = 4, r0 = 1/8, nothing fitted) against the fitted law m_J/x of experiment 29")
    for c, e in out["cutoffs"].items():
        print("  c=%2s: formula %.3f, fitted law %.3f   (main term at the join: %.1f; %d levels, x up to %.2f)"
              % (c, e["rms_misfit_formula_n4_r0_eighth"], e["rms_misfit_fitted_law_exp29"], e["largest_main_term"], e["levels_above_join"], e["x_max"]))
    (OUT / "above_join.json").write_text(json.dumps(out, indent=1))

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(8.0, 4.6), dpi=150)
    shades = plt.get_cmap("Blues")(np.linspace(0.35, 0.95, len(curves)))
    for col, (c, (xo, rem)) in zip(shades, curves.items()):
        if len(xo) < 5:
            continue
        k = max(1, len(xo) // 60)                       # running mean over a few levels: removes the fast ripple
        ker = np.ones(2 * k + 1) / (2 * k + 1)
        sm = np.convolve(rem, ker, mode="valid")
        ax.plot(xo[k:-k], sm, lw=1.4, color=col, label="cut-off %d" % c)
    xs = np.linspace(1.001, 8.0, 400)
    ax.plot(xs, 0.125 - a_pred * np.arcsin(1.0 / xs), color="#222222", lw=2.0, ls="--", label="formula: 1/8 - (9/4 pi) arcsin(1/x)")
    ax.set_xscale("log")
    ax.set_xlim(1.0, 8.0)
    ax.set_xticks([1, 1.5, 2, 3, 4, 6, 8])
    ax.set_xticklabels(["1", "1.5", "2", "3", "4", "6", "8"])
    ax.set_ylim(-1.3, 0.4)
    ax.set_xlabel("height divided by 4 pi c")
    ax.set_ylabel("offset from the ring, minus the main term 2c I(x)")
    ax.set_title("Levels above the end of the method: what is left after the main term\n(the main term itself is 3 to 31 ring spacings at the join)", fontsize=10)
    ax.grid(True, color="#dddddd", lw=0.6)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.legend(frameon=False, fontsize=8, ncol=2, loc="lower right")
    fig.tight_layout()
    fig.savefig(OUT / "fig4_above_join.png")
    print("\nwrote results/exp29/above_join.json and results/exp29/fig4_above_join.png")


if __name__ == "__main__":
    main()
