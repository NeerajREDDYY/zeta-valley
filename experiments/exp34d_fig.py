"""Experiment 34, figure: the measured bend below a whole cut-off k against the coefficient of ln f.

    PYTHONPATH=src:experiments ./.venv/bin/python experiments/exp34d_fig.py

x = b(k)/a(k), what the idea "log" predicts (b = coefficient of k^-s in ln f, a = coefficient of f);
y = r_P, the measured bend by the raw projection P, over the mean P of the reference numbers of the same function
    and matrix size (F34.2a).  Every window that has a ratio is shown; nothing is left out.
Series: (1) zeta and the real characters (old windows of experiment 33 and the member t = 0 of the dial), where
b/a is 1/j for p^j and 0 for a composite number; (2) the Davenport-Heilbronn function; (3) the dial family at
modulus 7 with t > 0; (4) the functions g at moduli 13 and 11.
Output: results/exp34/fig_log_rule.png, results/exp34/fig_log_rule_points.json
"""
import collections
import json
from fractions import Fraction
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import exp33o_phase_law as ph
from exp33zi_bend_weights import factor
from exp33zv_bend_table import rows_of
from exp33zy_two_parts import part

OUT = Path(__file__).resolve().parents[1] / "results" / "exp34"
INK, MUTED, GRID = "#1f2328", "#6b7280", "#e5e7eb"
# colour-blind-safe hues (Okabe-Ito) in a fixed order; each series also has its own marker shape
SERIES = [("zeta and real characters (product over primes)", "#0072B2", "o"),
          ("Davenport-Heilbronn function", "#D55E00", "s"),
          ("family at modulus 7, t = 1/4, 1/2, 1", "#009E73", "^"),
          ("functions at moduli 13 and 11 (t = inf and t = 1/2)", "#E69F00", "D")]


def d2(v, h=1 / 64):
    return (v[2:] - 2 * v[1:-1] + v[:-2]) / h ** 2


def old_points():
    tab = []
    for name in ("zeta", "chi4", "chi3", "chi5"):
        q = ph.FAM[name][0]
        for k, (N, v) in rows_of(name).items():
            if not ph.chi(name, k):
                continue
            c = np.array([k + j / 64 for j in range(-18, 1)])
            y = d2(np.asarray(v[:19])); L = d2(part(name, c, 2, 600))
            f = factor(k)
            tab.append((name, k, k / q, N, list(f.values())[0] if len(f) == 1 else 0, float((y * L).sum() / (L * L).sum())))
    ref = collections.defaultdict(list)
    for name, k, d, N, j, p in tab:
        if j == 1 and d >= 2:
            ref["zeta" if name == "zeta" else (name, N)].append(p)
    pts = []
    for name, k, d, N, j, p in tab:
        r = ref.get("zeta" if name == "zeta" else (name, N))
        if j != 1 and d >= 2 and r:
            pts.append({"x": 1 / j if j else 0.0, "y": p / float(np.mean(r)), "label": "%s %d" % (name, k)})
    return pts


def load(name, key="rP"):
    p = OUT / name
    if not p.exists():
        return []
    d = json.load(open(p))
    if isinstance(d, dict):
        d = d.get("P", [])
    return d


def main():
    series = [old_points(), [], [], []]
    for z in load("outcome_second_measure.json"):
        series[1].append({"x": z["log"], "y": z["rP"], "label": "DH %d" % z["k"]})
    for z in load("dial_outcome.json"):
        s = 0 if Fraction(z["t"]) == 0 else 2
        series[s].append({"x": z["log"], "y": z["rP"], "label": "mod 7, t = %s, %d" % (z["t"], z["k"])})
    for fn, lab in (("fam13_2_tinf_outcome.json", "mod 13"), ("fam11_1_tinf_outcome.json", "mod 11")):
        for z in load(fn):
            series[3].append({"x": z["log"], "y": z["rP"], "label": "%s, %d" % (lab, z["k"])})
    b2 = OUT / "fam13_batch2_outcome.json"                     # second batch at modulus 13 (F34.13): the five windows read with r_P
    if b2.exists():
        z = json.load(open(b2))
        for k in ("44", "46", "49", "50", "51"):
            series[3].append({"x": z[k]["b"] / z[k]["a"], "y": z[k]["r_P"], "label": "mod 13, %s" % k})
    b3 = OUT / "fam_batch3_outcome.json"                        # third batch (F34.17): four reversed windows
    if b3.exists():
        for z in json.load(open(b3)):
            series[3].append({"x": z["log"], "y": z["rP"], "label": "mod %d, t = %s, %d" % (z["q"], z["t"], z["k"])})
    allp = [p for s in series for p in s]
    x = np.array([p["x"] for p in allp]); y = np.array([p["y"] for p in allp])
    new = [p for s in series[1:] for p in s]
    fig, ax = plt.subplots(figsize=(7.4, 6.2), dpi=160)
    lo, hi = min(-1.6, x.min() - 0.2, y.min() - 0.2), max(1.8, x.max() + 0.3, y.max() + 0.3)
    ax.plot([lo, hi], [lo, hi], color=MUTED, lw=1.0, zorder=1)
    ax.axhline(0, color=GRID, lw=1.0, zorder=0); ax.axvline(0, color=GRID, lw=1.0, zorder=0)
    for (label, col, mk), pts in zip(SERIES, series):
        if pts:
            ax.scatter([p["x"] for p in pts], [p["y"] for p in pts], s=46, marker=mk, color=col, edgecolor="white", linewidth=1.2, zorder=3,
                       label="%s (%d windows)" % (label, len(pts)))
    ax.set_xlim(lo, hi); ax.set_ylim(lo, hi); ax.set_aspect("equal")
    ax.set_xlabel("predicted: coefficient of ln f at k, over the coefficient of f at k", color=INK)
    ax.set_ylabel("measured: bend below k, over the bend below the reference numbers", color=INK)
    ax.grid(True, color=GRID, lw=0.6); ax.set_axisbelow(True)
    for sp in ax.spines.values():
        sp.set_color(GRID)
    ax.tick_params(colors=MUTED, labelsize=9)
    ax.text(hi - 0.08, hi - 0.28, "measured = predicted", color=MUTED, fontsize=8.5, ha="right", va="top", rotation=45, rotation_mode="anchor")
    cc = float(np.corrcoef(x, y)[0, 1]) if len(allp) > 2 else float("nan")
    xn = np.array([p["x"] for p in new]); yn = np.array([p["y"] for p in new])
    cn = float(np.corrcoef(xn, yn)[0, 1]) if len(new) > 2 else float("nan")
    ax.set_title("The bend below a whole cut-off k follows the coefficient of ln f\n%d windows; correlation %.3f (%d windows without a product over primes: %.3f)"
                 % (len(allp), cc, len(new), cn), color=INK, fontsize=10.5, loc="left")
    leg = ax.legend(loc="upper left", fontsize=8.5, frameon=False, labelcolor=INK)
    fig.tight_layout()
    fig.savefig(OUT / "fig_log_rule.png")
    (OUT / "fig_log_rule_points.json").write_text(json.dumps({"series": [s[0] for s in SERIES], "points": series,
                                                             "correlation_all": cc, "correlation_without_product": cn}, indent=1))
    print("%d windows; correlation all %.3f; without a product over primes (%d): %.3f" % (len(allp), cc, len(new), cn))
    for (label, _, _), pts in zip(SERIES, series):
        print("   %-48s %d" % (label, len(pts)))


if __name__ == "__main__":
    main()
