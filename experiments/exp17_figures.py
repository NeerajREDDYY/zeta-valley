"""Experiment 17, figures for writeup/paperB2_weilform.tex (new files under
results/exp17/; nothing of experiments 3, 4, 11 is overwritten).

    PYTHONPATH=src ./.venv/bin/python experiments/exp17_figures.py [fig1 fig2 ...]

Print-size figures (width 6.4 in, 9 pt), white background, three colours
plus gray for controls, legend below the axes, no titles (captions are in
the paper).
"""
from __future__ import annotations

import csv
import glob
import json
import sys
from fractions import Fraction
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import mpmath as mp
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "exp17"
RUNS = OUT / "runs"
BLUE, ORANGE, GREEN, GRAY, DARK = "#257de0", "#f47230", "#00b894", "#8a8a8a", "#191919"
TEXT2, GRID = "#444444", "#e3e3e3"
mp.mp.dps = 30

plt.rcParams.update({
    "figure.facecolor": "white", "axes.facecolor": "white", "savefig.facecolor": "white",
    "font.family": "sans-serif", "font.sans-serif": ["Helvetica Neue", "Helvetica", "Arial", "DejaVu Sans"],
    "font.size": 9, "text.color": DARK, "axes.labelcolor": DARK, "axes.edgecolor": "#9a9a9a",
    "xtick.color": TEXT2, "ytick.color": TEXT2, "xtick.major.size": 3, "ytick.major.size": 3,
    "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6,
    "axes.spines.top": False, "axes.spines.right": False,
    "lines.linewidth": 1.4, "lines.markersize": 4.5, "legend.frameon": False, "legend.fontsize": 8.5,
    "axes.axisbelow": True, "axes.labelsize": 9, "xtick.labelsize": 8.5, "ytick.labelsize": 8.5,
    "mathtext.default": "regular",
})
W = 6.4


def l10(s):
    return float(mp.log10(abs(mp.mpf(s))))


def legend_below(fig, handles=None, labels=None, ncol=3, y=0.0):
    if handles is None:
        handles, labels = [], []
        for ax in fig.axes:
            h, l = ax.get_legend_handles_labels()
            for hh, ll in zip(h, l):
                if ll not in labels:
                    handles.append(hh)
                    labels.append(ll)
    fig.legend(handles, labels, loc="lower center", ncol=ncol, bbox_to_anchor=(0.5, y),
               handlelength=2.2, columnspacing=1.6)


def panel_label(ax, s):
    ax.text(0.0, 1.03, s, transform=ax.transAxes, fontsize=9, fontweight="bold", va="bottom", ha="left")


def load_sweeps(spec):
    out = {}
    for f in glob.glob(str(RUNS / ("sweep_%s_c*_N*.json" % spec))):
        r = json.loads(Path(f).read_text())
        out.setdefault(Fraction(r["cutoff"]), {})[r["N"]] = r
    return {c: dict(sorted(v.items())) for c, v in sorted(out.items())}


# ---------------------------------------------------------------- figure 1
def fig1():
    """zeta: (a) loss against the largest N, as a function of N/c;
    (b) first-zero error against the cut-off for fixed and for grown N."""
    data = {}
    with open(ROOT / "results" / "exp3" / "n_convergence.csv") as fh:
        for r in csv.DictReader(fh):
            data.setdefault(Fraction(r["cutoff"]), {})[int(r["N"])] = l10(r["lowest_eigenvalue"])
    for c, runs in load_sweeps("zeta").items():
        for N, r in runs.items():
            data.setdefault(c, {}).setdefault(N, l10(r["even"]["eigenvalue"]))
    fig, (a, b) = plt.subplots(1, 2, figsize=(W, 3.25), gridspec_kw={"width_ratios": [1, 1]})
    styles = {13: (BLUE, "o", "-"), 30: (ORANGE, "s", "-"), 67: (GREEN, "^", "-"),
              20: (GRAY, ".", ":"), 40: (GRAY, ".", "--"), 50: (GRAY, ".", "-."), 100: (GRAY, "x", "-")}
    for c in (20, 40, 50, 100, 13, 30, 67):
        runs = dict(sorted(data.get(Fraction(c), {}).items()))
        if len(runs) < 4 or max(runs) < 9 * c:      # an unfinished sweep would give a misleading reference
            continue
        Ns = np.array(list(runs), float)
        ref = runs[int(Ns[-1])]
        y = np.array([runs[int(N)] - ref for N in Ns])[:-1]     # the reference point itself is not drawn
        Ns = Ns[:-1]
        col, mk, ls = styles[c]
        a.plot(Ns / c, np.maximum(y, 1e-3), color=col, marker=mk, ls=ls, lw=1.2 if col != GRAY else 0.9,
               ms=4 if col != GRAY else 3, label="c = %d" % c, zorder=3 if col != GRAY else 2)
    a.axhline(np.log10(2), color=DARK, lw=0.7, ls=(0, (2, 2)))
    a.text(15.6, np.log10(2) * 1.25, "factor 2", fontsize=8, color=TEXT2, ha="right", va="bottom")
    a.set_yscale("log")
    a.set_ylim(2e-3, 400)
    a.set_xlim(0, 16)
    a.set_xlabel("matrix parameter over cut-off, N / c")
    a.set_ylabel(r"digits lost, $\log_{10}[\lambda_{\min}(N)/\lambda_{\min}(N_{\max})]$")
    panel_label(a, "(a)")

    def first_row(path):
        with open(path) as f:
            rows = list(csv.reader(f))
        return rows[0][1:], rows[1][1:]
    h, v = first_row(ROOT / "results" / "exp3" / "errors_by_cutoff.csv")
    c120 = np.array([float(x.split("=")[1]) for x in h])
    e120 = np.array([l10(x) for x in v])
    h, v = first_row(ROOT / "results" / "exp3" / "errors_by_cutoff_largeN.csv")
    cbig = np.array([float(x.split("=")[1].split()[0]) for x in h])
    ebig = np.array([l10(x) for x in v])
    b.plot(c120, e120, color=GRAY, marker="o", ms=3, lw=1.0, label="N = 120 (published table)")
    m = cbig < 60
    b.plot(cbig[m], ebig[m], color=BLUE, marker="o", ms=3.5, lw=1.2, label="N = max(240, 8c)")
    b.plot(cbig[~m], ebig[~m], color=BLUE, marker="o", ms=5, mfc="white", ls="none",
           label="c = 67, N = 560 (edge, see text)")
    b.plot([cbig[m][-1], cbig[~m][0]], [ebig[m][-1], ebig[~m][0]], color=BLUE, lw=0.8, ls=(0, (2, 2)))
    b.set_xlabel("cut-off c")
    b.set_ylabel(r"$\log_{10}$ (error of the first zero)")
    b.set_xlim(0, 105)
    panel_label(b, "(b)")
    ha, la = a.get_legend_handles_labels()
    hb, lb = b.get_legend_handles_labels()
    order = ["c = 13", "c = 30", "c = 67", "c = 20", "c = 40", "c = 50", "c = 100"]
    ha2 = [ha[la.index(o)] for o in order if o in la]
    la2 = [o for o in order if o in la]
    fig.tight_layout(rect=(0, 0.2, 1, 1), w_pad=2.0)
    fig.legend(ha2, la2, loc="lower left", ncol=4, bbox_to_anchor=(0.03, 0.0), handlelength=2.0, columnspacing=1.0)
    fig.legend(hb, lb, loc="lower left", ncol=1, bbox_to_anchor=(0.62, 0.0), handlelength=2.0)
    fig.savefig(OUT / "fig1_matrix_size.png", dpi=300)
    plt.close(fig)


# ---------------------------------------------------------------- figure 2
def fig2():
    """Davenport-Heilbronn near the sign change: eigenvalue against N, and c*(N)."""
    sw = load_sweeps("dh")
    summ = json.loads((OUT / "summary.json").read_text())
    fig, (a, b) = plt.subplots(1, 2, figsize=(W, 3.5))
    for c, col, mk in ((Fraction(121, 4), BLUE, "o"), (Fraction(61, 2), ORANGE, "s"), (Fraction(123, 4), GREEN, "^")):
        runs = sw.get(c, {})
        Ns = np.array([N for N in runs if N >= 60], float)
        y = np.array([float(runs[int(N)]["even"]["eigenvalue"]) for N in Ns]) / 1e-30
        a.plot(Ns, y, color=col, marker=mk, ms=3.5, label="c = %s" % (float(c)))
        e = summ.get("dh_lambda_vs_N", {}).get(str(c), {})
        if "limit_central" in e and len(Ns) >= 6:
            lim = e["limit_central"] / 1e-30
            a.plot([Ns[-1], 9000], [y[-1], lim], color=col, lw=0.8, ls=(0, (2, 2)))
            a.plot([9000], [lim], color=col, marker=mk, ms=4.5, mfc="white")
    a.axhline(0, color=DARK, lw=0.8)
    a.set_xscale("log")
    a.set_xlim(50, 12000)
    a.set_xticks([60, 120, 240, 480, 960, 1920, 9000])
    a.set_xticklabels(["60", "120", "240", "480", "960", "1920", r"$\infty$"])
    a.minorticks_off()
    a.set_ylim(-10, 50)
    a.set_xlabel("matrix parameter N")
    a.set_ylabel(r"smallest even eigenvalue ($10^{-30}$)")
    panel_label(a, "(a)")
    rows = summ.get("dh_cstar", {}).get("rows", [])
    if rows:
        N = np.array([r["N"] for r in rows], float)
        y = np.array([r["estimate"] for r in rows])
        b.plot(N, y, color=DARK, marker="o", ms=3.5, label="sign change of the eigenvalue at fixed N")
        t = summ.get("dh_N2880_test_of_extrapolation", {}).get("cstar")
        if t:
            b.plot([2880], [t["cstar_2880_linear_interpolation"]], color=BLUE, marker="D", ms=4.5, mfc="white", ls="none",
                   zorder=4, label="N = 2880 (not certified)")
        rng = summ["dh_cstar"].get("limit_range")
        if rng:
            b.plot([N[-1], 9000], [y[-1], 0.5 * (rng[0] + rng[1])], color=DARK, lw=0.8, ls=(0, (2, 2)))
            b.errorbar([9000], [0.5 * (rng[0] + rng[1])], yerr=[[0.5 * (rng[1] - rng[0])], [0.5 * (rng[1] - rng[0])]],
                       color=DARK, marker="o", ms=4.5, mfc="white", capsize=2, lw=0.8,
                       label="extrapolation in N (open symbols)")
    b.set_xscale("log")
    b.set_xlim(200, 12000)
    b.set_ylim(30.565, 30.63)
    b.set_xticks([240, 480, 960, 1920, 9000])
    b.set_xticklabels(["240", "480", "960", "1920", r"$\infty$"])
    b.minorticks_off()
    b.set_xlabel("matrix parameter N")
    b.set_ylabel("cut-off of the sign change, c*(N)")
    panel_label(b, "(b)")
    fig.tight_layout(rect=(0, 0.22, 1, 1), w_pad=2.0)
    ha, la = a.get_legend_handles_labels()
    hb, lb = b.get_legend_handles_labels()
    fig.legend(ha, la, loc="lower left", ncol=3, bbox_to_anchor=(0.07, 0.06), handlelength=2.0, columnspacing=1.0)
    fig.legend(hb, lb, loc="lower left", ncol=1, bbox_to_anchor=(0.55, 0.0), handlelength=2.0)
    fig.savefig(OUT / "fig2_dh_sign_change.png", dpi=300)
    plt.close(fig)


# ---------------------------------------------------------------- figure 3
def fig3():
    """Zero side at the sign change: |xhat| on the critical line and the
    contribution of each zero to the Rayleigh quotient."""
    A = {r["cutoff"]: r for r in json.loads((OUT / "decomp_A_N240.json").read_text())}
    C = {}
    p = OUT / "decomp_C_N240.json"
    if p.exists():
        C = {r["cutoff"]: r for r in json.loads(p.read_text())}
    fig, (a, b) = plt.subplots(2, 1, figsize=(W, 5.6), gridspec_kw={"height_ratios": [1.15, 1]})
    r = A["123/4"]
    g = np.array([z["gamma"] for z in r["online"]])
    con = np.array([l10(z["contribution"]) if mp.mpf(z["contribution"]) != 0 else -80 for z in r["online"]])
    if "123/4" in C:
        t = np.array(C["123/4"]["t"])
        v = np.array(C["123/4"]["log10_abs_xhat"])
        a.plot(t, 2 * v + np.log10(2), color=GRAY, lw=0.6, label=r"$2\,|\hat\xi(t)|^2$ on the critical line")
    m = g <= 200
    a.plot(g[m], con[m], ls="none", marker="o", ms=3, color=BLUE, label="zero on the line: contribution $2\\hat\\xi(\\gamma)^2$")
    for z in r["offline"][:4]:
        if z["gamma"] <= 200:
            a.plot([z["gamma"]], [l10(z["contribution"])], ls="none", marker="v", ms=6, color=ORANGE,
                   label="quadruple off the line: contribution (negative), absolute value" if z["k"] == 1 else None)
    a.axvline(85.6993, color=ORANGE, lw=0.7, ls=(0, (2, 2)))
    a.axvline(61.70, color=DARK, lw=0.7, ls=(0, (1, 2)))
    a.text(60.0, -8, "zeros matched\nto $10^{-3}$", fontsize=8, color=TEXT2, ha="right", va="top")
    a.text(87.0, -8, "first quadruple\noff the line", fontsize=8, color=TEXT2, ha="left", va="top")
    a.set_xlim(0, 200)
    a.set_ylim(-62, 4)
    a.set_xlabel("height t")
    a.set_ylabel(r"$\log_{10}$ of the contribution")
    panel_label(a, "(a)")
    # (b) cumulative
    conv = np.array([float(mp.mpf(z["contribution"]) / mp.mpf("1e-30")) for z in r["online"]])
    cum = np.cumsum(conv)
    off = np.array([[z["gamma"], float(mp.mpf(z["contribution"]) / mp.mpf("1e-30"))] for z in r["offline"]])
    b.step(np.concatenate([[0], g]), np.concatenate([[0], cum]), where="post", color=BLUE,
           label="zeros on the line up to height t")
    cumoff = np.cumsum(off[:, 1])
    b.step(np.concatenate([[0], off[:, 0], [790]]), np.concatenate([[0], cumoff, [cumoff[-1]]]), where="post",
           color=ORANGE, label="quadruples off the line up to height t")
    allg = np.concatenate([g, off[:, 0]])
    allc = np.concatenate([conv, off[:, 1]])
    o = np.argsort(allg)
    b.step(np.concatenate([[0], allg[o]]), np.concatenate([[0], np.cumsum(allc[o])]), where="post", color=GREEN,
           label="all zeros up to height t")
    b.axhline(0, color=DARK, lw=0.8)
    b.set_xlim(0, 300)
    b.set_xlabel("height t")
    b.set_ylabel(r"partial sum of contributions ($10^{-30}$)")
    panel_label(b, "(b)")
    fig.tight_layout(rect=(0, 0.1, 1, 1), h_pad=1.2)
    legend_below(fig, ncol=2)
    fig.savefig(OUT / "fig3_zero_by_zero.png", dpi=300)
    plt.close(fig)


# ---------------------------------------------------------------- figure 4
def fig4():
    """Thresholds at cut-off 13, N = 80: prime weights, position of 2,
    archimedean and pole terms, random symmetric matrices."""
    d = json.loads((OUT / "controls.json").read_text())
    th = {(r["direction"], r["sign"]): r for r in d["thresholds"] if r["cutoff"] == 13 and r["N"] == 80}
    sl = {r["direction"]: r for r in d["slopes"] if r["cutoff"] == 13 and r["N"] == 80}
    rows = [("pole", "pole term", GREEN), ("arch", "archimedean term", GREEN),
            ("pos2", "position of the prime 2", ORANGE),
            ("p2", r"weight of 2", BLUE), ("p3", "weight of 3", BLUE), ("p5", "weight of 5", BLUE),
            ("p7", "weight of 7", BLUE), ("p11", "weight of 11", BLUE),
            ("rnd1", "random symmetric 1", GRAY), ("rnd2", "random symmetric 2", GRAY),
            ("rnd3", "random symmetric 3", GRAY), ("rnd4", "random symmetric 4", GRAY),
            ("rnd5", "random symmetric 5", GRAY)]
    fig, ax = plt.subplots(figsize=(W, 3.9))
    lam = float(sl["p2"]["lambda_min"])
    for i, (key, lab, col) in enumerate(rows):
        y = len(rows) - 1 - i
        s1 = sl[key]["predicted_sign_of_e"]
        t1 = th.get((key, s1), {}).get("threshold")
        t2 = th.get((key, -s1), {}).get("threshold")
        if t1 and t2:
            ax.plot([np.log10(t1), np.log10(t2)], [y, y], color=col, lw=0.8)
        if t1:
            ax.plot([np.log10(t1)], [y], marker="o", color=col, ms=5, ls="none")
        if t2:
            ax.plot([np.log10(t2)], [y], marker="o", color=col, ms=5, mfc="white", ls="none")
        ax.plot([np.log10(lam / abs(sl[key]["s_float"]))], [y], marker="|", color=DARK, ms=9, ls="none")
    ax.axvline(np.log10(lam), color=DARK, lw=0.7, ls=(0, (2, 2)))
    ax.text(np.log10(lam) + 0.25, len(rows) - 0.4, r"$\lambda_{\min}=4.48\times10^{-59}$", fontsize=8, color=TEXT2, va="center")
    ax.set_yticks(range(len(rows)))
    ax.set_yticklabels([r[1] for r in rows][::-1])
    ax.set_ylim(-0.7, len(rows) - 0.1)
    ax.set_xlabel(r"$\log_{10}$ of the smallest $|\epsilon|$ that makes the matrix indefinite")
    ax.grid(axis="y", visible=False)
    from matplotlib.lines import Line2D
    hs = [Line2D([], [], marker="o", color=DARK, ls="none", ms=5),
          Line2D([], [], marker="o", color=DARK, mfc="white", ls="none", ms=5),
          Line2D([], [], marker="|", color=DARK, ls="none", ms=9)]
    fig.tight_layout(rect=(0, 0.09, 1, 1))
    fig.legend(hs, ["sign of $\\epsilon$ that lowers the ground state", "opposite sign",
                    "first-order prediction $\\lambda_{\\min}/|s_D|$"],
               loc="lower center", ncol=3, bbox_to_anchor=(0.5, 0.0), handlelength=1.2, columnspacing=1.4)
    fig.savefig(OUT / "fig4_sensitivity_controls.png", dpi=300)
    plt.close(fig)


# ---------------------------------------------------------------- figure 5
def fig5():
    """Two regimes: error of each of the first 50 zeros (data of experiments 3 and 6, read only)."""
    with open(ROOT / "results" / "exp3" / "errors_by_cutoff.csv") as f:
        rows = list(csv.reader(f))
    head = [float(h.split("=")[1]) for h in rows[0][1:]]
    k = np.arange(1, 51)
    fig, ax = plt.subplots(figsize=(W, 3.6))
    for c, ls, lw in ((5.0, (0, (1, 1.5)), 1.2), (13.0, "-", 1.6), (30.0, (0, (5, 2)), 1.2)):
        col = head.index(c) + 1
        y = [l10(r[col]) if r[col] else np.nan for r in rows[1:51]]
        ax.plot(k, y, color=BLUE, ls=ls, lw=lw, label="Weil form, cut-off %g (N = 120)" % c)
    pred = np.load(ROOT / "results" / "exp6" / "predictions_1-100.npz")
    pole = np.load(ROOT / "results" / "exp6" / "predictions_pole_1-100.npz")
    zero = pred["zero"][:50]
    ax.plot(k, np.log10(np.abs(pred["sharp_13"][:50] - zero)), color=ORANGE, lw=1.2, label="prime sum, primes up to 13")
    ax.plot(k, np.log10(np.abs(pred["gonek_13"][:50] - zero)), color=ORANGE, lw=1.2, ls=(0, (4, 2)),
            label="tapered prime sum, prime powers up to 169")
    ax.plot(k, np.log10(np.abs(pole["sharp_pole_10000000"][:50] - zero)), color=GREEN, lw=1.2,
            label=r"prime sum with pole term, primes up to $10^7$")
    ax.set_xlabel("zero number")
    ax.set_ylabel(r"$\log_{10}$ (absolute error of the zero)")
    ax.set_xlim(1, 50)
    ax.set_ylim(-150, 5)
    fig.tight_layout(rect=(0, 0.17, 1, 1))
    legend_below(fig, ncol=2)
    fig.savefig(OUT / "fig5_two_regimes.png", dpi=300)
    plt.close(fig)


def main():
    todo = sys.argv[1:] or ["fig1", "fig2", "fig3", "fig4", "fig5"]
    for name in todo:
        try:
            globals()[name]()
            print("ok", name)
        except Exception as exc:       # noqa: BLE001
            import traceback
            traceback.print_exc()
            print("FAILED", name, repr(exc))


if __name__ == "__main__":
    main()
