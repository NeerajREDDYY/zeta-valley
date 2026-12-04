"""Experiment 15: the compact table for the paper (coarse bins of u, one row per data set).

Ratio = rms error of the sharp prime sum / random-matrix prediction, in five ranges of
u = ln X* / L (X* = geometric mean of the largest prime power used and the next one, L = 2 pi x density
of zeros), with a jackknife error (20 blocks of consecutive zeros; for the families: over the characters).
The ranges are chosen so that the known structure is visible: below the curve at small u, the bump just
below u = 1, the dip above it.

    PYTHONPATH=src .venv/bin/python experiments/exp15_paper_table.py

Reads results/exp15/pred/*.npz and reference_curve.json; writes results/exp15/paper_table.json,
paper_table.log (printed table) and paper_table_rows.tex (the rows of the LaTeX table).
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import exp15_analysis as an  # noqa: E402

from zv import RESULTS, lfun  # noqa: E402

OUT = RESULTS / "exp15"
EDGES = np.array([0.2, 0.6, 0.9, 1.0, 1.3, 2.0])
# (key, LaTeX label, source, kind, L window or None, zeros skipped)
ROWS = [
    ("zeta_low", r"$\zeta$", "zeta", "single", (4.0, 6.0), 30),
    ("zeta_high", r"$\zeta$", "zeta", "single", (8.0, 10.0), 30),
    ("chi3_low", r"$\chi_3$ (real)", "chi3", "single", (4.0, 6.0), 30),
    ("chi3_high", r"$\chi_3$ (real)", "chi3", "single", (8.0, 10.0), 30),
    ("chi4_high", r"$\chi_4$ (real)", "chi4", "single", (8.0, 10.0), 30),
    ("chi5_high", r"$\chi_5$ (real)", "chi5", "single", (8.0, 10.0), 30),
    ("chi5c_a_high", r"$\chi_5(2,\cdot)$, order 4", "chi5c_a", "single", (8.0, 10.0), 30),
    ("chi5c_b_high", r"$\chi_5(3,\cdot)$, order 4", "chi5c_b", "single", (8.0, 10.0), 30),
    ("chi7c_a_high", r"$\chi_7(2,\cdot)$, order 3", "chi7c_a", "single", (8.0, 10.0), 30),
    ("q100", r"8 real $\chi$, $q\approx10^2$", "q100", "family", None, 3),
    ("q1000", r"40 real $\chi$, $q\approx10^3$", "q1000", "family", None, 3),
    ("q10000", r"40 real $\chi$, $q\approx10^4$", "q10000", "family", None, 3),
    ("q100000", r"38 real $\chi$, $q\approx10^5$", "q100000", "family", None, 3),
    ("delta", r"Ramanujan $\Delta$", "delta", "single", None, 10),
    ("e11", r"elliptic curve 11a", "e11", "single", None, 10),
]


def main():
    g = json.loads((OUT / "reference_curve.json").read_text())
    curve = lfun.curve_fn(g["u"], g["rms_error"])
    result, tex = {}, []
    head = "set                 zeros   heights            L         " + "   ".join(f"u {a:.1f}-{b:.1f}   " for a, b in zip(EDGES[:-1], EDGES[1:])) + "  u 0.6-2.0"
    print(head)
    for key, label, source, kind, window, skip in ROWS:
        d = an.load_family(source) if kind == "family" else an.load(source)
        if d is None:
            continue
        L = 2 * np.pi / d["gap"]
        rows = d["index"] > skip
        if window:
            rows &= (L >= window[0]) & (L < window[1])
        groups = d.get("group") if kind == "family" else None
        bins = lfun.bin_ratios(d["err"], d["u"], curve, rows=rows, edges=EDGES, groups=groups, min_points=100)
        whole = lfun.bin_ratios(d["err"], d["u"], curve, rows=rows, edges=np.array([0.6, 2.0]), groups=groups, min_points=100)
        r = {"label": label, "zeros": int(rows.sum()), "height_lo": float(d["zero"][rows].min()), "height_hi": float(d["zero"][rows].max()),
             "L_lo": float(L[rows].min()), "L_hi": float(L[rows].max()), "bins": bins, "u_0.6_to_2.0": whole[0] if whole else None}
        result[key] = r
        cells = []
        for a in EDGES[:-1]:
            b = [x for x in bins if abs(x["u_lo"] - a) < 1e-9]
            cells.append((b[0]["ratio"], b[0]["ratio_err"]) if b else None)
        cells.append((whole[0]["ratio"], whole[0]["ratio_err"]) if whole else None)
        print(f"{key:18s} {r['zeros']:6d}   {r['height_lo']:8.1f}-{r['height_hi']:8.1f}   {r['L_lo']:4.1f}-{r['L_hi']:4.1f}   "
              + "   ".join(f"{c[0]:.3f} +- {c[1]:.3f}" if c else "      --      " for c in cells))

        def tex_cell(c):
            return f"${c[0]:.3f}({round(1000 * c[1]):d})$" if c else "--"

        def height(x):
            return f"{x:.0f}" if x >= 10 else f"{x:.1f}"

        tex.append(f"{label} & ${r['zeros']}$ & ${height(r['height_lo'])}$--${height(r['height_hi'])}$ & ${r['L_lo']:.1f}$--${r['L_hi']:.1f}$ & "
                   + " & ".join(tex_cell(c) for c in cells) + r" \\")
    # same density of zeros, very different q and t: every set against zeta in the same window of L
    a = json.loads((OUT / "analysis.json").read_text())
    print("\nSame window of L: ratio of each set minus ratio of zeta, bins with 0.2 <= u < 2")
    same = {}
    for lo in (7.0, 8.0, 9.0):
        zw = [w for w in a["sets"]["zeta"] if w["L_lo"] == lo]
        if not zw:
            continue
        zb = {round(b["u_lo"], 3): b for b in zw[0]["bins"]}
        for name, ws in a["sets"].items():
            if name in ("zeta", "chi3_x1e8"):
                continue
            for w in ws:
                if w["L_lo"] != lo:
                    continue
                diff, sig = [], []
                for b in w["bins"]:
                    z = zb.get(round(b["u_lo"], 3))
                    if z is None or not (0.2 <= b["u_lo"] < 2.0) or not np.isfinite(b["ratio_err"]) or not np.isfinite(z["ratio_err"]):
                        continue
                    diff.append(b["ratio"] - z["ratio"])
                    sig.append(np.hypot(b["ratio_err"], z["ratio_err"]))
                if len(diff) < 5:
                    continue
                diff, sig = np.array(diff), np.array(sig)
                r = {"L_lo": lo, "zeros": w["zeros"], "height_lo": w["height_lo"], "height_hi": w["height_hi"], "bins": len(diff),
                     "mean_difference": float(diff.mean()), "rms_difference": float(np.sqrt(np.mean(diff**2))),
                     "largest_difference": float(np.abs(diff).max()), "chi2": float(np.sum((diff / sig) ** 2)),
                     "typical_error": float(np.median(sig))}
                same[f"{name}_L{lo:.0f}"] = r
                print(f"   L {lo:.0f}-{lo + 1:.0f}  {name:9s} ({w['zeros']:5d} zeros, t {w['height_lo']:7.1f}-{w['height_hi']:7.1f}) against zeta "
                      f"(t {zw[0]['height_lo']:.0f}-{zw[0]['height_hi']:.0f}): mean {r['mean_difference']:+.3f}, rms {r['rms_difference']:.3f}, "
                      f"largest {r['largest_difference']:.3f}, typical error {r['typical_error']:.3f}, chi^2 = {r['chi2']:.1f} for {r['bins']} bins")
    result["same_density_against_zeta"] = same
    (OUT / "paper_table.json").write_text(json.dumps(result, indent=1))
    (OUT / "paper_table_rows.tex").write_text("\n".join(tex) + "\n")


if __name__ == "__main__":
    main()
