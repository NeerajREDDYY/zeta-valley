"""Experiment 15, step 3: compare the errors of "zeros from primes" with the random-matrix curve.

    PYTHONPATH=src .venv/bin/python experiments/exp15_analysis.py

Reads results/exp15/pred/*.npz (made by exp15_primetest.py and exp15_degree2.py) and
results/exp15/reference_curve.json. For every data set and every window of "height" the rms error (in mean
gaps) is binned by u = ln X* / (2 pi density) and divided by the random-matrix prediction for the same
points. X* = geometric mean of the largest prime power in the sum and the next one with a non-zero coefficient
(the definition of the paper); the tables with X = largest prime power used are kept as "bins_u_last". The height variable is  L = 2 pi * density = mean number of zeros per unit height times 2 pi
(= ln(q t / 2 pi) for a Dirichlet L-function, ln(N t^2 / 4 pi^2)/... for degree 2: see NOTES.md).
Statistical errors: jackknife over 20 contiguous blocks of zeros (families: over the characters).

Output: results/exp15/analysis.json and the printed tables (analysis.log).
"""

from __future__ import annotations

import json

import numpy as np

from zv import RESULTS, lfun

OUT = RESULTS / "exp15"
L_EDGES = [4.0, 6.0, 7.0, 8.0, 9.0, 10.0, 11.0, 12.0, 13.0]
SKIP = 30  # lowest zeros left out for the single functions, as in experiment 6e
FAMILY_SKIP = 3  # lowest zeros left out for each member of a large-modulus family
GROUPS = {
    "A. real characters, high zeros": ["zeta", "chi3", "chi4", "chi5"],
    "C. complex characters": ["chi5c_a", "chi5c_b", "chi7c_a", "chi7c_b"],
    "E. real character mod 3 with primes up to 10^8 (heights 1000 to 2500)": ["chi3_x1e8"],
}
FAMILIES = ["q100", "q1000", "q10000", "q100000"]
LABEL = {
    "zeta": "zeta", "chi3": "real character mod 3", "chi4": "real character mod 4", "chi5": "real character mod 5",
    "chi5c_a": "mod 5, order 4, chi_5(2,.)", "chi5c_b": "mod 5, order 4, chi_5(3,.) (conjugate)",
    "chi7c_a": "mod 7, order 3, chi_7(2,.)", "chi7c_b": "mod 7, order 3, chi_7(4,.) (conjugate)",
    "q100": "8 real characters, q near 100", "q1000": "40 real characters, q near 1000",
    "q10000": "40 real characters, q near 10^4", "q100000": "38 real characters, q near 10^5",
    "delta": "Ramanujan Delta (degree 2)", "e11": "elliptic curve 11a (degree 2)",
    "chi3_x1e8": "real character mod 3, primes up to 10^8",
}


def load(name):
    path = OUT / "pred" / f"{name}.npz"
    if not path.exists():
        return None
    d = np.load(path)
    d = {k: d[k] for k in d.files}
    # the variable u of the paper: X* = geometric mean of the largest prime power used and the next one
    # (stored as u_mid by lfun.prime_test); the variable with X = largest prime power used is kept as u_last
    d["u_last"] = d["u"]
    d["u"] = d["u_mid"]
    return d


def load_family(fam):
    members = sorted((OUT / "zeros").glob("q*.json"))
    parts = []
    for m in members:
        info = json.loads(m.read_text())
        if info.get("family") != fam:
            continue
        d = load(info["name"])
        if d is None:
            continue
        d["group"] = np.full(len(d["zero"]), info["q"])
        parts.append(d)
    if not parts:
        return None
    ncut = min(p["err"].shape[1] for p in parts)
    out = {}
    for k in ("zero", "index", "gap", "baseline", "group"):
        out[k] = np.concatenate([p[k] for p in parts])
    for k in ("err", "u", "u_last", "ncross"):
        out[k] = np.concatenate([p[k][:, :ncut] for p in parts])
    out["members"] = len(parts)
    return out


def summarise(d, curve, skip, groups=None):
    """Tables by window of L = 2 pi / gap."""
    L = 2 * np.pi / d["gap"]
    out = []
    for lo, hi in zip(L_EDGES[:-1], L_EDGES[1:]):
        rows = (L >= lo) & (L < hi) & (d["index"] > skip)
        if rows.sum() < 150:
            continue
        table = lfun.bin_ratios(d["err"], d["u"], curve, rows=rows, groups=groups)
        table_last = lfun.bin_ratios(d["err"], d["u_last"], curve, rows=rows, groups=groups)
        b = d["baseline"][rows]
        out.append({
            "L_lo": lo, "L_hi": hi, "zeros": int(rows.sum()), "height_lo": float(d["zero"][rows].min()),
            "height_hi": float(d["zero"][rows].max()), "L_mean": float(L[rows].mean()),
            "baseline_rms": float(np.sqrt(np.nanmean(b**2))), "bins": table, "bins_u_last": table_last,
            "several_crossings_fraction": float(np.mean(d["ncross"][rows] > 1)),
        })
    return out


def all_bins(d, curve, skip, groups=None):
    """All zeros of the set together (for the figure)."""
    return lfun.bin_ratios(d["err"], d["u"], curve, rows=d["index"] > skip, groups=groups, min_points=100)


def overall(d, curve, skip, lo=0.6, hi=2.5, groups=None):
    rows = d["index"] > skip
    t = lfun.bin_ratios(d["err"], d["u"], curve, rows=rows, edges=np.array([lo, hi]), groups=groups)
    return t[0] if t else None


def show(name, windows):
    print(f"\n{LABEL.get(name, name)}")
    for w in windows:
        print(f"  window L = {w['L_lo']:.0f} to {w['L_hi']:.0f} (mean {w['L_mean']:.2f}): {w['zeros']} zeros, heights {w['height_lo']:.1f} to {w['height_hi']:.1f}; "
              f"error without primes {w['baseline_rms']:.3f} gaps")
        for b in w["bins"]:
            print(f"     u {b['u_lo']:.2f}-{b['u_hi']:.2f} (mean {b['u']:.2f}): measured {b['rms']:.4f}  predicted {b['predicted']:.4f}  "
                  f"ratio {b['ratio']:.3f} +- {b['ratio_err']:.3f}   ({b['points']} points, {b['zeros']} zeros, no crossing {b['no_crossing']})")


def main():
    g = json.loads((OUT / "reference_curve.json").read_text())
    curve = lfun.curve_fn(g["u"], g["rms_error"])
    result = {"L_edges": L_EDGES, "skip": SKIP, "family_skip": FAMILY_SKIP, "sets": {}, "overall_u_0.6_to_2.5": {}, "all_zeros": {}}
    for title, names in GROUPS.items():
        print("\n" + "=" * 100 + "\n" + title)
        for name in names:
            d = load(name)
            if d is None:
                print(f"\n{name}: no data")
                continue
            result["sets"][name] = summarise(d, curve, SKIP)
            result["overall_u_0.6_to_2.5"][name] = overall(d, curve, SKIP)
            result["all_zeros"][name] = all_bins(d, curve, SKIP)
            show(name, result["sets"][name])
    print("\n" + "=" * 100 + "\nB. real characters of large modulus, low zeros (pooled over the family)")
    for fam in FAMILIES:
        d = load_family(fam)
        if d is None:
            print(f"\n{fam}: no data")
            continue
        result["sets"][fam] = summarise(d, curve, FAMILY_SKIP, groups=d["group"])
        result["overall_u_0.6_to_2.5"][fam] = overall(d, curve, FAMILY_SKIP, groups=d["group"])
        result["all_zeros"][fam] = all_bins(d, curve, FAMILY_SKIP, groups=d["group"])
        show(fam, result["sets"][fam])
        # the lowest zeros of each member, by index
        low = []
        for k in range(1, 9):
            rows = d["index"] == k
            t = lfun.bin_ratios(d["err"], d["u"], curve, rows=rows, edges=np.array([0.3, 0.6, 1.0, 2.0]), min_points=30, groups=d["group"])
            low.append({"index": k, "bins": t})
        result.setdefault("lowest_zeros", {})[fam] = low
        print("  lowest zeros of each member (ratio to the curve for u in 0.3-0.6, 0.6-1, 1-2):")
        for row in low:
            print(f"     zero number {row['index']}: " + "   ".join(f"{b['ratio']:.2f} +- {b['ratio_err']:.2f}" for b in row["bins"]))
    print("\n" + "=" * 100 + "\nD. degree 2")
    for name in ("delta", "e11"):
        d = load(name)
        if d is None:
            print(f"\n{name}: no data")
            continue
        result["sets"][name] = summarise(d, curve, 10)
        result["overall_u_0.6_to_2.5"][name] = overall(d, curve, 10)
        result["all_zeros"][name] = all_bins(d, curve, 10)
        show(name, result["sets"][name])
        print("  all zeros but the lowest 10:")
        for b in result["all_zeros"][name]:
            print(f"     u {b['u_lo']:.2f}-{b['u_hi']:.2f} (mean {b['u']:.2f}): measured {b['rms']:.4f}  predicted {b['predicted']:.4f}  "
                  f"ratio {b['ratio']:.3f} +- {b['ratio_err']:.3f}   ({b['points']} points, {b['zeros']} zeros)")
    print("\n" + "=" * 100 + "\nAll zeros of each set together, u between 0.6 and 2.5")
    for name, b in result["overall_u_0.6_to_2.5"].items():
        if b:
            print(f"   {LABEL.get(name, name):45s} ratio {b['ratio']:.3f} +- {b['ratio_err']:.3f}  ({b['zeros']} zeros)")
    (OUT / "analysis.json").write_text(json.dumps(result, indent=1))


if __name__ == "__main__":
    main()
