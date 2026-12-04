"""Experiment 15: tables of measured error / random-matrix prediction, in markdown.

    PYTHONPATH=src .venv/bin/python experiments/exp15_tables.py

Reads results/exp15/analysis.json; writes results/exp15/tables.md.
"""

from __future__ import annotations

import json

from zv import RESULTS

OUT = RESULTS / "exp15"
BINS = [(0.1, 0.15), (0.15, 0.2), (0.2, 0.3), (0.3, 0.4), (0.4, 0.5), (0.5, 0.6), (0.6, 0.7), (0.7, 0.8), (0.8, 0.9), (0.9, 1.0),
        (1.0, 1.15), (1.15, 1.3), (1.3, 1.5), (1.5, 1.75), (1.75, 2.0), (2.0, 2.3), (2.3, 2.6), (2.6, 3.0)]


def cell(bins, lo, with_err=True):
    for b in bins:
        if abs(b["u_lo"] - lo) < 1e-9:
            if with_err and b["ratio_err"] == b["ratio_err"]:
                return f"{b['ratio']:.3f} ±{b['ratio_err']:.3f}"
            return f"{b['ratio']:.3f}"
    return ""


def table(title, columns, note=""):
    """columns: list of (header, bins)."""
    lines = [f"### {title}", ""]
    if note:
        lines += [note, ""]
    lines.append("| u | " + " | ".join(h for h, _ in columns) + " |")
    lines.append("|---|" + "---|" * len(columns))
    for lo, hi in BINS:
        cells = [cell(b, lo) for _, b in columns]
        if any(cells):
            lines.append(f"| {lo:.2f}-{hi:.2f} | " + " | ".join(cells) + " |")
    return "\n".join(lines) + "\n"


def win(a, name, lo):
    for w in a["sets"].get(name, []):
        if w["L_lo"] == lo:
            return w
    return None



def extra_tables(a):
    """Lowest zeros of the families, bias of exp(2 i theta), steps, primes against the staircase of the true zeros."""
    out = []
    low = a.get("lowest_zeros", {})
    if low:
        out.append("\n### Lowest zeros of the large-modulus families (ratio to the curve; error: jackknife over the characters)\n")
        out.append("| family | zero number | u 0.3-0.6 | u 0.6-1.0 | u 1.0-2.0 |\n|---|---|---|---|---|")
        for fam, rows in low.items():
            for r in rows:
                cells = []
                for lo in (0.3, 0.6, 1.0):
                    b = [x for x in r["bins"] if abs(x["u_lo"] - lo) < 1e-9]
                    cells.append(f"{b[0]['ratio']:.2f} ±{b[0]['ratio_err']:.2f}" if b else "")
                out.append(f"| {fam} | {r['index']} | " + " | ".join(cells) + " |")
    gf = OUT / "gram.json"
    if gf.exists():
        g = json.loads(gf.read_text())
        out.append("\n### Bias of the zeros: L x mean of exp(2 i theta(gamma))\n")
        out.append("Prediction -q/phi(q) (Dirichlet characters; from Gonek's lemma, see NOTES.md). Degree 2: no prediction derived.\n")
        out.append("| set | window | zeros | real part | imaginary part | ± | prediction |\n|---|---|---|---|---|---|---|")
        for name, b in g["bias"].items():
            pred = f"{b['prediction']:.3f}" if "prediction" in b else ""
            if "windows" in b:
                for w in b["windows"]:
                    out.append(f"| {name} | L {w['L_lo']:.0f}-{w['L_hi']:.0f} | {w['zeros']} | {w['re']:+.3f} | {w['im']:+.3f} | {w['err']:.3f} | {pred} |")
            else:
                out.append(f"| {name} | all | {b['zeros']} | {b['re']:+.3f} | {b['im']:+.3f} | {b['err']:.3f} | {pred} |")
        out.append("\n### Lines of the zeros at frequencies ln((a/b) q t / 2 pi): measured against the formula\n")
        out.append("L x mean of exp(2 i theta(gamma)) (a/b)^(i gamma) over all zeros of the set (lowest 30 left out); "
                   "deviation = |measured - predicted| / standard error.\n")
        out.append("| set | values of a/b | rms deviation | largest deviation | at a/b | largest |measured - predicted| |\n|---|---|---|---|---|---|")
        every = []
        for name, rows in g["lines"].items():
            dev = [abs(complex(r["measured_re"] - r["predicted_re"], r["measured_im"] - r["predicted_im"])) / r["err"] for r in rows]
            diff = [abs(complex(r["measured_re"] - r["predicted_re"], r["measured_im"] - r["predicted_im"])) for r in rows]
            k = max(range(len(dev)), key=dev.__getitem__)
            every += dev
            out.append(f"| {name} | {len(rows)} | {(sum(d * d for d in dev) / len(dev)) ** 0.5:.2f} | {dev[k]:.2f} | {rows[k]['y']} | {max(diff):.3f} |")
        out.append(f"| all | {len(every)} | {(sum(d * d for d in every) / len(every)) ** 0.5:.2f} | {max(every):.2f} |  |  |")
        out.append("\n### Steps of the ratio measured/predicted where X passes q t / 2 pi times a small number\n")
        out.append("Change of the ratio from the two bins just below to the two bins just above (bins of width ln 2 / 9 in ln X).\n")
        out.append("| set | window | zeros | at X = (1/2) q t / 2 pi | at X = q t / 2 pi | at X = 2 q t / 2 pi |\n|---|---|---|---|---|---|")
        for name, ws in g["steps"].items():
            for w in ws:
                st = w.get("steps")
                if not st:
                    continue
                cells = []
                for key in ("X = (1/2) q t / 2 pi", "X = q t / 2 pi", "X = 2 q t / 2 pi"):
                    x = st.get(key)
                    cells.append(f"{100 * x['step']:+.1f} % ±{100 * x['err']:.1f}" if x and x["step"] == x["step"] else "")
                out.append(f"| {name} | L {w['L_lo']:.0f}-{w['L_hi']:.0f} | {w['zeros']} | " + " | ".join(cells) + " |")
    mf = OUT / "mechanism.json"
    if mf.exists():
        m = json.loads(mf.read_text())
        out.append("\n### Prime sums against the band-limited staircase of the true zeros (L between 8 and 9)\n")
        out.append("rms error of the prime-sum estimate / rms error of the estimate from the staircase of the true zeros cut at the same frequency.\n")
        out.append("| set | cut-offs | u >= 0.5: smallest | largest | mean | u < 0.5: smallest | largest |\n|---|---|---|---|---|---|---|")
        for name, rows in m["like_for_like"].items():
            hi = [r["primes_over_staircase"] for r in rows if r["u"] >= 0.5]
            lo = [r["primes_over_staircase"] for r in rows if r["u"] < 0.5]
            out.append(f"| {name} | {len(rows)} | {min(hi):.3f} | {max(hi):.3f} | {sum(hi) / len(hi):.3f} | {min(lo):.3f} | {max(lo):.3f} |")
    return out


def main():
    a = json.loads((OUT / "analysis.json").read_text())
    out = ["# Experiment 15: measured rms error / random-matrix prediction", "",
           "Made by experiments/exp15_tables.py from analysis.json, gram.json, mechanism.json. L = 2 pi x density of zeros = ln(q t / 2 pi) for Dirichlet L-functions.",
           "Prediction = random-matrix curve of experiment 13 (results/exp15/reference_curve.json).",
           "u = ln X* / L, X* = geometric mean of the largest prime power used and the next one (definition of the paper).",
           "The error after ± is a jackknife over 20 blocks of consecutive zeros (families: over the characters).",
           "A cell without ± or with a very large ± is a bin at the edge of a window that holds only a few zeros: ignore it.", ""]
    for name, label in (("chi3", "real character mod 3"), ("zeta", "zeta"), ("chi4", "real character mod 4"), ("chi5", "real character mod 5"),
                        ("chi5c_a", "complex character mod 5 (order 4), chi_5(2,.)"), ("chi5c_b", "its conjugate chi_5(3,.)"),
                        ("chi7c_a", "complex character mod 7 (order 3), chi_7(2,.)"), ("chi7c_b", "its conjugate chi_7(4,.)"),
                        ("q100", "8 real characters, q near 100 (heights below 300)"), ("q1000", "40 real characters, q near 1000 (heights below 93)"),
                        ("q10000", "40 real characters, q near 10^4 (heights below 30)"), ("q100000", "38 real characters, q near 10^5 (heights below 20)"),
                        ("delta", "Ramanujan Delta (degree 2)"), ("e11", "elliptic curve 11a (degree 2)"), ("chi3_x1e8", "real character mod 3, primes up to 10^8")):
        ws = a["sets"].get(name)
        if not ws:
            continue
        cols = [(f"L {w['L_lo']:.0f}-{w['L_hi']:.0f}: {w['zeros']} zeros, t {w['height_lo']:.0f}-{w['height_hi']:.0f}", w["bins"]) for w in ws]
        if name in a.get("all_zeros", {}) and name in ("delta", "e11", "q100", "q1000", "q10000", "q100000"):
            cols.append(("all zeros", a["all_zeros"][name]))
        out.append(table(label, cols))
    # same L, different functions
    for lo in (7.0, 8.0, 9.0):
        cols = []
        for name in ("zeta", "chi3", "chi4", "chi5", "chi5c_a", "chi5c_b", "chi7c_a", "chi7c_b", "q100", "q1000", "q10000", "q100000", "delta", "e11"):
            w = win(a, name, lo)
            if w:
                cols.append((f"{name} ({w['zeros']})", w["bins"]))
        if cols:
            out.append(table(f"All functions at the same density of zeros: L between {lo:.0f} and {lo + 1:.0f}", cols,
                             "Number of zeros in brackets."))
    out.append("### All zeros of each set, u between 0.6 and 2.5\n")
    out.append("| set | ratio | zeros |\n|---|---|---|")
    for name, b in a["overall_u_0.6_to_2.5"].items():
        if b:
            out.append(f"| {name} | {b['ratio']:.3f} ±{b['ratio_err']:.3f} | {b['zeros']} |")
    # the zero lists and their checks
    import numpy as np

    out.append("\n### Zero lists and their completeness checks\n")
    out.append("| set | function(s) | zeros | heights | blocks checked | blocks refined | blocks with wrong count | mean of smooth count minus (n - 1/2) | smallest gap (mean gaps) |")
    out.append("|---|---|---|---|---|---|---|---|---|")
    singles = [("chi3", "real character mod 3"), ("chi4", "real character mod 4"), ("chi5", "real character mod 5"),
               ("chi5c_a", "chi_5(2,.), order 4"), ("chi5c_b", "chi_5(3,.), order 4"), ("chi7c_a", "chi_7(2,.), order 3"), ("chi7c_b", "chi_7(4,.), order 3"),
               ("delta", "Ramanujan Delta"), ("e11", "elliptic curve 11a")]
    for name, label in singles:
        f = OUT / "zeros" / f"{name}.json"
        if not f.exists():
            continue
        i = json.loads(f.read_text())
        out.append(f"| {name} | {label} | {i['found_total']} | {i['t_start']:.0f}-{i['t_end']:.0f} | {i['blocks']} | {i['blocks_refined']} | "
                   f"{len(i['mismatched_blocks'])} | {i['mean_offset']:+.5f} | {i['min_gap_in_mean_gaps']:.3f} |")
    fams = {}
    for f in sorted((OUT / "zeros").glob("q*.json")):
        i = json.loads(f.read_text())
        if "family" in i:
            fams.setdefault(i["family"], []).append(i)
    for fam in ("q100", "q1000", "q10000", "q100000"):
        m = fams.get(fam)
        if not m:
            continue
        qs = sorted(i["q"] for i in m)
        nz = sum(i["found_total"] for i in m)
        off = sum(i["mean_offset"] * i["found_total"] for i in m) / nz
        first = [float(np.load(OUT / "zeros" / f"{i['name']}.npz")["zeros"][0]) for i in m]
        out.append(f"| {fam} | {len(m)} real characters (Legendre symbols), prime q from {qs[0]} to {qs[-1]} | {nz} | 0-{m[0]['t_end']:.0f} | "
                   f"{sum(i['blocks'] for i in m)} | {sum(i['blocks_refined'] for i in m)} | {sum(len(i['mismatched_blocks']) for i in m)} | {off:+.5f} | "
                   f"{min(i['min_gap_in_mean_gaps'] for i in m):.3f} |")
        out.append(f"|  | lowest first zero in the family: {min(first):.4f}; highest: {max(first):.4f} |  |  |  |  |  |  |  |")
    out.append("\n### Effect of the definition of u (L between 8 and 9)\n")
    out.append("X* = geometric mean of the largest prime power used and the next one (used everywhere else); 'last' = largest prime power used.\n")
    cols = []
    for name in ("zeta", "chi3", "chi5c_a"):
        w = win(a, name, 8.0)
        if w:
            cols += [(f"{name}, X*", w["bins"]), (f"{name}, last", w["bins_u_last"])]
    lines = ["| u | " + " | ".join(h for h, _ in cols) + " |", "|---|" + "---|" * len(cols)]
    for lo, hi in BINS:
        cells = [cell(b, lo, with_err=False) for _, b in cols]
        if any(cells):
            lines.append(f"| {lo:.2f}-{hi:.2f} | " + " | ".join(cells) + " |")
    out.append("\n".join(lines))
    out += extra_tables(a)
    (OUT / "tables.md").write_text("\n".join(out) + "\n")
    print("\n".join(out))


if __name__ == "__main__":
    main()
