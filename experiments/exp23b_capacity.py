"""Experiment 23b (phase 2, dig 4): how far up does the cavity show the zeros?

Same model as experiment 23 (slit + prime mask, 10,000 round trips from noise, double precision),
but the far field is scanned up to height 4 pi c, with a grid fine enough to hold it, and the
mask errors include a smooth ripple (the harmful kind, see experiment 22).

Output: for every cut-off, the share of zeta zeros that are dark lines (within 0.02), in bands
of height measured in units of 2 pi c.

Run:
  PYTHONPATH=src ./.venv/bin/python experiments/exp23b_capacity.py
"""
from __future__ import annotations

import json
import math
import time

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import exp23_device_limits as d
from zv.zeros import load_zeros_float

OUT = d.OUT
BANDS = np.arange(0.0, 2.0001, 0.1)


def banded(t, logb, c, zeros):
    """Share of zeros found, per band of height / (2 pi c). Also the false dips per band."""
    d.ZEROS = zeros
    unit = 2 * math.pi * c
    rows = []
    for lo, hi in zip(BANDS[:-1], BANDS[1:]):
        a, b = max(5.0, lo * unit), hi * unit
        if b <= a + 1:
            rows.append(None)
            continue
        r = d.dips(t, logb, a, b)
        rows.append((r["found"], r["zeros_in_range"], r["false"]))
    return rows


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    zeros = load_zeros_float(4000)
    rng = np.random.default_rng(232)
    t0 = time.time()
    out = []
    for c in (13, 30, 100, 300):
        L, m, dy, tg = d.setup(c, nyq=max(490.0, 4.4 * math.pi * c))
        V = d.landscape(tg, c)
        e = 0.9 / (V.max() - V.min())
        T = 1 - e * (V - V.min())
        top = 4 * math.pi * c
        row = {"cutoff": c, "points_in_slit": m, "prime_powers": len(d.prime_powers(c)), "bands": [float(x) for x in BANDS]}
        for label, kind, eta in (("exact", None, 0.0), ("pixel_1e-3", "pixel", 1e-3), ("ripple_1e-4", "ripple", 1e-4),
                                 ("ripple_1e-3", "ripple", 1e-3)):
            Tn = T
            if kind == "pixel":
                g = rng.normal(size=d.NFFT)
                g = 0.5 * (g + g[(-np.arange(d.NFFT)) % d.NFFT])
                Tn = T * (1 + eta * g)
            elif kind == "ripple":
                ph = rng.uniform(0, 2 * np.pi, size=6)
                fr = rng.uniform(0.2, 3.0, size=6)
                Tn = T * (1 + eta * sum(np.cos(f * np.abs(tg) + p) for f, p in zip(fr, ph)) / math.sqrt(3))
            fields, gains = d.cavity(Tn, m, 10**4, rng, trials=3)
            per_trial = [banded(*d.far_field(u, dy, top + 5, step=0.004), c, zeros) for u in fields]
            found = [sum(r[0] for r in tr if r) for tr in per_trial]
            total = sum(r[1] for r in per_trial[0] if r)
            half = len(BANDS) // 2
            low = [sum(r[0] for r in tr[:half] if r) for tr in per_trial]
            low_total = sum(r[1] for r in per_trial[0][:half] if r)
            false_low = [sum(r[2] for r in tr[:half] if r) for tr in per_trial]
            share = [None if per_trial[0][i] is None else
                     float(np.mean([tr[i][0] for tr in per_trial]) / max(per_trial[0][i][1], 1)) for i in range(len(BANDS) - 1)]
            row[label] = {"found_below_4pic": found, "zeros_below_4pic": total, "found_below_2pic": low,
                          "zeros_below_2pic": low_total, "false_below_2pic": false_low, "share_per_band": share}
            print("c = %3d  %-11s  below 2 pi c: %s of %d (false %s) | below 4 pi c: %s of %d" % (
                c, label, low, low_total, false_low, found, total), flush=True)
            print("          share per band of 0.1 x 2 pi c: " + " ".join("--" if s is None else "%.2f" % s for s in share), flush=True)
        out.append(row)
        print("   (%.0f s so far)" % (time.time() - t0), flush=True)
    (OUT / "summary_capacity.json").write_text(json.dumps(out, indent=1))

    plt.rcParams.update({
        "figure.facecolor": d.SURFACE, "axes.facecolor": d.SURFACE, "savefig.facecolor": d.SURFACE,
        "font.family": "sans-serif", "font.size": 11, "text.color": d.TEXT, "axes.labelcolor": d.TEXT_2,
        "axes.edgecolor": d.GRID, "xtick.color": d.TEXT_2, "ytick.color": d.TEXT_2, "xtick.major.size": 0,
        "ytick.major.size": 0, "axes.spines.top": False, "axes.spines.right": False,
    })
    fig, ax = plt.subplots(1, 2, figsize=(13, 4.8), sharey=True)
    mid = 0.5 * (BANDS[:-1] + BANDS[1:])
    colors = {13: d.BLUE, 30: d.AQUA, 100: d.ORANGE, 300: d.PURPLE}
    for a, key, title in ((ax[0], "exact", "Ideal mask"), (ax[1], "ripple_1e-3", "Mask with a smooth error of 1 in 1,000")):
        for row in out:
            s = row[key]["share_per_band"]
            xs = [x for x, v in zip(mid, s) if v is not None]
            ys = [v for v in s if v is not None]
            a.plot(xs, ys, color=colors[row["cutoff"]], lw=2, marker="o", ms=4, label="cut-off %d" % row["cutoff"])
        a.set_xlabel("height, in units of 2 pi c")
        a.set_title(title, loc="left", fontsize=12)
        a.grid(True, color=d.GRID, lw=0.6)
    ax[0].set_ylabel("share of zeta zeros shown as dark lines")
    ax[0].legend(frameon=False, fontsize=9)
    fig.tight_layout()
    fig.savefig(OUT / "fig2_capacity.png", dpi=150)
    print("done in %.0f s" % (time.time() - t0))


if __name__ == "__main__":
    main()
