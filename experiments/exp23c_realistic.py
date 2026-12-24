"""Experiment 23c (phase 2, dig 4): the cavity with today's hardware numbers.

The literature helper's numbers for real hardware: a mask with 8 to 12 bits of grey levels,
amplitude errors from 1 part in 100 (normal) to 1 part in 10,000 (best claim), a detector that
sees 3 to 5 powers of ten. Here the simulated cavity of experiment 23 gets exactly these
handicaps, and we count how many zeta zeros below height 2 pi c are still seen.

    PYTHONPATH=src ./.venv/bin/python experiments/exp23c_realistic.py
"""
from __future__ import annotations

import json
import math

import numpy as np

import exp23_device_limits as d
from zv.zeros import load_zeros_float

OUT = d.OUT


def main():
    d.ZEROS = load_zeros_float(4000)
    rng = np.random.default_rng(2323)
    rows = []
    for c in (13, 30):
        L, m, dy, tg = d.setup(c, nyq=max(490.0, 4.4 * math.pi * c))
        V = d.landscape(tg, c)
        e = 0.9 / (V.max() - V.min())
        T = 1 - e * (V - V.min())
        top = 2 * math.pi * c
        for bits in (8, 10, 12, None):
            for ripple in (1e-2, 3e-3, 1e-3, 1e-4):
                Tn = T
                if bits:
                    levels = 2 ** bits - 1
                    Tn = np.round(Tn * levels) / levels
                ph = rng.uniform(0, 2 * np.pi, size=6)
                fr = rng.uniform(0.2, 3.0, size=6)
                Tn = Tn * (1 + ripple * sum(np.cos(f * np.abs(tg) + p) for f, p in zip(fr, ph)) / math.sqrt(3))
                fields, _ = d.cavity(Tn, m, 10**4, rng, trials=4)
                ff = [d.far_field(u, dy, top + 5, step=0.004) for u in fields]
                for floor in (1e-3, 1e-4, 1e-5, 0.0):
                    res = [d.dips(t, np.log10(10.0 ** b + floor), 5, top) for t, b in ff]
                    row = {"cutoff": c, "bits": bits, "ripple": ripple, "detector_floor": floor,
                           "zeros_in_range": res[0]["zeros_in_range"], "found": [r["found"] for r in res],
                           "false": [r["false"] for r in res]}
                    rows.append(row)
                    print("c = %2d  mask %-7s ripple %.0e  detector floor %-6s : zeros seen %s of %d, false dips %s" % (
                        c, ("%d bit" % bits) if bits else "ideal", ripple, ("%.0e" % floor) if floor else "none",
                        row["found"], row["zeros_in_range"], row["false"]), flush=True)
    (OUT / "summary_realistic.json").write_text(json.dumps(rows, indent=1))


if __name__ == "__main__":
    main()
