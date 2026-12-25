"""Experiment 33n: what is the small second wave?  (exploration AFTER the chi mod 3 test; nothing registered here)

Reads the wave of ln(eps) at ONE matrix size (the smallest of the scan, z = N/N_1 near 2.4) for zeta
(c = 4 to 10 and, when present, to 12) and for the characters (d = 4 to 9), removes a polynomial trend of
order 3, 4, 5 or 6, and asks:
  - how much does one wave with a fixed frequency explain (law: q - 1/q, pairs r - 1/r, and half of them)?
  - after the main wave is taken out, where are the peaks that are left, and do they move with the order
    of the trend (a peak that moves or dies with the order is a leftover of the trend, not a wave)?
Output: results/exp33/second_wave.txt
"""
import glob
import json
import re
import sys
from fractions import Fraction
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1] / "results"
OUT = ROOT / "exp33"


def zeta_rows(cmin, cmax):
    best = {}
    for f in glob.glob(str(OUT / "runs" / "c*_N*.json")):
        m = re.match(r"c(\d+)(?:p(\d+))?_N(\d+)\.json", Path(f).name)
        c = float(m.group(1) + "." + (m.group(2) or "0"))
        if not (cmin - 1e-9 <= c <= cmax + 1e-9):
            continue
        if abs(c * 16 - round(c * 16)) > 1e-9:
            continue
        N = int(m.group(3))
        if c not in best or N < best[c][0]:
            best[c] = (N, f)
    rows = []
    for c in sorted(best):
        d = json.load(open(best[c][1]))
        rows.append((c, float(np.log(float(d["smallest_eigenvalue"]))), best[c][0]))
    return rows


def char_rows(name):
    res = json.load(open(OUT / "char_waves" / (name + ".json")))
    return sorted((v["d"], v["ln_eps"], v.get("N", 0)) for v in res.values() if "ln_eps" in v)


def design(d, freqs):
    cols = [np.ones(len(d))]
    for f in freqs:
        cols += [np.cos(2 * np.pi * f * d), np.sin(2 * np.pi * f * d)]
    return np.vstack(cols).T


def share(d, y, freqs):
    A = design(d, freqs)
    co = np.linalg.lstsq(A, y, rcond=None)[0]
    return float(1 - np.var(y - A @ co) / np.var(y)), y - A @ co


def main():
    out = []

    def pr(s=""):
        print(s, flush=True)
        out.append(s)

    sets = [("zeta 4-10", zeta_rows(4, 10), [1.5])]
    z12 = zeta_rows(4, 12)
    if len(z12) > len(sets[0][1]) + 10:
        sets.append(("zeta 4-12", z12, [1.5]))
    for name, main_f in (("chi3", [1.5]), ("chi4", [8 / 3]), ("chi12", [4.8])):
        if (OUT / "char_waves" / (name + ".json")).exists():
            r = char_rows(name)
            if len(r) >= 81:
                sets.append((name, r, main_f))
    cands = [("0.686 (7/5)", 24 / 35), ("0.75 (half of 2)", 0.75), ("0.8333 (3/2)", 5 / 6), ("1.067 (5/3)", 16 / 15),
             ("1.333 (half of 3)", 4 / 3), ("1.5 (2)", 1.5), ("1.905 (7/3)", 40 / 21), ("2.1 (5/2)", 2.1),
             ("2.4 (half of 5)", 2.4), ("2.667 (3)", 8 / 3), ("3.75 (4)", 3.75), ("4.8 (5)", 4.8), ("6.857 (7)", 48 / 7)]
    grid = np.arange(0.3, 7.2, 0.01)
    for name, rows, main_f in sets:
        d = np.array([r[0] for r in rows])
        le = np.array([r[1] for r in rows])
        step = float(np.median(np.diff(d)))
        pr("%s: %d points from %g to %g (step %g; frequencies closer than %.2f cannot be told apart)"
           % (name, len(d), d[0], d[-1], step, 1 / (d[-1] - d[0])))
        x = (d - d.mean()) / (d.max() - d.min())
        for order in (3, 4, 5, 6):
            y = le - np.polyval(np.polyfit(x, le, order), x)
            pr("  trend of order %d removed: rms %.4f" % (order, float(y.std())))
            pr("     one fixed wave:  " + ";  ".join("%s: %.1f%%" % (lab, 100 * share(d, y, [f])[0]) for lab, f in cands if f < 0.5 / step))
            s0, rest = share(d, y, main_f)
            pg = np.array([1 - np.var(share(d, rest, [f])[1]) / np.var(rest) for f in grid[grid < 0.5 / step]])
            idx = [i for i in range(1, len(pg) - 1) if pg[i] > pg[i - 1] and pg[i] >= pg[i + 1]]
            idx = sorted(idx, key=lambda i: -pg[i])[:6]
            pr("     main wave %s taken out (%.1f%%); peaks left (share of the WHOLE wave): %s"
               % (", ".join("%.3f" % f for f in main_f), 100 * s0,
                  ", ".join("%.2f: %.1f%%" % (grid[i], 100 * pg[i] * (1 - s0)) for i in idx)))
        pr("")
    (OUT / "second_wave.txt").write_text("\n".join(out) + "\n")


if __name__ == "__main__":
    main()
